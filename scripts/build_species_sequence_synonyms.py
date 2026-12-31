#!/usr/bin/env python3
"""Build sequence-anchored protein/gene synonym indexes for mouse and dog.

For each species canonical Protein Equivalence Group (PEG), records:
  0. Canonical Ensembl gene IDs, representative protein sequence SHA-256s, and official symbols.
  1. Tier 1 (`exact_protein_sequence`): historical/cross-assembly gene IDs and symbols whose
     annotated full-length amino-acid translation is 100% identical (exact SHA-256) to a
     protein encoded by the canonical gene/PEG (e.g., mm10 Ensembl 102 Olfr* -> GRCm39 Or*,
     mm9 Ensembl 67 ENSMUSG -> GRCm39, CanFam3.1 Ensembl 85 / ROS_Cfam_1.0 Ensembl 115 /
     RefSeq 106 UU_Cfam_GSD_1.0 -> CanFam3.1 Ensembl 98). Symbols matching multiple genes
     inside the SAME PEG are preserved explicitly at PEG level (`exact_protein_sequence_peg_paralog`)
     rather than collapsed to one paralog or discarded as cross-PEG collisions.
  2. Tier 2a (`registry_official_symbol`): strictly unambiguous 1:1 current official registry
     symbols from MGI (`Status == "O"`) or NCBI/VGNC that differ from the Ensembl GTF symbol.
  3. Tier 2b (`registry_withdrawn_symbol`): strictly unambiguous 1:1 withdrawn official symbols
     from MGI (`MRK_List1.rpt` `Status == "W"`).
  4. Tier 2c (`registry_synonym`): curated, unambiguous 1:1 registry synonyms (excluding
     pure-digit tokens, <=2-character abbreviations, and EST/clone/Celera IDs).

Hard safety invariants:
  - Any symbol that is an official symbol of ANY other locus in the full canonical Ensembl GTF
    (including lncRNAs like H19, snRNAs like Rnu1a1, pseudogenes, TR_C/IG_C genes like Trac,
    or unplaced coding genes) or another official MGI/NCBI Gene/Pseudogene is strictly blocked
    from being hijacked by any Tier 1 or Tier 2 alias.
  - Multi-locus chimeric Ensembl models and cross-release named-gene identity conflicts (e.g.
    CanFam3.1 Ensembl 98 `ENSCAFG00000003020` labeled `AFP` vs NCBI `403550` `ALB` / `403551`
    `AFP`) are flagged (`identity_conflict`) and their conflicting symbols/Entrez IDs are
    quarantined rather than treated as interchangeable.
  - Cross-PEG colliding symbols are explicitly quarantined and never auto-mapped.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import re
from collections import defaultdict
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CACHE = Path.home() / ".cache" / "oncoref" / "species-crosswalk-inputs"
TARGET_SELECTION_ROOT = Path.home() / ".cache" / "oncoref" / "sources"

SCHEMA = "oncoref.species-sequence-synonyms"
SCHEMA_VERSION = 4
CROSSWALK_VERSION = "2026-12-31.1"

_AA21 = frozenset("ACDEFGHIKLMNPQRSTVWYU")
_RE_GENE = re.compile(r"\bgene:([^\s]+)")
_RE_SYM = re.compile(r"\bgene_symbol:([^\s]+)")
_RE_GTF_GID = re.compile(r'gene_id "([^"]+)"')
_RE_GTF_NAME = re.compile(r'gene_name "([^"]+)"')
_RE_LOC_SYMBOL = re.compile(r"^LOC\d+$", re.IGNORECASE)
_RE_CLONE_JUNK = re.compile(
    r"^(GA_X|AI\d{5}|AW\d{5}|AV\d{5}|AA\d{5}|BC\d{5}|MGC\d+|RP\d+-|IMAGE:|EST|C7\d{4}|D\d+ERTD)",
    re.IGNORECASE,
)


def is_named_official_symbol(sym: str) -> bool:
    """Return True for a curated non-placeholder official gene symbol (excluding LOC* and Ensembl IDs)."""
    s = str(sym or "").strip()
    if not s or s == "-":
        return False
    if _RE_LOC_SYMBOL.match(s):
        return False
    return not s.startswith(("ENSMUSG", "ENSCAFG"))


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(1 << 20)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def _seq_sha256(seq: str) -> str:
    return hashlib.sha256(seq.strip().rstrip("*").encode("ascii")).hexdigest()


def _unversion(gid: str) -> str:
    return gid.split(".", 1)[0].strip()


def _is_valid_tier2_synonym(sym: str, *, is_withdrawn_official: bool) -> bool:
    s = sym.strip()
    if not s or s == "-":
        return False
    if s.isdigit():
        return False
    if _RE_CLONE_JUNK.match(s):
        return False
    return is_withdrawn_official or len(s) > 2


def _iter_fasta(path: Path):
    cur_header: str | None = None
    chunks: list[str] = []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur_header is not None:
                    yield cur_header, "".join(chunks)
                cur_header = line[1:]
                chunks = []
            else:
                chunks.append(line)
        if cur_header is not None:
            yield cur_header, "".join(chunks)


def _parse_gtf_all_official_symbols(gtf_path: Path) -> dict[str, set[str]]:
    """Map uppercase official gene_name -> set[Ensembl gene_id] across ALL biotypes in canonical GTF."""
    out: dict[str, set[str]] = defaultdict(set)
    with gzip.open(gtf_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 9 or parts[2] != "gene":
                continue
            mg = _RE_GTF_GID.search(parts[8])
            mn = _RE_GTF_NAME.search(parts[8])
            if mg and mn:
                gid = _unversion(mg.group(1))
                name = mn.group(1).strip()
                if name:
                    out[name.upper()].add(gid)
    return out


def _normalize_aa21(seq: str) -> str | None:
    """Normalize an AA21 protein sequence (canonical 20 AAs + U selenocysteine); reject X/internal *."""
    clean = seq.strip().rstrip("*").upper()
    if not clean or (set(clean) - _AA21):
        return None
    return clean


def _parse_ensembl_pep(
    path: Path,
) -> tuple[dict[str, set[str]], dict[str, set[str]], dict[str, set[str]], dict[str, set[str]]]:
    """Return (seq_sha -> gene_ids, gene_id -> symbols, seq_sha -> symbols, gene_id -> seq_shas) for AA21 peptides."""
    seq_to_gids: dict[str, set[str]] = defaultdict(set)
    gid_to_syms: dict[str, set[str]] = defaultdict(set)
    seq_to_syms: dict[str, set[str]] = defaultdict(set)
    gid_to_seqs: dict[str, set[str]] = defaultdict(set)
    for header, seq in _iter_fasta(path):
        clean = _normalize_aa21(seq)
        if not clean:
            continue
        m_gene = _RE_GENE.search(header)
        if not m_gene:
            continue
        gid = _unversion(m_gene.group(1))
        m_sym = _RE_SYM.search(header)
        sym = m_sym.group(1).strip() if m_sym else ""
        h = _seq_sha256(clean)
        seq_to_gids[h].add(gid)
        gid_to_seqs[gid].add(h)
        if sym:
            gid_to_syms[gid].add(sym)
            seq_to_syms[h].add(sym)
    return seq_to_gids, gid_to_syms, seq_to_syms, gid_to_seqs


def _parse_refseq_pep(
    pep_path: Path, feature_table_path: Path
) -> tuple[dict[str, set[str]], dict[str, set[str]], dict[str, set[str]]]:
    """Return (seq_sha -> entrez_ids, entrez_id -> symbols, seq_sha -> symbols) for NCBI RefSeq."""
    prot_to_entrez: dict[str, set[str]] = defaultdict(set)
    prot_to_sym: dict[str, set[str]] = defaultdict(set)
    entrez_to_syms: dict[str, set[str]] = defaultdict(set)
    with gzip.open(feature_table_path, "rt", encoding="utf-8", errors="replace") as fh:
        header = [c.lstrip("#").strip() for c in fh.readline().rstrip("\r\n").split("\t")]
        idx = {name: i for i, name in enumerate(header)}
        i_feat = idx["feature"]
        i_prod = idx["product_accession"]
        i_sym = idx["symbol"]
        i_gid = idx["GeneID"]
        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) <= max(i_feat, i_prod, i_sym, i_gid):
                continue
            if parts[i_feat] != "CDS":
                continue
            prod = parts[i_prod].strip()
            gid = parts[i_gid].strip()
            sym = parts[i_sym].strip()
            if prod and gid:
                prot_to_entrez[prod].add(gid)
            if prod and sym:
                prot_to_sym[prod].add(sym)
            if gid and sym:
                entrez_to_syms[gid].add(sym)

    seq_to_entrez: dict[str, set[str]] = defaultdict(set)
    seq_to_syms: dict[str, set[str]] = defaultdict(set)
    for hdr, seq in _iter_fasta(pep_path):
        clean = _normalize_aa21(seq)
        if not clean:
            continue
        acc = hdr.split()[0].strip()
        gids = prot_to_entrez.get(acc)
        syms = prot_to_sym.get(acc)
        if not gids and not syms:
            continue
        h = _seq_sha256(clean)
        if gids:
            seq_to_entrez[h].update(gids)
        if syms:
            seq_to_syms[h].update(syms)
    return seq_to_entrez, entrez_to_syms, seq_to_syms


def _latest_target_selection_csv(species: str) -> Path:
    packaged = REPO_ROOT / "oncoref" / "data" / f"{species}-target-selection.csv.gz"
    if packaged.is_file():
        return packaged
    root = TARGET_SELECTION_ROOT / f"{species}-target-selection"
    candidates = sorted(root.glob(f"*/{species}-target-selection.csv.gz"))
    if not candidates:
        raise FileNotFoundError(
            f"No {species}-target-selection.csv.gz in {packaged.parent} or {root}"
        )
    return candidates[-1]


def _load_canonical_catalog(
    species: str,
) -> tuple[str, pd.DataFrame, dict[str, str], dict[str, list[str]]]:
    path = _latest_target_selection_csv(species)
    df = pd.read_csv(
        path,
        usecols=[
            "reference_id",
            "entity_id",
            "protein_group_label",
            "representative_gene_id",
            "member_gene_ids",
            "representative_sequence_sha256s",
        ],
    )
    ref_ids = set(df["reference_id"].dropna().astype(str))
    if len(ref_ids) != 1:
        raise ValueError(f"Expected 1 canonical reference_id for {species}, got {ref_ids}")
    ref_id = next(iter(ref_ids))
    gene_to_entity: dict[str, str] = {}
    entity_to_genes: dict[str, list[str]] = {}
    for r in df.itertuples(index=False):
        members = [_unversion(g) for g in json.loads(r.member_gene_ids)]
        entity_to_genes[r.entity_id] = members
        for g in members:
            gene_to_entity[g] = r.entity_id
    return ref_id, df, gene_to_entity, entity_to_genes


def _is_or_symbol(species: str, sym: str) -> bool:
    if not sym:
        return False
    if species == "mouse":
        return sym.startswith("Olfr") or bool(re.match(r"^Or\d+[a-z]+\d+", sym, re.IGNORECASE))
    return bool(re.match(r"^OR\d+[A-Z]+\d+", sym.upper()))


def _build_species(species: str, cache_dir: Path, out_path: Path) -> dict:
    taxon_id = 10090 if species == "mouse" else 9615
    ref_id, cat_df, gene_to_entity, entity_to_genes = _load_canonical_catalog(species)
    canonical_genes = set(gene_to_entity)
    sp_cache = cache_dir / species

    source_releases: list[dict[str, str]] = []

    def _rec_source(sid: str, path: Path, kind: str) -> Path:
        if not path.is_file():
            raise FileNotFoundError(f"Missing required reference file: {path}")
        source_releases.append(
            {
                "id": sid,
                "filename": path.name,
                "kind": kind,
                "sha256": _sha256_file(path),
            }
        )
        return path

    # 1. Canonical proteome + full GTF (for all-biotype official symbol blocklist)
    if species == "mouse":
        canon_pep = _rec_source(
            "grcm39-ensembl115",
            sp_cache / "Mus_musculus.GRCm39.pep.all.fa.gz",
            "canonical_proteome_fasta",
        )
        canon_gtf = _rec_source(
            "grcm39-ensembl115-gtf",
            sp_cache / "Mus_musculus.GRCm39.115.gtf.gz",
            "canonical_gtf",
        )
    else:
        canon_pep = _rec_source(
            "canfam31-ensembl98",
            sp_cache / "Canis_familiaris.CanFam3.1.pep.all.fa.gz",
            "canonical_proteome_fasta",
        )
        canon_gtf = _rec_source(
            "canfam31-ensembl98-gtf",
            sp_cache / "Canis_familiaris.CanFam3.1.98.gtf.gz",
            "canonical_gtf",
        )

    gtf_all_official = _parse_gtf_all_official_symbols(canon_gtf)
    canon_seq_to_gids, canon_gid_to_syms, _, canon_gid_to_seqs = _parse_ensembl_pep(canon_pep)
    canon_seq_to_gids = {
        h: (gids & canonical_genes)
        for h, gids in canon_seq_to_gids.items()
        if (gids & canonical_genes)
    }

    # Track official symbols of NON-catalog loci (lncRNAs, snRNAs, pseudogenes, TR_C/IG_C, unplaced genes)
    # so no Tier-1/Tier-2 alias can EVER hijack an official symbol belonging to another gene!
    def _collides_with_other_official_locus(sym_up: str, target_gids: set[str]) -> bool:
        gtf_owners = gtf_all_official.get(sym_up)
        return bool(gtf_owners and (gtf_owners - target_gids))

    # Tier 0: Canonical symbols (per gene)
    canonical_sym_by_gene: dict[str, set[str]] = defaultdict(set)
    for g in canonical_genes:
        for s in canon_gid_to_syms.get(g, ()):
            if s and not s.startswith(("ENSMUSG", "ENSCAFG")):
                canonical_sym_by_gene[g].add(s)
    for r in cat_df.itertuples(index=False):
        members = entity_to_genes[r.entity_id]
        lbl = str(r.protein_group_label or "").strip()
        if len(members) == 1 and lbl and not lbl.startswith(("ENSMUSG", "ENSCAFG", "PEG:")):
            canonical_sym_by_gene[members[0]].add(lbl)

    canon_sym_to_genes_ci: dict[str, set[str]] = defaultdict(set)
    for g, syms in canonical_sym_by_gene.items():
        for s in syms:
            canon_sym_to_genes_ci[s.upper()].add(g)

    # Tier 1: Exact full-length protein sequence matches across historical/alternate assemblies
    seq_alias_gid_cands: dict[str, set[str]] = defaultdict(set)
    seq_alias_sym_cands: dict[str, set[str]] = defaultdict(set)
    seq_alias_sym_orig: dict[str, set[str]] = defaultdict(set)
    seq_entrez_cands: dict[str, set[str]] = defaultdict(set)

    def _ingest_ensembl_alt(sid: str, path: Path) -> None:
        _rec_source(sid, path, "alternate_proteome_fasta")
        alt_seq_to_gids, alt_gid_to_syms, _, _ = _parse_ensembl_pep(path)
        for h, alt_gids in alt_seq_to_gids.items():
            target_gids = canon_seq_to_gids.get(h)
            if not target_gids:
                continue
            for ag in alt_gids:
                if ag not in canonical_genes:
                    seq_alias_gid_cands[ag].update(target_gids)
                for sym in alt_gid_to_syms.get(ag, ()):
                    if not sym or sym.startswith(("ENSMUSG", "ENSCAFG")) or sym.isdigit():
                        continue
                    up = sym.upper()
                    seq_alias_sym_cands[up].update(target_gids)
                    seq_alias_sym_orig[up].add(sym)

    if species == "mouse":
        _ingest_ensembl_alt("mm10-ensembl102", sp_cache / "Mus_musculus.GRCm38.pep.all.fa.gz")
        _ingest_ensembl_alt("mm9-ensembl67", sp_cache / "Mus_musculus.NCBIM37.67.pep.all.fa.gz")
    else:
        _ingest_ensembl_alt(
            "canfam31-ensembl85", sp_cache / "Canis_familiaris.CanFam3.1.pep.all.r85.fa.gz"
        )
        _ingest_ensembl_alt(
            "roscfam10-ensembl115",
            sp_cache / "Canis_lupus_familiaris.ROS_Cfam_1.0.pep.all.fa.gz",
        )
        ref_pep = _rec_source(
            "refseq106-protein",
            sp_cache / "GCF_011100685.1_UU_Cfam_GSD_1.0_protein.faa.gz",
            "alternate_proteome_fasta",
        )
        ref_ft = _rec_source(
            "refseq106-feature-table",
            sp_cache / "GCF_011100685.1_UU_Cfam_GSD_1.0_feature_table.txt.gz",
            "refseq_feature_table",
        )
        rs_seq_to_entrez, rs_entrez_to_syms, rs_seq_to_syms = _parse_refseq_pep(ref_pep, ref_ft)
        for h, eids in rs_seq_to_entrez.items():
            target_gids = canon_seq_to_gids.get(h)
            if not target_gids:
                continue
            for eid in eids:
                seq_entrez_cands[eid].update(target_gids)
                for sym in rs_entrez_to_syms.get(eid, ()):
                    if sym and not sym.startswith("ENSCAFG") and not sym.isdigit():
                        up = sym.upper()
                        seq_alias_sym_cands[up].update(target_gids)
                        seq_alias_sym_orig[up].add(sym)
        for h, syms in rs_seq_to_syms.items():
            target_gids = canon_seq_to_gids.get(h)
            if not target_gids:
                continue
            for sym in syms:
                if sym and not sym.startswith("ENSCAFG") and not sym.isdigit():
                    up = sym.upper()
                    seq_alias_sym_cands[up].update(target_gids)
                    seq_alias_sym_orig[up].add(sym)

    # Tier 2a (current official registry symbols), Tier 2b (withdrawn official symbols),
    # and Tier 2c (curated unambiguous registry synonyms).
    reg_entrez_cands: dict[str, set[str]] = defaultdict(set)
    official_sym_cands: dict[str, set[str]] = defaultdict(set)
    official_sym_orig: dict[str, set[str]] = defaultdict(set)
    withdrawn_sym_cands: dict[str, set[str]] = defaultdict(set)
    withdrawn_sym_orig: dict[str, set[str]] = defaultdict(set)
    reg_sym_cands: dict[str, set[str]] = defaultdict(set)
    reg_sym_orig: dict[str, set[str]] = defaultdict(set)
    other_registry_official_syms: dict[str, set[str]] = defaultdict(set)  # upper -> owner locus IDs
    conflicted_genes: set[str] = set()
    conflict_quarantined_syms: set[str] = set()

    if species == "mouse":
        p_mrk_ens = _rec_source("mgi-mrk-ensembl", sp_cache / "MRK_ENSEMBL.rpt", "mgi_report")
        p_mrk_entrez = _rec_source("mgi-entrez", sp_cache / "MGI_EntrezGene.rpt", "mgi_report")
        p_mrk_list1 = _rec_source("mgi-mrk-list1", sp_cache / "MRK_List1.rpt", "mgi_report")

        mgi_to_ens: dict[str, set[str]] = defaultdict(set)
        with p_mrk_ens.open(encoding="utf-8", errors="replace") as fh:
            for line in fh:
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) < 6:
                    continue
                mgi_id = parts[0].strip()
                ens_gid = _unversion(parts[5].strip())
                if mgi_id.startswith("MGI:") and ens_gid in canonical_genes:
                    mgi_to_ens[mgi_id].add(ens_gid)

        mgi_unique = {k: next(iter(v)) for k, v in mgi_to_ens.items() if len(v) == 1}

        with p_mrk_entrez.open(encoding="utf-8", errors="replace") as fh:
            for line in fh:
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) < 9:
                    continue
                mgi_id = parts[0].strip()
                sym = parts[1].strip()
                status = parts[2].strip()
                entrez = parts[8].strip()
                ens_gid = mgi_unique.get(mgi_id)
                if not ens_gid:
                    continue
                if entrez.isdigit():
                    reg_entrez_cands[entrez].add(ens_gid)
                if status == "O" and _is_valid_tier2_synonym(sym, is_withdrawn_official=True):
                    official_sym_cands[sym.upper()].add(ens_gid)
                    official_sym_orig[sym.upper()].add(sym)

        with p_mrk_list1.open(encoding="utf-8", errors="replace") as fh:
            _hdr = fh.readline()
            for line in fh:
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) < 12:
                    continue
                mgi_id = parts[0].strip()
                sym = parts[6].strip()
                status = parts[7].strip()
                mtype = parts[9].strip()
                # Record ALL official MGI Gene / Pseudogene symbols to prevent cross-locus hijacking
                if status == "O" and mtype in ("Gene", "Pseudogene") and sym:
                    owner = mgi_unique.get(mgi_id, mgi_id)
                    other_registry_official_syms[sym.upper()].add(owner)
                if mtype != "Gene":
                    continue
                if status == "O":
                    ens_gid = mgi_unique.get(mgi_id)
                    if not ens_gid:
                        continue
                    if _is_valid_tier2_synonym(sym, is_withdrawn_official=True):
                        official_sym_cands[sym.upper()].add(ens_gid)
                        official_sym_orig[sym.upper()].add(sym)
                    syns_raw = parts[11].strip()
                    if syns_raw:
                        for s in syns_raw.split("|"):
                            s = s.strip()
                            if _is_valid_tier2_synonym(s, is_withdrawn_official=False):
                                reg_sym_cands[s.upper()].add(ens_gid)
                                reg_sym_orig[s.upper()].add(s)
                elif status == "W" and len(parts) >= 13:
                    curr_mgi = parts[12].strip()
                    ens_gid = mgi_unique.get(curr_mgi)
                    if ens_gid and _is_valid_tier2_synonym(sym, is_withdrawn_official=True):
                        withdrawn_sym_cands[sym.upper()].add(ens_gid)
                        withdrawn_sym_orig[sym.upper()].add(sym)
    else:
        p_ncbi = _rec_source(
            "ncbi-canis-gene-info",
            sp_cache / "Canis_familiaris.gene_info.gz",
            "ncbi_gene_info",
        )
        seq_entrez_unique = {k: next(iter(v)) for k, v in seq_entrez_cands.items() if len(v) == 1}
        canon_sym_unique = {
            k: next(iter(v)) for k, v in canon_sym_to_genes_ci.items() if len(v) == 1
        }
        ncbi_rows: list[dict] = []
        ncbi_coding_by_sym_ci: dict[str, list[dict]] = defaultdict(list)
        with gzip.open(p_ncbi, "rt", encoding="utf-8", errors="replace") as fh:
            hdr = fh.readline().lstrip("#").rstrip("\r\n").split("\t")
            idx = {n: i for i, n in enumerate(hdr)}
            i_gid = idx["GeneID"]
            i_sym = idx["Symbol"]
            i_syn = idx["Synonyms"]
            i_dbx = idx["dbXrefs"]
            i_type = idx["type_of_gene"]
            for line in fh:
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) <= max(i_gid, i_sym, i_syn, i_dbx, i_type):
                    continue
                entrez = parts[i_gid].strip()
                sym = parts[i_sym].strip()
                syns_raw = parts[i_syn].strip()
                dbx = parts[i_dbx].strip()
                gtype = parts[i_type].strip()
                ens_all = (
                    [
                        _unversion(tok.split("Ensembl:", 1)[1])
                        for tok in dbx.split("|")
                        if tok.startswith("Ensembl:")
                    ]
                    if dbx != "-"
                    else []
                )
                ens_canon = sorted({g for g in ens_all if g in canonical_genes})
                row = {
                    "ez": entrez,
                    "sym": sym,
                    "syns": [
                        s.strip() for s in syns_raw.split("|") if s.strip() and s.strip() != "-"
                    ]
                    if syns_raw and syns_raw != "-"
                    else [],
                    "ens_all": ens_all,
                    "ens_canon": ens_canon,
                    "type": gtype,
                }
                ncbi_rows.append(row)
                if sym and sym != "-" and gtype == "protein-coding":
                    ncbi_coding_by_sym_ci[sym.upper()].append(row)

        # Pass 1 (anchored): exact RefSeq protein sequence or direct canonical Ensembl dbXref.
        # Disagreements between exact_seq and dbXref are never resolved by guessing.
        anchored_ez_to_ens: dict[str, str] = {}
        anchored_ens_to_rows: dict[str, list[dict]] = defaultdict(list)
        for row in ncbi_rows:
            ez = row["ez"]
            s_ens = seq_entrez_unique.get(ez)
            d_ens = (
                row["ens_canon"][0]
                if len(row["ens_canon"]) == 1 and row["type"] == "protein-coding"
                else None
            )
            if s_ens and d_ens and s_ens != d_ens:
                # Conflicting protein-sequence vs Ensembl dbXref anchor (#980)
                continue
            chosen = s_ens or d_ens
            if chosen:
                anchored_ez_to_ens[ez] = chosen
                anchored_ens_to_rows[chosen].append(row)

        # Pass 2 (guarded symbol-to-Entrez fallback, #980):
        # Only fall back by canonical symbol when the NCBI protein-coding gene has NO
        # Ensembl dbXref pointing to a different gene ID, owns the symbol uniquely, and
        # the target canonical Ensembl gene is not already anchored to another named gene.
        mapped_ez_to_ens: dict[str, str] = dict(anchored_ez_to_ens)
        ens_to_ncbi_rows: dict[str, list[dict]] = defaultdict(list)
        for g, rows_g in anchored_ens_to_rows.items():
            ens_to_ncbi_rows[g].extend(rows_g)

        for row in ncbi_rows:
            ez = row["ez"]
            if ez in mapped_ez_to_ens:
                continue
            if row["type"] != "protein-coding":
                continue
            if row["ens_all"]:
                # Explicit Ensembl dbXref outside canonical_genes (e.g. split post-CanFam3.1 locus
                # like AFP 403551 -> ENSCAFG00000053620): never bridge onto another gene by symbol.
                continue
            sym = row["sym"]
            if not is_named_official_symbol(sym):
                continue
            up = sym.upper()
            if len(ncbi_coding_by_sym_ci.get(up, ())) != 1:
                continue
            cand = canon_sym_unique.get(up)
            if not cand:
                continue
            existing_named = [
                r for r in anchored_ens_to_rows.get(cand, ()) if is_named_official_symbol(r["sym"])
            ]
            if existing_named:
                continue
            mapped_ez_to_ens[ez] = cand
            ens_to_ncbi_rows[cand].append(row)

        # Identify multi-locus / cross-release named-gene identity conflicts (#980):
        #   1) >1 distinct named (non-LOC) protein-coding NCBI genes map to the same canonical gene
        #      (e.g. chimeric Ensembl 98 models merging PNLIP+PNLIPRP1, ABCA5+ABCA8+ABCA9, etc.).
        #   2) A canonical gene's Ensembl 98 GTF symbol is the official current symbol of a DIFFERENT
        #      protein-coding NCBI gene while the canonical gene maps to another named NCBI gene
        #      (e.g. ENSCAFG00000003020: Ensembl 98 GTF AFP [403551] vs NCBI dbXref ALB [403550]).
        selected_row_by_ens: dict[str, dict] = {}
        for g in sorted(canonical_genes):
            rows_g = ens_to_ncbi_rows.get(g, [])
            named_rows = [r for r in rows_g if is_named_official_symbol(r["sym"])]
            mapped_ezs = {r["ez"] for r in rows_g}
            csyms_named = [
                s for s in canonical_sym_by_gene.get(g, ()) if is_named_official_symbol(s)
            ]

            has_multi_named = len(named_rows) > 1
            has_cross_release_conflict = False
            conflicting_syms: set[str] = set()
            if named_rows:
                for cs in csyms_named:
                    other_owners = [
                        o
                        for o in ncbi_coding_by_sym_ci.get(cs.upper(), ())
                        if o["ez"] not in mapped_ezs
                    ]
                    if other_owners:
                        has_cross_release_conflict = True
                        conflicting_syms.add(cs.upper())
                        for nr in named_rows:
                            conflicting_syms.add(nr["sym"].upper())
            if has_multi_named:
                for cs in csyms_named:
                    conflicting_syms.add(cs.upper())
                for nr in named_rows:
                    conflicting_syms.add(nr["sym"].upper())

            if has_multi_named or has_cross_release_conflict:
                conflicted_genes.add(g)
                conflict_quarantined_syms.update(conflicting_syms)
                continue

            # Clean non-conflicted locus: keep at most one unambiguous Entrez record
            # (preferring the single named gene over identical-protein LOC* paralogs).
            if len(named_rows) == 1:
                selected_row_by_ens[g] = named_rows[0]
            elif len(rows_g) == 1:
                selected_row_by_ens[g] = rows_g[0]

        # Record official NCBI symbols for hijack prevention across ALL loci
        selected_ez_to_ens = {r["ez"]: g for g, r in selected_row_by_ens.items()}
        for row in ncbi_rows:
            sym = row["sym"]
            if sym and sym != "-":
                owner = selected_ez_to_ens.get(row["ez"]) or f"GeneID:{row['ez']}"
                other_registry_official_syms[sym.upper()].add(owner)

        # Populate Tier 2a (current official NCBI/VGNC symbol), Tier 2c (synonyms), and Entrez
        # strictly for clean 1:1 non-conflicted genes (never classifying current symbols as withdrawn).
        for g, row in selected_row_by_ens.items():
            entrez = row["ez"]
            sym = row["sym"]
            if entrez.isdigit():
                reg_entrez_cands[entrez].add(g)
            if _is_valid_tier2_synonym(sym, is_withdrawn_official=True):
                official_sym_cands[sym.upper()].add(g)
                official_sym_orig[sym.upper()].add(sym)
            for s in row["syns"]:
                if _is_valid_tier2_synonym(s, is_withdrawn_official=False):
                    reg_sym_cands[s.upper()].add(g)
                    reg_sym_orig[s.upper()].add(s)

    def _is_hijacked_official_symbol(sym_up: str, target_gids: set[str]) -> bool:
        if _collides_with_other_official_locus(sym_up, target_gids):
            return True
        owners = other_registry_official_syms.get(sym_up)
        return bool(owners and (owners - target_gids))

    # Assemble strictly unambiguous per-gene & per-PEG records
    gene_seq_gids: dict[str, set[str]] = defaultdict(set)
    gene_seq_syms: dict[str, set[str]] = defaultdict(set)
    gene_official_syms: dict[str, set[str]] = defaultdict(set)
    gene_withdrawn_syms: dict[str, set[str]] = defaultdict(set)
    gene_reg_syms: dict[str, set[str]] = defaultdict(set)
    gene_entrez: dict[str, set[str]] = defaultdict(set)
    peg_paralog_seq_syms: dict[str, set[str]] = defaultdict(set)
    peg_paralog_seq_gids: dict[str, set[str]] = defaultdict(set)

    ambiguous_symbols: set[str] = set(conflict_quarantined_syms)
    hijacks_blocked = 0
    ambiguous_gids = 0

    for ag, targets in seq_alias_gid_cands.items():
        if targets & conflicted_genes:
            ambiguous_gids += 1
            continue
        if len(targets) == 1:
            gene_seq_gids[next(iter(targets))].add(ag)
        else:
            pegs = {gene_to_entity[g] for g in targets}
            if len(pegs) == 1:
                peg_paralog_seq_gids[next(iter(pegs))].add(ag)
            else:
                ambiguous_gids += 1

    if species == "dog":
        # Dog Entrez IDs already passed strict 1:1 non-conflicted selection above (#980)
        for eid, targets in reg_entrez_cands.items():
            if len(targets) == 1:
                g = next(iter(targets))
                if g not in conflicted_genes:
                    gene_entrez[g].add(eid)
    else:
        all_entrez_keys = set(seq_entrez_cands) | set(reg_entrez_cands)
        for eid in all_entrez_keys:
            t = seq_entrez_cands[eid] if eid in seq_entrez_cands else reg_entrez_cands[eid]
            if len(t) == 1:
                gene_entrez[next(iter(t))].add(eid)

    # Tier 0: canonical symbols
    for up, gids in canon_sym_to_genes_ci.items():
        if len(gids) > 1:
            pegs = {gene_to_entity[g] for g in gids}
            if len(pegs) > 1:
                ambiguous_symbols.add(up)
            else:
                # Same-PEG identical-sequence paralogs sharing one canonical symbol
                for g in gids:
                    for s in canonical_sym_by_gene[g]:
                        if s.upper() == up:
                            peg_paralog_seq_syms[next(iter(pegs))].add(s)
                ambiguous_symbols.add(up)

    claimed_ci: set[str] = set(canon_sym_to_genes_ci)

    # Tier 1: exact full-length protein sequence symbols
    for up, gids in seq_alias_sym_cands.items():
        if up in claimed_ci or up in ambiguous_symbols:
            continue
        if gids & conflicted_genes:
            ambiguous_symbols.add(up)
            continue
        if _is_hijacked_official_symbol(up, gids):
            hijacks_blocked += 1
            ambiguous_symbols.add(up)
            continue
        if len(gids) == 1:
            g = next(iter(gids))
            for s in sorted(seq_alias_sym_orig[up]):
                gene_seq_syms[g].add(s)
            claimed_ci.add(up)
        else:
            pegs = {gene_to_entity[g] for g in gids}
            if len(pegs) == 1:
                peg_id = next(iter(pegs))
                for s in sorted(seq_alias_sym_orig[up]):
                    peg_paralog_seq_syms[peg_id].add(s)
                claimed_ci.add(up)
            else:
                ambiguous_symbols.add(up)

    # Tier 2a: current official registry symbols (NCBI/VGNC or MGI Status == "O")
    for up, gids in official_sym_cands.items():
        if up in claimed_ci or up in ambiguous_symbols:
            continue
        if gids & conflicted_genes:
            ambiguous_symbols.add(up)
            continue
        if _is_hijacked_official_symbol(up, gids):
            hijacks_blocked += 1
            ambiguous_symbols.add(up)
            continue
        if len(gids) == 1:
            g = next(iter(gids))
            for s in sorted(official_sym_orig[up]):
                gene_official_syms[g].add(s)
            claimed_ci.add(up)
        else:
            ambiguous_symbols.add(up)

    # Tier 2b: genuinely withdrawn official symbols (MGI Status == "W")
    for up, gids in withdrawn_sym_cands.items():
        if up in claimed_ci or up in ambiguous_symbols:
            continue
        if gids & conflicted_genes:
            ambiguous_symbols.add(up)
            continue
        if _is_hijacked_official_symbol(up, gids):
            hijacks_blocked += 1
            ambiguous_symbols.add(up)
            continue
        if len(gids) == 1:
            g = next(iter(gids))
            for s in sorted(withdrawn_sym_orig[up]):
                gene_withdrawn_syms[g].add(s)
            claimed_ci.add(up)
        else:
            ambiguous_symbols.add(up)

    # Tier 2c: curated unambiguous registry synonyms
    for up, gids in reg_sym_cands.items():
        if up in claimed_ci or up in ambiguous_symbols:
            continue
        if gids & conflicted_genes:
            ambiguous_symbols.add(up)
            continue
        if _is_hijacked_official_symbol(up, gids):
            hijacks_blocked += 1
            ambiguous_symbols.add(up)
            continue
        if len(gids) == 1:
            g = next(iter(gids))
            for s in sorted(reg_sym_orig[up]):
                gene_reg_syms[g].add(s)
            claimed_ci.add(up)
        else:
            ambiguous_symbols.add(up)

    # Build compact per-PEG entities payload (rep SHA-256s + all AA21 alternate isoform 20-hex prefixes)
    entities: list[dict] = []
    or_gene_ids: set[str] = set()
    or_symbols: set[str] = set()
    total_alt_isoform_hashes = 0

    for r in cat_df.itertuples(index=False):
        members = entity_to_genes[r.entity_id]
        rep_shas = json.loads(r.representative_sequence_sha256s)
        rep_sha_set = set(rep_shas)
        all_member_shas: set[str] = set()
        for g in members:
            all_member_shas.update(canon_gid_to_seqs.get(g, ()))
        # Store compact 20-hex SHA-256 prefixes for all non-representative AA21 splice isoforms
        # (including selenoproteins with U that have rep_shas=[] in v1 AA20 catalogs)
        alt_prefixes = sorted({h[:20] for h in all_member_shas - rep_sha_set})
        total_alt_isoform_hashes += len(alt_prefixes)
        gene_records: list[dict] = []
        is_or_peg = False
        peg_all_syms: set[str] = set()
        for g in members:
            csyms = sorted(canonical_sym_by_gene.get(g, set()))
            ssyms = sorted(gene_seq_syms.get(g, set()))
            osyms = sorted(gene_official_syms.get(g, set()))
            wsyms = sorted(gene_withdrawn_syms.get(g, set()))
            rsyms = sorted(gene_reg_syms.get(g, set()))
            sgids = sorted(gene_seq_gids.get(g, set()))
            eids = sorted(gene_entrez.get(g, set()))
            all_g_syms = csyms + ssyms + osyms + wsyms + rsyms
            if any(_is_or_symbol(species, s) for s in all_g_syms):
                or_gene_ids.add(g)
                or_symbols.update(all_g_syms)
                is_or_peg = True
            peg_all_syms.update(all_g_syms)
            rec: dict = {"g": g}
            if csyms:
                rec["cs"] = csyms
            if ssyms:
                rec["ss"] = ssyms
            if osyms:
                rec["os"] = osyms
            if wsyms:
                rec["ws"] = wsyms
            if rsyms:
                rec["rs"] = rsyms
            if sgids:
                rec["sg"] = sgids
            if eids:
                rec["ez"] = eids
            if g in conflicted_genes:
                rec["ic"] = True
            gene_records.append(rec)

        ps = sorted(peg_paralog_seq_syms.get(r.entity_id, set()))
        pg = sorted(peg_paralog_seq_gids.get(r.entity_id, set()))
        if any(_is_or_symbol(species, s) for s in ps):
            is_or_peg = True
            or_gene_ids.update(members)
        if is_or_peg:
            or_symbols.update(peg_all_syms)
            or_symbols.update(ps)

        # Compact storage: when a PEG has a single representative sequence whose 20-hex prefix
        # equals entity_id[4:] (true for >99% of PEGs), omit redundant 64-char "q" hex strings;
        # loader reconstructs rep_sha20s = (eid[4:],) automatically.
        rep_prefixes = sorted({h[:20] for h in rep_shas})
        ent_rec: dict = {
            "e": r.entity_id,
            "l": str(r.protein_group_label),
            "m": gene_records,
        }
        if not (len(rep_prefixes) == 1 and r.entity_id == f"PEG:{rep_prefixes[0]}"):
            ent_rec["q"] = rep_prefixes
        if alt_prefixes:
            ent_rec["aq"] = alt_prefixes
        if ps:
            ent_rec["ps"] = ps
        if pg:
            ent_rec["pg"] = pg
        entities.append(ent_rec)

    payload = {
        "schema": SCHEMA,
        "schema_version": SCHEMA_VERSION,
        "version": CROSSWALK_VERSION,
        "species": species,
        "taxon_id": taxon_id,
        "canonical_reference_id": ref_id,
        "sequence_alphabet": "AA21 (canonical 20 AAs + U selenocysteine)",
        "source_releases": source_releases,
        "summary": {
            "canonical_pegs": len(entities),
            "canonical_genes": len(canonical_genes),
            "canonical_symbols": sum(len(v) for v in canonical_sym_by_gene.values()),
            "alternate_isoform_aa21_hashes": total_alt_isoform_hashes,
            "exact_sequence_symbol_aliases": sum(len(v) for v in gene_seq_syms.values()),
            "exact_sequence_peg_paralog_symbols": sum(
                len(v) for v in peg_paralog_seq_syms.values()
            ),
            "exact_sequence_gene_id_aliases": sum(len(v) for v in gene_seq_gids.values()),
            "exact_sequence_peg_paralog_gene_ids": sum(
                len(v) for v in peg_paralog_seq_gids.values()
            ),
            "registry_official_symbol_aliases": sum(len(v) for v in gene_official_syms.values()),
            "registry_withdrawn_symbol_aliases": sum(len(v) for v in gene_withdrawn_syms.values()),
            "registry_synonym_aliases": sum(len(v) for v in gene_reg_syms.values()),
            "unambiguous_entrez_ids": sum(len(v) for v in gene_entrez.values()),
            "multi_locus_identity_conflicts": len(conflicted_genes),
            "non_target_official_symbol_hijacks_blocked": hijacks_blocked,
            "ambiguous_symbols_quarantined": len(ambiguous_symbols),
            "ambiguous_sequence_gene_ids_quarantined": ambiguous_gids,
            "or_gene_ids": len(or_gene_ids),
            "or_symbols": len(or_symbols),
        },
        "or_gene_ids": sorted(or_gene_ids),
        "ambiguous_symbols": sorted(ambiguous_symbols),
        "entities": entities,
    }

    out_path.parent.mkdir(parents=True, exist_ok=True)
    raw_bytes = json.dumps(payload, separators=(",", ":"), sort_keys=False).encode("utf-8")
    with (
        out_path.open("wb") as raw_fh,
        gzip.GzipFile(filename="", mode="wb", fileobj=raw_fh, compresslevel=9, mtime=0) as gz_fh,
    ):
        gz_fh.write(raw_bytes)

    print(
        f"[{species}] wrote {out_path} ({out_path.stat().st_size:,} B) | "
        + json.dumps(payload["summary"], sort_keys=True)
    )
    return payload


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE)
    parser.add_argument("--species", choices=("mouse", "dog", "both"), default="both")
    args = parser.parse_args()

    targets = ("mouse", "dog") if args.species == "both" else (args.species,)
    for sp in targets:
        out = REPO_ROOT / "oncoref" / "data" / "species" / sp / "sequence-synonyms.json.gz"
        _build_species(sp, args.cache_dir, out)


if __name__ == "__main__":
    main()
