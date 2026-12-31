# Licensed under the Apache License, Version 2.0.
"""Sequence-anchored protein/gene synonym resolution for mouse and dog references.

Each canonical Protein Equivalence Group (PEG) in ``oncoref/data/species/<species>/
sequence-synonyms.json.gz`` records:
  - canonical Ensembl gene IDs, representative protein sequence SHA-256 digests, and
    canonical gene symbols;
  - Tier 1 (``exact_protein_sequence``): historical/cross-assembly gene IDs and symbols
    whose full-length amino-acid translation is 100% identical to a canonical protein,
    including PEG-level paralog aliases (`exact_protein_sequence_peg_paralog`) when
    identical-sequence paralogs live inside the same PEG;
  - Tier 2a (``registry_official_symbol``): unambiguous 1:1 current official registry
    symbols from MGI or NCBI/VGNC that differ from the canonical Ensembl GTF symbol;
  - Tier 2b (``registry_withdrawn_symbol``): unambiguous 1:1 official withdrawn symbols
    from MGI (``Status == "W"``);
  - Tier 2c (``registry_synonym``): curated, unambiguous 1:1 registry synonyms (with
    non-coding/other-locus official symbols, pure digits, <=2-char nicknames, and
    EST/clone IDs blocked).

Ambiguous cross-locus symbols, multi-locus/cross-release identity conflicts (e.g.
canine CanFam3.1 chimeric ``ENSCAFG00000003020`` spanning ALB/AFP/AFM), and
non-target official symbols (e.g. lncRNAs like H19 or TR_C genes like Trac) are
quarantined and never auto-mapped across distinct loci.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import re
from collections.abc import Iterable
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

from . import reference_data
from .species import resolve_species

_DATA_ROOT = Path(__file__).parent / "data" / "species"

SCHEMA = "oncoref.species-sequence-synonyms"
_AA21 = frozenset("ACDEFGHIKLMNPQRSTVWYU")
_RE_HEX_SHA = re.compile(r"^[0-9a-f]{20}(?:[0-9a-f]{44})?$")


@dataclass(frozen=True)
class SpeciesSynonymIndex:
    """In-memory lookup index built from ``sequence-synonyms.json.gz``."""

    species: str
    taxon_id: int
    canonical_reference_id: str
    version: str
    summary: dict[str, int]
    source_releases: tuple[dict[str, str], ...]
    or_gene_ids: frozenset[str]
    ambiguous_symbols_ci: frozenset[str]
    canonical_genes: frozenset[str]
    gene_to_entity: dict[str, str]
    entity_records: dict[str, dict]
    seq_sha_to_entities: dict[str, tuple[str, ...]]
    rep_sha20_to_entities: dict[str, tuple[str, ...]]
    alt_isoform_sha20_to_entities: dict[str, tuple[str, ...]]
    # Resolution maps: input -> (canonical_gene_id, tier)
    gene_id_map: dict[str, tuple[str, str]]
    entrez_map: dict[str, tuple[str, str]]
    symbol_exact_map: dict[str, tuple[str, str]]
    symbol_ci_map: dict[str, tuple[str, str]]
    # Same-PEG paralog maps (gene_id is None, entity_id is exact PEG): input -> (entity_id, tier)
    peg_paralog_gene_id_map: dict[str, tuple[str, str]]
    peg_paralog_symbol_ci_map: dict[str, tuple[str, str]]

    def resolve_one(self, raw: str) -> tuple[str | None, str | None, str]:
        """Resolve one identifier to ``(canonical_gene_id, entity_id, tier)``."""
        from .gene_ids import _is_missing_identifier, unversioned

        if _is_missing_identifier(raw):
            return None, None, "empty"
        text = str(raw).strip()
        if not text:
            return None, None, "empty"

        # 1. Version-stripped Ensembl gene ID (canonical or exact-sequence historical alias)
        base = unversioned(text).upper()
        if base in self.gene_id_map:
            gid, tier = self.gene_id_map[base]
            return gid, self.gene_to_entity[gid], tier
        if base in self.peg_paralog_gene_id_map:
            eid, tier = self.peg_paralog_gene_id_map[base]
            return None, eid, tier

        # 2. Pure numeric NCBI Entrez GeneID (never fall through into symbol maps)
        if text.isdigit():
            if text in self.entrez_map:
                gid, tier = self.entrez_map[text]
                return gid, self.gene_to_entity[gid], tier
            return None, None, "unmapped"

        # 3. Exact-case symbol (canonical > exact_protein_sequence > withdrawn > synonym)
        if text in self.symbol_exact_map:
            gid, tier = self.symbol_exact_map[text]
            return gid, self.gene_to_entity[gid], tier

        # 4. Case-insensitive symbol fallback (respecting same-PEG paralogs & quarantine)
        up = text.upper()
        if up in self.peg_paralog_symbol_ci_map:
            eid, tier = self.peg_paralog_symbol_ci_map[up]
            return None, eid, tier
        if up in self.ambiguous_symbols_ci:
            return None, None, "ambiguous_quarantined"
        if up in self.symbol_ci_map:
            gid, tier = self.symbol_ci_map[up]
            return gid, self.gene_to_entity[gid], tier

        return None, None, "unmapped"

    def resolve_many(
        self, identifiers: Iterable[str]
    ) -> list[tuple[str, str | None, str | None, str]]:
        """Resolve an iterable of identifiers, returning ``(input, gene_id, entity_id, tier)``."""
        return [(str(x), *self.resolve_one(x)) for x in identifiers]

    def synonyms_for_sequence(self, seq_or_sha: str) -> tuple[dict, ...]:
        """Return defensive copies of all PEG records encoding a protein sequence (AA21 or 20/64-char SHA-256).

        Searches both representative sequences and all AA21 alternate splice isoforms (including
        selenoproteins containing ``U``). Returns multiple records when an alternate splice
        isoform is identical across two separate PEGs.
        """
        q = str(seq_or_sha).strip()
        if not q:
            return ()
        ql = q.lower()
        if _RE_HEX_SHA.fullmatch(ql):
            sha64 = ql if len(ql) == 64 else ""
            sha20 = ql[:20]
        else:
            clean = "".join(q.split()).removesuffix("*").upper()
            if not clean or (set(clean) - _AA21):
                return ()
            sha64 = hashlib.sha256(clean.encode("ascii")).hexdigest()
            sha20 = sha64[:20]
        hits: list[str] = []
        if sha64 and sha64 in self.seq_sha_to_entities:
            hits.extend(self.seq_sha_to_entities[sha64])
        elif sha20 in self.rep_sha20_to_entities:
            hits.extend(self.rep_sha20_to_entities[sha20])
        if sha20 in self.alt_isoform_sha20_to_entities:
            for eid in self.alt_isoform_sha20_to_entities[sha20]:
                if eid not in hits:
                    hits.append(eid)
        return tuple(dict(self.entity_records[eid]) for eid in hits)

    def synonyms_for(self, query: str) -> dict | None:
        """Return a defensive copy of the sequence-anchored synonym record for a PEG, SHA-256, gene ID, or symbol."""
        q = str(query).strip()
        if not q:
            return None
        if q in self.entity_records:
            return dict(self.entity_records[q])
        if _RE_HEX_SHA.fullmatch(q.lower()):
            seq_hits = self.synonyms_for_sequence(q)
            if len(seq_hits) == 1:
                return seq_hits[0]
            return None
        _gid, eid, _tier = self.resolve_one(q)
        if eid and eid in self.entity_records:
            return dict(self.entity_records[eid])
        return None


def _build_human_synonym_index() -> SpeciesSynonymIndex:
    """Build a unified ``SpeciesSynonymIndex`` for human from ``gene_ids`` and the packaged catalog."""
    from . import gene_ids, species_target_selection
    from .load_dataset import get_data

    selected = resolve_species("human")
    meta = species_target_selection.packaged_species_metadata(selected) or {}
    cat = species_target_selection.packaged_species_results(selected, copy=False)

    canonical_genes: set[str] = set()
    gene_to_entity: dict[str, str] = {}
    entity_records: dict[str, dict] = {}
    seq_sha_map: dict[str, list[str]] = {}
    rep_sha20_map: dict[str, list[str]] = {}
    gene_id_map: dict[str, tuple[str, str]] = {}
    entrez_map: dict[str, tuple[str, str]] = {}
    symbol_exact_map: dict[str, tuple[str, str]] = {}
    symbol_ci_map: dict[str, tuple[str, str]] = {}
    symbol_ci_targets: dict[str, set[str]] = {}
    or_gids: set[str] = set()

    # Pre-fetch canonical gene space & aliases once (avoids 20k per-row regex/resolve calls)
    canon_gene_idx = gene_ids._canonical_gene_index()
    ens_aliases = gene_ids.ensembl_id_aliases()
    or_re = re.compile(r"^OR\d+[A-Z]+\d+P?$")

    eids_col = cat["entity_id"].tolist()
    lbls_col = cat["protein_group_label"].tolist()
    members_col = cat["member_gene_ids"].tolist()
    if "representative_sequence_sha256s" in cat.columns:
        shas_col = cat["representative_sequence_sha256s"].tolist()
    else:
        shas_col = [None] * len(eids_col)

    # Track canonical member genes & symbols
    canon_sym_by_gid: dict[str, str] = {}
    for eid_raw, lbl_raw, members_raw, raw_shas in zip(eids_col, lbls_col, members_col, shas_col):
        eid = "" if eid_raw is None else str(eid_raw)
        lbl = "" if lbl_raw is None else str(lbl_raw)
        raw_m = "[]" if members_raw is None else str(members_raw)
        if (
            raw_m.startswith('["')
            and raw_m.endswith('"]')
            and '","' not in raw_m
            and "\\" not in raw_m
        ):
            members_t: tuple[str, ...] = (raw_m[2:-2],)
        else:
            members_t = tuple(str(g) for g in json.loads(raw_m))
        if raw_shas is None or raw_shas == "" or raw_shas == "[]":
            rep_shas: tuple[str, ...] = ()
        else:
            raw_s = str(raw_shas)
            if (
                raw_s.startswith('["')
                and raw_s.endswith('"]')
                and '","' not in raw_s
                and "\\" not in raw_s
            ):
                s_val = raw_s[2:-2]
                rep_shas = (s_val,) if s_val else ()
            else:
                try:
                    rep_shas = tuple(str(s) for s in json.loads(raw_s) if s)
                except (TypeError, ValueError):
                    rep_shas = ()
        # Human PEG:<hash> entity IDs hash sorted member_gene_ids (never protein sequence SHA-256),
        # so do not treat eid[4:] as a sequence hash prefix when representative_sequence_sha256s is empty.

        canon_syms: list[str] = []
        for gid in members_t:
            canonical_genes.add(gid)
            gene_to_entity[gid] = eid
            gene_id_map[gid] = (gid, "canonical_gene_id")
            lookup_gid = ens_aliases.get(gid, gid)
            hit = canon_gene_idx.get(lookup_gid)
            if hit is None and ("." in gid or not gid.startswith("ENSG")):
                sym = gene_ids.canonical_gene_symbol(gid)
            else:
                sym = hit[0] if hit is not None else None
            if sym:
                canon_sym_by_gid[gid] = sym
                canon_syms.append(sym)
                if or_re.match(sym):
                    or_gids.add(gid)
                up_sym = sym.upper()
                targets = symbol_ci_targets.get(up_sym)
                if targets is None:
                    symbol_ci_targets[up_sym] = {eid}
                else:
                    targets.add(eid)

        for sha in rep_shas:
            seq_bucket = seq_sha_map.get(sha)
            if seq_bucket is None:
                seq_sha_map[sha] = [eid]
            else:
                seq_bucket.append(eid)
            prefix20 = sha[:20]
            bucket = rep_sha20_map.get(prefix20)
            if bucket is None:
                rep_sha20_map[prefix20] = [eid]
            elif eid not in bucket:
                bucket.append(eid)

        entity_records[eid] = {
            "entity_id": eid,
            "protein_group_label": lbl,
            "member_gene_ids": members_t,
            "representative_sequence_sha256s": rep_shas,
            "alternate_isoform_sha256_prefixes": (),
            "canonical_symbols": tuple(sorted(set(canon_syms))),
            "exact_sequence_symbols": (),
            "exact_sequence_peg_paralog_symbols": (),
            "registry_official_symbols": (),
            "registry_withdrawn_symbols": (),
            "registry_synonyms": (),
            "exact_sequence_gene_ids": (),
            "exact_sequence_peg_paralog_gene_ids": (),
            "entrez_gene_ids": (),
            "identity_conflict": False,
        }

    # Ambiguous canonical symbols across >1 distinct human PEG
    ambiguous_ci: set[str] = {k for k, eids in symbol_ci_targets.items() if len(eids) > 1}
    for gid, sym in canon_sym_by_gid.items():
        up = sym.upper()
        if up not in ambiguous_ci:
            symbol_exact_map.setdefault(sym, (gid, "canonical_symbol"))
            symbol_ci_map.setdefault(up, (gid, "canonical_symbol"))

    # Ensembl alt-haplotype / cross-release aliases
    for alt_gid, primary_gid in ens_aliases.items():
        if primary_gid in canonical_genes:
            gene_id_map.setdefault(alt_gid, (primary_gid, "ensembl_id_alias"))

    # Entrez GeneIDs
    entrez_by_eid: dict[str, list[str]] = {}
    entrez_df = get_data("ncbi-entrez-gene-mappings", copy=False)
    for ez_raw, gid_raw in zip(
        entrez_df["entrez_id"].tolist(),
        entrez_df["canonical_ensembl_gene_id"].tolist(),
    ):
        ez = str(ez_raw).strip()
        gid = gene_ids.unversioned(gid_raw)
        if ez.isdigit() and gid in canonical_genes:
            entrez_map.setdefault(ez, (gid, "entrez_gene_id"))
            entrez_by_eid.setdefault(gene_to_entity[gid], []).append(ez)

    # Official NCBI / HGNC symbol synonyms (exact-case first so case-colliding aliases
    # like C5a->C5 vs C5A->C5AR1 never misroute, then safe case-insensitive fallback).
    reg_syns_by_eid: dict[str, list[str]] = {}
    exact_syns, ci_syns = gene_ids._symbol_synonym_indexes()
    for alias, official in exact_syns.items():
        up = alias.upper()
        if up in symbol_ci_map or up in ambiguous_ci:
            continue
        hit = symbol_ci_map.get(official.upper())
        if hit is not None:
            gid = hit[0]
            symbol_exact_map.setdefault(alias, (gid, "registry_synonym"))
            reg_syns_by_eid.setdefault(gene_to_entity[gid], []).append(alias)
    for alias_up, official in ci_syns.items():
        if alias_up in symbol_ci_map or alias_up in ambiguous_ci:
            continue
        hit = symbol_ci_map.get(official.upper())
        if hit is not None:
            gid = hit[0]
            symbol_ci_map.setdefault(alias_up, (gid, "registry_synonym"))
            reg_syns_by_eid.setdefault(gene_to_entity[gid], []).append(alias_up)

    for eid, rec in entity_records.items():
        if eid in entrez_by_eid:
            rec["entrez_gene_ids"] = tuple(sorted(set(entrez_by_eid[eid])))
        if eid in reg_syns_by_eid:
            rec["registry_synonyms"] = tuple(sorted(set(reg_syns_by_eid[eid])))

    ref_id = str((meta.get("reference") or {}).get("reference_id") or "GRCh38.ensembl115")
    return SpeciesSynonymIndex(
        species=selected.name,
        taxon_id=selected.taxon_id,
        canonical_reference_id=ref_id,
        version=str(meta.get("policy_id") or "human-gene-ids"),
        summary={
            "canonical_pegs": len(entity_records),
            "entities": len(entity_records),
            "canonical_genes": len(canonical_genes),
            "symbols_exact": len(symbol_exact_map),
            "entrez_ids": len(entrez_map),
            "or_gene_ids": len(or_gids),
        },
        source_releases=(
            {"source": "canonical-gene-space"},
            {"source": "ensembl-id-aliases"},
            {"source": "ncbi-symbol-synonyms"},
            {"source": "ncbi-entrez-gene-mappings"},
        ),
        or_gene_ids=frozenset(or_gids),
        ambiguous_symbols_ci=frozenset(ambiguous_ci),
        canonical_genes=frozenset(canonical_genes),
        gene_to_entity=gene_to_entity,
        entity_records=entity_records,
        seq_sha_to_entities={k: tuple(v) for k, v in seq_sha_map.items()},
        rep_sha20_to_entities={k: tuple(v) for k, v in rep_sha20_map.items()},
        alt_isoform_sha20_to_entities={},
        gene_id_map=gene_id_map,
        entrez_map=entrez_map,
        symbol_exact_map=symbol_exact_map,
        symbol_ci_map=symbol_ci_map,
        peg_paralog_gene_id_map={},
        peg_paralog_symbol_ci_map={},
    )


@lru_cache(maxsize=4)
def load_species_synonyms(species: str) -> SpeciesSynonymIndex:
    """Load the unified sequence/registry synonym index for ``human``, ``dog``, or ``mouse``."""
    selected = resolve_species(species)
    if selected.taxon_id == 9606:
        path = _DATA_ROOT / selected.name / "sequence-synonyms.json.gz"
        if not path.is_file():
            return _build_human_synonym_index()
    else:
        source_name = f"{selected.name}-sequence-synonyms"
        if source_name in reference_data.REFERENCE_SOURCES:
            path = reference_data.bundled_or_managed_path(
                source_name, bundled_dir=_DATA_ROOT.parent
            )
        else:
            path = _DATA_ROOT / selected.name / "sequence-synonyms.json.gz"
            if not path.is_file():
                raise FileNotFoundError(
                    f"No shipped sequence-synonyms index for species {selected.name!r} at {path}"
                )
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        payload = json.load(fh)
    if payload.get("schema") != SCHEMA or payload.get("taxon_id") != selected.taxon_id:
        raise ValueError(f"Invalid sequence-synonyms schema or taxon in {path}")

    ambiguous_ci = frozenset(str(s).upper() for s in payload.get("ambiguous_symbols", ()))
    or_gids = frozenset(str(g) for g in payload.get("or_gene_ids", ()))

    canonical_genes: set[str] = set()
    gene_to_entity: dict[str, str] = {}
    entity_records: dict[str, dict] = {}
    seq_sha_map: dict[str, list[str]] = {}
    rep_sha20_map: dict[str, list[str]] = {}
    alt_sha20_map: dict[str, list[str]] = {}
    gene_id_map: dict[str, tuple[str, str]] = {}
    entrez_map: dict[str, tuple[str, str]] = {}
    symbol_exact_map: dict[str, tuple[str, str]] = {}
    symbol_ci_map: dict[str, tuple[str, str]] = {}
    peg_paralog_gene_id_map: dict[str, tuple[str, str]] = {}
    peg_paralog_symbol_ci_map: dict[str, tuple[str, str]] = {}

    tier_rank = {
        "canonical_symbol": 0,
        "exact_protein_sequence_symbol": 1,
        "registry_official_symbol": 2,
        "registry_withdrawn_symbol": 3,
        "registry_synonym": 4,
    }

    def _register_sym(sym: str, gid: str, tier: str) -> None:
        up = sym.upper()
        if up in ambiguous_ci:
            return
        prev = symbol_exact_map.get(sym)
        if prev is None or tier_rank[tier] < tier_rank[prev[1]]:
            symbol_exact_map[sym] = (gid, tier)
        prev_ci = symbol_ci_map.get(up)
        if prev_ci is None or tier_rank[tier] < tier_rank[prev_ci[1]]:
            symbol_ci_map[up] = (gid, tier)

    for ent in payload["entities"]:
        eid = ent["e"]
        if "q" in ent:
            rep_shas = tuple(ent["q"])
        elif eid.startswith("PEG:") and len(eid) == 24:
            rep_shas = (eid[4:],)
        else:
            rep_shas = ()
        all_canon_syms: list[str] = []
        all_seq_syms: list[str] = []
        all_official_syms: list[str] = []
        all_withdrawn_syms: list[str] = []
        all_reg_syms: list[str] = []
        all_seq_gids: list[str] = []
        all_entrez: list[str] = []
        members: list[str] = []
        has_identity_conflict = False

        for m in ent["m"]:
            gid = m["g"]
            members.append(gid)
            canonical_genes.add(gid)
            gene_to_entity[gid] = eid
            gene_id_map[gid] = (gid, "canonical_gene_id")
            if m.get("ic"):
                has_identity_conflict = True

            for sg in m.get("sg", ()):
                gene_id_map.setdefault(sg, (gid, "exact_protein_sequence_gene_id"))
                all_seq_gids.append(sg)
            for ez in m.get("ez", ()):
                entrez_map.setdefault(ez, (gid, "entrez_gene_id"))
                all_entrez.append(ez)
            for s in m.get("cs", ()):
                _register_sym(s, gid, "canonical_symbol")
                all_canon_syms.append(s)
            for s in m.get("ss", ()):
                _register_sym(s, gid, "exact_protein_sequence_symbol")
                all_seq_syms.append(s)
            for s in m.get("os", ()):
                _register_sym(s, gid, "registry_official_symbol")
                all_official_syms.append(s)
            for s in m.get("ws", ()):
                _register_sym(s, gid, "registry_withdrawn_symbol")
                all_withdrawn_syms.append(s)
            for s in m.get("rs", ()):
                _register_sym(s, gid, "registry_synonym")
                all_reg_syms.append(s)

        paralog_syms = tuple(ent.get("ps", ()))
        paralog_gids = tuple(ent.get("pg", ()))
        for s in paralog_syms:
            peg_paralog_symbol_ci_map.setdefault(
                s.upper(), (eid, "exact_protein_sequence_peg_paralog")
            )
        for pg in paralog_gids:
            peg_paralog_gene_id_map.setdefault(pg, (eid, "exact_protein_sequence_peg_paralog"))

        alt_sha20s = tuple(ent.get("aq", ()))
        for sha in rep_shas:
            seq_sha_map.setdefault(sha, []).append(eid)
            bucket = rep_sha20_map.setdefault(sha[:20], [])
            if eid not in bucket:
                bucket.append(eid)
        for sha20 in alt_sha20s:
            alt_sha20_map.setdefault(sha20, []).append(eid)

        entity_records[eid] = {
            "entity_id": eid,
            "protein_group_label": ent["l"],
            "member_gene_ids": tuple(members),
            "representative_sequence_sha256s": rep_shas,
            "alternate_isoform_sha256_prefixes": alt_sha20s,
            "canonical_symbols": tuple(sorted(set(all_canon_syms))),
            "exact_sequence_symbols": tuple(sorted(set(all_seq_syms))),
            "exact_sequence_peg_paralog_symbols": paralog_syms,
            "registry_official_symbols": tuple(sorted(set(all_official_syms))),
            "registry_withdrawn_symbols": tuple(sorted(set(all_withdrawn_syms))),
            "registry_synonyms": tuple(sorted(set(all_reg_syms))),
            "exact_sequence_gene_ids": tuple(sorted(set(all_seq_gids))),
            "exact_sequence_peg_paralog_gene_ids": paralog_gids,
            "entrez_gene_ids": tuple(sorted(set(all_entrez))),
            "identity_conflict": has_identity_conflict,
        }

    return SpeciesSynonymIndex(
        species=selected.name,
        taxon_id=selected.taxon_id,
        canonical_reference_id=payload["canonical_reference_id"],
        version=payload["version"],
        summary=dict(payload["summary"]),
        source_releases=tuple(payload["source_releases"]),
        or_gene_ids=or_gids,
        ambiguous_symbols_ci=ambiguous_ci,
        canonical_genes=frozenset(canonical_genes),
        gene_to_entity=gene_to_entity,
        entity_records=entity_records,
        seq_sha_to_entities={k: tuple(v) for k, v in seq_sha_map.items()},
        rep_sha20_to_entities={k: tuple(v) for k, v in rep_sha20_map.items()},
        alt_isoform_sha20_to_entities={k: tuple(v) for k, v in alt_sha20_map.items()},
        gene_id_map=gene_id_map,
        entrez_map=entrez_map,
        symbol_exact_map=symbol_exact_map,
        symbol_ci_map=symbol_ci_map,
        peg_paralog_gene_id_map=peg_paralog_gene_id_map,
        peg_paralog_symbol_ci_map=peg_paralog_symbol_ci_map,
    )
