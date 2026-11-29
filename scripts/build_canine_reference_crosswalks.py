#!/usr/bin/env python3
"""Build SHA-256-verified exact-sequence ReferenceCrosswalk records for canine references.

Crosswalks between NCBI RefSeq 106 (GCF_011100685.1, UU_Cfam_GSD_1.0) and Ensembl 98
(GCA_000002285.2, CanFam3.1) are constructed strictly from identical full-length
amino-acid translations across the pinned FASTA and annotation tables in
oncoref/data/species/dog/assets.json. Gene-symbol equality and orthology are never
used, all paralog/multi-locus alternatives are retained, and unmapped features stay
unresolved. No network I/O when --offline is used with --cache-root/--local-overrides.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
from collections import defaultdict
from pathlib import Path

from oncoref.expression_contract import ReferenceCrosswalk
from oncoref.reference_identity import ReferenceIdentity
from oncoref.species_assets import ensure_asset, registered_references, species_asset

CROSSWALK_VERSION = "2026-11-29.1"
DEFAULT_OUTPUT = (
    Path(__file__).resolve().parents[1]
    / "oncoref"
    / "data"
    / "species"
    / "dog"
    / "reference-crosswalks.json.gz"
)


def _read_gzip_fasta(path: Path) -> tuple[dict[str, str], dict[str, str]]:
    seqs: dict[str, str] = {}
    headers: dict[str, str] = {}
    cur_id: str | None = None
    chunks: list[str] = []
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur_id is not None:
                    if cur_id in seqs:
                        raise ValueError(f"Duplicate FASTA identifier {cur_id!r} in {path.name}")
                    seqs[cur_id] = "".join(chunks)
                header = line[1:]
                cur_id = header.split()[0]
                headers[cur_id] = header
                chunks = []
            else:
                chunks.append(line)
        if cur_id is not None:
            if cur_id in seqs:
                raise ValueError(f"Duplicate FASTA identifier {cur_id!r} in {path.name}")
            seqs[cur_id] = "".join(chunks)
    return seqs, headers


def build_crosswalks(*, cache_root: Path | None = None, offline: bool = True) -> dict[str, object]:
    refs = {
        row["id"]: ReferenceIdentity.from_dict(row["identity"])
        for row in registered_references("dog")
    }
    refseq = refs["refseq106"]
    ensembl = refs["ensembl98"]

    assets = {
        aid: species_asset(aid, species="dog")
        for aid in (
            "refseq106-protein",
            "refseq106-feature_table",
            "ensembl98-protein",
            "ensembl98-gtf",
        )
    }
    paths = {
        aid: ensure_asset(asset, offline=offline, cache_root=cache_root)
        for aid, asset in assets.items()
    }

    ref_seqs, _ = _read_gzip_fasta(paths["refseq106-protein"])
    ens_versioned_seqs, ens_versioned_headers = _read_gzip_fasta(paths["ensembl98-protein"])

    # Ensembl 98 GTF protein_id and gene_id are unversioned; verify 1:1 uniqueness.
    ens_seqs: dict[str, str] = {}
    ens_prot_to_gene: dict[str, str] = {}
    for ver_pid, seq in ens_versioned_seqs.items():
        pid = ver_pid.split(".")[0]
        if pid in ens_seqs:
            raise ValueError(f"Ambiguous unversioned Ensembl protein ID: {pid}")
        ens_seqs[pid] = seq
        header = ens_versioned_headers[ver_pid]
        match = re.search(r"\bgene:(ENSCAFG\d+)(?:\.\d+)?\b", header)
        if not match:
            raise ValueError(f"Missing Ensembl gene tag in FASTA header: {header}")
        ens_prot_to_gene[pid] = match.group(1)

    # Verify Ensembl GTF CDS protein_id -> gene_id agrees with FASTA headers.
    gtf_prot_to_gene: dict[str, str] = {}
    with gzip.open(paths["ensembl98-gtf"], "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#") or "\tCDS\t" not in line:
                continue
            attrs = line.split("\t")[8]
            g_match = re.search(r'gene_id "(ENSCAFG\d+)"', attrs)
            p_match = re.search(r'protein_id "(ENSCAFP\d+)"', attrs)
            if g_match and p_match:
                gtf_prot_to_gene[p_match.group(1)] = g_match.group(1)
    for pid, gid in gtf_prot_to_gene.items():
        if ens_prot_to_gene.get(pid) != gid:
            raise ValueError(f"Ensembl 98 GTF/FASTA gene mismatch for {pid}")

    ref_prot_to_genes: dict[str, set[str]] = defaultdict(set)
    with gzip.open(paths["refseq106-feature_table"], "rt", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["# feature"] == "CDS" and row["product_accession"] and row["GeneID"]:
                ref_prot_to_genes[row["product_accession"].strip()].add(row["GeneID"].strip())

    ref_by_seq: dict[str, list[str]] = defaultdict(list)
    for pid, seq in sorted(ref_seqs.items()):
        ref_by_seq[seq].append(pid)
    ens_by_seq: dict[str, list[str]] = defaultdict(list)
    for pid, seq in sorted(ens_seqs.items()):
        ens_by_seq[seq].append(pid)

    shared_sequences = sorted(set(ref_by_seq) & set(ens_by_seq))
    protein_pairs_fwd = sorted(
        {(rp, ep) for seq in shared_sequences for rp in ref_by_seq[seq] for ep in ens_by_seq[seq]}
    )
    protein_pairs_rev = sorted({(ep, rp) for rp, ep in protein_pairs_fwd})

    gene_pairs_fwd = sorted(
        {
            (rg, ens_prot_to_gene[ep])
            for rp, ep in protein_pairs_fwd
            for rg in ref_prot_to_genes.get(rp, ())
        }
    )
    gene_pairs_rev = sorted({(eg, rg) for rg, eg in gene_pairs_fwd})

    evidence_protein = {
        "refseq106_protein": assets["refseq106-protein"].sha256,
        "ensembl98_protein": assets["ensembl98-protein"].sha256,
        "ensembl98_gtf": assets["ensembl98-gtf"].sha256,
    }
    evidence_gene = {
        **evidence_protein,
        "refseq106_feature_table": assets["refseq106-feature_table"].sha256,
    }

    records = [
        (
            "refseq106-to-ensembl98-protein",
            "refseq106",
            "ensembl98",
            ReferenceCrosswalk(
                source=refseq,
                target=ensembl,
                feature_level="protein",
                source_namespace="NCBI RefSeq protein",
                target_namespace="Ensembl protein",
                version=CROSSWALK_VERSION,
                evidence=evidence_protein,
                pairs=tuple(protein_pairs_fwd),
            ),
            "Exact full-length amino-acid sequence equality between NCBI RefSeq 106 protein accessions and unversioned Ensembl 98 CanFam3.1 protein IDs; retains all multi-locus paralog alternatives and never uses symbol or orthology heuristics.",
        ),
        (
            "ensembl98-to-refseq106-protein",
            "ensembl98",
            "refseq106",
            ReferenceCrosswalk(
                source=ensembl,
                target=refseq,
                feature_level="protein",
                source_namespace="Ensembl protein",
                target_namespace="NCBI RefSeq protein",
                version=CROSSWALK_VERSION,
                evidence=evidence_protein,
                pairs=tuple(protein_pairs_rev),
            ),
            "Exact full-length amino-acid sequence equality between unversioned Ensembl 98 CanFam3.1 protein IDs and NCBI RefSeq 106 protein accessions; retains all multi-locus paralog alternatives and never uses symbol or orthology heuristics.",
        ),
        (
            "refseq106-to-ensembl98-gene",
            "refseq106",
            "ensembl98",
            ReferenceCrosswalk(
                source=refseq,
                target=ensembl,
                feature_level="gene",
                source_namespace="NCBI Gene",
                target_namespace="Ensembl gene",
                version=CROSSWALK_VERSION,
                evidence=evidence_gene,
                pairs=tuple(gene_pairs_fwd),
            ),
            "Directed gene-level annotation crosswalk requiring at least one identical full-length encoded protein sequence between an NCBI GeneID in RefSeq 106 and an Ensembl gene ID in CanFam3.1 release 98; retains all multi-copy alternatives and excludes symbol-only or noncoding matches.",
        ),
        (
            "ensembl98-to-refseq106-gene",
            "ensembl98",
            "refseq106",
            ReferenceCrosswalk(
                source=ensembl,
                target=refseq,
                feature_level="gene",
                source_namespace="Ensembl gene",
                target_namespace="NCBI Gene",
                version=CROSSWALK_VERSION,
                evidence=evidence_gene,
                pairs=tuple(gene_pairs_rev),
            ),
            "Directed gene-level annotation crosswalk requiring at least one identical full-length encoded protein sequence between an Ensembl gene ID in CanFam3.1 release 98 and an NCBI GeneID in RefSeq 106; retains all multi-copy alternatives and excludes symbol-only or noncoding matches.",
        ),
    ]

    return {
        "schema": "oncoref.species-reference-crosswalks",
        "schema_version": 1,
        "taxon_id": 9615,
        "summary": {
            "refseq106_proteins": len(ref_seqs),
            "ensembl98_proteins": len(ens_seqs),
            "shared_exact_protein_sequences": len(shared_sequences),
            "protein_pairs": len(protein_pairs_fwd),
            "gene_pairs": len(gene_pairs_fwd),
            "mapped_refseq106_genes": len({a for a, _ in gene_pairs_fwd}),
            "mapped_ensembl98_genes": len({b for _, b in gene_pairs_fwd}),
        },
        "crosswalks": [
            {
                "id": cid,
                "source_id": src_id,
                "target_id": dst_id,
                "method": "exact_protein_sequence_identity",
                "notes": notes,
                "crosswalk": cw.as_dict(),
            }
            for cid, src_id, dst_id, cw, notes in records
        ],
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache-root", type=Path, default=None)
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    payload = build_crosswalks(cache_root=args.cache_root, offline=args.offline)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    raw = (json.dumps(payload, indent=2, sort_keys=True) + "\n").encode("utf-8")
    args.output.write_bytes(gzip.compress(raw, mtime=0))
    print(json.dumps(payload["summary"], indent=2))


if __name__ == "__main__":
    main()
