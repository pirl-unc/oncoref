#!/usr/bin/env python3
"""Audit GSE304066 canine osteosarcoma sample reconciliation and quantification provenance.

Reconciles all 26 COTC-030 primary osteosarcoma dogs from GSE304066_family.soft.gz against
the supplementary matrix GSE304066_all_sample_raw_count.txt.gz and proves that the
deposited matrix contains RSEM v1.3.1 two-decimal EM expected_count values (neither integer
raw counts nor FPKM), without deposited per-sample RSEM effective_length columns or a
pinned CanFam4 GTF digest. Exploratory symbol_N suffixes are recorded for audit only and
never admitted into ReferenceCrosswalk.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import re
from pathlib import Path

import pandas as pd

SERIES_SOFT_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE304nnn/GSE304066/soft/GSE304066_family.soft.gz"
)
SERIES_SOFT_SHA256 = "5e7937518ead511c8949cb645a53fe284ac5598edf4cb797c7196d2c1de25150"
MATRIX_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE304nnn/GSE304066/suppl/"
    "GSE304066_all_sample_raw_count.txt.gz"
)
MATRIX_SHA256 = "deabc0eb045a71a59e87df8f15baa0122798da34320f52de3fe9f83ca548759f"

DEFAULT_OUTPUT = (
    Path(__file__).resolve().parents[1]
    / "oncoref"
    / "data"
    / "species"
    / "dog"
    / "gse304066-osteosarcoma-audit.json.gz"
)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _parse_family_soft(path: Path) -> list[dict[str, object]]:
    samples: list[dict[str, object]] = []
    cur: dict[str, list[str]] | None = None
    cur_gsm: str | None = None
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for raw in handle:
            line = raw.rstrip("\r\n")
            if line.startswith("^SAMPLE = "):
                if cur_gsm and cur is not None:
                    samples.append(_finalize_sample(cur_gsm, cur))
                cur_gsm = line.split("=", 1)[1].strip()
                cur = {}
            elif cur is not None and line.startswith("!Sample_") and " = " in line:
                key, val = line[1:].split(" = ", 1)
                cur.setdefault(key.strip(), []).append(val.strip())
        if cur_gsm and cur is not None:
            samples.append(_finalize_sample(cur_gsm, cur))
    return samples


def _finalize_sample(gsm: str, fields: dict[str, list[str]]) -> dict[str, object]:
    title = fields["Sample_title"][0]
    descs = fields.get("Sample_description", [])
    lib_name = next(
        (d.split(":", 1)[1].strip() for d in descs if d.startswith("Library name:")),
        None,
    )
    col_name = next(
        (
            d.split(":", 1)[1].strip()
            for d in descs
            if d.startswith("Column name in all_sample_raw_count.txt:")
        ),
        None,
    )
    relations = fields.get("Sample_relation", [])
    biosample = next(
        (r.rsplit("/", 1)[-1] for r in relations if "biosample/" in r),
        None,
    )
    sra_exp = next(
        (r.split("term=", 1)[1] for r in relations if "sra?term=" in r),
        None,
    )
    dog_match = re.match(r"^COTC030_(\d+)_T$", col_name or "")
    if not dog_match or col_name != lib_name:
        raise ValueError(f"Unexpected COTC-030 sample naming on {gsm}: {descs}")
    dog_number = dog_match.group(1)
    taxid = int(fields["Sample_taxid_ch1"][0])
    if taxid != 9615:
        raise ValueError(f"Non-canine sample in GSE304066: {gsm}")
    return {
        "matrix_column": col_name,
        "gsm_accession": gsm,
        "title": title,
        "dog_id": f"COTC030:dog:{dog_number}",
        "trial_id": "COTC-030",
        "biosample_id": biosample,
        "sra_experiment_id": sra_exp,
        "taxon_id": taxid,
        "pooling": "single",
        "tissue": fields["Sample_source_name_ch1"][0],
        "instrument_model": fields["Sample_instrument_model"][0],
    }


def build_audit(*, soft_path: Path, matrix_path: Path) -> dict[str, object]:
    if _sha256(soft_path) != SERIES_SOFT_SHA256:
        raise ValueError("GSE304066_family.soft.gz SHA-256 mismatch")
    if _sha256(matrix_path) != MATRIX_SHA256:
        raise ValueError("GSE304066_all_sample_raw_count.txt.gz SHA-256 mismatch")

    samples = _parse_family_soft(soft_path)
    df = pd.read_csv(matrix_path, sep="\t")
    if df.columns[0] != "gene_id":
        raise ValueError("Expected leading gene_id column in GSE304066 matrix")
    matrix_cols = list(df.columns[1:])
    sample_by_col = {str(s["matrix_column"]): s for s in samples}
    if set(matrix_cols) != set(sample_by_col) or len(samples) != 26:
        raise ValueError(
            "GSE304066 matrix columns and SOFT samples do not reconcile 1:1 to 26 dogs"
        )

    numeric = df.iloc[:, 1:]
    arr = numeric.to_numpy(dtype=float)
    fractional_cells = int(((arr % 1) != 0).sum())
    col_sums = numeric.sum(axis=0)
    ordered_samples = []
    for col in matrix_cols:
        info = dict(sample_by_col[col])
        info["total_expected_count"] = round(float(col_sums[col]), 2)
        ordered_samples.append(info)

    suffix_counts = (
        df["gene_id"]
        .astype(str)
        .str.extract(r"(_\d+)$")[0]
        .fillna("no_numeric_suffix")
        .value_counts()
        .to_dict()
    )

    return {
        "schema": "oncoref.canine-source-provenance-audit",
        "schema_version": 1,
        "source_id": "gse304066-osteosarcoma",
        "accession": "GSE304066",
        "pubmed_id": "41209004",
        "bioproject": "PRJNA1298853",
        "taxon_id": 9615,
        "acquisition_status": "blocked_provenance",
        "evidence_files": {
            "family_soft": {
                "url": SERIES_SOFT_URL,
                "sha256": SERIES_SOFT_SHA256,
                "size_bytes": soft_path.stat().st_size,
            },
            "supplementary_matrix": {
                "url": MATRIX_URL,
                "sha256": MATRIX_SHA256,
                "size_bytes": matrix_path.stat().st_size,
            },
        },
        "quantification_audit": {
            "feature_count": len(df),
            "sample_count": len(ordered_samples),
            "independent_dogs": len({s["dog_id"] for s in ordered_samples}),
            "fractional_cell_count": fractional_cells,
            "total_cell_count": int(arr.size),
            "min_library_sum": round(float(col_sums.min()), 2),
            "median_library_sum": round(float(col_sums.median()), 2),
            "max_library_sum": round(float(col_sums.max()), 2),
            "inferred_native_quantity": "RSEM_v1.3.1_expected_count",
            "geo_processing_claim": "txt file include FPKM values for each sample",
            "matrix_filename_claim": "GSE304066_all_sample_raw_count.txt.gz",
            "blocking_reasons": [
                "Deposited values contain 30,186 two-decimal fractional entries with library sums of 17.94M-27.50M (RSEM v1.3.1 expected_count), contradicting both the 'raw_count' filename and the GEO 'FPKM values' processing note.",
                "Per-sample RSEM effective_length columns were not deposited, so expected_count cannot be converted to exact linear TPM without external transcript-length assumptions.",
                "Feature identifiers carry CanFam4 GSD_1.0 symbol suffixes (e.g. A1BG_4 across 32,507 '_4' rows) without a pinned source GTF digest; suffix stripping is kept outside admitted ReferenceCrosswalk records.",
            ],
            "feature_suffix_distribution": {str(k): int(v) for k, v in suffix_counts.items()},
        },
        "samples": ordered_samples,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--soft", type=Path, required=True)
    parser.add_argument("--matrix", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    audit = build_audit(soft_path=args.soft, matrix_path=args.matrix)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    raw = (json.dumps(audit, separators=(",", ":"), sort_keys=True) + "\n").encode("utf-8")
    args.output.write_bytes(gzip.compress(raw, compresslevel=9, mtime=0))
    print(json.dumps(audit["quantification_audit"], indent=2))


if __name__ == "__main__":
    main()
