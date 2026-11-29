#!/usr/bin/env python3
"""Recompute primary CIC-rearranged sarcoma TMB from Nacev et al. 2022 MOESM3.

Download Supplementary Data 2 (`41467_2022_30453_MOESM3_ESM.xlsx`) from
Nacev et al. 2022 (PMID:35705560, PMC9200818), then pass its path via --workbook.
Joins sheet `4_Fusion source` (CIC-rearranged fusions in pathology-reviewed
`RCS_Other`) to `1_Master_Patient_Table` (`Sample type == 'Primary'`), verifies
the source SHA-256, exports all 10 primary CIC-rearranged round-cell sarcoma
patients (including 4 with MSK-IMPACT `NA` TMB), and computes unweighted
median and mean TMB across the 6 TMB-evaluable primary patients. No network I/O.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
from statistics import mean, median

import openpyxl

STUDY = "sarcoma_mskcc_2022"
REFERENCE = "PMID:35705560"
SOURCE = {
    "workbook": {
        "filename": "41467_2022_30453_MOESM3_ESM.xlsx",
        "url": "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-022-30453-x/MediaObjects/41467_2022_30453_MOESM3_ESM.xlsx",
        "sha256": "5a52a117e49b948abab5bda98374768079273524829b12fc40dd75cc1f473192",
    }
}
FIELDS = (
    "patient_id",
    "sample_id",
    "oncotree_code",
    "sample_type",
    "gene_panel",
    "sample_coverage_x",
    "fusion",
    "fusion_source",
    "primary_site_detailed",
    "tmb_evaluable",
    "tmb_mut_mb",
)


def summarize(rows: list[dict[str, str]]) -> dict[str, object]:
    """Summarize all primary CIC-rearranged RCS_Other cases and TMB-evaluable subset."""
    if not rows:
        raise ValueError("No primary CIC-rearranged sarcoma rows found")
    if len({r["sample_id"] for r in rows}) != len(rows):
        raise ValueError("Duplicate sample_id rows")
    if len({r["patient_id"] for r in rows}) != len(rows):
        raise ValueError("Repeated patients require an explicit sampling policy")

    evaluable = [
        float(r["tmb_mut_mb"])
        for r in rows
        if str(r["tmb_evaluable"]).lower() == "true" and str(r["tmb_mut_mb"]).strip() != ""
    ]
    if not evaluable or any(not math.isfinite(v) or v < 0 for v in evaluable):
        raise ValueError("Missing or invalid evaluable TMB values")

    return {
        "n_primary_cic_patients": len(rows),
        "n_tmb_evaluable": len(evaluable),
        "n_tmb_withheld_na": len(rows) - len(evaluable),
        "median_mut_mb": median(evaluable),
        "rounded_median_mut_mb": round(median(evaluable), 2),
        "mean_mut_mb": mean(evaluable),
        "rounded_mean_mut_mb": round(mean(evaluable), 2),
        "minimum_mut_mb": min(evaluable),
        "maximum_mut_mb": max(evaluable),
    }


def extract(workbook_path: Path) -> list[dict[str, str]]:
    digest = hashlib.sha256(Path(workbook_path).read_bytes()).hexdigest()
    if digest != SOURCE["workbook"]["sha256"]:
        raise ValueError(
            f"workbook SHA-256 {digest} differs from reviewed {SOURCE['workbook']['sha256']}"
        )

    wb = openpyxl.load_workbook(workbook_path, read_only=True, data_only=True)
    ws_fusions = list(wb["4_Fusion source"].iter_rows(values_only=True))
    f_header = [str(c or "").strip() for c in ws_fusions[0]]
    f_idx = {name: i for i, name in enumerate(f_header)}

    cic_rcs_fusions: dict[str, tuple[str, str]] = {}
    for raw in ws_fusions[1:]:
        sample_id = str(raw[f_idx["Sample ID"]] or "").strip()
        fusion = str(raw[f_idx["Fusion"]] or "").strip()
        source = str(raw[f_idx["Source"]] or "").strip()
        code = str(raw[f_idx["Curated OncoTree code"]] or "").strip()
        if sample_id and code == "RCS_Other" and "CIC" in fusion:
            if sample_id in cic_rcs_fusions:
                raise ValueError(f"Duplicate fusion annotation for {sample_id}")
            cic_rcs_fusions[sample_id] = (fusion, source)

    ws_master = list(wb["1_Master_Patient_Table"].iter_rows(values_only=True))
    m_header = [str(c or "").strip() for c in ws_master[0]]
    m_idx = {name: i for i, name in enumerate(m_header)}

    rows: list[dict[str, str]] = []
    for raw in ws_master[1:]:
        sample_id = str(raw[m_idx["Sample ID"]] or "").strip()
        if sample_id not in cic_rcs_fusions:
            continue
        sample_type = str(raw[m_idx["Sample type"]] or "").strip()
        if sample_type != "Primary":
            continue
        code = str(raw[m_idx["Curated OncoTree code"]] or "").strip()
        if code != "RCS_Other":
            raise ValueError(f"Unexpected OncoTree code {code} on {sample_id}")
        fusion, fusion_source = cic_rcs_fusions[sample_id]
        raw_tmb = raw[m_idx["TMB score (mut/Mb)"]]
        tmb_str = (
            "" if raw_tmb is None or str(raw_tmb).strip().upper() == "NA" else f"{float(raw_tmb):g}"
        )
        rows.append(
            {
                "patient_id": str(raw[m_idx["Patient ID"]] or "").strip(),
                "sample_id": sample_id,
                "oncotree_code": code,
                "sample_type": sample_type,
                "gene_panel": str(raw[m_idx["Gene panel"]] or "").strip(),
                "sample_coverage_x": str(raw[m_idx["Sample coverage (x)"]] or "").strip(),
                "fusion": fusion,
                "fusion_source": fusion_source,
                "primary_site_detailed": str(
                    raw[m_idx["Primary tumor site (detailed)"]] or ""
                ).strip(),
                "tmb_evaluable": "true" if tmb_str != "" else "false",
                "tmb_mut_mb": tmb_str,
            }
        )

    rows.sort(key=lambda r: r["sample_id"])
    summarize(rows)
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workbook", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()

    rows = extract(args.workbook)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with (args.output_dir / "tmb-nacev2022-cic-sample-rates.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    result = {
        "study": STUDY,
        "reference": REFERENCE,
        "pmcid": "PMC9200818",
        "sources": SOURCE,
        "method": (
            "Join Nacev et al. 2022 Supplementary Data 2 (`41467_2022_30453_MOESM3_ESM.xlsx`) "
            "sheet `4_Fusion source` (`Curated OncoTree code == 'RCS_Other'` and `CIC` fusion) "
            "to `1_Master_Patient_Table` (`Sample type == 'Primary'`). Excludes intragenic CIC "
            "rearrangements in DDLS/PLLS and a secondary CIC-ERF fusion in metastatic ULMS. "
            "Summarizes MSK-IMPACT `TMB score (mut/Mb)` across the 6 TMB-evaluable primary "
            "patients (out of 10 unique primary CIC-rearranged round-cell sarcoma patients; "
            "4 IMPACT410/IMPACT468 samples have `NA` TMB)."
        ),
        "limitations": (
            "Small rare-sarcoma primary sample size (n=6 TMB-evaluable of 10 primary CIC-rearranged "
            "RCS_Other patients; fusions: 6 CIC-DUX4/DUX4-CIC, 2 CIC break-apart FISH, 1 CIC-LEUTX, "
            "1 NUTM1-CIC). Targeted clinical panel (MSK-IMPACT410/468 matched tumor-normal coding "
            "nonsynonymous mutations per Mb), not whole-exome sequencing. Concordant with Nacev 2022's "
            "overall RCS_Other median of 0.9 mut/Mb (n=21)."
        ),
        "results": summarize(rows),
    }
    (args.output_dir / "tmb-nacev2022-cic-recomputed.json").write_text(
        json.dumps(result, indent=2) + "\n"
    )


if __name__ == "__main__":
    main()
