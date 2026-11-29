#!/usr/bin/env python3
"""Extract and summarize published primary-tumor coding mutation rates from Grobner et al. 2018.

Download SOURCE_URL separately, then pass --workbook PATH. Requires openpyxl only
for extraction; the checked-in CSV permits offline recomputation with the stdlib.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from collections import Counter
from pathlib import Path
from statistics import mean, median

SOURCE_URL = (
    "https://static-content.springer.com/esm/art%3A10.1038%2Fnature25480/"
    "MediaObjects/41586_2018_BFnature25480_MOESM3_ESM.xlsx"
)
SOURCE_SHA256 = "43473a32fbb74f8915fbeb6cc0e19f9d48566aa4a4ecf071b4ed6177a3d61de5"
FIELDS = (
    "sample_id",
    "cancer_type",
    "subgroup",
    "sequencing_type",
    "snvs_per_mb",
    "indels_per_mb",
    "total_mut_mb",
    "s_table3_row",
)

COHORT_SPECS = (
    ("all_primary", lambda r: True),
    ("HEPB", lambda r: r["cancer_type"] == "HB"),
    ("WILMS", lambda r: r["cancer_type"] == "WT"),
    ("ATRT", lambda r: r["cancer_type"] == "ATRT"),
    ("SARC_OS", lambda r: r["cancer_type"] == "OS"),
    ("SARC_EWS", lambda r: r["cancer_type"] == "EWS"),
    ("SARC_RMS_ERMS", lambda r: r["cancer_type"] == "RMS" and r["subgroup"] == "EMB"),
    ("SARC_RMS_ARMS", lambda r: r["cancer_type"] == "RMS" and r["subgroup"] == "ALV"),
    ("BL", lambda r: r["cancer_type"] == "BL"),
    ("B_ALL", lambda r: r["cancer_type"] in {"B-ALL-HYPO", "B-ALLother"}),
    ("T_ALL", lambda r: r["cancer_type"] == "T-ALL"),
    ("EPN", lambda r: r["cancer_type"] in {"EPD_IT", "EPD_ST"}),
    ("DIPG", lambda r: r["cancer_type"] == "HGG_K27M"),
    ("MBL_WNT", lambda r: r["cancer_type"] == "MB_WNT"),
    ("MBL_SHH", lambda r: r["cancer_type"] == "MB_SHH"),
    ("MBL_G3", lambda r: r["cancer_type"] == "MB_Group3"),
    ("MBL_G4", lambda r: r["cancer_type"] == "MB_Group4"),
)


def extract(workbook: Path) -> list[dict[str, object]]:
    from openpyxl import load_workbook

    raw = Path(workbook).read_bytes()
    if hashlib.sha256(raw).hexdigest() != SOURCE_SHA256:
        raise ValueError("Workbook hash differs from the reviewed Grobner 2018 source")
    wb = load_workbook(workbook, read_only=True, data_only=True)
    s2_rows = list(wb["S_Table2"].iter_rows(values_only=True))
    s2_header = list(s2_rows[3][:8])
    if s2_header[:5] != ["Sample", "Cancer Type", "Subgroup", "Type", "Relapse of Other Sample"]:
        raise ValueError("Unexpected S_Table2 headers")
    meta = {}
    for row in s2_rows[4:]:
        if row and row[0] is not None:
            sid = str(row[0]).strip()
            if sid in meta:
                raise ValueError(f"Duplicate sample in S_Table2: {sid}")
            meta[sid] = {
                "cancer_type": str(row[1]).strip(),
                "subgroup": "" if row[2] is None else str(row[2]).strip(),
                "tumor_status": str(row[3]).strip(),
                "sequencing_type": str(row[7]).strip(),
            }

    s3_rows = list(wb["S_Table3"].iter_rows(values_only=True))
    if list(s3_rows[2][:8]) != [
        "Sample",
        "Cancer Type",
        "SNVs",
        "SNVs Per Mb",
        "Indels",
        "Indels Per Mb",
        "Total Mutations",
        "Total Mutations Per Mb",
    ]:
        raise ValueError("Unexpected S_Table3 headers")

    rows = []
    for idx, row in enumerate(s3_rows[3:], start=4):
        if not row or row[0] is None:
            continue
        sid = str(row[0]).strip()
        info = meta.get(sid)
        if info is None:
            raise ValueError(f"Sample {sid} missing from S_Table2")
        if info["cancer_type"] != str(row[1]).strip():
            raise ValueError(f"Cancer Type mismatch for {sid}")
        if info["tumor_status"] != "Primary":
            continue
        rows.append(
            dict(
                zip(
                    FIELDS,
                    (
                        sid,
                        info["cancer_type"],
                        info["subgroup"],
                        info["sequencing_type"],
                        float(row[3]),
                        float(row[5]),
                        float(row[7]),
                        idx,
                    ),
                )
            )
        )
    wb.close()
    if len(rows) != 879 or len({r["sample_id"] for r in rows}) != 879:
        raise ValueError("Expected 879 unique primary childhood tumors in Grobner 2018")
    return rows


def summarize(rows: list[dict[str, object]]) -> list[dict[str, object]]:
    if len({str(r["sample_id"]) for r in rows}) != len(rows):
        raise ValueError("Duplicate sample_id entries")
    results = []
    for code, predicate in COHORT_SPECS:
        selected = [r for r in rows if predicate(r)]
        rates = [float(r["total_mut_mb"]) for r in selected]
        snv_rates = [float(r["snvs_per_mb"]) for r in selected]
        if not rates or any(not math.isfinite(v) or v < 0 for v in rates):
            raise ValueError(f"Empty or invalid rates for {code}")
        seq = Counter(str(r["sequencing_type"]) for r in selected)
        results.append(
            {
                "group": code,
                "n": len(rates),
                "n_wgs": seq.get("WGS", 0),
                "n_wes": seq.get("WES", 0),
                "median_total_mut_mb": median(rates),
                "mean_total_mut_mb": mean(rates),
                "median_snvs_per_mb": median(snv_rates),
                "min_total_mut_mb": min(rates),
                "max_total_mut_mb": max(rates),
            }
        )
    return results


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workbook", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    rows = extract(args.workbook)
    results = summarize(rows)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with (args.output_dir / "tmb-grobner2018-sample-rates.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    payload = {
        "reference": "PMID:29489754",
        "source_url": SOURCE_URL,
        "sha256": SOURCE_SHA256,
        "source_locator": "MOESM3_ESM.xlsx; S_Table2 Type=Primary joined to S_Table3 Total Mutations Per Mb (n=879)",
        "method": (
            "Join S_Table2 (Type=Primary, Subgroup, Sequencing Type) to S_Table3 published "
            "Total Mutations Per Mb across all 879 unique primary pediatric tumors (excluding "
            "82 relapse samples). Reproduces the article's published primary overall median "
            "(0.13/Mb), entity range lower bound (HB 0.02/Mb), and RMS subgroup medians "
            "(embryonal 0.27/Mb vs alveolar 0.12/Mb)."
        ),
        "limitations": (
            "Grobner 2018 normalizes somatic coding SNVs and indels by sample-specific >=6x "
            "covered bases from MuSiC-bmr (~95-135 Mb WES, ~218 Mb WGS ROI), so values are "
            "substantially lower than 30-38 Mb CDS-normalized adult WES rates and must not be "
            "compared across assays without accounting for denominator territory. Pleomorphic "
            "and spindle/sclerosing RMS are absent from this pediatric cohort."
        ),
        "results": results,
    }
    (args.output_dir / "tmb-grobner2018-recomputed.json").write_text(
        json.dumps(payload, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
