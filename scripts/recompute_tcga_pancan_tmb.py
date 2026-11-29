#!/usr/bin/env python3
"""Summarize TCGA PanCancer Atlas nonsynonymous TMB across pinned cBioPortal cohorts.

Mirrors scripts/recompute_normal_like_breast_tmb.py across pinned revision
0cc9138746c08b304f8dac92c31983e0ef44af1d for BRCA PAM50 subtypes, HNSC HPV subtypes,
TCGA-SARC soft-tissue sarcoma histologies, KICH, PCPG, and TGCT. Requires
cases_sequenced eligibility, primary tumor sample type, unique patient IDs, and
non-empty PanCancer Atlas SUBTYPE classification (which excludes un-subtyped portal
rows where absent MAF calls were zero-filled). No network I/O.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
from statistics import mean, median

REVISION = "0cc9138746c08b304f8dac92c31983e0ef44af1d"
MEDIA_BASE = f"https://media.githubusercontent.com/media/cBioPortal/datahub/{REVISION}/public"
RAW_BASE = f"https://raw.githubusercontent.com/cBioPortal/datahub/{REVISION}/public"

STUDIES = {
    "brca": {
        "study_id": "brca_tcga_pan_can_atlas_2018",
        "sample_sha256": "e96e6e4895a6ddcdb31d508a9e8f5676ca78ce396d2f82cd111a286a17e75ca6",
        "patient_sha256": "13c939025794ce21905ccb3409865fa08506b2283b432f8e3a3022f60a4c7682",
        "sequenced_sha256": "ae464df8154970f13b1cfe34e5538f9286abbe8bd13e1105474638ff2b45c19a",
    },
    "hnsc": {
        "study_id": "hnsc_tcga_pan_can_atlas_2018",
        "sample_sha256": "cb7beef2111e56636674f50af28d5653f416ea2ca5ccaa2704448c3e13864fcb",
        "patient_sha256": "bb4a5e490d1b51a532c806d81f55fde447476e59e094bedf9602ac708290b46d",
        "sequenced_sha256": "831603548eb6bc6cac9688db2df021f653c20f69d2f2887e1867032da32e94bc",
    },
    "sarc": {
        "study_id": "sarc_tcga_pan_can_atlas_2018",
        "sample_sha256": "ef919038bd6bd6803fe84e67b4a966e60301e7fd421ed10e3ea767245cce6c44",
        "patient_sha256": "356d91b96b2a95319135d489738b902829b9eb9e04db76adc247915e12366da4",
        "sequenced_sha256": "3c8cabefe19bfaabf7a6065c16d98ce5a8e00240c4374a55982e1b9733b95c60",
    },
    "kich": {
        "study_id": "kich_tcga_pan_can_atlas_2018",
        "sample_sha256": "710f1e87d0cbed4f23f58fd623ecba66dfbb4e6b8fe57ddf95ffa96dfc87e8a3",
        "patient_sha256": "7065a0f7cbae15470c464576b372e8e1fae2796af18fa38960945d6924a77eff",
        "sequenced_sha256": "0740f16dd12198c1eff2b27862c80d0c16764874cd0245ee195d791d3797aa20",
    },
    "pcpg": {
        "study_id": "pcpg_tcga_pan_can_atlas_2018",
        "sample_sha256": "9f8752b15f36c94452849f88d5f22651fff38ebdb398f7ab4f556fd9f96e1e0c",
        "patient_sha256": "131080814b9d14bb25ff1d424b6aed925d8313559b2c99143c42594af11cc124",
        "sequenced_sha256": "9d7b6d0f9d4277bb9973d11597468d80300dc38d82b898b820c1461e27cdc946",
    },
    "tgct": {
        "study_id": "tgct_tcga_pan_can_atlas_2018",
        "sample_sha256": "a1f9831e0806ddf4672928037c215032b6ac6461ff34fd445c2e4c9ce387627a",
        "patient_sha256": "3a5ffc4207f911deb7dff7d1d62ebb4014c202ae35a82cfc9e383c9663190de3",
        "sequenced_sha256": "85f670c9f903b398bd5a77173b014ddb5229f19d7085699fd7367e5c6900bd12",
    },
}

FIELDS = ("study", "sample_id", "patient_id", "subtype", "oncotree_code", "nonsynonymous_mut_mb")

COHORT_SPECS = (
    ("BRCA_Basal", lambda r: r["study"] == "brca" and r["subtype"] == "BRCA_Basal"),
    ("BRCA_HER2", lambda r: r["study"] == "brca" and r["subtype"] == "BRCA_Her2"),
    ("BRCA_LumB", lambda r: r["study"] == "brca" and r["subtype"] == "BRCA_LumB"),
    ("BRCA_LumA", lambda r: r["study"] == "brca" and r["subtype"] == "BRCA_LumA"),
    ("BRCA_Normal", lambda r: r["study"] == "brca" and r["subtype"] == "BRCA_Normal"),
    ("HNSC_HPVneg", lambda r: r["study"] == "hnsc" and r["subtype"] == "HNSC_HPV-"),
    ("HNSC_HPVpos", lambda r: r["study"] == "hnsc" and r["subtype"] == "HNSC_HPV+"),
    ("SARC", lambda r: r["study"] == "sarc" and r["oncotree_code"] != "DES"),
    ("SARC_DDLPS", lambda r: r["study"] == "sarc" and r["subtype"] == "SARC_DDLPS"),
    ("SARC_LMS", lambda r: r["study"] == "sarc" and r["subtype"] == "SARC_LMS"),
    (
        "SARC_UPS",
        lambda r: (
            r["study"] == "sarc" and r["subtype"] == "SARC_MFS/UPS" and r["oncotree_code"] == "MFH"
        ),
    ),
    (
        "SARC_MYXFIB",
        lambda r: (
            r["study"] == "sarc" and r["subtype"] == "SARC_MFS/UPS" and r["oncotree_code"] == "MFS"
        ),
    ),
    (
        "SARC_SYN",
        lambda r: (
            r["study"] == "sarc" and r["subtype"] == "SARC_Other" and r["oncotree_code"] == "SYNS"
        ),
    ),
    ("KICH", lambda r: r["study"] == "kich" and r["subtype"] == "KICH"),
    ("PCPG", lambda r: r["study"] == "pcpg" and r["subtype"] == "PCPG"),
    (
        "TGCT",
        lambda r: r["study"] == "tgct" and r["subtype"] in {"TGCT_seminoma", "TGCT_non-seminoma"},
    ),
)


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8") as handle:
        return list(csv.DictReader((s for s in handle if not s.startswith("#")), delimiter="\t"))


def extract_all(source_dir: Path) -> list[dict[str, object]]:
    rows = []
    for short, spec in STUDIES.items():
        for kind in ("sample", "patient", "sequenced"):
            p = source_dir / f"{short}_pancan_{kind}.txt"
            actual = hashlib.sha256(p.read_bytes()).hexdigest()
            if actual != spec[f"{kind}_sha256"]:
                raise ValueError(f"{p.name} sha256 {actual} != expected {spec[f'{kind}_sha256']}")
        patients = _read_tsv(source_dir / f"{short}_pancan_patient.txt")
        subtypes = {r["PATIENT_ID"]: r.get("SUBTYPE", "").strip() for r in patients}
        if len(subtypes) != len(patients):
            raise ValueError(f"Duplicate patient metadata in {short}")
        seq_meta = dict(
            s.split(":", 1)
            for s in (source_dir / f"{short}_pancan_sequenced.txt").read_text().splitlines()
            if ":" in s
        )
        eligible = set(seq_meta["case_list_ids"].split())
        study_rows = []
        for r in _read_tsv(source_dir / f"{short}_pancan_sample.txt"):
            subtype = subtypes.get(r["PATIENT_ID"], "")
            if not subtype or r["SAMPLE_ID"] not in eligible:
                continue
            if r.get("SAMPLE_TYPE") != "Primary":
                raise ValueError(f"Non-primary sample in {short}: {r['SAMPLE_ID']}")
            val = float(r["TMB_NONSYNONYMOUS"])
            if not math.isfinite(val) or val < 0:
                raise ValueError(f"Invalid TMB in {short}: {r['SAMPLE_ID']}")
            study_rows.append(
                dict(
                    zip(
                        FIELDS,
                        (
                            short,
                            r["SAMPLE_ID"],
                            r["PATIENT_ID"],
                            subtype,
                            r.get("ONCOTREE_CODE", "").strip(),
                            val,
                        ),
                    )
                )
            )
        if len({r["patient_id"] for r in study_rows}) != len(study_rows):
            raise ValueError(f"Repeated patients in {short}")
        study_rows.sort(key=lambda r: str(r["sample_id"]))
        rows.extend(study_rows)
    return rows


def summarize(rows: list[dict[str, object]]) -> list[dict[str, object]]:
    results = []
    for code, predicate in COHORT_SPECS:
        selected = [r for r in rows if predicate(r)]
        if len({str(r["sample_id"]) for r in selected}) != len(selected):
            raise ValueError(f"Duplicate samples in {code}")
        if len({str(r["patient_id"]) for r in selected}) != len(selected):
            raise ValueError(f"Repeated patients in {code}")
        values = [float(r["nonsynonymous_mut_mb"]) for r in selected]
        if not values or any(not math.isfinite(v) or v < 0 for v in values):
            raise ValueError(f"Invalid TMB values in {code}")
        results.append(
            {
                "cancer_code": code,
                "n": len(values),
                "median": median(values),
                "mean": mean(values),
                "rounded_median": round(median(values), 2),
                "rounded_mean": round(mean(values), 2),
                "minimum": min(values),
                "maximum": max(values),
            }
        )
    return results


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    rows = extract_all(args.source_dir)
    results = summarize(rows)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with (args.output_dir / "tmb-pancan-sample-rates.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    with (args.output_dir / "tmb-pancan-cohort-summary.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(results[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    sources = {
        short: {
            "study_id": spec["study_id"],
            "sample": {
                "url": f"{MEDIA_BASE}/{spec['study_id']}/data_clinical_sample.txt",
                "sha256": spec["sample_sha256"],
            },
            "patient": {
                "url": f"{MEDIA_BASE}/{spec['study_id']}/data_clinical_patient.txt",
                "sha256": spec["patient_sha256"],
            },
            "sequenced": {
                "url": f"{RAW_BASE}/{spec['study_id']}/case_lists/cases_sequenced.txt",
                "sha256": spec["sequenced_sha256"],
            },
        }
        for short, spec in STUDIES.items()
    }
    payload = {
        "revision": REVISION,
        "reference": "PMID:29625048",
        "sources": sources,
        "method": (
            "Join sample PATIENT_ID to patient SUBTYPE across pinned TCGA PanCancer Atlas "
            "studies; require non-empty SUBTYPE, SAMPLE_TYPE=Primary, and mutation-profile "
            "eligibility in cases_sequenced; verify one sample per unique patient; summarize "
            "portal TMB_NONSYNONYMOUS. For SARC, exclude the two benign desmoid fibromatosis "
            "(DES) cases per TCGA-SARC pathology criteria and disambiguate UPS (MFH), MFS, and "
            "SYNS via concordant ONCOTREE_CODE within AWG SUBTYPE."
        ),
        "limitations": (
            "Derived sample statistics from portal-provided nonsynonymous TMB rates without "
            "independent callable-base reconstruction; not medians printed in the cited papers."
        ),
        "results": results,
    }
    (args.output_dir / "tmb-pancan-recomputed.json").write_text(
        json.dumps(payload, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
