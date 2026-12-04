#!/usr/bin/env python3
# Licensed under the Apache License, Version 2.0.
"""Fetch verified healthy adult WT mouse organ 10x scRNA-seq GEO inputs.

Downloads strictly healthy, adult, unperturbed wild-type control GSM files across
16 independent NCBI GEO 10x UMI studies covering all 10 adult somatic organs missing
or under-replicated in Tabula Muris + CELLxGENE Census:
  - Esophagus (protected):     GSE339073 (GSM9888060), GSE311819 (GSM9332710)
  - Stomach (protected):       GSE319373 (4 WT GSMs), GSE346333 (GSM10032091)
  - Pituitary gland (vital):   GSE120410, GSE310493 (ND controls only)
  - Adrenal gland (vital):     GSE253849 (11 adult mouse GSMs: GSM8028742..GSM8028752)
  - Spinal cord (vital):       GSE162610 (3 uninjured WT GSMs: GSM4955359..GSM4955361)
  - Eye / Cornea (vital):      GSE336843 (WT-1, WT-2), GSE294213 (unsutured control)
  - Salivary gland (protected):GSE150327 (Adult SMG), GSE273445 (Non-IR adult SMG)
  - Bone / Osteoclast (vital): GSE289940 (Con_L1/L2), GSE315430 (Adult long bone)
  - Bronchus / Trachea (vital):GSE318853 (Ctrl dorsal + ventral trachea)
  - Colon (protected):         GSE285985 (11 adult 6w-1yr WT GSMs across 9 mice)

Saves files under ``tmp/normal-atlas/mouse-organs/<GSE>/`` with resume and concurrent
fetching; avoids downloading irrelevant knockout/infected/human samples from full
``*_RAW.tar`` bundles.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUT_DIR = ROOT / "tmp" / "normal-atlas" / "mouse-organs"


def _gsm_url(gsm: str, filename: str) -> str:
    prefix = gsm[:-3] + "nnn"
    return f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{prefix}/{gsm}/suppl/{filename}"


def _gse_url(gse: str, filename: str) -> str:
    prefix = gse[:-3] + "nnn"
    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse}/suppl/{filename}"


def _mtx_triplet(
    gse: str, gsm: str, prefix: str, features_name: str = "features.tsv.gz"
) -> list[tuple[str, str]]:
    return [
        (f"{gse}/{prefix}_barcodes.tsv.gz", _gsm_url(gsm, f"{prefix}_barcodes.tsv.gz")),
        (f"{gse}/{prefix}_{features_name}", _gsm_url(gsm, f"{prefix}_{features_name}")),
        (f"{gse}/{prefix}_matrix.mtx.gz", _gsm_url(gsm, f"{prefix}_matrix.mtx.gz")),
    ]


MOUSE_ORGAN_GEO_FILES: list[tuple[str, str]] = [
    # 1. Esophagus (protected)
    *_mtx_triplet("GSE339073", "GSM9888060", "GSM9888060_JS01"),
    (
        "GSE311819/GSM9332710_CTL_filtered_feature_bc_matrix.h5",
        _gsm_url("GSM9332710", "GSM9332710_CTL_filtered_feature_bc_matrix.h5"),
    ),
    # 2. Stomach (protected)
    *_mtx_triplet("GSE319373", "GSM9516803", "GSM9516803_A5313_SP258_036_14_WT"),
    *_mtx_triplet("GSE319373", "GSM9516804", "GSM9516804_A5313_SP258_036_73WT"),
    *_mtx_triplet("GSE319373", "GSM9516807", "GSM9516807_A5313_SP258_036_38"),
    *_mtx_triplet("GSE319373", "GSM9516809", "GSM9516809_A5313_SP258_036_40"),
    (
        "GSE346333/GSM10032091_Sample_3672-MZ-1.sample_feature_bc_matrix.h5",
        _gsm_url("GSM10032091", "GSM10032091_Sample_3672-MZ-1.sample_feature_bc_matrix.h5"),
    ),
    # 3. Pituitary gland (vital)
    ("GSE120410/GSE120410_barcodes.tsv.gz", _gse_url("GSE120410", "GSE120410_barcodes.tsv.gz")),
    ("GSE120410/GSE120410_genes.tsv.gz", _gse_url("GSE120410", "GSE120410_genes.tsv.gz")),
    ("GSE120410/GSE120410_matrix.mtx.gz", _gse_url("GSE120410", "GSE120410_matrix.mtx.gz")),
    ("GSE310493/GSE310493_barcodes.tsv.gz", _gse_url("GSE310493", "GSE310493_barcodes.tsv.gz")),
    ("GSE310493/GSE310493_features.tsv.gz", _gse_url("GSE310493", "GSE310493_features.tsv.gz")),
    ("GSE310493/GSE310493_matrix.mtx.gz", _gse_url("GSE310493", "GSE310493_matrix.mtx.gz")),
    # 4. Adrenal gland (vital) — 11 healthy adult WT mice (exclude human GSM8028731..741)
    (
        "GSE253849/GSM8028742_AdGl_Fe_raw_feature_bc_matrix.h5",
        _gsm_url("GSM8028742", "GSM8028742_AdGl_Fe_raw_feature_bc_matrix.h5"),
    ),
    (
        "GSE253849/GSM8028743_Ms_AM_F_raw_feature_bc_matrix.h5",
        _gsm_url("GSM8028743", "GSM8028743_Ms_AM_F_raw_feature_bc_matrix.h5"),
    ),
    (
        "GSE253849/GSM8028744_ol2_raw_feature_bc_matrix.h5",
        _gsm_url("GSM8028744", "GSM8028744_ol2_raw_feature_bc_matrix.h5"),
    ),
    (
        "GSE253849/GSM8028745_Ol_2_raw_feature_bc_matrix.h5",
        _gsm_url("GSM8028745", "GSM8028745_Ol_2_raw_feature_bc_matrix.h5"),
    ),
    (
        "GSE253849/GSM8028746_Ol_3_raw_feature_bc_matrix.h5",
        _gsm_url("GSM8028746", "GSM8028746_Ol_3_raw_feature_bc_matrix.h5"),
    ),
    (
        "GSE253849/GSM8028747_al_raw_feature_bc_matrix.h5",
        _gsm_url("GSM8028747", "GSM8028747_al_raw_feature_bc_matrix.h5"),
    ),
    (
        "GSE253849/GSM8028748_AdGl_Ma_raw_feature_bc_matrix.h5",
        _gsm_url("GSM8028748", "GSM8028748_AdGl_Ma_raw_feature_bc_matrix.h5"),
    ),
    (
        "GSE253849/GSM8028749_AG_male_ms_2_raw_feature_bc_matrix.h5",
        _gsm_url("GSM8028749", "GSM8028749_AG_male_ms_2_raw_feature_bc_matrix.h5"),
    ),
    (
        "GSE253849/GSM8028750_Ms_AM_M_raw_feature_bc_matrix.h5",
        _gsm_url("GSM8028750", "GSM8028750_Ms_AM_M_raw_feature_bc_matrix.h5"),
    ),
    (
        "GSE253849/GSM8028751_ol4_raw_feature_bc_matrix.h5",
        _gsm_url("GSM8028751", "GSM8028751_ol4_raw_feature_bc_matrix.h5"),
    ),
    (
        "GSE253849/GSM8028752_meth_raw_feature_bc_matrix.h5",
        _gsm_url("GSM8028752", "GSM8028752_meth_raw_feature_bc_matrix.h5"),
    ),
    # 5. Spinal cord (vital) — 3 uninjured adult WT mice
    (
        "GSE162610/GSM4955359_qc_filtered_feature_bc_matrix_uninj_sample1.txt.gz",
        _gsm_url("GSM4955359", "GSM4955359_qc_filtered_feature_bc_matrix_uninj_sample1.txt.gz"),
    ),
    (
        "GSE162610/GSM4955360_qc_filtered_feature_bc_matrix_uninj_sample2.txt.gz",
        _gsm_url("GSM4955360", "GSM4955360_qc_filtered_feature_bc_matrix_uninj_sample2.txt.gz"),
    ),
    (
        "GSE162610/GSM4955361_qc_filtered_feature_bc_matrix_uninj_sample3.txt.gz",
        _gsm_url("GSM4955361", "GSM4955361_qc_filtered_feature_bc_matrix_uninj_sample3.txt.gz"),
    ),
    (
        "GSE162610/GSE162610_barcode_metadata.tsv.gz",
        _gse_url("GSE162610", "GSE162610_barcode_metadata.tsv.gz"),
    ),
    # 6. Eye / Cornea (vital)
    *_mtx_triplet("GSE336843", "GSM9843634", "GSM9843634_WT-1", features_name="genes.tsv.gz"),
    *_mtx_triplet("GSE336843", "GSM9843635", "GSM9843635_WT-2", features_name="genes.tsv.gz"),
    *_mtx_triplet("GSE294213", "GSM8900428", "GSM8900428_nosut"),
    # 7. Salivary gland (protected)
    (
        "GSE150327/GSM4546898_Adult_filtered_feature_bc_matrix.h5",
        _gsm_url("GSM4546898", "GSM4546898_Adult_filtered_feature_bc_matrix.h5"),
    ),
    *_mtx_triplet("GSE273445", "GSM8428625", "GSM8428625_NoIR_SMG"),
    # 8. Bone & Osteoclasts (vital)
    *_mtx_triplet("GSE289940", "GSM8801893", "GSM8801893_Con_L1"),
    *_mtx_triplet("GSE289940", "GSM8801894", "GSM8801894_Con_L2"),
    *_mtx_triplet("GSE315430", "GSM9427928", "GSM9427928_Adult"),
    # 9. Bronchus / Trachea (vital, 2nd independent study alongside Tabula Muris)
    *_mtx_triplet("GSE318853", "GSM9504717", "GSM9504717_Ctrl_D"),
    *_mtx_triplet("GSE318853", "GSM9504718", "GSM9504718_Ctrl_V"),
    # 10. Colon (protected, 2nd independent study alongside CELLxGENE Census; 9 adult WT mice)
    *_mtx_triplet("GSE285985", "GSM8714511", "GSM8714511_6w_All_M_M1"),
    *_mtx_triplet("GSE285985", "GSM8714512", "GSM8714512_8w_All_F_M1"),
    *_mtx_triplet("GSE285985", "GSM8714513", "GSM8714513_8w_Distal_M_M3"),
    *_mtx_triplet("GSE285985", "GSM8714514", "GSM8714514_8w_Distal_M_M4"),
    *_mtx_triplet("GSE285985", "GSM8714515", "GSM8714515_8w_Distal_M_M5"),
    *_mtx_triplet("GSE285985", "GSM8714516", "GSM8714516_8w_Distal_M_M2"),
    *_mtx_triplet("GSE285985", "GSM8714517", "GSM8714517_8w_Middle_M_M2"),
    *_mtx_triplet("GSE285985", "GSM8714518", "GSM8714518_8w_Distal_F_M3"),
    *_mtx_triplet("GSE285985", "GSM8714519", "GSM8714519_8w_Middle_F_M3"),
    *_mtx_triplet("GSE285985", "GSM8714520", "GSM8714520_6m_All_M_M1"),
    *_mtx_triplet("GSE285985", "GSM8714521", "GSM8714521_1yr_All_M_M1"),
]


def _download_one(rel_path: str, url: str, out_dir: Path) -> tuple[str, int]:
    dest = out_dir / rel_path
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.is_file() and dest.stat().st_size > 0:
        return rel_path, dest.stat().st_size
    cmd = ["curl", "-fsSL", "-C", "-", "--retry", "6", "--retry-delay", "3", "-o", str(dest), url]
    subprocess.run(cmd, check=True)
    return rel_path, dest.stat().st_size


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    total_bytes = 0
    done = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        futs = {
            pool.submit(_download_one, rel, url, args.out_dir): rel
            for rel, url in MOUSE_ORGAN_GEO_FILES
        }
        for fut in concurrent.futures.as_completed(futs):
            rel, size = fut.result()
            done += 1
            total_bytes += size
            if done % 15 == 0 or done == len(MOUSE_ORGAN_GEO_FILES):
                print(
                    f"[fetch-mouse-organs] {done}/{len(MOUSE_ORGAN_GEO_FILES)} files "
                    f"({total_bytes / 1e6:.1f} MB)",
                    flush=True,
                )
    print(f"[fetch-mouse-organs] DONE: {done} files, {total_bytes / 1e6:.1f} MB total.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
