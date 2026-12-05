#!/usr/bin/env python3
# Licensed under the Apache License, Version 2.0.
"""Fetch and SHA-256-verify all public raw inputs for scripts/build_dog_target_catalog.py.

Populates:
  - tmp/dog_catalog_inputs/ (Bgee 15.2 metadata + dog_inputs/ baseline & core cohorts)
  - tmp/dog_153_extra/      (expanded canine tumor cohorts, alveolar macrophages, GSE225599 PBMC)
  - tmp/normal-atlas/dog-sc/ (5 expanded healthy adult canine 10x scRNA-seq atlases:
                              E-MTAB-14296 lung, GSE254005 duodenum, GSE291209 bone marrow,
                              GSE301630 independent PBMC #2, GSE218355 Beagle T cells)

Reuses already-verified local copies (including ~/.cache/oncoref/species-crosswalk-inputs/dog/)
and downloads missing files concurrently with resume and SHA-256 verification against
oncoref/data/species/dog/screening-sources.csv.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import csv
import hashlib
import os
import re
import shutil
import subprocess
import sys
import threading
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_SCRATCH_DIR = Path(
    os.environ.get("ONCOREF_DOG_INPUTS_DIR", str(ROOT / "tmp" / "dog_catalog_inputs"))
)
DEFAULT_EXTRA_DIR = Path(
    os.environ.get("ONCOREF_DOG_EXTRA_DIR", str(DEFAULT_SCRATCH_DIR.parent / "dog_153_extra"))
)
DEFAULT_DOG_SC_DIR = Path(
    os.environ.get("ONCOREF_DOG_SC_DIR", str(ROOT / "tmp" / "normal-atlas" / "dog-sc"))
)
CROSSWALK_CACHE = Path.home() / ".cache" / "oncoref" / "species-crosswalk-inputs" / "dog"

BGEE_BASE = (
    "https://www.bgee.org/ftp/bgee_v15_2/download/processed_expr_values/rna_seq/"
    "Canis_lupus_familiaris"
)

EXPLICIT_URLS: dict[str, str] = {
    "Canis_familiaris.CanFam3.1.98.gtf.gz": (
        "https://ftp.ensembl.org/pub/release-98/gtf/canis_familiaris/"
        "Canis_familiaris.CanFam3.1.98.gtf.gz"
    ),
    "Canis_familiaris.CanFam3.1.pep.all.fa.gz": (
        "https://ftp.ensembl.org/pub/release-98/fasta/canis_familiaris/pep/"
        "Canis_familiaris.CanFam3.1.pep.all.fa.gz"
    ),
    "Canis_familiaris.CanFam3.1.cdna.all.fa.gz": (
        "https://ftp.ensembl.org/pub/release-98/fasta/canis_familiaris/cdna/"
        "Canis_familiaris.CanFam3.1.cdna.all.fa.gz"
    ),
    "Canis_familiaris.CanFam3.1.ncrna.fa.gz": (
        "https://ftp.ensembl.org/pub/release-98/fasta/canis_familiaris/ncrna/"
        "Canis_familiaris.CanFam3.1.ncrna.fa.gz"
    ),
    "GCF_011100685.1_UU_Cfam_GSD_1.0_feature_table.txt.gz": (
        "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/011/100/685/"
        "GCF_011100685.1_UU_Cfam_GSD_1.0/"
        "GCF_011100685.1_UU_Cfam_GSD_1.0_feature_table.txt.gz"
    ),
    "Canis_lupus_familiaris_RNA-Seq_experiments_libraries.tar.gz": (
        f"{BGEE_BASE}/Canis_lupus_familiaris_RNA-Seq_experiments_libraries.tar.gz"
    ),
    "bgee-srp181218.tsv.gz": (
        f"{BGEE_BASE}/Canis_lupus_familiaris_RNA-Seq_read_counts_TPM_SRP181218.tsv.gz"
    ),
    "bgee-srp009687-curl.tsv.gz": (
        f"{BGEE_BASE}/Canis_lupus_familiaris_RNA-Seq_read_counts_TPM_SRP009687.tsv.gz"
    ),
    "dog-protein-abundance.tsv": (
        "https://massive.ucsd.edu/ProteoSAFe/DownloadResultFile?"
        "file=f.MSV000099744/updates/2026-03-23_jfederspiel_6c91304a/other/"
        "t04_protein_postbridge_ibaq_pd.txt"
    ),
    "dog-protein-search.fasta": (
        "https://massive.ucsd.edu/ProteoSAFe/DownloadResultFile?"
        "file=f.MSV000099744/sequence/Dog_UP000002254_9615_noisoform.fasta"
    ),
    "GSE119810_series_matrix.txt.gz": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE119nnn/GSE119810/matrix/"
        "GSE119810_series_matrix.txt.gz"
    ),
}

EXTRA_DIR_FILES = frozenset(
    {
        "GSE283373_RawCountsAnnotated.xlsx",
        "GSE225599_RAW.tar",
        "GSE130874_read_count_matrix.tsv.gz",
        "GSE160124_FCresult.txt.gz",
        "GSE199292_All_Samples_Raw_Counts.txt.gz",
        "GSE214154_Canine_SoftTissueSarcoma_RNAseq_Raw_CountData.csv.gz",
        "GSE208664_cSTS_HTSeq_counts.csv.gz",
        "GSE317244_DS1_rawCounts.txt.gz",
        "GSE288068_HS_MSU_RNAseq_Analysis_rawCounts.txt.gz",
        "GSE288068_HS_BD_OD_PJ_RNAseq_rawCounts.txt.gz",
        "GSE250310_counts.txt.gz",
        "GSE196108_Sanders_raw_counts.txt.gz",
        "GSE289443_Canine_Thyroid_Carcinoma_Raw_CountData.csv.gz",
        "GSE345838_Canine_Acute_Leukemia_featurecounts_raw_counts.txt.gz",
        "GSE230271_MGT_10S_FPKM.csv.gz",
    }
)

EXPANDED_DOG_SC_FILES: list[tuple[str, str]] = [
    (
        "GSE254005/GSE254005_RAW.tar",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE254nnn/GSE254005/suppl/GSE254005_RAW.tar",
    ),
    (
        "GSE291209/GSE291209_RAW.tar",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE291nnn/GSE291209/suppl/GSE291209_RAW.tar",
    ),
    (
        "GSE301630/GSE301630_RAW.tar",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE301nnn/GSE301630/suppl/GSE301630_RAW.tar",
    ),
    (
        "GSE218355/GSE218355_RAW.tar",
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE218nnn/GSE218355/suppl/GSE218355_RAW.tar",
    ),
    *[
        (
            f"E-MTAB-14296/sample{i}_{sfx}",
            f"http://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/296/E-MTAB-14296/Files/sample{i}_{sfx}",
        )
        for i in (1, 2, 3, 4)
        for sfx in ("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz")
    ],
    # Normal adult canine neuroretina (GSE271945: N350, N354)
    *[
        (
            f"GSE271945/{gsm}_{did}.{sfx}",
            f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{gsm[:-3]}nnn/{gsm}/suppl/{gsm}_{did}.{sfx}",
        )
        for gsm, did in (("GSM8389451", "N350"), ("GSM8389452", "N354"))
        for sfx in ("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz")
    ],
    # Healthy non-Leishmania control dog PBMCs #3 (GSE313451)
    *[
        (
            f"GSE313451/{fn}",
            f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{gsm[:-3]}nnn/{gsm}/suppl/{fn}",
        )
        for gsm, fn in (
            ("GSM9368227", "GSM9368227_cf6_PUK.h5"),
            ("GSM9368228", "GSM9368228_cf6_HC.h5"),
            ("GSM9368229", "GSM9368229_cf6_H3PBMC.h5"),
        )
    ],
]

PLACENTA_EXTRA_FILES: list[tuple[str, str]] = [
    # GSE126031: 6 healthy canine placentas (3 mid-gestation + 3 prepartum; excludes antigestagen abortion group3)
    *[
        (
            f"placenta/{fn}",
            f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{gsm[:-3]}nnn/{gsm}/suppl/{fn}",
        )
        for gsm, fn in (
            ("GSM3589422", "GSM3589422_Nescafe_onlyPL.txt.gz"),
            ("GSM3589423", "GSM3589423_Gold_onlyPL.txt.gz"),
            ("GSM3589424", "GSM3589424_Kurtulus_onlyPL.txt.gz"),
            ("GSM3589425", "GSM3589425_Amy_onlyPL.txt.gz"),
            ("GSM3589426", "GSM3589426_Kimba_onlyPL.txt.gz"),
            ("GSM3589427", "GSM3589427_Senta_onlyPL.txt.gz"),
            ("GSM2086258", "GSM2086258_canis_familiaris_genes.fpkm_tracking.gz"),
        )
    ],
]


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(4 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _url_for_filename(filename: str) -> str:
    if filename in EXPLICIT_URLS:
        return EXPLICIT_URLS[filename]
    if filename.startswith("Canis_lupus_familiaris_RNA-Seq_read_counts_TPM_"):
        return f"{BGEE_BASE}/{filename}"
    m = re.match(r"^(GSE(\d+))_", filename)
    if m:
        gse = m.group(1)
        num = m.group(2)
        prefix = f"GSE{num[:-3]}nnn" if len(num) > 3 else "GSEnnn"
        return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse}/suppl/{filename}"
    raise ValueError(f"Cannot infer public URL for dog screening input: {filename}")


def _dest_for_filename(filename: str, scratch_dir: Path, extra_dir: Path) -> Path:
    if filename == "Canis_lupus_familiaris_RNA-Seq_experiments_libraries.tar.gz":
        return scratch_dir / filename
    if filename in EXTRA_DIR_FILES:
        return extra_dir / filename
    return scratch_dir / "dog_inputs" / filename


_MASSIVE_LOCK = threading.Lock()


def _download_one(
    dest: Path,
    url: str,
    expected_sha: str | None = None,
    expected_bytes: int | None = None,
) -> tuple[str, str]:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.is_file():
        if expected_sha:
            if _sha256(dest) == expected_sha:
                return dest.name, "cached"
        elif dest.stat().st_size > 0:
            return dest.name, "cached"

    # Reuse matching cached file from ~/.cache/oncoref/species-crosswalk-inputs/dog/
    if expected_sha and CROSSWALK_CACHE.is_dir():
        cand = CROSSWALK_CACHE / dest.name
        if cand.is_file() and _sha256(cand) == expected_sha:
            shutil.copy2(cand, dest)
            return dest.name, "copied_cache"

    tmp = dest.with_suffix(dest.suffix + ".part")
    is_massive = "massive.ucsd.edu" in url
    cmd = ["curl", "-fL", "-sS"]
    if not is_massive:
        cmd.extend(["-C", "-"])
    cmd.extend(["--retry", "8", "--retry-all-errors", "--retry-delay", "5", url, "-o", str(tmp)])
    if is_massive:
        with _MASSIVE_LOCK:
            tmp.unlink(missing_ok=True)
            subprocess.run(cmd, check=True)
    else:
        subprocess.run(cmd, check=True)
    if expected_sha:
        got = _sha256(tmp)
        if got != expected_sha:
            tmp.unlink(missing_ok=True)
            raise ValueError(
                f"SHA-256 mismatch for {dest.name}: got {got}, expected {expected_sha} ({url})"
            )
    if expected_bytes is not None and tmp.stat().st_size != expected_bytes:
        tmp.unlink(missing_ok=True)
        raise ValueError(
            f"Size mismatch for {dest.name}: got {tmp.stat().st_size}, expected {expected_bytes}"
        )
    tmp.replace(dest)
    return dest.name, "downloaded"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scratch-dir", type=Path, default=DEFAULT_SCRATCH_DIR)
    parser.add_argument("--extra-dir", type=Path, default=DEFAULT_EXTRA_DIR)
    parser.add_argument("--dog-sc-dir", type=Path, default=DEFAULT_DOG_SC_DIR)
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--skip-expanded-sc", action="store_true")
    args = parser.parse_args(argv)

    manifest_path = ROOT / "oncoref" / "data" / "species" / "dog" / "screening-sources.csv"
    jobs: list[tuple[Path, str, str | None, int | None]] = []
    seen_dests: set[Path] = set()
    with manifest_path.open("r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            fn = row["filename"].strip()
            # Skip already-expanded single-cell entries if screening-sources.csv has been updated
            if (
                fn.startswith("dog-expanded-scrna-")
                or fn.startswith("sample")
                or fn.startswith("GSM")
                or fn
                in {
                    "GSE254005_RAW.tar",
                    "GSE291209_RAW.tar",
                    "GSE301630_RAW.tar",
                    "GSE218355_RAW.tar",
                }
            ):
                continue
            dest = _dest_for_filename(fn, args.scratch_dir, args.extra_dir)
            if dest in seen_dests:
                continue
            seen_dests.add(dest)
            url = _url_for_filename(fn)
            sha = row["sha256"].strip() or None
            size = int(row["bytes"]) if row["bytes"].strip().isdigit() else None
            jobs.append((dest, url, sha, size))

    for rel, url in PLACENTA_EXTRA_FILES:
        dest = args.extra_dir / rel
        if dest not in seen_dests:
            seen_dests.add(dest)
            jobs.append((dest, url, None, None))

    if not args.skip_expanded_sc:
        for rel, url in EXPANDED_DOG_SC_FILES:
            dest = args.dog_sc_dir / rel
            if dest not in seen_dests:
                seen_dests.add(dest)
                jobs.append((dest, url, None, None))

    print(
        f"Fetching/verifying {len(jobs)} dog catalog input files (workers={args.workers})...",
        flush=True,
    )
    counts = {"cached": 0, "copied_cache": 0, "downloaded": 0}
    failed: list[str] = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        futs = {
            pool.submit(_download_one, dest, url, sha, size): (dest, url)
            for dest, url, sha, size in jobs
        }
        for fut in concurrent.futures.as_completed(futs):
            dest, url = futs[fut]
            try:
                name, status = fut.result()
                counts[status] += 1
                print(f"  [{status:12s}] {name}", flush=True)
            except Exception as exc:
                failed.append(f"{dest.name}: {exc}")
                print(f"  [FAIL        ] {dest.name}: {exc}", file=sys.stderr, flush=True)

    print(
        f"Done: cached={counts['cached']}, copied_cache={counts['copied_cache']}, "
        f"downloaded={counts['downloaded']}, failed={len(failed)}",
        flush=True,
    )
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
