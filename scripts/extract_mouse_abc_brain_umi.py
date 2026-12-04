#!/usr/bin/env python3
# Licensed under the Apache License, Version 2.0.
"""Extract adult whole-mouse-brain 10x v3 UMI rare-cell counts from Allen Brain Cell Atlas.

Streams raw integer 10x Genomics v3 UMI expression matrices (Yao et al., Nature 2023;
``WMB-10Xv3`` release ``20230630`` / metadata ``20230830``) one brain region at a time,
aggregates exact donor- and subclass-resolved UMI detection counts (``n_cells``,
``n_positive``, ``n_multi``, ``n_fractional``) across all non-Unsafe Ensembl 115
GRCm39 coding genes (plus canonical benchmark loci), writes compact per-region
parquets under ``tmp/normal-atlas/mouse-abc/``, and immediately removes each
multi-GB raw ``.h5ad`` file to keep peak disk usage bounded (<15 GB).

Default regions cover all 9 adult subcortical, midbrain, thalamic, hypothalamic,
hindbrain (pons + medulla), whole-cell cerebellar, pallidal, olfactory, and cortical-
subplate partitions (1,421,306 whole cells across 328/334 ABC subclasses, closing all
brainstem/midbrain/thalamic/hindbrain/ependymal/choroid-plexus/whole-cell-cerebellar
gaps relative to CELLxGENE Census).

Outputs:
  - ``tmp/normal-atlas/mouse-abc/mouse-abc-rare-cell-umi.csv.gz``
  - ``tmp/normal-atlas/mouse-abc/mouse-abc-summary.json``
"""

from __future__ import annotations

import argparse
import concurrent.futures
import hashlib
import json
import os
import subprocess
import sys
import urllib.request
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_ABC_DIR = ROOT / "tmp" / "normal-atlas" / "mouse-abc"
DEFAULT_CATALOG_PATH = ROOT / "oncoref" / "data" / "mouse-target-selection.csv.gz"

MANIFEST_URL = (
    "https://allen-brain-cell-atlas.s3.us-west-2.amazonaws.com/releases/20230830/manifest.json"
)
CELL_METADATA_URL = (
    "https://allen-brain-cell-atlas.s3.us-west-2.amazonaws.com/metadata/WMB-10X/20230830/views/"
    "cell_metadata_with_cluster_annotation.csv"
)
GENE_METADATA_URL = (
    "https://allen-brain-cell-atlas.s3.us-west-2.amazonaws.com/metadata/WMB-10X/20230830/gene.csv"
)

# 9 subcortical, brainstem, diencephalic, cerebellar, pallidal, olfactory & subplate regions
# (1,421,306 whole cells covering 328/334 Allen WMB-10Xv3 subclasses)
DEFAULT_REGIONS: tuple[str, ...] = (
    "OLF",
    "CTXsp",
    "PAL",
    "P",
    "CB",
    "TH",
    "MY",
    "HY",
    "MB",
)

ALL_WMB10XV3_REGIONS: tuple[str, ...] = (
    *DEFAULT_REGIONS,
    "HPF",
    "Isocortex-2",
    "Isocortex-1",
    "STR",
)

# Exclude infiltrating peripheral lymphoid cells (may contain Manageable B cells)
EXCLUDED_SUBCLASSES = frozenset({"338 Lymphoid NN"})

# Canonical benchmark/control symbols always retained in extraction even if currently Unsafe
BENCHMARK_SYMBOLS = frozenset(
    {
        "Sycp1",
        "Hmga2",
        "Plac1",
        "Magea8",
        "Magea13",
        "Tex19.1",
        "Dmrt1",
        "Lmx1a",
        "Gbx2",
        "Foxb1",
        "Nkx1-2",
        "Fgf17",
        "Tal2",
        "Mcidas",
        "Siglec15",
    }
)

MIN_POP_CELLS = 10
SOURCE_ID = "allen_wmb_10xv3"


def _curl_download(url: str, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    cmd = ["curl", "-fL", "-C", "-", "--retry", "8", "--retry-delay", "3", "-o", str(dest), url]
    subprocess.run(cmd, check=True)


def _parallel_range_download(
    url: str,
    dest: Path,
    total_size: int,
    *,
    workers: int = 8,
    chunk_bytes: int = 64 << 20,
) -> None:
    """Download a large S3 object via concurrent HTTP Range requests with resume."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    # Pre-create / open file in r+b mode (truncate if wrong size)
    if not dest.is_file() or dest.stat().st_size != total_size:
        with dest.open("wb") as fh:
            fh.truncate(total_size)
    done_marker = dest.with_suffix(dest.suffix + ".parts.json")
    completed: set[int] = set()
    if done_marker.is_file():
        try:
            saved = json.loads(done_marker.read_text())
            if saved.get("size") == total_size and saved.get("chunk_bytes") == chunk_bytes:
                completed = set(saved.get("completed", []))
        except Exception:
            completed = set()

    ranges: list[tuple[int, int, int]] = []
    idx = 0
    for start in range(0, total_size, chunk_bytes):
        end = min(start + chunk_bytes - 1, total_size - 1)
        if idx not in completed:
            ranges.append((idx, start, end))
        idx += 1

    if not ranges:
        return

    fd = os.open(str(dest), os.O_RDWR)
    try:

        def _fetch_chunk(item: tuple[int, int, int]) -> int:
            c_idx, start, end = item
            expected_len = end - start + 1
            for attempt in range(6):
                try:
                    req = urllib.request.Request(url, headers={"Range": f"bytes={start}-{end}"})
                    with urllib.request.urlopen(req, timeout=60) as resp:
                        buf = bytearray()
                        while len(buf) < expected_len:
                            piece = resp.read(1 << 20)
                            if not piece:
                                break
                            buf.extend(piece)
                    if len(buf) != expected_len:
                        raise IOError(f"Short read {len(buf)} != {expected_len}")
                    pos = start
                    view = memoryview(buf)
                    written = 0
                    while written < expected_len:
                        n = os.pwrite(fd, view[written:], pos + written)
                        written += n
                    return c_idx
                except Exception:
                    if attempt == 5:
                        raise
            return c_idx

        total_chunks = idx
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
            futs = [pool.submit(_fetch_chunk, r) for r in ranges]
            for fut in concurrent.futures.as_completed(futs):
                c_idx = fut.result()
                completed.add(c_idx)
                done_marker.write_text(
                    json.dumps(
                        {
                            "size": total_size,
                            "chunk_bytes": chunk_bytes,
                            "completed": sorted(completed),
                        }
                    )
                )
                if len(completed) % 10 == 0 or len(completed) == total_chunks:
                    pct = 100.0 * len(completed) / total_chunks
                    print(
                        f"  [range-dl] {dest.name}: {len(completed)}/{total_chunks} chunks ({pct:.0f}%)",
                        flush=True,
                    )
    finally:
        os.close(fd)
    done_marker.unlink(missing_ok=True)


def _md5(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(4 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _load_manifest(abc_dir: Path, *, allow_download: bool) -> dict:
    manifest_path = abc_dir / "manifest.json"
    if not manifest_path.is_file():
        if not allow_download:
            raise FileNotFoundError(f"Missing {manifest_path}; pass --download to fetch it.")
        _curl_download(MANIFEST_URL, manifest_path)
    return json.loads(manifest_path.read_text())


def _region_h5ad_info(manifest: dict, region: str) -> tuple[str, str, int]:
    key = f"WMB-10Xv3-{region}"
    info = manifest["file_listing"]["WMB-10Xv3"]["expression_matrices"][key]["raw"]["files"]["h5ad"]
    return str(info["url"]), str(info["file_hash"]), int(info["size"])


def _ensure_cell_metadata(abc_dir: Path, *, allow_download: bool) -> pd.DataFrame:
    parquet_path = abc_dir / "cell_metadata_wmb10xv3.parquet"
    if parquet_path.is_file():
        return pd.read_parquet(parquet_path)
    csv_path = abc_dir / "cell_metadata_with_cluster_annotation.csv"
    if not csv_path.is_file():
        if not allow_download:
            raise FileNotFoundError(f"Missing {parquet_path}; pass --download to fetch metadata.")
        _curl_download(CELL_METADATA_URL, csv_path)
    cols = [
        "cell_label",
        "donor_label",
        "donor_sex",
        "feature_matrix_label",
        "region_of_interest_acronym",
        "library_method",
        "class",
        "subclass",
    ]
    df = pd.read_csv(csv_path, usecols=cols, low_memory=False)
    v3 = df[df["feature_matrix_label"].astype(str).str.startswith("WMB-10Xv3-")].copy()
    v3.to_parquet(parquet_path, index=False)
    csv_path.unlink(missing_ok=True)
    return v3


def _load_target_gene_ids(catalog_path: Path) -> tuple[set[str], set[str]]:
    """Return (target_gene_ids, all_coding_gene_ids) from the mouse reference catalog."""
    df = pd.read_csv(catalog_path, usecols=["category", "protein_group_label", "member_gene_ids"])
    all_coding: set[str] = set()
    target: set[str] = set()
    for cat, sym, raw in zip(df["category"], df["protein_group_label"], df["member_gene_ids"]):
        gids = [str(g).split(".")[0] for g in json.loads(str(raw))]
        all_coding.update(gids)
        if cat != "Unsafe" or str(sym) in BENCHMARK_SYMBOLS:
            target.update(gids)
    return target, all_coding


def _read_h5_str_array(ds) -> np.ndarray:
    raw = ds[:]
    if raw.dtype.kind == "S":
        return np.char.decode(raw, "utf-8")
    return np.asarray([x.decode("utf-8") if isinstance(x, bytes) else str(x) for x in raw])


def _read_h5ad_index(group: h5py.Group) -> np.ndarray:
    idx_key = group.attrs.get("_index", "_index")
    if isinstance(idx_key, bytes):
        idx_key = idx_key.decode("utf-8")
    if idx_key in group:
        return _read_h5_str_array(group[idx_key])
    for candidate in ("_index", "cell_label", "gene_identifier"):
        if candidate in group:
            return _read_h5_str_array(group[candidate])
    raise KeyError(
        f"Could not locate index dataset in HDF5 group {group.name}: {list(group.keys())}"
    )


def process_region_h5ad(
    region: str,
    h5ad_path: Path,
    meta_v3: pd.DataFrame,
    target_gids: set[str],
    all_coding_gids: set[str],
    out_dir: Path,
    *,
    chunk_rows: int = 20_000,
) -> dict:
    """Stream one WMB-10Xv3-<region>-raw.h5ad file in row chunks via h5py CSR."""
    fml = f"WMB-10Xv3-{region}"
    reg_meta = meta_v3[
        meta_v3["feature_matrix_label"].eq(fml)
        & ~meta_v3["subclass"].isin(EXCLUDED_SUBCLASSES)
        & meta_v3["subclass"].notna()
        & meta_v3["donor_label"].notna()
    ].copy()
    if reg_meta.empty:
        raise ValueError(f"No metadata rows for {fml}")

    with h5py.File(h5ad_path, "r") as f:
        obs_labels = _read_h5ad_index(f["obs"])
        var_ids = np.asarray([g.split(".")[0] for g in _read_h5ad_index(f["var"])], dtype=object)
        n_obs = len(obs_labels)
        n_var = len(var_ids)

        # Verify CSR structure
        x_grp = f["X"]
        indptr = x_grp["indptr"][:]
        if len(indptr) != n_obs + 1:
            raise ValueError(
                f"{h5ad_path.name}: expected CSR indptr of len {n_obs + 1}, got {len(indptr)}"
            )
        data_ds = x_grp["data"]
        indices_ds = x_grp["indices"]

        # Map obs index -> metadata row -> (donor_label, subclass) population ID
        meta_idx = reg_meta.set_index("cell_label")[["donor_label", "subclass"]]
        obs_df = pd.DataFrame(
            {"cell_label": obs_labels, "row_idx": np.arange(n_obs, dtype=np.int32)}
        )
        obs_df = obs_df.join(meta_idx, on="cell_label", how="inner")

        # Keep donor × subclass populations with >= MIN_POP_CELLS cells
        pop_counts = (
            obs_df.groupby(["donor_label", "subclass"], sort=False)
            .size()
            .rename("n_cells")
            .reset_index()
        )
        pop_counts = pop_counts[pop_counts["n_cells"] >= MIN_POP_CELLS].reset_index(drop=True)
        pop_counts["pop_id"] = np.arange(len(pop_counts), dtype=np.int32)
        obs_df = obs_df.merge(
            pop_counts[["donor_label", "subclass", "pop_id"]],
            on=["donor_label", "subclass"],
            how="inner",
        )

        # Row-indexed array: -1 for excluded cells, else pop_id
        row_to_pop = np.full(n_obs, -1, dtype=np.int32)
        row_to_pop[obs_df["row_idx"].to_numpy()] = obs_df["pop_id"].to_numpy()

        # Column-indexed array: -1 for non-target genes, else local gene index [0..n_sel-1]
        assayed_coding = sorted({str(g) for g in var_ids if str(g) in all_coding_gids})
        sel_mask = np.asarray([str(g) in target_gids for g in var_ids], dtype=bool)
        sel_col_indices = np.flatnonzero(sel_mask)
        sel_gene_ids = [str(var_ids[i]) for i in sel_col_indices]
        n_sel = len(sel_gene_ids)
        col_to_local = np.full(n_var, -1, dtype=np.int32)
        col_to_local[sel_col_indices] = np.arange(n_sel, dtype=np.int32)

        n_pops = len(pop_counts)
        pos_acc = np.zeros((n_pops, n_sel), dtype=np.int32)
        multi_acc = np.zeros((n_pops, n_sel), dtype=np.int32)
        n_fractional_total = 0

        for start in range(0, n_obs, chunk_rows):
            end = min(start + chunk_rows, n_obs)
            pops_chunk = row_to_pop[start:end]
            if not np.any(pops_chunk >= 0):
                continue
            p0 = int(indptr[start])
            p1 = int(indptr[end])
            if p1 <= p0:
                continue
            vals = data_ds[p0:p1]
            cols = indices_ds[p0:p1]

            # Strict integer UMI check
            if vals.dtype.kind == "f":
                frac_mask = vals != np.floor(vals)
                if np.any(frac_mask):
                    n_fractional_total += int(frac_mask.sum())

            local_cols = col_to_local[cols]
            row_lengths = np.diff(indptr[start : end + 1])
            row_pops = np.repeat(pops_chunk, row_lengths)

            keep = (row_pops >= 0) & (local_cols >= 0) & (vals > 0)
            if not np.any(keep):
                continue
            kp = row_pops[keep]
            kg = local_cols[keep]
            kv = vals[keep]

            flat_pos = kp.astype(np.int64) * n_sel + kg.astype(np.int64)
            pos_counts = np.bincount(flat_pos, minlength=n_pops * n_sel)
            pos_acc += pos_counts.reshape(n_pops, n_sel).astype(np.int32)

            multi_mask = kv >= 2
            if np.any(multi_mask):
                flat_multi = flat_pos[multi_mask]
                multi_counts = np.bincount(flat_multi, minlength=n_pops * n_sel)
                multi_acc += multi_counts.reshape(n_pops, n_sel).astype(np.int32)

    if n_fractional_total > 0:
        raise ValueError(f"{h5ad_path.name}: detected {n_fractional_total} fractional counts!")

    # Emit only rows with n_multi > 0 (plus compact region metadata)
    nz_pops, nz_genes = np.nonzero(multi_acc > 0)
    out_df = pd.DataFrame(
        {
            "gene_id": [sel_gene_ids[g] for g in nz_genes],
            "region": region,
            "donor_id": pop_counts["donor_label"].iloc[nz_pops].to_numpy(),
            "cell_type": pop_counts["subclass"].iloc[nz_pops].to_numpy(),
            "n_cells": pop_counts["n_cells"].iloc[nz_pops].to_numpy(dtype=np.int32),
            "n_positive": pos_acc[nz_pops, nz_genes].astype(np.int32),
            "n_multi": multi_acc[nz_pops, nz_genes].astype(np.int32),
            "n_fractional": np.zeros(len(nz_pops), dtype=np.int32),
        }
    )
    part_path = out_dir / f"part-{region}.parquet"
    out_df.to_parquet(part_path, index=False)

    meta_out = {
        "region": region,
        "feature_matrix_label": fml,
        "n_obs_file": int(n_obs),
        "n_panel_cells": int(len(obs_df)),
        "n_donors": int(pop_counts["donor_label"].nunique()),
        "n_subclasses": int(pop_counts["subclass"].nunique()),
        "n_populations": int(n_pops),
        "n_assayed_coding_genes": int(len(assayed_coding)),
        "n_target_genes_scanned": int(n_sel),
        "n_multi_rows": int(len(out_df)),
        "n_fractional_total": int(n_fractional_total),
        "donors": sorted(pop_counts["donor_label"].unique().tolist()),
        "assayed_coding_genes": assayed_coding,
    }
    (out_dir / f"part-{region}.meta.json").write_text(json.dumps(meta_out, indent=2) + "\n")
    print(
        f"[allen-abc] {region}: {len(obs_df):,} cells | {pop_counts['donor_label'].nunique()} donors | "
        f"{pop_counts['subclass'].nunique()} subclasses | {len(out_df):,} multi-UMI rows -> {part_path.name}",
        flush=True,
    )
    return meta_out


# Map Allen WMB-10Xv3 34 classes -> disjoint major CNS lineages so donor populations
# meet OncoRef's 1,000-cell assess_rare_cell_rna floor (~89.3% cell retention across 386 pops)
def _class_to_cns_lineage(cls: str) -> str:
    s = str(cls)
    if s.startswith("30 "):
        return "brain_astro_epen_choroid"
    if s.startswith("31 "):
        return "brain_oligo_opc"
    if s.startswith("32 "):
        return "brain_oec"
    if s.startswith("33 "):
        return "brain_vascular"
    if s.startswith("34 "):
        return "brain_microglia_immune"
    if s.startswith(("28 ", "29 ")):
        return "brain_cerebellar_neuron"
    if s.startswith(("19 ", "20 ", "21 ")):
        return "brain_midbrain_neuron"
    if s.startswith(("17 ", "18 ")):
        return "brain_thalamic_neuron"
    if s.startswith(("12 ", "13 ", "14 ", "15 ", "16 ")):
        return "brain_hypothalamic_neuron"
    if s.startswith(("22 ", "23 ", "24 ", "25 ", "26 ", "27 ")):
        return "brain_hindbrain_neuron"
    return "brain_forebrain_neuron"


def finalize(abc_dir: Path, regions: list[str]) -> None:
    """Merge per-region parquets into disjoint donor x CNS-lineage rare-cell UMI populations."""
    parts = []
    region_metas = []
    all_assayed: set[str] = set()
    all_donors: set[str] = set()
    total_cells = 0
    for reg in regions:
        p = abc_dir / f"part-{reg}.parquet"
        mp = abc_dir / f"part-{reg}.meta.json"
        if not p.is_file() or not mp.is_file():
            raise FileNotFoundError(f"Missing extracted part for region {reg}: {p}")
        parts.append(pd.read_parquet(p))
        m = json.loads(mp.read_text())
        region_metas.append(
            {k: v for k, v in m.items() if k not in ("assayed_coding_genes", "donors")}
        )
        all_assayed.update(m["assayed_coding_genes"])
        all_donors.update(m["donors"])
        total_cells += int(m["n_panel_cells"])

    meta_v3 = pd.read_parquet(abc_dir / "cell_metadata_wmb10xv3.parquet")
    fmls = [f"WMB-10Xv3-{r}" for r in regions]
    sub_meta = meta_v3[
        meta_v3["feature_matrix_label"].isin(fmls)
        & ~meta_v3["subclass"].isin(EXCLUDED_SUBCLASSES)
        & meta_v3["subclass"].notna()
        & meta_v3["donor_label"].notna()
    ].copy()
    cls_map = {c: _class_to_cns_lineage(c) for c in sub_meta["class"].dropna().unique()}
    sub_to_lin = dict(
        zip(
            sub_meta["subclass"].astype(str),
            sub_meta["class"].map(cls_map).fillna("brain_forebrain_neuron"),
        )
    )
    sub_meta["lineage"] = sub_meta["subclass"].astype(str).map(sub_to_lin)

    # Exact denominator: sum cells only over (region, donor, subclass) slices that were
    # included in part-<REG>.parquet (>= MIN_POP_CELLS within region)
    reg_pop = (
        sub_meta.groupby(["feature_matrix_label", "donor_label", "subclass", "lineage"], sort=False)
        .size()
        .rename("reg_cells")
        .reset_index()
    )
    reg_pop = reg_pop[reg_pop["reg_cells"] >= MIN_POP_CELLS]
    true_pop_cells = (
        reg_pop.groupby(["donor_label", "lineage"], sort=False)["reg_cells"]
        .sum()
        .rename("n_cells")
        .reset_index()
        .rename(columns={"donor_label": "donor_id", "lineage": "cell_type"})
    )

    raw = pd.concat(parts, ignore_index=True)
    raw["lineage"] = raw["cell_type"].astype(str).map(sub_to_lin)
    raw = raw.dropna(subset=["lineage"]).copy()
    agg = (
        raw.groupby(["gene_id", "donor_id", "lineage"], sort=False, as_index=False)
        .agg(
            n_positive=("n_positive", "sum"),
            n_multi=("n_multi", "sum"),
            n_fractional=("n_fractional", "sum"),
        )
        .rename(columns={"lineage": "cell_type"})
        .merge(true_pop_cells, on=["donor_id", "cell_type"], how="inner")
    )
    agg["source_id"] = SOURCE_ID
    agg["tissue"] = "brain"
    agg["tier"] = "vital"

    # Add one zero-witness row for every assayed coding gene with zero multi-UMI rows
    # so assess_rare_cell_rna knows the entire Allen WMB-10Xv3 gene universe was assayed.
    genes_with_multi = set(agg["gene_id"].unique())
    zero_genes = sorted(all_assayed - genes_with_multi)
    if zero_genes:
        top_pop = true_pop_cells.sort_values("n_cells", ascending=False).iloc[0]
        zero_df = pd.DataFrame(
            {
                "gene_id": zero_genes,
                "source_id": SOURCE_ID,
                "donor_id": str(top_pop["donor_id"]),
                "tissue": "brain",
                "cell_type": str(top_pop["cell_type"]),
                "tier": "vital",
                "n_cells": int(top_pop["n_cells"]),
                "n_positive": 0,
                "n_multi": 0,
                "n_fractional": 0,
            }
        )
        out = pd.concat([agg, zero_df], ignore_index=True)
    else:
        out = agg

    cols = [
        "gene_id",
        "source_id",
        "donor_id",
        "tissue",
        "cell_type",
        "tier",
        "n_cells",
        "n_positive",
        "n_multi",
        "n_fractional",
    ]
    out = out[cols].sort_values(["gene_id", "donor_id", "cell_type"]).reset_index(drop=True)
    out_csv = abc_dir / "mouse-abc-rare-cell-umi.csv.gz"
    out.to_csv(out_csv, index=False, compression="gzip")

    summary = {
        "source_id": SOURCE_ID,
        "dataset": "Allen Brain Cell Atlas WMB-10Xv3 (Yao et al., Nature 2023)",
        "release": "20230630/20230830",
        "regions": regions,
        "n_regions": len(regions),
        "n_panel_cells": int(total_cells),
        "n_donors": int(len(all_donors)),
        "n_subclasses": int(true_pop_cells["cell_type"].nunique()),
        "n_populations": int(len(true_pop_cells)),
        "n_assayed_coding_genes": int(len(all_assayed)),
        "n_genes_with_multi_umi": int(len(genes_with_multi)),
        "n_output_rows": int(len(out)),
        "excluded_subclasses": sorted(EXCLUDED_SUBCLASSES),
        "per_region": region_metas,
    }
    summary_path = abc_dir / "mouse-abc-summary.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n")
    print(
        f"[allen-abc] FINALIZED: {total_cells:,} cells | {len(all_donors)} donors | "
        f"{true_pop_cells['cell_type'].nunique()} subclasses | "
        f"{len(genes_with_multi):,} multi-UMI genes -> {out_csv}",
        flush=True,
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--abc-dir", type=Path, default=DEFAULT_ABC_DIR)
    parser.add_argument("--catalog-path", type=Path, default=DEFAULT_CATALOG_PATH)
    parser.add_argument(
        "--regions",
        nargs="+",
        default=list(DEFAULT_REGIONS),
        help="WMB-10Xv3 regions to include (or 'ALL' for all 13 regions).",
    )
    parser.add_argument(
        "--download",
        action="store_true",
        help="Download missing region .h5ad files one at a time, extract, and unlink each .h5ad.",
    )
    parser.add_argument(
        "--download-region",
        type=str,
        default=None,
        help="Download a single region .h5ad via parallel HTTP range requests (network step only).",
    )
    parser.add_argument(
        "--process-region",
        type=str,
        default=None,
        help="Process a single pre-downloaded region .h5ad offline.",
    )
    parser.add_argument("--h5ad-path", type=Path, default=None)
    parser.add_argument(
        "--unlink-after",
        action="store_true",
        help="Delete --h5ad-path immediately after successful extraction.",
    )
    parser.add_argument(
        "--finalize",
        action="store_true",
        help="Merge extracted per-region parquets into mouse-abc-rare-cell-umi.csv.gz.",
    )
    parser.add_argument("--skip-md5", action="store_true")
    args = parser.parse_args()

    args.abc_dir.mkdir(parents=True, exist_ok=True)
    regions = list(ALL_WMB10XV3_REGIONS) if args.regions == ["ALL"] else list(args.regions)

    if args.download_region:
        manifest = _load_manifest(args.abc_dir, allow_download=True)
        url, expected_md5, expected_size = _region_h5ad_info(manifest, args.download_region)
        tmp_h5ad = args.h5ad_path or (
            args.abc_dir / f"tmp-WMB-10Xv3-{args.download_region}-raw.h5ad"
        )
        print(
            f"[allen-abc] Parallel-downloading {args.download_region} ({expected_size / 1e9:.2f} GB) ...",
            flush=True,
        )
        _parallel_range_download(url, tmp_h5ad, expected_size)
        if not args.skip_md5:
            actual_md5 = _md5(tmp_h5ad)
            if actual_md5 != expected_md5:
                raise RuntimeError(
                    f"{args.download_region} MD5 mismatch: got {actual_md5}, expected {expected_md5}"
                )
        print(f"[allen-abc] Downloaded & MD5-verified {tmp_h5ad.name}", flush=True)
        return 0

    if args.process_region:
        meta_v3 = _ensure_cell_metadata(args.abc_dir, allow_download=False)
        target_gids, all_coding = _load_target_gene_ids(args.catalog_path)
        h5ad_path = args.h5ad_path or (
            args.abc_dir / f"tmp-WMB-10Xv3-{args.process_region}-raw.h5ad"
        )
        process_region_h5ad(
            args.process_region, h5ad_path, meta_v3, target_gids, all_coding, args.abc_dir
        )
        if args.unlink_after:
            h5ad_path.unlink(missing_ok=True)
        return 0

    if args.download:
        manifest = _load_manifest(args.abc_dir, allow_download=True)
        meta_v3 = _ensure_cell_metadata(args.abc_dir, allow_download=True)
        target_gids, all_coding = _load_target_gene_ids(args.catalog_path)
        for reg in regions:
            part_path = args.abc_dir / f"part-{reg}.parquet"
            meta_path = args.abc_dir / f"part-{reg}.meta.json"
            if part_path.is_file() and meta_path.is_file():
                print(f"[allen-abc] {reg}: already extracted ({part_path.name}), skipping")
                continue
            url, expected_md5, expected_size = _region_h5ad_info(manifest, reg)
            tmp_h5ad = args.abc_dir / f"tmp-WMB-10Xv3-{reg}-raw.h5ad"
            print(f"[allen-abc] Downloading {reg} ({expected_size / 1e9:.2f} GB) ...", flush=True)
            _parallel_range_download(url, tmp_h5ad, expected_size)
            if not args.skip_md5:
                actual_md5 = _md5(tmp_h5ad)
                if actual_md5 != expected_md5:
                    raise RuntimeError(
                        f"{reg} MD5 mismatch: got {actual_md5}, expected {expected_md5}"
                    )
            process_region_h5ad(reg, tmp_h5ad, meta_v3, target_gids, all_coding, args.abc_dir)
            tmp_h5ad.unlink(missing_ok=True)
        finalize(args.abc_dir, regions)
        return 0

    if args.finalize:
        finalize(args.abc_dir, regions)
        return 0

    parser.print_help()
    return 1


if __name__ == "__main__":
    sys.exit(main())
