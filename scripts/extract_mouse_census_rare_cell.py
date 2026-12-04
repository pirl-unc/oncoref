#!/usr/bin/env python3
"""Stream adult somatic normal mus_musculus UMI rare-cell counts from pinned CELLxGENE Census.

Reads the cached Census inventory under ``tmp/normal-atlas/mouse-census-2025-11-08/``,
selects strictly verified adult (>=6-week through 18-month / prime adult) non-reproductive,
non-thymic, unperturbed Vital & Protected UMI populations, and streams ``X["raw"]`` for all
non-Unsafe Ensembl 115 mouse coding genes in resumable chunks.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import cellxgene_census as cc
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parents[1]

ADULT_STAGES = frozenset(
    {
        "6-week-old stage",
        "7-week-old stage",
        "8-week-old stage",
        "9-week-old stage",
        "10-week-old stage",
        "11-week-old stage",
        "12-week-old stage",
        "19-week-old stage",
        "25-week-old stage",
        "2-month-old stage",
        "3-month-old stage",
        "3-6 month-old mature stage",
        "4-month-old stage",
        "6-month-old stage",
        "7-month-old stage",
        "8-month-old stage",
        "9-month-old stage",
        "10-month-old stage",
        "11-month-old stage",
        "12-month-old stage",
        "13-month-old stage",
        "15-month-old stage",
        "16-month-old stage",
        "18-month-old stage",
        "prime adult stage",
        "mature stage",
    }
)

UMI_ASSAYS = frozenset(
    {
        "10x 3' v3",
        "10x 3' v2",
        "10x 3' v1",
        "10x 5' v1",
        "10x 5' v2",
        "10x multiome",
        "Drop-seq",
        "inDrop",
        "DroNc-seq",
        "BD Rhapsody Whole Transcriptome Analysis",
        "10x 3' transcription profiling",
    }
)

# Exclude experimental perturbation / injury / KO / post-infection studies
EXCLUDED_COLLECTION_PREFIXES = (
    "ef9f0fae",  # Sciatic nerve cut, BoTX injected and MuSK knockout muscle
    "606dc65c",  # Mouse Post-Flu Time Series
    "c450e15d",  # WT-THR vs DN-THR / T3 thyroid perturbation
    "0faa1af6",  # 24-month aged WT and Rag1-KO microglia / aged oligodendrocytes
)

# Tabula Muris Senis shares 3-month donors/protocol with Tabula Muris 10x droplet
TABULA_MURIS_COLLECTION_PREFIX = "0b9d8a04"

TISSUE_MAP: dict[str, tuple[str, str]] = {
    "brain": ("brain", "vital"),
    "central nervous system": ("brain", "vital"),
    "nervous system": ("peripheral nerve", "vital"),
    "eye": ("eye", "vital"),
    "heart": ("heart", "vital"),
    "lung": ("lung", "vital"),
    "liver": ("liver", "vital"),
    "kidney": ("kidney", "vital"),
    "pancreas": ("pancreas", "vital"),
    "small intestine": ("small intestine", "vital"),
    "bone marrow": ("bone marrow", "vital"),
    "musculature": ("skeletal muscle", "vital"),
    "colon": ("colon", "protected"),
    "large intestine": ("colon", "protected"),
    "skin of body": ("skin", "protected"),
    "spleen": ("spleen", "protected"),
    "blood": ("blood", "protected"),
    "lymph node": ("lymph node", "protected"),
    "urinary bladder": ("urinary bladder", "protected"),
    "tongue": ("tongue", "protected"),
    "mucosa": ("oral mucosa", "protected"),
    "respiratory system": ("bronchus", "vital"),
}

GENERIC_CELL_TYPES = frozenset({"unknown", "cell", "animal cell", "eukaryotic cell", "native cell"})
EXCLUDED_TISSUE_RE = (
    "mesonephros|mammary|thymus|testis|ovary|uterus|placenta|embryo|prostate|fat|adipose"
)


def _source_id_for_collection(collection_id: str) -> str:
    cid = str(collection_id)
    if cid.startswith(TABULA_MURIS_COLLECTION_PREFIX):
        return "tabula_muris_consortium"
    return f"census:{cid[:8]}"


def _load_target_gene_ids(mouse_catalog_path: Path) -> set[str]:
    """Select all non-Unsafe mouse coding Ensembl gene IDs (CTA, CA, RA, Other)."""
    df = pd.read_csv(mouse_catalog_path, usecols=["category", "member_gene_ids"])
    non_unsafe = df[~df["category"].eq("Unsafe")]
    gids: set[str] = set()
    for raw in non_unsafe["member_gene_ids"]:
        for g in json.loads(str(raw)):
            gids.add(str(g).split(".")[0])
    return gids


def prepare_panel(
    inv_dir: Path, mouse_catalog_path: Path
) -> tuple[pd.DataFrame, pd.DataFrame, np.ndarray, np.ndarray]:
    """Select panel cells, donor-resolved populations (>=10 cells), and target var features."""
    ds = pd.read_csv(inv_dir / "datasets.csv")
    ds_to_col = dict(zip(ds["dataset_id"].astype(str), ds["collection_id"].astype(str)))

    obs_files = sorted(inv_dir.glob("observations-*.parquet"))
    obs_dfs = [pq.read_table(p).to_pandas() for p in obs_files]
    obs = pd.concat(obs_dfs, ignore_index=True)
    obs["collection_id"] = obs["dataset_id"].astype(str).map(ds_to_col).fillna("")

    mask = (
        obs["assay"].isin(UMI_ASSAYS)
        & obs["development_stage"].isin(ADULT_STAGES)
        & obs["tissue_general"].isin(TISSUE_MAP)
        & ~obs["collection_id"].str.startswith(EXCLUDED_COLLECTION_PREFIXES)
        & ~obs["tissue"].astype(str).str.lower().str.contains(EXCLUDED_TISSUE_RE, na=False)
        & ~obs["cell_type"].astype(str).str.lower().isin(GENERIC_CELL_TYPES)
    )
    panel = obs.loc[mask].copy()
    tg_str = panel["tissue_general"].astype(str)
    panel["organ"] = tg_str.map(lambda t: TISSUE_MAP[t][0])
    panel["tier"] = tg_str.map(lambda t: TISSUE_MAP[t][1])
    panel["source_id"] = panel["collection_id"].map(_source_id_for_collection)
    panel["donor_key"] = panel["source_id"] + ":" + panel["donor_id"].astype(str)

    pop_cols = [
        "source_id",
        "collection_id",
        "donor_key",
        "organ",
        "tier",
        "cell_type",
        "suspension_type",
    ]
    pop_counts = (
        panel.groupby(pop_cols, observed=True, sort=False).size().rename("n_cells").reset_index()
    )
    pop_counts = pop_counts[pop_counts["n_cells"] >= 10].reset_index(drop=True)
    pop_counts["population_id"] = np.arange(len(pop_counts), dtype=np.int32)

    panel = panel.merge(pop_counts[[*pop_cols, "population_id"]], on=pop_cols, how="inner")
    panel = panel.sort_values("soma_joinid").reset_index(drop=True)

    target_gids = _load_target_gene_ids(mouse_catalog_path)
    var = pq.read_table(inv_dir / "features.parquet").to_pandas()
    var["gene_id"] = var["feature_id"].astype(str).str.split(".").str[0]
    sel_var = (
        var[var["gene_id"].isin(target_gids)]
        .drop_duplicates("soma_joinid")
        .sort_values("soma_joinid")
        .reset_index(drop=True)
    )

    return (
        pop_counts,
        sel_var,
        panel["soma_joinid"].to_numpy(dtype=np.int64),
        panel["population_id"].to_numpy(dtype=np.int32),
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--inv-dir",
        type=Path,
        default=ROOT / "tmp/normal-atlas/mouse-census-2025-11-08",
    )
    parser.add_argument(
        "--mouse-catalog",
        type=Path,
        default=ROOT / "oncoref/data/mouse-target-selection.csv.gz",
    )
    parser.add_argument("--chunk", type=int, default=250_000)
    parser.add_argument("--shard", default="0/1", help="K/N shard index for parallel streaming")
    parser.add_argument("--skip-aggregate", action="store_true")
    parser.add_argument("--aggregate-only", action="store_true")
    args = parser.parse_args()
    shard_k, shard_n = map(int, args.shard.split("/"))

    inv_dir: Path = args.inv_dir
    manifest = json.loads((inv_dir / "manifest.json").read_text())
    release = manifest["census_release"]

    print(f"Preparing adult somatic mouse Census panel ({release})...", flush=True)
    pops, sel_var, obs_ids, obs_pops = prepare_panel(inv_dir, args.mouse_catalog)
    n_cells = len(obs_ids)
    n_pops = len(pops)
    n_genes = len(sel_var)
    n_chunks = -(-n_cells // args.chunk)
    print(
        f"  Panel: {n_cells:,} cells | {n_pops:,} donor×cell populations | {n_genes:,} target genes | {n_chunks} chunks",
        flush=True,
    )

    chunk_dir = inv_dir / "panel-chunks"
    chunk_dir.mkdir(parents=True, exist_ok=True)
    if not args.aggregate_only:
        pops.to_parquet(inv_dir / "panel-populations.parquet", index=False)
        sel_var[["soma_joinid", "gene_id", "feature_name"]].to_csv(
            inv_dir / "selected-genes.csv", index=False
        )

    var_ids = sel_var["soma_joinid"].to_numpy(dtype=np.int64)
    var_map = np.full(int(var_ids.max()) + 1, -1, dtype=np.int32)
    var_map[var_ids] = np.arange(n_genes, dtype=np.int32)
    gene_arr = sel_var["gene_id"].to_numpy()

    if not args.aggregate_only:
        ctx = cc.get_default_soma_context(
            {"soma.init_buffer_bytes": 512 * 1024**2, "py.init_buffer_bytes": 512 * 1024**2}
        )
        with cc.open_soma(census_version=release, context=ctx) as census:
            x = census["census_data"]["mus_musculus"].ms["RNA"].X["raw"]
            for cid in range(shard_k, n_chunks, shard_n):
                part = chunk_dir / f"part-{cid:04d}.parquet"
                if part.exists():
                    print(f"  chunk {cid + 1}/{n_chunks}: cached", flush=True)
                    continue
                lo = cid * args.chunk
                hi = min(n_cells, (cid + 1) * args.chunk)
                c_obs = obs_ids[lo:hi]
                c_pop = obs_pops[lo:hi]

                # Compact local population mapping for this chunk only
                uniq_pops, inv_pops = np.unique(c_pop, return_inverse=True)
                row_map = np.full(int(c_obs.max()) + 1, -1, dtype=np.int32)
                row_map[c_obs] = inv_pops.astype(np.int32)

                n_pos = np.zeros((len(uniq_pops), n_genes), dtype=np.int32)
                n_mul = np.zeros((len(uniq_pops), n_genes), dtype=np.int32)
                n_frac = np.zeros((len(uniq_pops), n_genes), dtype=np.int32)

                for table in x.read(coords=(c_obs, var_ids)).tables():
                    rows = row_map[table["soma_dim_0"].to_numpy()]
                    cols = var_map[table["soma_dim_1"].to_numpy()]
                    vals = table["soma_data"].to_numpy()
                    valid = (rows >= 0) & (cols >= 0) & np.isfinite(vals) & (vals > 0)
                    if not valid.all():
                        rows, cols, vals = rows[valid], cols[valid], vals[valid]
                    idx = (rows, cols)
                    np.add.at(n_pos, idx, 1)
                    np.add.at(n_mul, idx, vals >= 2)
                    np.add.at(n_frac, idx, vals != np.floor(vals))

                rr, cc_idx = np.nonzero(n_mul)
                res = pd.DataFrame(
                    {
                        "population_id": uniq_pops[rr],
                        "gene_id": gene_arr[cc_idx],
                        "n_positive": n_pos[rr, cc_idx],
                        "n_multi": n_mul[rr, cc_idx],
                        "n_fractional": n_frac[rr, cc_idx],
                    }
                )
                tmp = part.with_suffix(".partial")
                res.to_parquet(tmp, index=False)
                tmp.replace(part)
                print(
                    f"  chunk {cid + 1}/{n_chunks}: {len(c_obs):,} cells -> {len(res):,} multi-UMI rows",
                    flush=True,
                )

    if args.skip_aggregate:
        print(f"Shard {args.shard} complete.", flush=True)
        return 0

    print("Aggregating all chunks into mouse-census-rare-cell-umi.csv.gz...", flush=True)
    # Reuse frozen panel-populations.parquet if present so population_ids match streamed chunks exactly
    pops_path = inv_dir / "panel-populations.parquet"
    if args.aggregate_only and pops_path.is_file():
        pops = pd.read_parquet(pops_path)
        pops["organ"] = pops["organ"].astype(str).replace({"trachea": "bronchus"})
        pops["tier"] = pops["tier"].astype(str).str.lower()
        pops.loc[pops["organ"].eq("bronchus"), "tier"] = "vital"
    parts = [pq.read_table(p).to_pandas() for p in sorted(chunk_dir.glob("part-*.parquet"))]
    all_df = pd.concat(parts, ignore_index=True)
    agg = all_df.groupby(["population_id", "gene_id"], sort=False, as_index=False)[
        ["n_positive", "n_multi", "n_fractional"]
    ].sum()
    merged = agg.merge(pops, on="population_id", how="left")
    merged = merged.rename(columns={"donor_key": "donor_id", "organ": "tissue"})
    # Strip redundant "<source_id>:" prefix so donor_id matches Tabula Muris 10x natively
    merged["source_id"] = merged["source_id"].astype(str)
    merged["donor_id"] = [
        did[len(sid) + 1 :] if did.startswith(f"{sid}:") else did
        for sid, did in zip(merged["source_id"], merged["donor_id"].astype(str))
    ]
    out_cols = [
        "gene_id",
        "source_id",
        "collection_id",
        "donor_id",
        "tissue",
        "cell_type",
        "tier",
        "suspension_type",
        "n_cells",
        "n_positive",
        "n_multi",
        "n_fractional",
    ]
    out_df = merged[out_cols].copy()

    # Add one zero-witness row for every assayed target gene with 0 multi-UMI detections
    assayed_with_multi = set(out_df["gene_id"].unique())
    missing_witness = sorted(set(gene_arr.tolist()) - assayed_with_multi)
    if missing_witness:
        sample_p = pops.iloc[0]
        s_sid = str(sample_p["source_id"])
        s_did = str(sample_p["donor_key"])
        if s_did.startswith(f"{s_sid}:"):
            s_did = s_did[len(s_sid) + 1 :]
        w_df = pd.DataFrame(
            {
                "gene_id": missing_witness,
                "source_id": s_sid,
                "collection_id": str(sample_p["collection_id"]),
                "donor_id": s_did,
                "tissue": str(sample_p["organ"]),
                "cell_type": str(sample_p["cell_type"]),
                "tier": str(sample_p["tier"]),
                "suspension_type": str(sample_p["suspension_type"]),
                "n_cells": int(sample_p["n_cells"]),
                "n_positive": 0,
                "n_multi": 0,
                "n_fractional": 0,
            }
        )
        out_df = pd.concat([out_df, w_df], ignore_index=True)

    out_path = inv_dir / "mouse-census-rare-cell-umi.csv.gz"
    out_df.to_csv(out_path, index=False, compression={"method": "gzip", "mtime": 0})
    summary = {
        "census_release": release,
        "n_panel_cells": n_cells,
        "n_populations": n_pops,
        "n_studies": int(pops["source_id"].nunique()),
        "n_organs": int(pops["organ"].nunique()),
        "n_target_genes_screened": n_genes,
        "n_output_rows": len(out_df),
        "n_fractional_rows": int((out_df["n_fractional"] > 0).sum()),
        "output_path": str(out_path),
    }
    (inv_dir / "rare-cell-summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("DONE!", json.dumps(summary, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
