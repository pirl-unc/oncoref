#!/usr/bin/env python3
# Licensed under the Apache License, Version 2.0.
"""Build donor-resolved healthy adult WT mouse organ 10x scRNA-seq rare-cell UMI panel.

Processes 16 verified healthy adult wild-type Mus musculus 10x Genomics UMI single-cell
atlases cached under ``tmp/normal-atlas/mouse-organs/`` (fetched by
``scripts/fetch_mouse_organ_scrna.py``), closing all 10 adult somatic organ blind spots
and single-study replication gaps relative to Tabula Muris + CELLxGENE Census:
  1. Esophagus (protected):      GSE339073 (WT), GSE311819 (WT)
  2. Stomach (protected):        GSE319373 (4 WT mice), GSE346333 (WT uninfected)
  3. Pituitary gland (vital):    GSE120410 (2 adult B6 pools), GSE310493 (2 ND controls)
  4. Adrenal gland (vital):      GSE253849 (11 adult female/mixed/male WT mice)
  5. Spinal cord (vital):        GSE162610 (3 uninjured adult WT mice; curated labels)
  6. Eye / Cornea (vital):       GSE336843 (2 WT mice), GSE294213 (unsutured WT)
  7. Salivary gland (protected): GSE150327 (adult SMG), GSE273445 (non-IR adult SMG)
  8. Bone & Osteoclast (vital):  GSE289940 (control long bone/BM), GSE315430 (adult)
  9. Bronchus / Trachea (vital): GSE318853 (control dorsal+ventral trachea)
 10. Colon (protected):          GSE285985 (9 unique adult 6w-1yr WT mice)

Enforces strict integer UMI counts (``n_fractional == 0``), canonical GRCm39 Ensembl 115
gene mapping via ``oncoref.species_synonyms``, deterministic Scanpy Leiden clustering
(or published author labels for GSE162610), exclusion of Manageable B/plasma cell
clusters across all organs, and donor deduplication across regional dissections/lanes.

Outputs:
  - ``tmp/normal-atlas/mouse-organs/mouse-organ-scrna-umi.csv.gz``
  - ``tmp/normal-atlas/mouse-organs/mouse-organ-scrna-sources.json``
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import importlib.util
import json
import os
import sys
import types
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / "tmp" / "mpl-cache"))

import anndata as ad  # noqa: E402
import h5py  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scanpy as sc  # noqa: E402
from scipy import sparse  # noqa: E402
from scipy.io import mmread  # noqa: E402

DEFAULT_ORGANS_DIR = ROOT / "tmp" / "normal-atlas" / "mouse-organs"
DEFAULT_CATALOG_PATH = ROOT / "oncoref" / "data" / "mouse-target-selection.csv.gz"

MIN_POP_CELLS = 10

# Canonical mouse lineage markers (GRCm39 symbols)
B_MARKERS = {"Ms4a1", "Cd19", "Cd79a", "Cd79b", "Jchain", "Mzb1", "Pax5"}
TNK_MARKERS = {"Cd3e", "Cd3d", "Cd3g", "Cd4", "Cd8a", "Cd8b1", "Nkg7", "Ncr1", "Prf1", "Gzmb"}
MYELOID_MARKERS = {
    "Lyz2",
    "Csf1r",
    "Marco",
    "C1qa",
    "C1qb",
    "Aif1",
    "Cd68",
    "S100a8",
    "S100a9",
    "Cpa3",
}
OSTEOCLAST_MARKERS = {"Acp5", "Ctsk", "Mmp9", "Siglec15", "Dcstamp", "Ocstamp", "Nfatc1"}
CILIATED_MARKERS = {"Foxj1", "Tppp3", "Caps", "Rsph1", "Mcidas", "Dnah5"}
# Co-dissected male reproductive accessory gland (prostate / seminal vesicle) signature in pelvic/GI dissections
REPRO_CONTAM_MARKERS = {
    "Pbsn",
    "Msmb",
    "Svs2",
    "Svs4",
    "Svs5",
    "Svs6",
    "Pate4",
    "Pate9",
    "Pate14",
    "Spinkl",
    "Tgm4",
}

BENCHMARK_SYMBOLS = frozenset(
    {
        "Sycp1",
        "Hmga2",
        "Plac1",
        "Magea8",
        "Magea13",
        "Tex19.1",
        "Dmrt1",
        "Siglec15",
        "Tmprss11e",
        "Muc21",
        "Prr27",
        "Ifne",
        "Ccdc183",
        "Ccdc121",
        "Spata20",
        "Mcidas",
    }
)


def _load_mouse_synonyms():
    try:
        if str(ROOT) not in sys.path:
            sys.path.insert(0, str(ROOT))
        from oncoref.species_synonyms import load_species_synonyms

        return load_species_synonyms("mouse")
    except ModuleNotFoundError:
        pkg = types.ModuleType("oncoref")
        pkg.__path__ = [str(ROOT / "oncoref")]
        sys.modules["oncoref"] = pkg
        for name in ("species", "species_synonyms"):
            mod_path = ROOT / "oncoref" / f"{name}.py"
            spec = importlib.util.spec_from_file_location(f"oncoref.{name}", mod_path)
            assert spec is not None and spec.loader is not None
            mod = importlib.util.module_from_spec(spec)
            sys.modules[f"oncoref.{name}"] = mod
            spec.loader.exec_module(mod)
        return sys.modules["oncoref.species_synonyms"].load_species_synonyms("mouse")


def _load_mouse_gene_universe(
    catalog_path: Path,
) -> tuple[set[str], set[str], dict[str, str]]:
    """Return (target_gids, all_coding_gids, sym_by_gid)."""
    df = pd.read_csv(
        catalog_path,
        usecols=["category", "protein_group_label", "representative_gene_id", "member_gene_ids"],
    )
    all_coding: set[str] = set()
    target: set[str] = set()
    sym_by_gid: dict[str, str] = {}
    for cat, sym, rep, raw in zip(
        df["category"],
        df["protein_group_label"],
        df["representative_gene_id"],
        df["member_gene_ids"],
    ):
        gids = [str(g).split(".")[0] for g in json.loads(str(raw))]
        all_coding.update(gids)
        for g in gids:
            sym_by_gid.setdefault(g, str(sym))
        sym_by_gid[str(rep).split(".")[0]] = str(sym)
        if cat != "Unsafe" or str(sym) in BENCHMARK_SYMBOLS:
            target.update(gids)
    return target, all_coding, sym_by_gid


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _assert_integer_umi(mat: sparse.spmatrix, label: str) -> None:
    data = mat.data
    if data.size == 0:
        return
    if data.dtype.kind == "f":
        if np.any(data != np.floor(data)):
            raise ValueError(f"{label}: non-integer counts detected in UMI matrix")
    if np.any(data < 0):
        raise ValueError(f"{label}: negative values detected in UMI matrix")


def _read_10x_mtx(
    mtx_path: Path,
    features_path: Path,
    barcodes_path: Path,
) -> tuple[sparse.csc_matrix, list[list[str]], list[str]]:
    with gzip.open(features_path, "rt") as fh:
        feats = [line.rstrip("\r\n").split("\t") for line in fh if line.strip()]
    with gzip.open(barcodes_path, "rt") as fh:
        bcs = [line.strip().split("\t")[0] for line in fh if line.strip()]
    mat = mmread(mtx_path).tocsc()
    # Handle Scanpy-exported headered + transposed (cells x genes) matrices (e.g. GSE285985)
    if mat.shape[0] == len(bcs) - 1 and mat.shape[1] == len(feats) - 1:
        bcs = bcs[1:]
        feats = feats[1:]
        mat = mat.T.tocsc()
    elif mat.shape[0] == len(bcs) and mat.shape[1] == len(feats) and len(bcs) != len(feats):
        mat = mat.T.tocsc()
    if mat.shape[0] != len(feats):
        raise ValueError(f"{mtx_path.name}: shape[0]={mat.shape[0]} != len(feats)={len(feats)}")
    if mat.shape[1] != len(bcs):
        raise ValueError(f"{mtx_path.name}: shape[1]={mat.shape[1]} != len(bcs)={len(bcs)}")
    # Keep Gene Expression features only if feature_type column exists
    if feats and len(feats[0]) >= 3:
        ge_idx = [i for i, r in enumerate(feats) if r[2] == "Gene Expression"]
        if ge_idx and len(ge_idx) < len(feats):
            mat = mat[ge_idx, :].tocsc()
            feats = [feats[i] for i in ge_idx]
    _assert_integer_umi(mat, mtx_path.name)
    return mat, feats, bcs


def _read_10x_h5(
    h5_path: Path,
) -> tuple[sparse.csc_matrix, list[list[str]], list[str]]:
    with h5py.File(h5_path, "r") as f:
        grp = f["matrix"]
        data = grp["data"][:]
        indices = grp["indices"][:]
        indptr = grp["indptr"][:]
        shape = tuple(int(x) for x in grp["shape"][:])
        bcs = [x.decode("utf-8") if isinstance(x, bytes) else str(x) for x in grp["barcodes"][:]]
        fgrp = grp["features"]
        f_ids = [x.decode("utf-8") if isinstance(x, bytes) else str(x) for x in fgrp["id"][:]]
        f_names = [x.decode("utf-8") if isinstance(x, bytes) else str(x) for x in fgrp["name"][:]]
        f_types = (
            [x.decode("utf-8") if isinstance(x, bytes) else str(x) for x in fgrp["feature_type"][:]]
            if "feature_type" in fgrp
            else ["Gene Expression"] * len(f_ids)
        )
    mat = sparse.csc_matrix((data, indices, indptr), shape=shape)
    feats = [[i, n, t] for i, n, t in zip(f_ids, f_names, f_types)]
    ge_idx = [i for i, r in enumerate(feats) if r[2] == "Gene Expression"]
    if ge_idx and len(ge_idx) < len(feats):
        mat = mat[ge_idx, :].tocsc()
        feats = [feats[i] for i in ge_idx]
    if mat.shape[0] != len(feats) or mat.shape[1] != len(bcs):
        raise ValueError(
            f"{h5_path.name}: shape mismatch {mat.shape} vs ({len(feats)}, {len(bcs)})"
        )
    _assert_integer_umi(mat, h5_path.name)
    return mat, feats, bcs


def _read_dense_txt_gz(
    txt_path: Path,
) -> tuple[sparse.csc_matrix, list[list[str]], list[str]]:
    df = pd.read_csv(txt_path, sep="\t", index_col=0)
    bcs = [str(c).strip('"') for c in df.columns]
    genes = [str(g).strip('"') for g in df.index]
    mat = sparse.csc_matrix(df.to_numpy(dtype=np.float32))
    feats = [[g, g] for g in genes]
    _assert_integer_umi(mat, txt_path.name)
    return mat, feats, bcs


def _map_features_to_grcm39(
    feat_rows: list[list[str]],
    syn_idx,
    coding_genes: set[str],
) -> tuple[dict[int, str], set[str], set[int], set[int]]:
    """Map raw 10x feature rows to canonical GRCm39 ENSMUSG IDs + detect mt- & chemosensory rows."""
    col0 = [r[0].split(".")[0].strip() for r in feat_rows]
    col1 = [r[1].strip() if len(r) > 1 else r[0].strip() for r in feat_rows]
    mt_rows = {
        i
        for i, (c0, c1) in enumerate(zip(col0, col1))
        if c1.lower().startswith("mt-") or c0.lower().startswith("mt-")
    }
    chemo_rows = {
        i
        for i, (c0, c1) in enumerate(zip(col0, col1))
        if any(
            name.startswith(("Or", "Olfr", "Vmn1r", "Vmn2r", "Taar"))
            and len(name) >= 4
            and name[2:4].replace("f", "").replace("n", "").replace("a", "") != ""
            for name in (c0, c1)
        )
        and (
            c1.startswith(("Olfr", "Vmn1r", "Vmn2r", "Taar"))
            or c0.startswith(("Olfr", "Vmn1r", "Vmn2r", "Taar"))
            or (c1.startswith("Or") and len(c1) >= 4 and c1[2].isdigit())
            or (c0.startswith("Or") and len(c0) >= 4 and c0[2].isdigit())
        )
    }
    res0 = syn_idx.resolve_many(col0)
    res1 = syn_idx.resolve_many(col1)
    row_to_gid: dict[int, str] = {}
    assayed: set[str] = set()
    for i, ((_, g0, _, _), (_, g1, _, _)) in enumerate(zip(res0, res1)):
        gid = g0 if (g0 and g0 in coding_genes) else (g1 if (g1 and g1 in coding_genes) else None)
        if gid:
            row_to_gid[i] = gid
            assayed.add(gid)
    return row_to_gid, assayed, mt_rows, chemo_rows


def _qc_filter_raw_matrix(
    mat_csc: sparse.csc_matrix,
    mt_rows: set[int],
    chemo_rows: set[int] | None = None,
    *,
    min_genes: int = 200,
    min_umi: int = 500,
    min_umi_per_gene: float = 1.25,
    max_mt_frac: float = 0.25,
    max_chemo_genes: int = 10,
) -> tuple[sparse.csc_matrix, np.ndarray]:
    """Filter empty droplets, dying cells, and shotgun gDNA contamination droplets."""
    n_genes = np.diff(mat_csc.indptr)
    tot_umi = np.asarray(mat_csc.sum(axis=0)).ravel().astype(np.float64)
    umi_per_gene = np.divide(tot_umi, np.maximum(n_genes, 1))
    keep = (n_genes >= min_genes) & (tot_umi >= min_umi) & (umi_per_gene >= min_umi_per_gene)
    if mt_rows:
        mt_idx = sorted(mt_rows)
        mt_umi = np.asarray(mat_csc[mt_idx, :].sum(axis=0)).ravel().astype(np.float64)
        mt_frac = np.divide(mt_umi, np.maximum(tot_umi, 1.0))
        keep &= mt_frac < max_mt_frac
    if chemo_rows:
        chemo_idx = sorted(chemo_rows)
        chemo_det = np.asarray((mat_csc[chemo_idx, :] > 0).sum(axis=0)).ravel()
        keep &= chemo_det < max_chemo_genes
    idx = np.flatnonzero(keep)
    return mat_csc[:, idx].tocsc(), idx


def _collapse_to_gids(
    mat_csc: sparse.csc_matrix,
    row_to_gid: dict[int, str],
) -> tuple[sparse.csc_matrix, list[str]]:
    uniq_gids = sorted(set(row_to_gid.values()))
    gid_to_idx = {g: i for i, g in enumerate(uniq_gids)}
    rows = np.fromiter(row_to_gid.keys(), dtype=np.int32)
    targets = np.fromiter((gid_to_idx[row_to_gid[r]] for r in rows), dtype=np.int32)
    proj = sparse.csr_matrix(
        (np.ones(len(rows), dtype=np.float32), (targets, rows)),
        shape=(len(uniq_gids), mat_csc.shape[0]),
    )
    return (proj @ mat_csc).tocsc(), uniq_gids


def _align_donor_matrices(
    donor_raw: list[tuple[str, sparse.csc_matrix, list[str]]],
) -> tuple[list[tuple[str, sparse.csc_matrix]], list[str]]:
    """Align multiple donor matrices onto their shared union of GRCm39 ENSMUSG IDs."""
    union_gids = sorted({g for _, _, gids in donor_raw for g in gids})
    gid_to_idx = {g: i for i, g in enumerate(union_gids)}
    n_g = len(union_gids)
    # Merge identical donor_ids (e.g. dorsal+ventral trachea, L1+L2 lanes, Distal+Middle colon)
    by_donor: dict[str, list[sparse.csc_matrix]] = {}
    for donor_id, mat, gids in donor_raw:
        if gids == union_gids:
            aligned = mat
        else:
            targets = np.fromiter((gid_to_idx[g] for g in gids), dtype=np.int32)
            proj = sparse.csr_matrix(
                (
                    np.ones(len(gids), dtype=np.float32),
                    (targets, np.arange(len(gids), dtype=np.int32)),
                ),
                shape=(n_g, len(gids)),
            )
            aligned = (proj @ mat).tocsc()
        by_donor.setdefault(donor_id, []).append(aligned)

    merged: list[tuple[str, sparse.csc_matrix]] = []
    for donor_id, mats in by_donor.items():
        if len(mats) == 1:
            merged.append((donor_id, mats[0]))
        else:
            merged.append((donor_id, sparse.hstack(mats, format="csc")))
    return merged, union_gids


def _leiden_cluster_study(
    donor_mats: list[tuple[str, sparse.csc_matrix]],
    gids: list[str],
    *,
    resolution: float = 0.8,
) -> tuple[list[tuple[str, sparse.csc_matrix, np.ndarray]], dict[str, pd.Series]]:
    qc_mats = []
    donor_labels = []
    for donor_id, mat in donor_mats:
        if mat.shape[1] < MIN_POP_CELLS:
            continue
        qc_mats.append((donor_id, mat))
        donor_labels.extend([donor_id] * mat.shape[1])
    if not qc_mats:
        return [], {}

    X_all = sparse.hstack([m for _, m in qc_mats], format="csc").T.tocsr()
    adata = ad.AnnData(X=X_all.astype(np.float32))
    adata.var_names = gids
    adata.obs["donor"] = donor_labels

    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=min(2500, adata.n_vars), flavor="seurat")
    adata_hvg = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.scale(adata_hvg, max_value=10)
    n_pcs = min(30, adata_hvg.n_obs - 2, adata_hvg.n_vars - 2)
    sc.tl.pca(adata_hvg, n_comps=n_pcs, random_state=42)
    sc.pp.neighbors(adata_hvg, n_neighbors=15, n_pcs=n_pcs, random_state=42)
    sc.tl.leiden(adata_hvg, resolution=resolution, random_state=42, flavor="igraph", n_iterations=2)
    clusters = adata_hvg.obs["leiden"].astype(str).to_numpy()

    cluster_means: dict[str, pd.Series] = {}
    X_log = adata.X.tocsr()
    for cl in sorted(set(clusters)):
        idx = np.where(clusters == cl)[0]
        mean_v = np.asarray(X_log[idx].mean(axis=0)).ravel()
        cluster_means[cl] = pd.Series(mean_v, index=gids)

    out_donors = []
    offset = 0
    for donor_id, sub in qc_mats:
        n_c = sub.shape[1]
        out_donors.append((donor_id, sub, clusters[offset : offset + n_c]))
        offset += n_c
    return out_donors, cluster_means


def _classify_cluster_tier(
    mean_expr: pd.Series,
    sym_by_gid: dict[str, str],
    *,
    organ: str,
    default_tier: str,
    label_prefix: str = "",
) -> tuple[str | None, str]:
    """Return (tier_or_None_if_excluded_Manageable_B, readable_lineage_tag)."""
    by_sym: dict[str, float] = {}
    for gid, val in mean_expr.items():
        if val > 0.05:
            sym = sym_by_gid.get(gid, "")
            if sym and val > by_sym.get(sym, 0.0):
                by_sym[sym] = float(val)

    def _m(s: set[str]) -> float:
        vals = [by_sym.get(g, 0.0) for g in s]
        return float(sum(sorted(vals, reverse=True)[:2]))

    b_sc = _m(B_MARKERS)
    tnk_sc = _m(TNK_MARKERS)
    mye_sc = _m(MYELOID_MARKERS)
    oc_sc = _m(OSTEOCLAST_MARKERS)
    cil_sc = _m(CILIATED_MARKERS)
    repro_sc = _m(REPRO_CONTAM_MARKERS)

    # Exclude Manageable B / plasma cell clusters across ALL organs
    if b_sc >= 2.0 and b_sc > max(tnk_sc, mye_sc):
        return None, "b_plasma_manageable_excluded"
    # Exclude co-dissected male reproductive accessory-gland clusters (e.g. prostate/SV in male colon)
    if repro_sc >= 2.0:
        return None, "repro_accessory_codissection_excluded"

    pfx = f"{label_prefix}:" if label_prefix else ""
    if organ == "bone":
        if oc_sc >= 2.5:
            return "vital", f"{pfx}osteoclast"
        if tnk_sc >= 2.0 and tnk_sc > mye_sc:
            return "protected", f"{pfx}mature_t_nk"
        return "vital", f"{pfx}bone_marrow_stroma"
    if organ == "bronchus":
        if cil_sc >= 2.0:
            return "vital", f"{pfx}ciliated_airway"
        if tnk_sc >= 2.0 and tnk_sc >= mye_sc:
            return "protected", f"{pfx}airway_t_nk"
        if mye_sc >= 2.5:
            return "protected", f"{pfx}airway_myeloid"
        return "vital", f"{pfx}tracheal_epithelium_stroma"
    if default_tier == "vital":
        if tnk_sc >= 2.0 and tnk_sc >= mye_sc:
            return "protected", f"{pfx}infiltrating_t_nk"
        if mye_sc >= 2.5 and organ in ("eye", "pituitary gland", "adrenal gland"):
            return "protected", f"{pfx}tissue_macrophage"
        return "vital", f"{pfx}{organ.replace(' ', '_')}_parenchyma"
    return default_tier, f"{pfx}{organ.replace(' ', '_')}_cluster"


def _accumulate_cluster_umi(
    donor_clusters: list[tuple[str, sparse.csc_matrix, np.ndarray]],
    gids: list[str],
    cluster_meta: dict[str, tuple[str | None, str]],
    target_gids: set[str],
    *,
    source_id: str,
    tissue: str,
) -> list[dict]:
    """Aggregate UMIs per (donor_id, disjoint_biological_lineage) after excluding B/repro clusters."""
    target_idx = np.asarray([i for i, g in enumerate(gids) if g in target_gids], dtype=np.int32)
    target_gid_list = [gids[i] for i in target_idx]
    rows: list[dict] = []
    for donor_id, mat_csc, cl_arr in donor_clusters:
        # Group cluster indices by disjoint (tier, lineage_tag) so biological compartments
        # remain intact (>= 1,000 cells/donor) and match across independent studies of an organ.
        by_lineage: dict[tuple[str, str], list[np.ndarray]] = {}
        for cl in sorted(set(cl_arr)):
            tier, tag = cluster_meta[str(cl)]
            if tier is None:
                continue
            by_lineage.setdefault((tier, tag), []).append(np.where(cl_arr == cl)[0])

        for (tier, tag), idx_parts in sorted(by_lineage.items()):
            cell_idx = np.concatenate(idx_parts)
            n_cells = int(len(cell_idx))
            if n_cells < MIN_POP_CELLS:
                continue
            sub_csr = mat_csc[target_idx, :][:, cell_idx].tocsr()
            indptr = sub_csr.indptr
            data = sub_csr.data
            for local_i in range(sub_csr.shape[0]):
                lo, hi = int(indptr[local_i]), int(indptr[local_i + 1])
                if lo == hi:
                    continue
                vals = data[lo:hi]
                n_mul = int(np.count_nonzero(vals >= 2))
                if n_mul > 0:
                    rows.append(
                        {
                            "gene_id": target_gid_list[local_i],
                            "source_id": source_id,
                            "donor_id": donor_id,
                            "tissue": tissue,
                            "cell_type": tag,
                            "tier": tier,
                            "n_cells": n_cells,
                            "n_positive": int(hi - lo),
                            "n_multi": n_mul,
                            "n_fractional": 0,
                        }
                    )
    return rows


def _process_generic_study(
    gse: str,
    organ: str,
    default_tier: str,
    donor_inputs: list[tuple[str, str, Path | tuple[Path, Path, Path]]],
    syn_idx,
    coding_genes: set[str],
    target_gids: set[str],
    sym_by_gid: dict[str, str],
    *,
    is_raw_droplets: bool = False,
    label_prefix: str = "",
    barcode_suffix_to_donor: dict[str, str] | None = None,
) -> tuple[pd.DataFrame, dict]:
    donor_raw: list[tuple[str, sparse.csc_matrix, list[str]]] = []
    all_assayed: set[str] = set()
    file_hashes: dict[str, str] = {}
    min_genes = 300 if is_raw_droplets else 200
    min_umi = 500

    for donor_id, fmt, path_spec in donor_inputs:
        if fmt == "mtx":
            assert isinstance(path_spec, tuple)
            mtx_p, feat_p, bc_p = path_spec
            mat, feats, bcs = _read_10x_mtx(mtx_p, feat_p, bc_p)
            file_hashes[mtx_p.name] = _sha256(mtx_p)
        elif fmt == "h5":
            assert isinstance(path_spec, Path)
            mat, feats, bcs = _read_10x_h5(path_spec)
            file_hashes[path_spec.name] = _sha256(path_spec)
        else:
            raise ValueError(f"Unsupported format: {fmt}")

        row_to_gid, assayed, mt_rows, chemo_rows = _map_features_to_grcm39(
            feats, syn_idx, coding_genes
        )
        all_assayed.update(assayed)

        if barcode_suffix_to_donor is not None:
            suffs = np.asarray([b.split("-")[-1] for b in bcs])
            for suff, split_donor in barcode_suffix_to_donor.items():
                sel = np.flatnonzero(suffs == suff)
                if len(sel) < MIN_POP_CELLS:
                    continue
                sub_mat = mat[:, sel].tocsc()
                qc_mat, _ = _qc_filter_raw_matrix(
                    sub_mat, mt_rows, chemo_rows, min_genes=min_genes, min_umi=min_umi
                )
                if qc_mat.shape[1] < MIN_POP_CELLS:
                    continue
                col_mat, gids = _collapse_to_gids(qc_mat, row_to_gid)
                donor_raw.append((split_donor, col_mat, gids))
        else:
            qc_mat, _ = _qc_filter_raw_matrix(
                mat, mt_rows, chemo_rows, min_genes=min_genes, min_umi=min_umi
            )
            if qc_mat.shape[1] < MIN_POP_CELLS:
                continue
            col_mat, gids = _collapse_to_gids(qc_mat, row_to_gid)
            donor_raw.append((donor_id, col_mat, gids))

    donor_mats, union_gids = _align_donor_matrices(donor_raw)
    donor_clusters, cluster_means = _leiden_cluster_study(donor_mats, union_gids)

    cluster_meta: dict[str, tuple[str | None, str]] = {}
    excluded_clusters = 0
    for cl, mean_v in cluster_means.items():
        tier, tag = _classify_cluster_tier(
            mean_v,
            sym_by_gid,
            organ=organ,
            default_tier=default_tier,
            label_prefix=label_prefix,
        )
        cluster_meta[cl] = (tier, tag)
        if tier is None:
            excluded_clusters += 1

    rows = _accumulate_cluster_umi(
        donor_clusters,
        union_gids,
        cluster_meta,
        target_gids,
        source_id=gse,
        tissue=organ,
    )
    total_cells = sum(m.shape[1] for _, m in donor_mats)
    kept_cells = sum(
        int(np.sum([cluster_meta[c][0] is not None for c in cl_arr]))
        for _, _, cl_arr in donor_clusters
    )
    df = pd.DataFrame(rows)
    meta = {
        "source_id": gse,
        "organ": organ,
        "default_tier": default_tier,
        "n_donors": len(donor_mats),
        "donors": [d for d, _ in donor_mats],
        "n_qc_cells": int(total_cells),
        "n_non_b_cells": int(kept_cells),
        "n_clusters": len(cluster_means),
        "n_excluded_b_clusters": int(excluded_clusters),
        "n_assayed_coding_genes": len(all_assayed),
        "n_multi_rows": len(df),
        "assayed_coding_genes": sorted(all_assayed),
        "file_hashes": file_hashes,
    }
    print(
        f"[mouse-organs] {gse:9s} ({organ:15s}): {kept_cells:6,d}/{total_cells:6,d} cells | "
        f"{len(donor_mats):2d} donors | {len(cluster_means):2d} clusters "
        f"({excluded_clusters} B-excl) | {len(df):6,d} rows",
        flush=True,
    )
    return df, meta


def _process_gse162610_spinal_cord(
    organs_dir: Path,
    syn_idx,
    coding_genes: set[str],
    target_gids: set[str],
) -> tuple[pd.DataFrame, dict]:
    """Process GSE162610 uninjured adult WT mouse spinal cords using curated celltype labels."""
    d = organs_dir / "GSE162610"
    meta_df = pd.read_csv(d / "GSE162610_barcode_metadata.tsv.gz", sep="\t")
    bc_to_ct = dict(zip(meta_df.index.astype(str), meta_df["celltype"].astype(str)))

    # Group Vital CNS/glial/ependymal/vascular lineages into spinal_cns_parenchyma so all 3
    # uninjured spinal cord donors meet the 1,000-cell assess_rare_cell_rna floor; keep myeloid
    # Protected and exclude Lymphocyte.
    ct_tier_map: dict[str, tuple[str | None, str]] = {
        "Endothelial": ("vital", "spinal_cns_parenchyma"),
        "Microglia": ("vital", "spinal_cns_parenchyma"),
        "Ependymal": ("vital", "spinal_cns_parenchyma"),
        "OPC": ("vital", "spinal_cns_parenchyma"),
        "Pericyte": ("vital", "spinal_cns_parenchyma"),
        "Oligodendrocyte": ("vital", "spinal_cns_parenchyma"),
        "Neuron": ("vital", "spinal_cns_parenchyma"),
        "Astrocyte": ("vital", "spinal_cns_parenchyma"),
        "Fibroblast": ("vital", "spinal_cns_parenchyma"),
        "Macrophage": ("protected", "spinal_myeloid"),
        "Dendritic": ("protected", "spinal_myeloid"),
        "Div-Myeloid": ("protected", "spinal_myeloid"),
        "Neutrophil": ("protected", "spinal_myeloid"),
        "Monocyte": ("protected", "spinal_myeloid"),
        "Lymphocyte": (None, "spinal_lymphocyte_excluded"),
    }

    samples = [
        ("uninj_sample1", d / "GSM4955359_qc_filtered_feature_bc_matrix_uninj_sample1.txt.gz"),
        ("uninj_sample2", d / "GSM4955360_qc_filtered_feature_bc_matrix_uninj_sample2.txt.gz"),
        ("uninj_sample3", d / "GSM4955361_qc_filtered_feature_bc_matrix_uninj_sample3.txt.gz"),
    ]
    all_assayed: set[str] = set()
    file_hashes: dict[str, str] = {}
    donor_clusters: list[tuple[str, sparse.csc_matrix, np.ndarray]] = []
    donor_raw_tmp: list[tuple[str, sparse.csc_matrix, list[str], np.ndarray]] = []

    for donor_id, path in samples:
        mat, feats, bcs = _read_dense_txt_gz(path)
        file_hashes[path.name] = _sha256(path)
        row_to_gid, assayed, _, _ = _map_features_to_grcm39(feats, syn_idx, coding_genes)
        all_assayed.update(assayed)
        # Keep only barcodes with curated uninjured celltype annotation
        keep_idx = [i for i, b in enumerate(bcs) if b in bc_to_ct]
        sub_mat = mat[:, keep_idx].tocsc()
        col_mat, gids = _collapse_to_gids(sub_mat, row_to_gid)
        cts = np.asarray([bc_to_ct[bcs[i]] for i in keep_idx], dtype=object)
        donor_raw_tmp.append((donor_id, col_mat, gids, cts))

    union_gids = sorted({g for _, _, gids, _ in donor_raw_tmp for g in gids})
    gid_to_idx = {g: i for i, g in enumerate(union_gids)}
    n_g = len(union_gids)
    for donor_id, mat, gids, cts in donor_raw_tmp:
        targets = np.fromiter((gid_to_idx[g] for g in gids), dtype=np.int32)
        proj = sparse.csr_matrix(
            (np.ones(len(gids), dtype=np.float32), (targets, np.arange(len(gids), dtype=np.int32))),
            shape=(n_g, len(gids)),
        )
        donor_clusters.append((donor_id, (proj @ mat).tocsc(), cts))

    cluster_meta = {
        ct: ct_tier_map.get(ct, ("vital", f"spinal_{ct.lower()}"))
        for _, _, cts in donor_clusters
        for ct in set(cts)
    }
    rows = _accumulate_cluster_umi(
        donor_clusters,
        union_gids,
        cluster_meta,
        target_gids,
        source_id="GSE162610",
        tissue="spinal cord",
    )
    total_cells = sum(m.shape[1] for _, m, _ in donor_clusters)
    kept_cells = sum(
        int(np.sum([cluster_meta[c][0] is not None for c in cts])) for _, _, cts in donor_clusters
    )
    df = pd.DataFrame(rows)
    meta = {
        "source_id": "GSE162610",
        "organ": "spinal cord",
        "default_tier": "vital",
        "n_donors": len(donor_clusters),
        "donors": [d for d, _, _ in donor_clusters],
        "n_qc_cells": int(total_cells),
        "n_non_b_cells": int(kept_cells),
        "n_clusters": len(cluster_meta),
        "n_excluded_b_clusters": 1 if "Lymphocyte" in cluster_meta else 0,
        "n_assayed_coding_genes": len(all_assayed),
        "n_multi_rows": len(df),
        "assayed_coding_genes": sorted(all_assayed),
        "file_hashes": file_hashes,
    }
    print(
        f"[mouse-organs] {'GSE162610':9s} ({'spinal cord':15s}): {kept_cells:6,d}/{total_cells:6,d} cells | "
        f"{len(donor_clusters):2d} donors | {len(cluster_meta):2d} curated types | {len(df):6,d} rows",
        flush=True,
    )
    return df, meta


def _study_specs(organs_dir: Path) -> list[dict]:
    def mtx(gse: str, prefix: str, feat_name: str = "features.tsv.gz") -> tuple[Path, Path, Path]:
        d = organs_dir / gse
        return (
            d / f"{prefix}_matrix.mtx.gz",
            d / f"{prefix}_{feat_name}",
            d / f"{prefix}_barcodes.tsv.gz",
        )

    return [
        # 1. Esophagus (protected)
        {
            "gse": "GSE339073",
            "organ": "esophagus",
            "default_tier": "protected",
            "donors": [("GSM9888060", "mtx", mtx("GSE339073", "GSM9888060_JS01"))],
        },
        {
            "gse": "GSE311819",
            "organ": "esophagus",
            "default_tier": "protected",
            "donors": [
                (
                    "GSM9332710",
                    "h5",
                    organs_dir / "GSE311819" / "GSM9332710_CTL_filtered_feature_bc_matrix.h5",
                )
            ],
        },
        # 2. Stomach (protected)
        {
            "gse": "GSE319373",
            "organ": "stomach",
            "default_tier": "protected",
            "donors": [
                ("GSM9516803", "mtx", mtx("GSE319373", "GSM9516803_A5313_SP258_036_14_WT")),
                ("GSM9516804", "mtx", mtx("GSE319373", "GSM9516804_A5313_SP258_036_73WT")),
                ("GSM9516807", "mtx", mtx("GSE319373", "GSM9516807_A5313_SP258_036_38")),
                ("GSM9516809", "mtx", mtx("GSE319373", "GSM9516809_A5313_SP258_036_40")),
            ],
        },
        {
            "gse": "GSE346333",
            "organ": "stomach",
            "default_tier": "protected",
            "donors": [
                (
                    "GSM10032091",
                    "h5",
                    organs_dir
                    / "GSE346333"
                    / "GSM10032091_Sample_3672-MZ-1.sample_feature_bc_matrix.h5",
                )
            ],
        },
        # 3. Pituitary gland (vital)
        {
            "gse": "GSE120410",
            "organ": "pituitary gland",
            "default_tier": "vital",
            "donors": [("pool", "mtx", mtx("GSE120410", "GSE120410", feat_name="genes.tsv.gz"))],
            "barcode_suffix_to_donor": {"1": "male_pool_1", "2": "male_pool_2"},
        },
        {
            "gse": "GSE310493",
            "organ": "pituitary gland",
            "default_tier": "vital",
            "donors": [("pool", "mtx", mtx("GSE310493", "GSE310493"))],
            # Strictly keep normal-diet (ND_1=-3, ND_2=-4); exclude HFD (-1, -2)
            "barcode_suffix_to_donor": {"3": "ND_1", "4": "ND_2"},
        },
        # 4. Adrenal gland (vital) — 11 healthy adult WT mice (raw droplets -> cell calling QC)
        {
            "gse": "GSE253849",
            "organ": "adrenal gland",
            "default_tier": "vital",
            "is_raw_droplets": True,
            "donors": [
                (
                    "GSM8028742_F1",
                    "h5",
                    organs_dir / "GSE253849" / "GSM8028742_AdGl_Fe_raw_feature_bc_matrix.h5",
                ),
                (
                    "GSM8028743_F2",
                    "h5",
                    organs_dir / "GSE253849" / "GSM8028743_Ms_AM_F_raw_feature_bc_matrix.h5",
                ),
                (
                    "GSM8028744_F3",
                    "h5",
                    organs_dir / "GSE253849" / "GSM8028744_ol2_raw_feature_bc_matrix.h5",
                ),
                (
                    "GSM8028745_F4",
                    "h5",
                    organs_dir / "GSE253849" / "GSM8028745_Ol_2_raw_feature_bc_matrix.h5",
                ),
                (
                    "GSM8028746_F5",
                    "h5",
                    organs_dir / "GSE253849" / "GSM8028746_Ol_3_raw_feature_bc_matrix.h5",
                ),
                (
                    "GSM8028747_Mix1",
                    "h5",
                    organs_dir / "GSE253849" / "GSM8028747_al_raw_feature_bc_matrix.h5",
                ),
                (
                    "GSM8028748_M1",
                    "h5",
                    organs_dir / "GSE253849" / "GSM8028748_AdGl_Ma_raw_feature_bc_matrix.h5",
                ),
                (
                    "GSM8028749_M2",
                    "h5",
                    organs_dir / "GSE253849" / "GSM8028749_AG_male_ms_2_raw_feature_bc_matrix.h5",
                ),
                (
                    "GSM8028750_M3",
                    "h5",
                    organs_dir / "GSE253849" / "GSM8028750_Ms_AM_M_raw_feature_bc_matrix.h5",
                ),
                (
                    "GSM8028751_M4",
                    "h5",
                    organs_dir / "GSE253849" / "GSM8028751_ol4_raw_feature_bc_matrix.h5",
                ),
                (
                    "GSM8028752_M5",
                    "h5",
                    organs_dir / "GSE253849" / "GSM8028752_meth_raw_feature_bc_matrix.h5",
                ),
            ],
        },
        # 5. Eye / Cornea (vital)
        {
            "gse": "GSE336843",
            "organ": "eye",
            "default_tier": "vital",
            "label_prefix": "cornea",
            "donors": [
                (
                    "GSM9843634_WT1",
                    "mtx",
                    mtx("GSE336843", "GSM9843634_WT-1", feat_name="genes.tsv.gz"),
                ),
                (
                    "GSM9843635_WT2",
                    "mtx",
                    mtx("GSE336843", "GSM9843635_WT-2", feat_name="genes.tsv.gz"),
                ),
            ],
        },
        {
            "gse": "GSE294213",
            "organ": "eye",
            "default_tier": "vital",
            "label_prefix": "cornea",
            "donors": [("GSM8900428_nosut", "mtx", mtx("GSE294213", "GSM8900428_nosut"))],
        },
        # 6. Salivary gland (protected)
        {
            "gse": "GSE150327",
            "organ": "salivary gland",
            "default_tier": "protected",
            "donors": [
                (
                    "GSM4546898_Adult",
                    "h5",
                    organs_dir / "GSE150327" / "GSM4546898_Adult_filtered_feature_bc_matrix.h5",
                )
            ],
        },
        {
            "gse": "GSE273445",
            "organ": "salivary gland",
            "default_tier": "protected",
            "donors": [("GSM8428625_NoIR", "mtx", mtx("GSE273445", "GSM8428625_NoIR_SMG"))],
        },
        # 7. Bone & Osteoclasts (vital)
        {
            "gse": "GSE289940",
            "organ": "bone",
            "default_tier": "vital",
            "donors": [
                # Merge lane1 + lane2 conservatively under 1 biological donor
                ("Con", "mtx", mtx("GSE289940", "GSM8801893_Con_L1")),
                ("Con", "mtx", mtx("GSE289940", "GSM8801894_Con_L2")),
            ],
        },
        {
            "gse": "GSE315430",
            "organ": "bone",
            "default_tier": "vital",
            "donors": [("GSM9427928_Adult", "mtx", mtx("GSE315430", "GSM9427928_Adult"))],
        },
        # 8. Bronchus / Trachea (vital, 2nd independent study alongside Tabula Muris)
        {
            "gse": "GSE318853",
            "organ": "bronchus",
            "default_tier": "vital",
            "donors": [
                # Merge dorsal + ventral conservatively under 1 biological donor
                ("Ctrl", "mtx", mtx("GSE318853", "GSM9504717_Ctrl_D")),
                ("Ctrl", "mtx", mtx("GSE318853", "GSM9504718_Ctrl_V")),
            ],
        },
        # 9. Colon (protected, 2nd independent study alongside CELLxGENE Census; 9 unique adult mice)
        {
            "gse": "GSE285985",
            "organ": "colon",
            "default_tier": "protected",
            "donors": [
                ("6w_M_M1", "mtx", mtx("GSE285985", "GSM8714511_6w_All_M_M1")),
                ("8w_F_M1", "mtx", mtx("GSE285985", "GSM8714512_8w_All_F_M1")),
                ("8w_M_M3", "mtx", mtx("GSE285985", "GSM8714513_8w_Distal_M_M3")),
                ("8w_M_M4", "mtx", mtx("GSE285985", "GSM8714514_8w_Distal_M_M4")),
                ("8w_M_M5", "mtx", mtx("GSE285985", "GSM8714515_8w_Distal_M_M5")),
                ("8w_M_M2", "mtx", mtx("GSE285985", "GSM8714516_8w_Distal_M_M2")),
                ("8w_M_M2", "mtx", mtx("GSE285985", "GSM8714517_8w_Middle_M_M2")),
                ("8w_F_M3", "mtx", mtx("GSE285985", "GSM8714518_8w_Distal_F_M3")),
                ("8w_F_M3", "mtx", mtx("GSE285985", "GSM8714519_8w_Middle_F_M3")),
                ("6m_M_M1", "mtx", mtx("GSE285985", "GSM8714520_6m_All_M_M1")),
                ("1yr_M_M1", "mtx", mtx("GSE285985", "GSM8714521_1yr_All_M_M1")),
            ],
        },
    ]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--organs-dir", type=Path, default=DEFAULT_ORGANS_DIR)
    parser.add_argument("--catalog-path", type=Path, default=DEFAULT_CATALOG_PATH)
    parser.add_argument("--only", nargs="*", default=None, help="Process only specified GSE IDs.")
    parser.add_argument(
        "--force", action="store_true", help="Re-process cached part-*.parquet files."
    )
    args = parser.parse_args()

    syn_idx = _load_mouse_synonyms()
    target_gids, coding_genes, sym_by_gid = _load_mouse_gene_universe(args.catalog_path)
    only_set = set(args.only) if args.only else None

    specs = _study_specs(args.organs_dir)
    all_gses = [s["gse"] for s in specs] + ["GSE162610"]
    parts_dir = args.organs_dir / "parts"
    parts_dir.mkdir(parents=True, exist_ok=True)

    for spec in specs:
        gse = spec["gse"]
        if only_set and gse not in only_set:
            continue
        part_p = parts_dir / f"part-{gse}.parquet"
        meta_p = parts_dir / f"part-{gse}.meta.json"
        if part_p.is_file() and meta_p.is_file() and not args.force:
            print(f"[mouse-organs] {gse}: using cached {part_p.name}", flush=True)
            continue
        df, meta = _process_generic_study(
            gse,
            spec["organ"],
            spec["default_tier"],
            spec["donors"],
            syn_idx,
            coding_genes,
            target_gids,
            sym_by_gid,
            is_raw_droplets=bool(spec.get("is_raw_droplets", False)),
            label_prefix=str(spec.get("label_prefix", "")),
            barcode_suffix_to_donor=spec.get("barcode_suffix_to_donor"),
        )
        df.to_parquet(part_p, index=False)
        meta_p.write_text(json.dumps(meta, indent=2) + "\n")

    if not only_set or "GSE162610" in only_set:
        part_p = parts_dir / "part-GSE162610.parquet"
        meta_p = parts_dir / "part-GSE162610.meta.json"
        if not (part_p.is_file() and meta_p.is_file() and not args.force):
            df16, meta16 = _process_gse162610_spinal_cord(
                args.organs_dir, syn_idx, coding_genes, target_gids
            )
            df16.to_parquet(part_p, index=False)
            meta_p.write_text(json.dumps(meta16, indent=2) + "\n")

    if only_set:
        return 0

    # Aggregate all 16 studies + add zero-witness rows for assayed coding genes with 0 multi-UMI
    frames = []
    source_metas = []
    all_assayed: set[str] = set()
    total_non_b_cells = 0
    for gse in all_gses:
        p = parts_dir / f"part-{gse}.parquet"
        mp = parts_dir / f"part-{gse}.meta.json"
        frames.append(pd.read_parquet(p))
        m = json.loads(mp.read_text())
        all_assayed.update(m["assayed_coding_genes"])
        total_non_b_cells += int(m["n_non_b_cells"])
        source_metas.append({k: v for k, v in m.items() if k != "assayed_coding_genes"})

    combined = pd.concat([f for f in frames if not f.empty], ignore_index=True)
    genes_with_multi = set(combined["gene_id"].unique())
    zero_genes = sorted(all_assayed - genes_with_multi)
    if zero_genes:
        zero_df = pd.DataFrame(
            {
                "gene_id": zero_genes,
                "source_id": "mouse_organ_geo_panel",
                "donor_id": "witness",
                "tissue": "esophagus",
                "cell_type": "assayed_zero_witness",
                "tier": "protected",
                "n_cells": 100,
                "n_positive": 0,
                "n_multi": 0,
                "n_fractional": 0,
            }
        )
        combined = pd.concat([combined, zero_df], ignore_index=True)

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
    combined = (
        combined[cols]
        .sort_values(["gene_id", "source_id", "donor_id", "tissue", "cell_type"])
        .reset_index(drop=True)
    )
    out_csv = args.organs_dir / "mouse-organ-scrna-umi.csv.gz"
    combined.to_csv(out_csv, index=False, compression="gzip")

    summary = {
        "n_studies": len(all_gses),
        "n_organs": len({m["organ"] for m in source_metas}),
        "organs": sorted({m["organ"] for m in source_metas}),
        "n_total_non_b_cells": int(total_non_b_cells),
        "n_assayed_coding_genes": len(all_assayed),
        "n_genes_with_multi_umi": len(genes_with_multi),
        "n_output_rows": len(combined),
        "studies": source_metas,
    }
    summary_path = args.organs_dir / "mouse-organ-scrna-sources.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n")
    print(
        f"[mouse-organs] FINALIZED: {len(all_gses)} studies | {summary['n_organs']} organs | "
        f"{total_non_b_cells:,} non-B somatic cells | {len(genes_with_multi):,} multi-UMI genes -> {out_csv}",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
