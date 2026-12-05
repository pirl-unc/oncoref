#!/usr/bin/env python3
"""Build donor-resolved healthy adult canine 10x scRNA-seq rare-cell UMI panel.

Processes five independent healthy adult domestic dog (Canis lupus familiaris)
10x Genomics UMI single-cell atlases cached under ``tmp/normal-atlas/dog-sc/``:
  1. E-MTAB-14296 — Healthy Canine Lung (4 adult dogs; Vital epithelial/endothelial/
     stromal + Protected immune/ciliated/goblet; excludes Manageable B/plasma)
  2. GSE254005    — Healthy Canine Duodenum / Small Intestine (3 healthy controls h_1..h_3;
     excludes CIE disease dogs & Manageable B/plasma; Vital epithelium/stroma + Protected immune)
  3. GSE291209    — Healthy Canine Bone Marrow + CD34+ HSPCs (3 adult dogs; donor-deduplicated;
     Vital HSPCs/myeloid/erythroid/megakaryocyte progenitors + Protected T/NK; excludes Manageable B/plasma)
  4. GSE301630    — Healthy Canine PBMC #2 (6 adult dogs, CanFam4 mapped via species_synonyms;
     Protected T/NK/monocytes/neutrophils + Vital platelets; excludes Manageable B cells)
  5. GSE218355    — Healthy Adult Beagle TCRab+ T Cells (4 adult Beagles; Protected T-cell subsets)

Outputs ``tmp/normal-atlas/dog-sc/dog-expanded-scrna-umi.csv.gz`` and
``tmp/normal-atlas/dog-sc/dog-expanded-scrna-sources.json`` ready for direct
concatenation into ``scripts/build_dog_target_catalog.py`` -> ``assess_rare_cell_rna``.
"""

from __future__ import annotations

import gzip
import hashlib
import importlib.util
import json
import os
import sys
import tarfile
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / "tmp/mpl-cache"))

import anndata as ad  # noqa: E402
import h5py  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scanpy as sc  # noqa: E402
from scipy import sparse  # noqa: E402
from scipy.io import mmread  # noqa: E402


def _load_dog_synonyms():
    try:
        if str(ROOT) not in sys.path:
            sys.path.insert(0, str(ROOT))
        from oncoref.species_synonyms import load_species_synonyms

        return load_species_synonyms("dog")
    except ModuleNotFoundError:
        # Lightweight scanpy venv without full oncoref runtime dependencies (e.g. datacache)
        import types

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
        return sys.modules["oncoref.species_synonyms"].load_species_synonyms("dog")


DOG_SC_DIR = ROOT / "tmp/normal-atlas/dog-sc"

# Canonical CanFam3.1 lineage markers (Ensembl 98 ENSCAFG IDs + symbols fallback).
# Note: CD79A (ENSCAFG00000004980) is intentionally omitted from B_MARKERS because in
# Ensembl 98 CanFam3.1 its gene model captures adjacent ribosomal RPS19 reads ubiquitously.
B_MARKERS = {"MS4A1", "CD19", "CD79B", "JCHAIN", "MZB1", "PAX5"}
TNK_MARKERS = {
    "CD3E",
    "CD3D",
    "CD3G",
    "CD4",
    "CD8A",
    "CD8B",
    "NKG7",
    "NCR1",
    "PRF1",
    "GZMB",
    "GNLY",
}
# Canonical myeloid/macrophage markers (LYZ and FABP4 are intentionally omitted because LYZ is
# highly expressed in lung AT2/serous epithelium and FABP4 in lung capillary endothelium).
MYELOID_MARKERS = {
    "CSF1R",
    "MARCO",
    "C1QA",
    "C1QB",
    "AIF1",
    "CD68",
    "S100A8",
    "S100A12",
    "TYROBP",
    "CPA3",
}
LEUKOCYTE_CD45_MARKERS = {"PTPRC"}
CILIATED_GOBLET_MARKERS = {"FOXJ1", "TPPP3", "CAPS", "RSPH1", "MUC5AC", "MUC5B"}
PLT_MARKERS = {"PPBP", "ITGA2B", "PF4", "GP9"}
HSPC_ERYTHROID_MARKERS = {"CD34", "KIT", "GATA2", "AVP", "HLF", "HBB", "ALAS2", "GATA1", "KLF1"}


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _map_features_to_canfam31(
    feat_rows: list[list[str]],
    syn_idx,
    coding_genes: set[str],
) -> tuple[dict[int, str], set[str]]:
    """Map raw 10x feature rows (col0 ID, col1 symbol) to canonical CanFam3.1 ENSCAFG IDs."""
    col0 = [r[0].split(".")[0].strip() for r in feat_rows]
    col1 = [r[1].strip() if len(r) > 1 else r[0].strip() for r in feat_rows]
    res0 = syn_idx.resolve_many(col0)
    res1 = syn_idx.resolve_many(col1)
    row_to_gid: dict[int, str] = {}
    assayed: set[str] = set()
    for i, ((_, g0, _, _), (_, g1, _, _)) in enumerate(zip(res0, res1)):
        gid = g0 if (g0 and g0 in coding_genes) else (g1 if (g1 and g1 in coding_genes) else None)
        if gid:
            row_to_gid[i] = gid
            assayed.add(gid)
    return row_to_gid, assayed


def _collapse_matrix_to_gids(
    mat_csc: sparse.csc_matrix,
    row_to_gid: dict[int, str],
) -> tuple[sparse.csc_matrix, list[str]]:
    """Collapse feature rows mapped to the same canonical ENSCAFG by summing UMIs."""
    uniq_gids = sorted(set(row_to_gid.values()))
    gid_to_idx = {g: i for i, g in enumerate(uniq_gids)}
    rows = np.fromiter(row_to_gid.keys(), dtype=np.int32)
    targets = np.fromiter((gid_to_idx[row_to_gid[r]] for r in rows), dtype=np.int32)
    proj = sparse.csr_matrix(
        (np.ones(len(rows), dtype=np.float32), (targets, rows)),
        shape=(len(uniq_gids), mat_csc.shape[0]),
    )
    collapsed = (proj @ mat_csc).tocsc()
    return collapsed, uniq_gids


def _leiden_cluster_study(
    donor_mats: list[tuple[str, sparse.csc_matrix]],
    gids: list[str],
    *,
    resolution: float = 0.8,
) -> tuple[list[tuple[str, sparse.csc_matrix, np.ndarray]], dict[str, pd.Series]]:
    """Run deterministic Scanpy Leiden clustering across all QC-passing cells in one study."""
    qc_mats = []
    donor_labels = []
    for donor_id, mat in donor_mats:
        n_genes = np.diff(mat.indptr)
        tot_umi = np.asarray(mat.sum(axis=0)).ravel().astype(np.float64)
        umi_per_gene = np.divide(tot_umi, np.maximum(n_genes, 1))
        keep = (n_genes >= 200) & (tot_umi >= 500) & (umi_per_gene >= 1.25)
        if keep.sum() < 10:
            continue
        sub = mat[:, keep].tocsc()
        qc_mats.append((donor_id, sub))
        donor_labels.extend([donor_id] * sub.shape[1])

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

    # Compute cluster-mean log-normalized expression for marker-based tier assignment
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
    default_tier: str,
    organ: str,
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
    cd45_sc = _m(LEUKOCYTE_CD45_MARKERS)
    cil_sc = _m(CILIATED_GOBLET_MARKERS)

    # Exclude Manageable mature B/plasma clusters across all organs (consistent with human & GSE225599)
    if b_sc >= 2.0 and b_sc > max(tnk_sc, mye_sc):
        return None, "b_plasma_manageable_excluded"
    if organ == "lung":
        if cil_sc >= 2.0:
            return "protected", "ciliated_goblet"
        if tnk_sc >= 1.5 and tnk_sc >= mye_sc:
            return "protected", "t_nk_lymphocyte"
        if mye_sc >= 2.0 and cd45_sc >= 0.25:
            return "protected", "macrophage_myeloid"
        return "vital", "parenchymal_stromal"
    if organ == "small intestine":
        if tnk_sc >= 1.5 and tnk_sc >= mye_sc:
            return "protected", "intraepithelial_t_nk"
        if mye_sc >= 2.0:
            return "protected", "lamina_propria_myeloid"
        return "vital", "duodenal_epithelium_stroma"
    if organ == "bone marrow":
        hspc_sc = _m(HSPC_ERYTHROID_MARKERS)
        if tnk_sc >= 2.0 and tnk_sc > mye_sc:
            return "protected", "mature_t_nk"
        if hspc_sc >= 1.5 and hspc_sc >= mye_sc * 0.5:
            return "vital", "marrow_hspc_erythroid"
        return "vital", "marrow_myeloid_stroma"
    if organ == "blood":
        return default_tier, "T/NK lymphocyte"
    if organ == "eye":
        if tnk_sc >= 2.0 and tnk_sc >= mye_sc:
            return "protected", "retina_infiltrating_t_nk"
        return "vital", "retina_neuro_glia"
    if organ == "spinal cord":
        if tnk_sc >= 2.0 and tnk_sc >= mye_sc:
            return "protected", "spinal_infiltrating_t_nk"
        if mye_sc >= 2.5:
            return "protected", "spinal_myeloid"
        return "vital", "spinal_cns_parenchyma"
    return default_tier, "somatic_cluster"


def _read_10x_h5(h5_path: Path) -> tuple[sparse.csc_matrix, list[list[str]]]:
    with h5py.File(h5_path, "r") as f:
        grp = f["matrix"]
        data = grp["data"][:]
        indices = grp["indices"][:]
        indptr = grp["indptr"][:]
        shape = tuple(int(x) for x in grp["shape"][:])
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
    if mat.data.dtype.kind == "f" and np.any(mat.data != np.floor(mat.data)):
        raise ValueError(f"{h5_path.name}: fractional counts detected")
    return mat, feats


def _align_donor_matrices(
    donor_raw: list[tuple[str, sparse.csc_matrix, list[str]]],
    *,
    intersect: bool = False,
) -> tuple[list[tuple[str, sparse.csc_matrix]], list[str]]:
    if intersect and donor_raw:
        target_gids = sorted(set.intersection(*(set(gids) for _, _, gids in donor_raw)))
    else:
        target_gids = sorted({g for _, _, gids in donor_raw for g in gids})
    gid_to_idx = {g: i for i, g in enumerate(target_gids)}
    n_g = len(target_gids)
    aligned: list[tuple[str, sparse.csc_matrix]] = []
    for donor_id, mat, gids in donor_raw:
        if gids == target_gids:
            aligned.append((donor_id, mat))
        else:
            keep = [(i, gid_to_idx[g]) for i, g in enumerate(gids) if g in gid_to_idx]
            src_idx = np.fromiter((s for s, _ in keep), dtype=np.int32)
            dst_idx = np.fromiter((d for _, d in keep), dtype=np.int32)
            proj = sparse.csr_matrix(
                (
                    np.ones(len(keep), dtype=np.float32),
                    (dst_idx, src_idx),
                ),
                shape=(n_g, len(gids)),
            )
            aligned.append((donor_id, (proj @ mat).tocsc()))
    return aligned, target_gids


def _accumulate_cluster_umi(
    donor_clusters: list[tuple[str, sparse.csc_matrix, np.ndarray]],
    gids: list[str],
    cluster_meta: dict[str, tuple[str | None, str]],
    *,
    source_id: str,
    tissue: str,
) -> list[dict]:
    """Emit (gene_id, source_id, donor_id, tissue, cell_type, tier, n_cells, n_positive, n_multi).

    Aggregates cells per disjoint biological lineage ``tag`` (after fine Leiden clustering
    isolates and excludes Manageable B/plasma clusters) so intact donor populations clear
    OncoRef's 1,000-cell ``assess_rare_cell_rna`` floor and match across independent studies.
    """
    rows: list[dict] = []
    for donor_id, mat_csc, cl_arr in donor_clusters:
        by_lineage: dict[tuple[str, str], list[np.ndarray]] = {}
        for cl in sorted(set(cl_arr)):
            tier, tag = cluster_meta[cl]
            if tier is None:
                continue
            by_lineage.setdefault((tier, tag), []).append(np.where(cl_arr == cl)[0])

        for (tier, tag), idx_parts in sorted(by_lineage.items()):
            cell_idx = np.concatenate(idx_parts)
            n_cells = len(cell_idx)
            if n_cells < 10:
                continue
            sub_csr = mat_csc[:, cell_idx].tocsr()
            indptr = sub_csr.indptr
            data = sub_csr.data
            for g_i in range(sub_csr.shape[0]):
                lo, hi = indptr[g_i], indptr[g_i + 1]
                if lo == hi:
                    continue
                vals = data[lo:hi]
                n_mul = int(np.count_nonzero(vals >= 2))
                if n_mul > 0:
                    n_pos = int(hi - lo)
                    rows.append(
                        {
                            "gene_id": gids[g_i],
                            "source_id": source_id,
                            "donor_id": donor_id,
                            "tissue": tissue,
                            "cell_type": tag,
                            "tier": tier,
                            "n_cells": n_cells,
                            "n_positive": n_pos,
                            "n_multi": n_mul,
                        }
                    )
    return rows


def _process_pbmc_lineages(
    donor_mats: list[tuple[str, sparse.csc_matrix]],
    gids: list[str],
    sym_by_gid: dict[str, str],
    *,
    source_id: str,
) -> list[dict]:
    """Partition healthy canine PBMCs identically to GSE225599 (T/NK, mono, neut Protected; platelets Vital; exclude B)."""
    sym_to_rows: dict[str, list[int]] = defaultdict(list)
    for i, g in enumerate(gids):
        sym = sym_by_gid.get(g, "")
        if sym:
            sym_to_rows[sym].append(i)

    def _rows_for(mset: set[str]) -> list[int]:
        return [idx for s in mset for idx in sym_to_rows.get(s, ())]

    r_tnk = _rows_for(TNK_MARKERS)
    r_b = _rows_for(B_MARKERS)
    r_mono = _rows_for({"LYZ", "CSF1R", "C1QA", "AIF1"})
    r_neut = _rows_for({"S100A8", "S100A12"})
    r_plt = _rows_for(PLT_MARKERS)

    rows: list[dict] = []
    for donor_id, mat_csc in donor_mats:
        n_genes = np.diff(mat_csc.indptr)
        tot_umi = np.asarray(mat_csc.sum(axis=0)).ravel()

        def _sc(r_idxs: list[int], _m=mat_csc) -> np.ndarray:
            if not r_idxs:
                return np.zeros(_m.shape[1], dtype=np.float64)
            return np.asarray(_m[r_idxs, :].sum(axis=0)).ravel()

        s_tnk, s_b, s_mono, s_neut, s_plt = (
            _sc(r_tnk),
            _sc(r_b),
            _sc(r_mono),
            _sc(r_neut),
            _sc(r_plt),
        )
        qc_nuc = (n_genes >= 200) & (tot_umi >= 500) & ((tot_umi / np.maximum(n_genes, 1)) >= 1.25)
        is_b = qc_nuc & (s_b >= 2) & (s_b >= s_tnk) & (s_b >= s_mono)
        is_plt = (s_plt >= 3) & (n_genes >= 50) & (n_genes < 1200) & (s_tnk == 0) & (s_b == 0)
        is_neut = (
            qc_nuc & (~is_b) & (~is_plt) & (s_neut >= 2) & (s_neut > s_tnk) & (s_neut >= s_mono)
        )
        is_mono = qc_nuc & (~is_b) & (~is_plt) & (~is_neut) & (s_mono >= 2) & (s_mono > s_tnk)
        is_tnk = qc_nuc & (~is_b) & (~is_plt) & (~is_neut) & (~is_mono) & (s_tnk >= 2)

        for mask, ct, tier in (
            (is_tnk, "T/NK lymphocyte", "protected"),
            (is_mono, "monocyte", "protected"),
            (is_neut, "neutrophil", "protected"),
            (is_plt, "platelet", "vital"),
        ):
            idx = np.where(mask)[0]
            n_cells = len(idx)
            if n_cells < 10:
                continue
            sub_csr = mat_csc[:, idx].tocsr()
            indptr, data = sub_csr.indptr, sub_csr.data
            for g_i in range(sub_csr.shape[0]):
                lo, hi = indptr[g_i], indptr[g_i + 1]
                if lo == hi:
                    continue
                vals = data[lo:hi]
                n_mul = int(np.count_nonzero(vals >= 2))
                if n_mul > 0:
                    rows.append(
                        {
                            "gene_id": gids[g_i],
                            "source_id": source_id,
                            "donor_id": donor_id,
                            "tissue": "blood",
                            "cell_type": ct,
                            "tier": tier,
                            "n_cells": n_cells,
                            "n_positive": int(hi - lo),
                            "n_multi": n_mul,
                        }
                    )
    return rows


def main() -> int:
    # Load canonical CanFam3.1 coding gene universe & symbol map from packaged dog catalog
    dog_cat = pd.read_csv(
        ROOT / "oncoref/data/dog-target-selection.csv.gz",
        usecols=["protein_group_label", "member_gene_ids"],
    )
    coding_genes: set[str] = set()
    sym_by_gid: dict[str, str] = {}
    for r in dog_cat.itertuples(index=False):
        lbl = str(r.protein_group_label)
        for g in json.loads(str(r.member_gene_ids)):
            coding_genes.add(g)
            sym_by_gid[g] = lbl.split("/")[0]
    syn_idx = _load_dog_synonyms()

    all_rows: list[dict] = []
    source_rows: list[dict] = []
    all_assayed: set[str] = set()

    # 1. E-MTAB-14296: Healthy Canine Lung (4 adult dogs)
    lung_dir = DOG_SC_DIR / "E-MTAB-14296"
    if (lung_dir / "sample1_matrix.mtx.gz").is_file():
        print("1/5 Processing E-MTAB-14296 healthy canine lung (4 dogs)...", flush=True)
        donor_mats = []
        gids_ref = None
        for i in range(1, 5):
            f_path = lung_dir / f"sample{i}_features.tsv.gz"
            m_path = lung_dir / f"sample{i}_matrix.mtx.gz"
            with gzip.open(f_path, "rt", encoding="utf-8") as ffh:
                feat_rows = [ln.rstrip("\n").split("\t") for ln in ffh if ln.strip()]
            r2g, ass = _map_features_to_canfam31(feat_rows, syn_idx, coding_genes)
            all_assayed |= ass
            with gzip.open(m_path, "rb") as mfh:
                mat = mmread(mfh).tocsc()
            c_mat, gids = _collapse_matrix_to_gids(mat, r2g)
            gids_ref = gids
            donor_mats.append((f"lung_dog{i}", c_mat))
            source_rows.append(
                {
                    "source_id": f"emtab14296-lung-dog{i}",
                    "pillar": "normal_cell_and_rare_umi",
                    "filename": m_path.name,
                    "unit": "UMI counts",
                    "strain": f"healthy adult dog lung biopsy #{i} (E-MTAB-14296)",
                    "bytes": m_path.stat().st_size,
                    "sha256": _sha256(m_path),
                }
            )
        assert gids_ref is not None
        d_cl, cl_means = _leiden_cluster_study(donor_mats, gids_ref, resolution=0.8)
        cl_meta = {
            cl: _classify_cluster_tier(m, sym_by_gid, default_tier="vital", organ="lung")
            for cl, m in cl_means.items()
        }
        r_lung = _accumulate_cluster_umi(
            d_cl, gids_ref, cl_meta, source_id="emtab14296_dog_lung_10x", tissue="lung"
        )
        print(
            f"    -> {len(cl_means)} clusters ({sum(1 for t, _ in cl_meta.values() if t is None)} B/plasma excluded), "
            f"{len(r_lung):,} multi-UMI rows",
            flush=True,
        )
        all_rows.extend(r_lung)

    # 2. GSE254005: Healthy Canine Duodenum (3 healthy controls h_1..h_3 ONLY; exclude CIE)
    duod_tar = DOG_SC_DIR / "GSE254005/GSE254005_RAW.tar"
    if duod_tar.is_file():
        print(
            "2/5 Processing GSE254005 healthy canine duodenum (3 healthy controls h_1..h_3)...",
            flush=True,
        )
        source_rows.append(
            {
                "source_id": "gse254005-dog-duodenum-10x",
                "pillar": "normal_cell_and_rare_umi",
                "filename": duod_tar.name,
                "unit": "UMI counts",
                "strain": "healthy adult dog duodenum controls h_1..h_3 (GSE254005; CIE excluded)",
                "bytes": duod_tar.stat().st_size,
                "sha256": _sha256(duod_tar),
            }
        )
        donor_mats = []
        gids_ref = None
        with tarfile.open(duod_tar) as tf:
            for pfx, did in (
                ("GSM8031698_h_1", "h_1"),
                ("GSM8031699_h_2", "h_2"),
                ("GSM8031700_h_3", "h_3"),
            ):
                with gzip.open(
                    tf.extractfile(f"{pfx}_features.tsv.gz"), "rt", encoding="utf-8"
                ) as ffh:
                    feat_rows = [ln.rstrip("\n").split("\t") for ln in ffh if ln.strip()]
                r2g, ass = _map_features_to_canfam31(feat_rows, syn_idx, coding_genes)
                all_assayed |= ass
                with gzip.open(tf.extractfile(f"{pfx}_matrix.mtx.gz"), "rb") as mfh:
                    mat = mmread(mfh).tocsc()
                c_mat, gids = _collapse_matrix_to_gids(mat, r2g)
                gids_ref = gids
                donor_mats.append((did, c_mat))
        assert gids_ref is not None
        d_cl, cl_means = _leiden_cluster_study(donor_mats, gids_ref, resolution=0.8)
        cl_meta = {
            cl: _classify_cluster_tier(m, sym_by_gid, default_tier="vital", organ="small intestine")
            for cl, m in cl_means.items()
        }
        r_duod = _accumulate_cluster_umi(
            d_cl,
            gids_ref,
            cl_meta,
            source_id="gse254005_dog_duodenum_10x",
            tissue="small intestine",
        )
        print(
            f"    -> {len(cl_means)} clusters ({sum(1 for t, _ in cl_meta.values() if t is None)} B/plasma excluded), "
            f"{len(r_duod):,} multi-UMI rows",
            flush=True,
        )
        all_rows.extend(r_duod)

    # 3. GSE291209: Healthy Canine Bone Marrow (3 dogs unsorted BM_1..3) + FACS-sorted CD34+ HSPCs
    # (CD34_1..2 kept as a separate cell_type population so FACS enrichment never inflates whole-BM denominators)
    bm_tar = DOG_SC_DIR / "GSE291209/GSE291209_RAW.tar"
    if bm_tar.is_file():
        print(
            "3/7 Processing GSE291209 healthy canine bone marrow + separated CD34+ HSPCs (3 dogs)...",
            flush=True,
        )
        source_rows.append(
            {
                "source_id": "gse291209-dog-marrow-10x",
                "pillar": "normal_cell_and_rare_umi",
                "filename": bm_tar.name,
                "unit": "UMI counts",
                "strain": "healthy adult dog bone marrow + separated CD34+ HSPCs (3 donors, GSE291209)",
                "bytes": bm_tar.stat().st_size,
                "sha256": _sha256(bm_tar),
            }
        )
        bm_unsorted: list[tuple[str, sparse.csc_matrix]] = []
        cd34_sorted: list[tuple[str, sparse.csc_matrix]] = []
        gids_ref = None
        with tarfile.open(bm_tar) as tf:
            for pfx, did, is_cd34 in (
                ("GSM8830796_BM_1", "bm_dog1", False),
                ("GSM8830799_CD34_1", "bm_dog1", True),
                ("GSM8830797_BM_2", "bm_dog2", False),
                ("GSM8830800_CD34_2", "bm_dog2", True),
                ("GSM8830798_BM_3", "bm_dog3", False),
            ):
                with gzip.open(
                    tf.extractfile(f"{pfx}_features.tsv.gz"), "rt", encoding="utf-8"
                ) as ffh:
                    feat_rows = [ln.rstrip("\n").split("\t") for ln in ffh if ln.strip()]
                r2g, ass = _map_features_to_canfam31(feat_rows, syn_idx, coding_genes)
                all_assayed |= ass
                with gzip.open(tf.extractfile(f"{pfx}_matrix.mtx.gz"), "rb") as mfh:
                    mat = mmread(mfh).tocsc()
                c_mat, gids = _collapse_matrix_to_gids(mat, r2g)
                gids_ref = gids
                if is_cd34:
                    cd34_sorted.append((did, c_mat))
                else:
                    bm_unsorted.append((did, c_mat))
        assert gids_ref is not None
        d_cl, cl_means = _leiden_cluster_study(bm_unsorted, gids_ref, resolution=0.8)
        cl_meta = {
            cl: _classify_cluster_tier(m, sym_by_gid, default_tier="vital", organ="bone marrow")
            for cl, m in cl_means.items()
        }
        r_bm = _accumulate_cluster_umi(
            d_cl, gids_ref, cl_meta, source_id="gse291209_dog_marrow_10x", tissue="bone marrow"
        )
        # Process FACS-sorted CD34+ HSPC fractions separately (still under donor bm_dog1/bm_dog2)
        d_cl_cd34, cl_means_cd34 = _leiden_cluster_study(cd34_sorted, gids_ref, resolution=0.6)
        cl_meta_cd34 = {}
        for cl, m in cl_means_cd34.items():
            t_c, _ = _classify_cluster_tier(
                m, sym_by_gid, default_tier="vital", organ="bone marrow"
            )
            cl_meta_cd34[cl] = (
                (None, "b_plasma_manageable_excluded")
                if t_c is None
                else ("vital", "cd34_sorted_hspc")
            )
        r_cd34 = _accumulate_cluster_umi(
            d_cl_cd34,
            gids_ref,
            cl_meta_cd34,
            source_id="gse291209_dog_marrow_10x",
            tissue="bone marrow",
        )
        print(
            f"    -> unsorted {len(cl_means)} clusters ({sum(1 for t, _ in cl_meta.values() if t is None)} B/plasma excluded), "
            f"{len(r_bm):,} rows; CD34+ sorted {len(r_cd34):,} rows",
            flush=True,
        )
        all_rows.extend(r_bm)
        all_rows.extend(r_cd34)

    # 4. GSE301630: Independent Healthy Canine PBMC #2 (6 dogs, CanFam4 -> CanFam3.1 via species_synonyms)
    pbmc2_tar = DOG_SC_DIR / "GSE301630/GSE301630_RAW.tar"
    if pbmc2_tar.is_file():
        print(
            "4/5 Processing GSE301630 independent healthy canine PBMC #2 (6 dogs, CanFam4)...",
            flush=True,
        )
        source_rows.append(
            {
                "source_id": "gse301630-dog-pbmc2-10x",
                "pillar": "normal_cell_and_rare_umi",
                "filename": pbmc2_tar.name,
                "unit": "UMI counts",
                "strain": "healthy adult small-breed dog PBMCs (6 donors, CanFam4 -> CanFam3.1, GSE301630)",
                "bytes": pbmc2_tar.stat().st_size,
                "sha256": _sha256(pbmc2_tar),
            }
        )
        donor_mats = []
        gids_ref = None
        with tarfile.open(pbmc2_tar) as tf:
            for i in range(1, 7):
                pfx = f"GSM90866{70 + i}_Healthy{i}"
                with gzip.open(
                    tf.extractfile(f"{pfx}_features.tsv.gz"), "rt", encoding="utf-8"
                ) as ffh:
                    feat_rows = [ln.rstrip("\n").split("\t") for ln in ffh if ln.strip()]
                r2g, ass = _map_features_to_canfam31(feat_rows, syn_idx, coding_genes)
                all_assayed |= ass
                with gzip.open(tf.extractfile(f"{pfx}_matrix.mtx.gz"), "rb") as mfh:
                    mat = mmread(mfh).tocsc()
                c_mat, gids = _collapse_matrix_to_gids(mat, r2g)
                gids_ref = gids
                donor_mats.append((f"Healthy{i}", c_mat))
        assert gids_ref is not None
        r_pbmc2 = _process_pbmc_lineages(
            donor_mats, gids_ref, sym_by_gid, source_id="gse301630_dog_pbmc2_10x"
        )
        print(f"    -> {len(r_pbmc2):,} multi-UMI rows", flush=True)
        all_rows.extend(r_pbmc2)

    # 5. GSE218355: Healthy Adult Beagle TCRab+ T Cells (3 verified Beagles;
    # GSM6742836_DOG1_Irma is excluded because its GEO features.tsv.gz has 27,980 rows vs 20,257 matrix rows)
    tcell_tar = DOG_SC_DIR / "GSE218355/GSE218355_RAW.tar"
    if tcell_tar.is_file():
        print(
            "5/5 Processing GSE218355 healthy Beagle TCRab+ T cells (3 verified Beagles)...",
            flush=True,
        )
        source_rows.append(
            {
                "source_id": "gse218355-dog-tcells-10x",
                "pillar": "normal_cell_and_rare_umi",
                "filename": tcell_tar.name,
                "unit": "UMI counts",
                "strain": "healthy adult Beagle circulating TCRab+ T cells (3 verified dogs DOG2..4, GSE218355)",
                "bytes": tcell_tar.stat().st_size,
                "sha256": _sha256(tcell_tar),
            }
        )
        donor_mats = []
        gids_ref = None
        with tarfile.open(tcell_tar) as tf:
            for pfx, did in (
                ("GSM6742838_DOG2_Theo", "DOG2_Theo"),
                ("GSM6742840_DOG3_Toto", "DOG3_Toto"),
                ("GSM6742842_DOG4_Zappa", "DOG4_Zappa"),
            ):
                with gzip.open(
                    tf.extractfile(f"{pfx}_features.tsv.gz"), "rt", encoding="utf-8"
                ) as ffh:
                    feat_rows = [ln.rstrip("\n").split("\t") for ln in ffh if ln.strip()]
                r2g, ass = _map_features_to_canfam31(feat_rows, syn_idx, coding_genes)
                all_assayed |= ass
                with gzip.open(tf.extractfile(f"{pfx}_matrix.mtx.gz"), "rb") as mfh:
                    mat = mmread(mfh).tocsc()
                if len(feat_rows) != mat.shape[0]:
                    raise ValueError(
                        f"{pfx}: features ({len(feat_rows)}) != matrix rows ({mat.shape[0]})"
                    )
                c_mat, gids = _collapse_matrix_to_gids(mat, r2g)
                gids_ref = gids
                donor_mats.append((did, c_mat))
        assert gids_ref is not None
        d_cl, cl_means = _leiden_cluster_study(donor_mats, gids_ref, resolution=0.6)
        cl_meta = {
            cl: _classify_cluster_tier(m, sym_by_gid, default_tier="protected", organ="blood")
            for cl, m in cl_means.items()
        }
        r_tc = _accumulate_cluster_umi(
            d_cl, gids_ref, cl_meta, source_id="gse218355_dog_tcells_10x", tissue="blood"
        )
        print(
            f"    -> {len(cl_means)} clusters ({sum(1 for t, _ in cl_meta.values() if t is None)} B/plasma excluded), "
            f"{len(r_tc):,} multi-UMI rows",
            flush=True,
        )
        all_rows.extend(r_tc)

    # 6. GSE271945: Normal Adult Canine Neuroretina (2 healthy dogs: N350, N354; Vital eye)
    # Use strict intersection of mapped CanFam3.1 coding genes across N350 (RefSeq) and N354
    # (CanFam3.1) so unmapped cross-assembly genes are never zero-filled across donors.
    ret_dir = DOG_SC_DIR / "GSE271945"
    ret_samples = [
        ("N350", "GSM8389451_N350"),
        ("N354", "GSM8389452_N354"),
    ]
    if all((ret_dir / f"{pfx}.matrix.mtx.gz").is_file() for _, pfx in ret_samples):
        print(
            "6/7 Processing GSE271945 normal adult canine neuroretina (2 dogs: N350, N354; intersected gene universe)...",
            flush=True,
        )
        donor_raw = []
        for did, pfx in ret_samples:
            mp = ret_dir / f"{pfx}.matrix.mtx.gz"
            fp = ret_dir / f"{pfx}.features.tsv.gz"
            source_rows.append(
                {
                    "source_id": f"gse271945-dog-retina-{did.lower()}",
                    "pillar": "normal_cell_and_rare_umi",
                    "filename": mp.name,
                    "unit": "UMI counts",
                    "strain": f"normal adult canine neuroretina ({did}, GSE271945)",
                    "bytes": mp.stat().st_size,
                    "sha256": _sha256(mp),
                }
            )
            with gzip.open(fp, "rt", encoding="utf-8") as ffh:
                feat_rows = [ln.rstrip("\n").split("\t") for ln in ffh if ln.strip()]
            r2g, ass = _map_features_to_canfam31(feat_rows, syn_idx, coding_genes)
            mat = mmread(mp).tocsc()
            if len(feat_rows) != mat.shape[0]:
                raise ValueError(f"{pfx}: features ({len(feat_rows)}) != matrix ({mat.shape[0]})")
            c_mat, gids = _collapse_matrix_to_gids(mat, r2g)
            donor_raw.append((did, c_mat, gids))
        d_mats, common_gids = _align_donor_matrices(donor_raw, intersect=True)
        all_assayed |= set(common_gids)
        d_cl, cl_means = _leiden_cluster_study(d_mats, common_gids, resolution=0.8)
        cl_meta = {
            cl: _classify_cluster_tier(m, sym_by_gid, default_tier="vital", organ="eye")
            for cl, m in cl_means.items()
        }
        r_ret = _accumulate_cluster_umi(
            d_cl, common_gids, cl_meta, source_id="gse271945_dog_retina_10x", tissue="eye"
        )
        print(
            f"    -> {len(common_gids):,} common genes, {len(cl_means)} clusters "
            f"({sum(1 for t, _ in cl_meta.values() if t is None)} B/plasma excluded), "
            f"{len(r_ret):,} multi-UMI rows",
            flush=True,
        )
        all_rows.extend(r_ret)

    # Note: GSE354644 (canine spinal cord GSM10199585) is intentionally excluded because it is
    # single-nucleus RNA-seq (snRNA-seq; nuclear lysis buffer, MT%=0.28%, Ribo%=0.62%, n=1),
    # which captures intronic pre-mRNA spillover incompatible with whole-cell scRNA-seq screening.

    # 7. GSE313451: Healthy Non-Leishmania Control Dog PBMCs #3 (3 healthy controls)
    pbmc3_dir = DOG_SC_DIR / "GSE313451"
    pbmc3_samples = [
        ("PUK_pool3", "GSM9368227_cf6_PUK.h5"),
        ("HC", "GSM9368228_cf6_HC.h5"),
        ("H3PBMC", "GSM9368229_cf6_H3PBMC.h5"),
    ]
    if all((pbmc3_dir / fn).is_file() for _, fn in pbmc3_samples):
        print(
            "7/7 Processing GSE313451 healthy non-Leishmania control dog PBMCs #3 (3 controls)...",
            flush=True,
        )
        donor_raw = []
        for did, fn in pbmc3_samples:
            hp = pbmc3_dir / fn
            source_rows.append(
                {
                    "source_id": f"gse313451-dog-pbmc3-{did.lower()}",
                    "pillar": "normal_cell_and_rare_umi",
                    "filename": hp.name,
                    "unit": "UMI counts",
                    "strain": f"healthy non-Leishmania control dog PBMCs ({did}, GSE313451)",
                    "bytes": hp.stat().st_size,
                    "sha256": _sha256(hp),
                }
            )
            mat, feat_rows = _read_10x_h5(hp)
            r2g, ass = _map_features_to_canfam31(feat_rows, syn_idx, coding_genes)
            all_assayed |= ass
            c_mat, gids = _collapse_matrix_to_gids(mat, r2g)
            donor_raw.append((did, c_mat, gids))
        d_mats, union_gids = _align_donor_matrices(donor_raw)
        r_pbmc3 = _process_pbmc_lineages(
            d_mats, union_gids, sym_by_gid, source_id="gse313451_dog_pbmc3_10x"
        )
        print(f"    -> {len(r_pbmc3):,} multi-UMI rows", flush=True)
        all_rows.extend(r_pbmc3)

    out_df = pd.DataFrame(all_rows)
    # Compact zero-witness rows for assayed coding genes with 0 multi-UMI detections
    seen_multi = set(out_df["gene_id"].unique()) if not out_df.empty else set()
    missing_w = sorted(all_assayed - seen_multi)
    if missing_w and not out_df.empty:
        s0 = out_df.iloc[0]
        w_df = pd.DataFrame(
            {
                "gene_id": missing_w,
                "source_id": str(s0["source_id"]),
                "donor_id": str(s0["donor_id"]),
                "tissue": str(s0["tissue"]),
                "cell_type": str(s0["cell_type"]),
                "tier": str(s0["tier"]),
                "n_cells": int(s0["n_cells"]),
                "n_positive": 0,
                "n_multi": 0,
            }
        )
        out_df = pd.concat([out_df, w_df], ignore_index=True)

    out_path = DOG_SC_DIR / "dog-expanded-scrna-umi.csv.gz"
    out_df.to_csv(out_path, index=False, compression={"method": "gzip", "mtime": 0})
    (DOG_SC_DIR / "dog-expanded-scrna-sources.json").write_text(
        json.dumps(source_rows, indent=2) + "\n"
    )
    print(
        f"DONE! Wrote {out_path} ({len(out_df):,} rows across {out_df['source_id'].nunique()} studies, "
        f"{out_df['tissue'].nunique()} organs, {len(all_assayed):,} assayed genes).",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
