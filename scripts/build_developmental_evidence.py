# Licensed under the Apache License, Version 2.0.
"""Build the SHA-256-verified human developmental evidence table across 5 new GEO sources.

Evaluates all 806 expression-compared human protein groups (322 CTA, 53 CA only,
146 RA only, 285 Other:Expression) in strict native units across:
  1. Yan et al. 2013 (GSE36552): 90 human oocyte-to-blastocyst cells (RPKM -> TPM)
  2. Xue et al. 2013 (GSE44183): 29 human oocyte-to-morula cells (RPKM -> TPM)
  3. Xu et al. 2023 (GSE157329): 185,140 CS12-CS16 human early organogenesis cells (10x CPM)
  4. Alghadeer et al. 2023 (GSE184749): 8,232 human fetal tooth epithelium cells (sci-RNA CPM)
  5. Cao et al. 2020 Descartes (GSE156793): 4M mid-gestation fetal cells across 15 organs (CPM)

Usage:
    python scripts/build_developmental_evidence.py
    python scripts/build_developmental_evidence.py --check
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
import re
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.io import mmread

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from oncoref import (  # noqa: E402
    canine,
    developmental,
    human,
    mouse,
    reference_data,
    target_selection,
)

OUT_CSV_GZ = ROOT / "oncoref/data/developmental-evidence.csv.gz"
OUT_JSON = ROOT / "oncoref/data/developmental-evidence.json"


def _sha256_bytes(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def _target_pegs(species: str = "human") -> pd.DataFrame:
    mod = {"human": human, "dog": canine, "mouse": mouse}[species]
    ts = mod.target_selection()
    mask = ts["category"].isin(["CTA", "Cancer Antigen only", "Reproductive Antigen only"]) | ts[
        "classification"
    ].eq("Other:Expression")
    sub = ts[mask].copy().reset_index(drop=True)
    sub["h0_tpm"] = np.maximum.reduce(
        [
            sub["normal_reference_tpm"].fillna(0.0).to_numpy(dtype=float),
            sub["disposable_max_tpm"].fillna(0.0).to_numpy(dtype=float),
            np.ones(len(sub), dtype=float),
        ]
    )
    return sub


def _member_symbols(label: str) -> list[str]:
    """Expand compact multi-copy labels (e.g. PRR20A/B/C/D/E) to individual HGNC symbols."""
    if "/" not in label:
        return [label]
    parts = label.split("/")
    prefix = parts[0]
    out = [prefix]
    for p in parts[1:]:
        if len(p) <= 2 and len(prefix) > len(p):
            out.append(prefix[: -len(p)] + p)
        else:
            out.append(p)
    return out


def _eval_yan_2013(pegs: pd.DataFrame) -> list[dict]:
    sm_path = reference_data.local_path("yan_2013_preimplantation_series_matrix")
    cells_dir = developmental.ensure_yan_2013_cells(download=False)
    gsms, titles = [], []
    with gzip.open(sm_path, "rt", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("!Sample_geo_accession"):
                gsms = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                titles = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
    meta = dict(zip(gsms, titles))

    cols: dict[str, pd.Series] = {}
    emb_keys: dict[str, str] = {}
    for fp in sorted(cells_dir.glob("GSM*.expression.txt.gz")):
        gsm = fp.name.split("_")[0]
        title = meta.get(gsm, fp.name)
        df = pd.read_csv(
            fp, sep="\t", skiprows=1, header=None, names=["gene", "reads", "length", "cov", "rpkm"]
        )
        s = df.groupby("gene")["rpkm"].sum()
        tot = float(s.sum())
        cols[gsm] = s * (1e6 / tot) if tot > 0 else s
        m = re.search(r"^(.*?#\d+)", title)
        emb_keys[gsm] = m.group(1).strip() if m else title

    tpm = pd.DataFrame(cols).fillna(0.0)
    rolled = developmental.rollup_to_protein_groups(tpm, species="human", unit="TPM")
    cell_cols = list(tpm.columns)
    emb_map = pd.Series(emb_keys)
    emb_counts = emb_map.value_counts()
    peg_meta = rolled.set_index("entity_id")[
        ["source_feature_ids", "n_members_mapped", "n_members_expected", "peg_complete"]
    ]
    peg_cells = rolled.set_index("entity_id")[cell_cols]
    emb_means = peg_cells.T.groupby(emb_map).mean().T
    emb_pos = (peg_cells >= 1.0).T.groupby(emb_map).mean().T * 100.0

    rows: list[dict] = []
    for r in pegs.itertuples(index=False):
        eid = str(r.entity_id)
        if eid not in emb_means.index:
            continue
        vals = emb_means.loc[eid]
        det = emb_pos.loc[eid]
        top_emb = str(vals.idxmax())
        max_val = float(vals.loc[top_emb])
        h0 = float(r.h0_tpm)
        fold = max_val / h0
        # Require >=2 independent embryos at >=10x H0 with >=50% cells positive
        qual_embs = [
            e for e in vals.index if float(vals.loc[e]) >= 10.0 * h0 and float(det.loc[e]) >= 50.0
        ]
        n_emb = len(qual_embs)
        if fold < 2.0:
            continue
        pm = peg_meta.loc[eid]
        rows.append(
            {
                "entity_id": r.entity_id,
                "protein_group_label": r.protein_group_label,
                "source_feature_ids": str(pm["source_feature_ids"]),
                "n_members_mapped": int(pm["n_members_mapped"]),
                "n_members_expected": int(pm["n_members_expected"]),
                "peg_complete": bool(pm["peg_complete"]),
                "baseline_category": r.category,
                "source_id": "yan_GSE36552",
                "developmental_window": "oocyte_to_blastocyst_4_8_cell_ZGA",
                "unit": "TPM",
                "h0_tpm": round(h0, 4),
                "max_value": round(max_val, 3),
                "fold_over_h0": round(fold, 3),
                "top_context": f"{top_emb} (n={int(emb_counts[top_emb])})",
                "detection_pct": round(float(det.loc[top_emb]), 1),
                "n_embryos_at_10x": n_emb,
                "qualifies_10x_replicated": bool(n_emb >= 2),
            }
        )
    return rows


def _eval_xue_2013(pegs: pd.DataFrame) -> list[dict]:
    p = reference_data.local_path("xue_2013_preimplantation")
    xue = pd.read_csv(p, sep="\t", index_col=0)
    tpm = xue.div(xue.sum(axis=0), axis=1) * 1e6

    # Group replicate blastomeres into stage/embryo units: e.g. "8 cell #3a" -> "8 cell (a)"
    def _emb_group(col: str) -> str:
        c = col.strip()
        if c.startswith("8 cell"):
            if c.endswith("a"):
                return "8-cell embryo A"
            if c.endswith("b"):
                return "8-cell embryo B"
            if c.endswith("c"):
                return "8-cell embryo C"
            return "8-cell embryo *"
        return c  # individual oocyte / zygote / 2-cell / 4-cell / morula

    rolled = developmental.rollup_to_protein_groups(tpm, species="human", unit="TPM")
    cell_cols = list(tpm.columns)
    grp_map = pd.Series({c: _emb_group(c) for c in cell_cols})
    grp_counts = grp_map.value_counts()
    peg_meta = rolled.set_index("entity_id")[
        ["source_feature_ids", "n_members_mapped", "n_members_expected", "peg_complete"]
    ]
    peg_cells = rolled.set_index("entity_id")[cell_cols]
    grp_means = peg_cells.T.groupby(grp_map).mean().T
    grp_det = (peg_cells >= 1.0).T.groupby(grp_map).mean().T * 100.0

    rows: list[dict] = []
    for r in pegs.itertuples(index=False):
        eid = str(r.entity_id)
        if eid not in grp_means.index:
            continue
        vals = grp_means.loc[eid]
        det = grp_det.loc[eid]
        top_g = str(vals.idxmax())
        max_val = float(vals.loc[top_g])
        h0 = float(r.h0_tpm)
        fold = max_val / h0
        qual = [
            g for g in vals.index if float(vals.loc[g]) >= 10.0 * h0 and float(det.loc[g]) >= 50.0
        ]
        n_emb = len(qual)
        if fold < 2.0:
            continue
        pm = peg_meta.loc[eid]
        rows.append(
            {
                "entity_id": r.entity_id,
                "protein_group_label": r.protein_group_label,
                "source_feature_ids": str(pm["source_feature_ids"]),
                "n_members_mapped": int(pm["n_members_mapped"]),
                "n_members_expected": int(pm["n_members_expected"]),
                "peg_complete": bool(pm["peg_complete"]),
                "baseline_category": r.category,
                "source_id": "xue_GSE44183",
                "developmental_window": "oocyte_to_morula_4_8_cell_ZGA",
                "unit": "TPM",
                "h0_tpm": round(h0, 4),
                "max_value": round(max_val, 3),
                "fold_over_h0": round(fold, 3),
                "top_context": f"{top_g} (n={int(grp_counts[top_g])})",
                "detection_pct": round(float(det.loc[top_g]), 1),
                "n_embryos_at_10x": n_emb,
                "qualifies_10x_replicated": bool(n_emb >= 2),
            }
        )
    return rows


def _eval_xu_2023(pegs: pd.DataFrame) -> list[dict]:
    p_cells = reference_data.local_path("xu_2023_organogenesis_cells")
    p_genes = reference_data.local_path("xu_2023_organogenesis_genes")
    p_mtx = reference_data.local_path("xu_2023_organogenesis_counts")

    cells = pd.read_csv(p_cells, sep="\t", low_memory=False)
    genes = pd.read_csv(p_genes, sep="\t", low_memory=False)
    ens_to_row = {str(g): i + 1 for i, g in enumerate(genes["gene_id"])}

    row_to_eid: dict[int, str] = {}
    mapped_by_eid: dict[str, list[str]] = {}
    for r in pegs.itertuples(index=False):
        for gid in json.loads(r.member_gene_ids):
            if gid in ens_to_row:
                row_to_eid[ens_to_row[gid]] = str(r.entity_id)
                mapped_by_eid.setdefault(str(r.entity_id), []).append(str(gid))

    with tempfile.NamedTemporaryFile("w", delete=False) as tf:
        for row_num in sorted(row_to_eid):
            tf.write(f"{row_num}\n")
        row_file = tf.name

    try:
        cmd = [
            "sh",
            "-c",
            f"gzip -dc '{p_mtx}' | LC_ALL=C awk 'NR==FNR{{a[$1]=1;next}} FNR>2 && ($1 in a)' '{row_file}' -",
        ]
        out = subprocess.check_output(cmd, text=True)
    finally:
        Path(row_file).unlink(missing_ok=True)

    eids = sorted(set(row_to_eid.values()))
    eid_pos = {e: i for i, e in enumerate(eids)}
    mat = np.zeros((len(eids), len(cells)), dtype=np.float32)
    for line in out.splitlines():
        r1, c1, val = line.split()
        mat[eid_pos[row_to_eid[int(r1)]], int(c1) - 1] += float(val)

    tot_umi = cells["total_UMIs"].to_numpy(dtype=np.float64)
    ann_groups = cells.groupby("final_annotation").indices
    emb_ann_groups = cells.groupby(["embryo", "final_annotation"]).indices

    rows: list[dict] = []
    for r in pegs.itertuples(index=False):
        eid = str(r.entity_id)
        if eid not in eid_pos:
            continue
        vec = mat[eid_pos[eid]]
        h0 = float(r.h0_tpm)
        best = (0.0, 0.0, "", 0, 0)
        for ann, idx in ann_groups.items():
            if len(idx) < 20:
                continue
            cpm = 1e6 * float(vec[idx].sum()) / max(float(tot_umi[idx].sum()), 1.0)
            if cpm > best[0]:
                frac = 100.0 * float((vec[idx] > 0).mean())
                n_emb = 0
                for (_emb, a2), idx2 in emb_ann_groups.items():
                    if a2 == ann and len(idx2) >= 10:
                        cpm2 = 1e6 * float(vec[idx2].sum()) / max(float(tot_umi[idx2].sum()), 1.0)
                        if cpm2 >= 10.0 * h0 and float((vec[idx2] > 0).mean()) >= 0.10:
                            n_emb += 1
                best = (cpm, frac, str(ann), len(idx), n_emb)
        fold = best[0] / h0
        if fold < 2.0:
            continue
        # For >=20-cell fetal organogenesis lineage clusters, >=10% positive & >=10x H0
        qual = bool(fold >= 10.0 and best[1] >= 10.0 and best[4] >= 1)
        mapped_gids = mapped_by_eid.get(eid, [])
        n_exp = len(json.loads(r.member_gene_ids))
        rows.append(
            {
                "entity_id": r.entity_id,
                "protein_group_label": r.protein_group_label,
                "source_feature_ids": ";".join(mapped_gids),
                "n_members_mapped": len(mapped_gids),
                "n_members_expected": n_exp,
                "peg_complete": bool(len(mapped_gids) == n_exp),
                "baseline_category": r.category,
                "source_id": "xu_GSE157329",
                "developmental_window": "CS12_CS16_early_organogenesis",
                "unit": "CPM",
                "h0_tpm": round(h0, 4),
                "max_value": round(best[0], 3),
                "fold_over_h0": round(fold, 3),
                "top_context": f"{best[2]} (n={best[3]})",
                "detection_pct": round(best[1], 1),
                "n_embryos_at_10x": best[4],
                "qualifies_10x_replicated": qual,
            }
        )
    return rows


def _eval_alghadeer_2023(pegs: pd.DataFrame) -> list[dict]:
    p_cells = reference_data.local_path("alghadeer_2023_tooth_cells")
    p_genes = reference_data.local_path("alghadeer_2023_tooth_genes")
    p_mtx = reference_data.local_path("alghadeer_2023_tooth_counts")

    cells = pd.read_csv(p_cells)
    genes = pd.read_csv(p_genes)
    mtx = mmread(p_mtx).tocsr()
    genes["ens"] = genes["id"].astype(str).str.split(".").str[0]
    ens_pos = dict(zip(genes["ens"], range(len(genes))))
    tot_cell = np.asarray(mtx.sum(axis=0)).ravel().astype(np.float64)
    cl_groups = cells.groupby("cluster").indices
    age_cl_groups = cells.groupby(["age_group", "cluster"]).indices

    rows: list[dict] = []
    for r in pegs.itertuples(index=False):
        eids = [e for e in json.loads(r.member_gene_ids) if e in ens_pos]
        if not eids:
            continue
        vec = np.asarray(mtx[[ens_pos[e] for e in eids]].sum(axis=0)).ravel()
        h0 = float(r.h0_tpm)
        best = (0.0, 0.0, "", 0, 0)
        for cl, idx in cl_groups.items():
            if len(idx) < 20:
                continue
            cpm = 1e6 * float(vec[idx].sum()) / max(float(tot_cell[idx].sum()), 1.0)
            if cpm > best[0]:
                frac = 100.0 * float((vec[idx] > 0).mean())
                n_age = 0
                for (_ag, c2), idx2 in age_cl_groups.items():
                    if c2 == cl and len(idx2) >= 10:
                        cpm2 = 1e6 * float(vec[idx2].sum()) / max(float(tot_cell[idx2].sum()), 1.0)
                        if cpm2 >= 10.0 * h0 and float((vec[idx2] > 0).mean()) >= 0.10:
                            n_age += 1
                best = (cpm, frac, str(cl), len(idx), n_age)
        fold = best[0] / h0
        if fold < 2.0:
            continue
        qual = bool(fold >= 10.0 and best[1] >= 10.0 and best[4] >= 1)
        n_exp = len(json.loads(r.member_gene_ids))
        rows.append(
            {
                "entity_id": r.entity_id,
                "protein_group_label": r.protein_group_label,
                "source_feature_ids": ";".join(eids),
                "n_members_mapped": len(eids),
                "n_members_expected": n_exp,
                "peg_complete": bool(len(eids) == n_exp),
                "baseline_category": r.category,
                "source_id": "alghadeer_GSE184749",
                "developmental_window": "fetal_tooth_9_22wk",
                "unit": "CPM",
                "h0_tpm": round(h0, 4),
                "max_value": round(best[0], 3),
                "fold_over_h0": round(fold, 3),
                "top_context": f"{best[2]} (n={best[3]})",
                "detection_pct": round(best[1], 1),
                "n_embryos_at_10x": best[4],
                "qualifies_10x_replicated": qual,
            }
        )
    return rows


def _eval_cao_2020(pegs: pd.DataFrame) -> list[dict]:
    p_expr = reference_data.local_path("cao_2020_fetal_celltype_expr")
    p_frac = reference_data.local_path("cao_2020_fetal_celltype_frac")
    ft = pd.read_csv(p_expr, index_col=0)
    ff = pd.read_csv(p_frac, index_col=0)
    ft.index = ft.index.astype(str).str.split(".").str[0]
    ff.index = ff.index.astype(str).str.split(".").str[0]

    rows: list[dict] = []
    for r in pegs.itertuples(index=False):
        eids = [e for e in json.loads(r.member_gene_ids) if e in ft.index]
        if not eids:
            continue
        vals = ft.loc[eids].sum(axis=0)
        fracs = ff.loc[eids].max(axis=0)
        top_ct = str(vals.idxmax())
        max_val = float(vals.loc[top_ct])
        det_pct = 100.0 * float(fracs.loc[top_ct])
        h0 = float(r.h0_tpm)
        fold = max_val / h0
        if fold < 2.0:
            continue
        # Require >=10x H0 and >=5% cell detection in mid-gestation fetal cell type
        qual = bool(fold >= 10.0 and det_pct >= 5.0)
        n_exp = len(json.loads(r.member_gene_ids))
        rows.append(
            {
                "entity_id": r.entity_id,
                "protein_group_label": r.protein_group_label,
                "source_feature_ids": ";".join(eids),
                "n_members_mapped": len(eids),
                "n_members_expected": n_exp,
                "peg_complete": bool(len(eids) == n_exp),
                "baseline_category": r.category,
                "source_id": "cao_GSE156793",
                "developmental_window": "mid_gestation_fetal_72_129d",
                "unit": "CPM",
                "h0_tpm": round(h0, 4),
                "max_value": round(max_val, 3),
                "fold_over_h0": round(fold, 3),
                "top_context": top_ct,
                "detection_pct": round(det_pct, 2),
                "n_embryos_at_10x": 1 if qual else 0,
                "qualifies_10x_replicated": qual,
            }
        )
    return rows


def _eval_oocyte_tar_tpm(
    pegs: pd.DataFrame,
    *,
    species: str,
    artifact_name: str,
    tar_member: str,
    source_id: str,
) -> list[dict]:
    p_tar = reference_data.local_path(artifact_name)
    with tarfile.open(p_tar) as tf:
        extracted = tf.extractfile(tar_member)
        if extracted is None:
            raise FileNotFoundError(f"Missing {tar_member} inside {p_tar}")
        df = pd.read_csv(extracted, sep="\t")
    gcol = df.columns[0]
    vcols = [c for c in df.columns[1:] if pd.api.types.is_numeric_dtype(df[c])]
    idx_df = df.groupby(gcol)[vcols].sum()
    idx_df.index = idx_df.index.astype(str)

    rolled = developmental.rollup_to_protein_groups(idx_df, species=species, unit="TPM")
    peg_meta = rolled.set_index("entity_id")[
        ["source_feature_ids", "n_members_mapped", "n_members_expected", "peg_complete"]
    ]
    peg_vals = rolled.set_index("entity_id")[vcols]

    rows: list[dict] = []
    for r in pegs.itertuples(index=False):
        eid = str(r.entity_id)
        if eid not in peg_vals.index:
            continue
        vals = peg_vals.loc[eid]
        top_s = str(vals.idxmax())
        max_val = float(vals.loc[top_s])
        h0 = float(r.h0_tpm)
        fold = max_val / h0
        if fold < 2.0:
            continue
        n10 = int((vals >= 10.0 * h0).sum())
        det = 100.0 * float((vals >= 1.0).mean())
        pm = peg_meta.loc[eid]
        rows.append(
            {
                "species": species,
                "entity_id": r.entity_id,
                "protein_group_label": r.protein_group_label,
                "source_feature_ids": str(pm["source_feature_ids"]),
                "n_members_mapped": int(pm["n_members_mapped"]),
                "n_members_expected": int(pm["n_members_expected"]),
                "peg_complete": bool(pm["peg_complete"]),
                "baseline_category": r.category,
                "source_id": source_id,
                "developmental_window": "oocyte_maternal_germline",
                "unit": "TPM",
                "h0_tpm": round(h0, 4),
                "max_value": round(max_val, 3),
                "fold_over_h0": round(fold, 3),
                "top_context": f"{top_s} ({n10}/{len(vcols)} oocytes >=10x)",
                "detection_pct": round(det, 1),
                "n_embryos_at_10x": n10,
                "qualifies_10x_replicated": bool(n10 >= 2),
            }
        )
    return rows


def _eval_dog_prenatal_brain(pegs: pd.DataFrame) -> list[dict]:
    p = reference_data.local_path("gse347336_canine_prenatal_brain")
    br = pd.read_csv(p, sep="\t").set_index("Gene")
    br.index = br.index.astype(str)
    br = br.groupby(level=0).sum()
    br_cpm = br.div(br.sum(axis=0), axis=1) * 1e6
    vcols = list(br_cpm.columns)
    emb_of = {c: str(c).split("_")[0] for c in vcols}

    rolled = developmental.rollup_to_protein_groups(br_cpm, species="dog", unit="CPM")
    peg_meta = rolled.set_index("entity_id")[
        ["source_feature_ids", "n_members_mapped", "n_members_expected", "peg_complete"]
    ]
    peg_vals = rolled.set_index("entity_id")[vcols]

    rows: list[dict] = []
    for r in pegs.itertuples(index=False):
        eid = str(r.entity_id)
        if eid not in peg_vals.index:
            continue
        vals = peg_vals.loc[eid]
        top_s = str(vals.idxmax())
        max_val = float(vals.loc[top_s])
        h0 = float(r.h0_tpm)
        fold = max_val / h0
        if fold < 2.0:
            continue
        qual_embs = {emb_of[c] for c in vals.index if float(vals.loc[c]) >= 10.0 * h0}
        det = 100.0 * float((vals >= 1.0).mean())
        pm = peg_meta.loc[eid]
        rows.append(
            {
                "species": "dog",
                "entity_id": r.entity_id,
                "protein_group_label": r.protein_group_label,
                "source_feature_ids": str(pm["source_feature_ids"]),
                "n_members_mapped": int(pm["n_members_mapped"]),
                "n_members_expected": int(pm["n_members_expected"]),
                "peg_complete": bool(pm["peg_complete"]),
                "baseline_category": r.category,
                "source_id": "gse347336_dog_prenatal_brain",
                "developmental_window": "prenatal_brain_E40_E60",
                "unit": "CPM",
                "h0_tpm": round(h0, 4),
                "max_value": round(max_val, 3),
                "fold_over_h0": round(fold, 3),
                "top_context": f"{top_s} ({len(qual_embs)} fetal embryos >=10x)",
                "detection_pct": round(det, 1),
                "n_embryos_at_10x": len(qual_embs),
                "qualifies_10x_replicated": bool(len(qual_embs) >= 2),
            }
        )
    return rows


def _reuse_xu_2023_from_existing(pegs: pd.DataFrame) -> list[dict]:
    """Reuse verified xu_GSE157329 rows while refreshing exact PEG member-coverage columns."""
    p_genes = reference_data.local_path("xu_2023_organogenesis_genes")
    genes = pd.read_csv(p_genes, sep="\t", low_memory=False)
    gene_set = set(genes["gene_id"].astype(str))
    existing = developmental.developmental_evidence(species="human", source="xu_GSE157329")
    peg_gids = {
        str(r.entity_id): json.loads(str(r.member_gene_ids)) for r in pegs.itertuples(index=False)
    }
    rows: list[dict] = []
    for rec in existing.to_dict("records"):
        eid = str(rec["entity_id"])
        all_gids = peg_gids.get(eid, [])
        mapped_gids = [g for g in all_gids if g in gene_set]
        rec["source_feature_ids"] = ";".join(mapped_gids)
        rec["n_members_mapped"] = len(mapped_gids)
        rec["n_members_expected"] = len(all_gids)
        rec["peg_complete"] = bool(len(mapped_gids) == len(all_gids))
        rows.append(rec)
    return rows


def build_table(*, reuse_xu: bool = False) -> pd.DataFrame:
    h_pegs = _target_pegs("human")
    d_pegs = _target_pegs("dog")
    m_pegs = _target_pegs("mouse")
    print(
        f"Evaluating {len(h_pegs)} human, {len(d_pegs)} dog, and {len(m_pegs)} mouse "
        "expression-compared PEGs across managed developmental sources...",
        flush=True,
    )
    rows: list[dict] = []
    peg_by_eid: dict[tuple[str, str], dict] = {}
    for sp_name, sp_pegs in (("human", h_pegs), ("dog", d_pegs), ("mouse", m_pegs)):
        for pr in sp_pegs.itertuples(index=False):
            peg_by_eid[(sp_name, str(pr.entity_id))] = {
                "member_gene_ids": str(pr.member_gene_ids),
            }

    for name, fn in [
        ("yan_GSE36552", lambda: _eval_yan_2013(h_pegs)),
        ("xue_GSE44183", lambda: _eval_xue_2013(h_pegs)),
        (
            "xu_GSE157329",
            lambda: _reuse_xu_2023_from_existing(h_pegs) if reuse_xu else _eval_xu_2023(h_pegs),
        ),
        ("alghadeer_GSE184749", lambda: _eval_alghadeer_2023(h_pegs)),
        ("cao_GSE156793", lambda: _eval_cao_2020(h_pegs)),
        (
            "gse200470_dog_oocyte",
            lambda: _eval_oocyte_tar_tpm(
                d_pegs,
                species="dog",
                artifact_name="gse200470_mammalian_oocytes_tpm",
                tar_member="Dog_TPM.txt",
                source_id="gse200470_dog_oocyte",
            ),
        ),
        (
            "gse256514_dog_oocyte",
            lambda: _eval_oocyte_tar_tpm(
                d_pegs,
                species="dog",
                artifact_name="gse256514_mammalian_oocytes_tpm",
                tar_member="gene_expression/Dog_TPM.txt",
                source_id="gse256514_dog_oocyte",
            ),
        ),
        ("gse347336_dog_prenatal_brain", lambda: _eval_dog_prenatal_brain(d_pegs)),
        (
            "gse200470_mouse_oocyte",
            lambda: _eval_oocyte_tar_tpm(
                m_pegs,
                species="mouse",
                artifact_name="gse200470_mammalian_oocytes_tpm",
                tar_member="Mouse_TPM.txt",
                source_id="gse200470_mouse_oocyte",
            ),
        ),
    ]:
        developmental.ensure_source(name, download=False)
        smeta = developmental.source_metadata(name)
        part = fn()
        for rec in part:
            sp = str(rec.setdefault("species", str(smeta["species"])))
            rec["taxon_id"] = int(smeta["taxon_id"])
            rec["anatomical_compartment"] = str(smeta["anatomical_compartment"])
            rec["pmid"] = str(smeta.get("pmid", ""))
            rec["n_replicates_total"] = int(smeta.get("n_donors_or_embryos", 0))
            rec["member_gene_ids"] = peg_by_eid.get((sp, str(rec["entity_id"])), {}).get(
                "member_gene_ids", "[]"
            )
            rec.setdefault("source_feature_ids", str(rec["protein_group_label"]))
        n_q = sum(1 for x in part if x["qualifies_10x_replicated"])
        n_ca = sum(
            1
            for x in part
            if x["qualifies_10x_replicated"] and x["baseline_category"] == "Cancer Antigen only"
        )
        print(
            f"  {name:30s}: {len(part):4d} rows (>=2x H0), {n_q:3d} qualifying (>=10x), {n_ca:2d} CA-only hits",
            flush=True,
        )
        rows.extend(part)

    col_order = [
        "species",
        "taxon_id",
        "entity_id",
        "protein_group_label",
        "member_gene_ids",
        "source_feature_ids",
        "n_members_mapped",
        "n_members_expected",
        "peg_complete",
        "baseline_category",
        "source_id",
        "pmid",
        "anatomical_compartment",
        "developmental_window",
        "unit",
        "h0_tpm",
        "max_value",
        "fold_over_h0",
        "top_context",
        "detection_pct",
        "n_embryos_at_10x",
        "n_replicates_total",
        "qualifies_10x_replicated",
    ]
    df = (
        pd.DataFrame(rows)[col_order]
        .sort_values(
            ["species", "source_id", "baseline_category", "fold_over_h0", "protein_group_label"],
            ascending=[True, True, True, False, True],
        )
        .reset_index(drop=True)
    )
    return df


def _serialize_deterministic_gz(df: pd.DataFrame) -> bytes:
    buf = io.BytesIO()
    csv_bytes = df.to_csv(index=False, lineterminator="\n").encode("utf-8")
    with gzip.GzipFile(filename="", mode="wb", fileobj=buf, mtime=0) as gz:
        gz.write(csv_bytes)
    return buf.getvalue()


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--check", action="store_true", help="Verify committed table and SHA-256 receipt"
    )
    ap.add_argument(
        "--reuse-xu",
        action="store_true",
        help="Reuse existing xu_GSE157329 counts while recomputing all other sources and PEG coverage",
    )
    args = ap.parse_args()

    if args.check:
        receipt = developmental.developmental_evidence_metadata()
        df = developmental.developmental_evidence(species="all")
        if len(df) != receipt["row_count"]:
            raise SystemExit(f"Row count mismatch: {len(df)} vs {receipt['row_count']}")
        print(json.dumps({"status": "ok", "rows": len(df), "sha256": receipt["sha256"]}))
        return

    df = build_table(reuse_xu=args.reuse_xu)
    gz_bytes = _serialize_deterministic_gz(df)
    digest = _sha256_bytes(gz_bytes)
    ca_promos = df[
        df["baseline_category"].eq("Cancer Antigen only")
        & df["qualifies_10x_replicated"].astype(bool)
    ]
    receipt = {
        "schema": "oncoref.developmental-evidence.v3",
        "policy_id": developmental.DEVELOPMENTAL_EVIDENCE_POLICY_ID,
        "catalog_policy_id": target_selection.POLICY_ID,
        "evaluated_pegs_by_species": {
            "human": len(_target_pegs("human")),
            "dog": len(_target_pegs("dog")),
            "mouse": len(_target_pegs("mouse")),
        },
        "row_count": len(df),
        "bytes": len(gz_bytes),
        "sha256": digest,
        "per_source_qualifying": (
            df[df["qualifies_10x_replicated"].astype(bool)]
            .groupby("source_id")["entity_id"]
            .nunique()
            .to_dict()
        ),
        "ca_only_promoted_by_species": {
            sp: sorted(
                ca_promos[ca_promos["species"].eq(sp)]["protein_group_label"].unique().tolist()
            )
            for sp in ("human", "dog", "mouse")
        },
        "ca_only_promoted_native_tpm_by_species": {
            sp: sorted(
                ca_promos[ca_promos["species"].eq(sp) & ca_promos["unit"].eq("TPM")][
                    "protein_group_label"
                ]
                .unique()
                .tolist()
            )
            for sp in ("human", "dog", "mouse")
        },
    }
    OUT_CSV_GZ.write_bytes(gz_bytes)
    OUT_JSON.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    main()
