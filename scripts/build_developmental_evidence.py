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
    br_tpm = developmental.counts_to_exonic_union_tpm(br, species="dog")
    vcols = list(br_tpm.columns)
    emb_of = {c: str(c).split("_")[0] for c in vcols}

    rolled = developmental.rollup_to_protein_groups(br_tpm, species="dog", unit="TPM")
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
                "unit": "TPM",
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


def _eval_gse247382_human_placenta(pegs: pd.DataFrame) -> list[dict]:
    p = reference_data.local_path("gse247382_human_placenta_tpm")
    pl = pd.read_csv(p, index_col=0)
    pl.index = [str(x).split("_", 1)[0].split(".", 1)[0] for x in pl.index]
    pl = pl.groupby(level=0).sum()
    vcols = list(pl.columns)
    cvs_cols = [c for c in vcols if c.startswith("CVS_")]
    pl_cols = [c for c in vcols if c.startswith("PL_")]

    rolled = developmental.rollup_to_protein_groups(pl, species="human", unit="TPM")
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
        arr_cvs = vals[cvs_cols].to_numpy(dtype=float)
        arr_pl = vals[pl_cols].to_numpy(dtype=float)
        h0 = float(r.h0_tpm)
        # Replicated supported value: 2nd-highest independent pregnancy within each trimester
        supp_cvs = float(np.sort(arr_cvs)[-2]) if len(arr_cvs) >= 2 else 0.0
        supp_pl = float(np.sort(arr_pl)[-2]) if len(arr_pl) >= 2 else 0.0
        n_cvs_10x = int((arr_cvs >= 10.0 * h0).sum())
        n_pl_10x = int((arr_pl >= 10.0 * h0).sum())
        if supp_cvs >= supp_pl:
            supp_val = supp_cvs
            top_ctx = f"1st_tri_CVS ({n_cvs_10x}/{len(cvs_cols)} >=10x; 3rd_tri={n_pl_10x}/{len(pl_cols)})"
            det = 100.0 * float((arr_cvs >= 1.0).mean())
        else:
            supp_val = supp_pl
            top_ctx = (
                f"3rd_tri_PL ({n_pl_10x}/{len(pl_cols)} >=10x; 1st_tri={n_cvs_10x}/{len(cvs_cols)})"
            )
            det = 100.0 * float((arr_pl >= 1.0).mean())
        fold = supp_val / h0
        if fold < 2.0:
            continue
        # Independent subject IDs (numeric suffix) qualifying at >=10x across either trimester
        qual_subjects = {
            str(c).rsplit("_", 1)[-1] for c in vcols if float(vals.loc[c]) >= 10.0 * h0
        }
        pm = peg_meta.loc[eid]
        rows.append(
            {
                "species": "human",
                "entity_id": r.entity_id,
                "protein_group_label": r.protein_group_label,
                "source_feature_ids": str(pm["source_feature_ids"]),
                "n_members_mapped": int(pm["n_members_mapped"]),
                "n_members_expected": int(pm["n_members_expected"]),
                "peg_complete": bool(pm["peg_complete"]),
                "baseline_category": r.category,
                "source_id": "gse247382_human_placenta",
                "developmental_window": "placenta_first_and_third_trimester",
                "unit": "TPM",
                "h0_tpm": round(h0, 4),
                "max_value": round(supp_val, 3),
                "fold_over_h0": round(fold, 3),
                "top_context": top_ctx,
                "detection_pct": round(det, 1),
                "n_embryos_at_10x": len(qual_subjects),
                "qualifies_10x_replicated": bool(supp_val >= 10.0 * h0 and len(qual_subjects) >= 2),
            }
        )
    return rows


def _eval_gse89497_human_trophoblast(pegs: pd.DataFrame) -> list[dict]:
    paths = developmental.ensure_source("gse89497_human_trophoblast", download=False)
    tr = developmental._load_raw_source_matrix("gse89497_human_trophoblast", paths)

    def _group_label(col: str) -> str:
        toks = col.split("_")
        stage, ct = toks[0], toks[1]
        if ct.startswith("CTB"):
            return f"{stage}_CTB"
        if ct.startswith("STR"):
            return f"{stage}_STR"
        return f"{stage}_{ct}"

    grp_by_col = {c: _group_label(c) for c in tr.columns}
    troph_groups = sorted({g for g in grp_by_col.values() if not g.endswith("_STR")})
    grp_cols = {g: [c for c, cg in grp_by_col.items() if cg == g] for g in troph_groups}

    rolled = developmental.rollup_to_protein_groups(tr, species="human", unit="TPM")
    peg_meta = rolled.set_index("entity_id")[
        ["source_feature_ids", "n_members_mapped", "n_members_expected", "peg_complete"]
    ]
    vcols = [c for c in tr.columns if c in rolled.columns]
    peg_vals = rolled.set_index("entity_id")[vcols]

    rows: list[dict] = []
    for r in pegs.itertuples(index=False):
        eid = str(r.entity_id)
        if eid not in peg_vals.index:
            continue
        s = peg_vals.loc[eid]
        h0 = float(r.h0_tpm)
        best_mn = 0.0
        best_grp = ""
        best_det = 0.0
        best_pos = 0
        best_n = 0
        n_grps_10x = 0
        for g in troph_groups:
            cols_g = [c for c in grp_cols[g] if c in s.index]
            if not cols_g:
                continue
            arr = s[cols_g].to_numpy(dtype=float)
            n_cells = len(arr)
            pos = int((arr >= 1.0).sum())
            det = 100.0 * pos / n_cells if n_cells else 0.0
            mn = float(arr.mean()) if n_cells else 0.0
            if n_cells >= 20 and pos >= 5 and det >= 10.0 and mn >= 10.0 * h0:
                n_grps_10x += 1
            if mn > best_mn:
                best_mn = mn
                best_grp = g
                best_det = det
                best_pos = pos
                best_n = n_cells
        fold = best_mn / h0
        if fold < 2.0:
            continue
        qual = bool(best_n >= 20 and best_pos >= 5 and best_det >= 10.0 and fold >= 10.0)
        pm = peg_meta.loc[eid]
        rows.append(
            {
                "species": "human",
                "entity_id": r.entity_id,
                "protein_group_label": r.protein_group_label,
                "source_feature_ids": str(pm["source_feature_ids"]),
                "n_members_mapped": int(pm["n_members_mapped"]),
                "n_members_expected": int(pm["n_members_expected"]),
                "peg_complete": bool(pm["peg_complete"]),
                "baseline_category": r.category,
                "source_id": "gse89497_human_trophoblast",
                "developmental_window": "placenta_trophoblast_W8_W24",
                "unit": "TPM",
                "h0_tpm": round(h0, 4),
                "max_value": round(best_mn, 3),
                "fold_over_h0": round(fold, 3),
                "top_context": f"{best_grp} (n={best_n})",
                "detection_pct": round(best_det, 1),
                "n_embryos_at_10x": n_grps_10x,
                "qualifies_10x_replicated": qual,
            }
        )
    return rows


def _eval_gse152248_mouse_placenta_snrna(pegs: pd.DataFrame) -> list[dict]:
    p_mat = reference_data.local_path("gse152248_mouse_placenta_snrna_matrix")
    p_cl = reference_data.local_path("gse152248_mouse_placenta_snrna_clusters")
    cl_df = pd.read_csv(p_cl, sep="\t")
    stage_map = {"1": "E9.5", "2": "E10.5", "3": "E12.5", "4": "E14.5"}

    # Build fast candidate symbol filter (all non-Unsafe mouse coding symbols & synonyms)
    gidx = developmental.gene_index(species="mouse")
    peg_eids = set(pegs["entity_id"].astype(str))
    target_syms: set[str] = set()
    for lbl in pegs["protein_group_label"].astype(str):
        for tok in lbl.split("/"):
            target_syms.add(tok.upper())
    for sym in gidx.loc[gidx["entity_id"].isin(peg_eids), "symbol"].astype(str):
        if sym:
            target_syms.add(sym.upper())
    try:
        from oncoref.species_synonyms import load_species_synonyms

        for sym in load_species_synonyms("mouse").symbol_exact_map:
            target_syms.add(sym.upper())
    except FileNotFoundError:
        pass

    matched_rows: dict[str, np.ndarray] = {}
    with gzip.open(p_mat, "rt", encoding="utf-8") as fh:
        cols = [c.strip('"') for c in fh.readline().rstrip("\n").split("\t")]
        cl_arr = cl_df["cluster"].reindex(cols).fillna("Unknown").to_numpy()
        st_arr = np.array([stage_map.get(c.rsplit("_", 1)[-1], "?") for c in cols])
        clusters = sorted(set(cl_arr))
        stages = sorted(set(st_arr))
        cl_masks = {k: (cl_arr == k) for k in clusters}
        cl_st_masks = {
            (k, st): (cl_arr == k) & (st_arr == st)
            for k in clusters
            for st in stages
            if int(((cl_arr == k) & (st_arr == st)).sum()) >= 10
        }
        for line in fh:
            tab = line.find("\t")
            if tab <= 0:
                continue
            gname = line[:tab].strip('"')
            if gname.upper() not in target_syms:
                continue
            vals = np.fromstring(line[tab + 1 :], sep="\t", dtype=np.float64)
            matched_rows[gname] = np.expm1(vals) * 100.0

    raw_df = pd.DataFrame(
        {g: [float(arr[cl_masks[k]].mean()) for k in clusters] for g, arr in matched_rows.items()},
        index=clusters,
    ).T
    rolled = developmental.rollup_to_protein_groups(raw_df, species="mouse", unit="UMI-CPM")
    peg_meta = rolled.set_index("entity_id")[
        ["source_feature_ids", "n_members_mapped", "n_members_expected", "peg_complete"]
    ]
    peg_vals = rolled.set_index("entity_id")[clusters]

    rows: list[dict] = []
    for r in pegs.itertuples(index=False):
        eid = str(r.entity_id)
        if eid not in peg_vals.index:
            continue
        vals = peg_vals.loc[eid]
        top_cl = str(vals.idxmax())
        max_val = float(vals.loc[top_cl])
        h0 = float(r.h0_tpm)
        fold = max_val / h0
        if fold < 2.0:
            continue
        pm = peg_meta.loc[eid]
        feats = [f for f in str(pm["source_feature_ids"]).split(";") if f in matched_rows]
        comb = np.sum([matched_rows[f] for f in feats], axis=0)
        det = 100.0 * float((comb[cl_masks[top_cl]] > 0).mean())
        n_stages_10x = 0
        for st in stages:
            m = cl_st_masks.get((top_cl, st))
            if (
                m is not None
                and float(comb[m].mean()) >= 10.0 * h0
                and float((comb[m] > 0).mean()) >= 0.10
            ):
                n_stages_10x += 1
        qual = bool(fold >= 10.0 and det >= 10.0 and n_stages_10x >= 2)
        rows.append(
            {
                "species": "mouse",
                "entity_id": r.entity_id,
                "protein_group_label": r.protein_group_label,
                "source_feature_ids": str(pm["source_feature_ids"]),
                "n_members_mapped": int(pm["n_members_mapped"]),
                "n_members_expected": int(pm["n_members_expected"]),
                "peg_complete": bool(pm["peg_complete"]),
                "baseline_category": r.category,
                "source_id": "gse152248_mouse_placenta_snrna",
                "developmental_window": "placenta_trophoblast_E9.5_E14.5",
                "unit": "UMI-CPM",
                "h0_tpm": round(h0, 4),
                "max_value": round(max_val, 3),
                "fold_over_h0": round(fold, 3),
                "top_context": f"{top_cl} ({n_stages_10x}/4 stages >=10x)",
                "detection_pct": round(det, 1),
                "n_embryos_at_10x": n_stages_10x,
                "qualifies_10x_replicated": qual,
            }
        )
    return rows


def _eval_gse106487_human_spermatogenesis(pegs: pd.DataFrame) -> list[dict]:
    """Wang et al. 2018 Cell Stem Cell (GSE106487): 3,059 fertile adult human testis cells (Smart-seq2 TPM)."""
    raw_tar = reference_data.local_path("gse106487_human_spermatogenesis_raw")
    gidx = developmental.gene_index(species="human")
    eid_to_syms = gidx.groupby("entity_id")["symbol"].apply(list).to_dict()
    marker_syms = {
        s for syms in developmental.HUMAN_SPERMATOGENESIS_STAGE_MARKERS.values() for s in syms
    }
    target_syms = set(pegs["protein_group_label"].astype(str).tolist()) | marker_syms
    for eid in pegs["entity_id"].astype(str):
        target_syms.update(eid_to_syms.get(eid, []))

    dfs: list[pd.DataFrame] = []
    donor_cells: dict[str, str] = {}
    with tarfile.open(raw_tar, "r") as tf:
        for member in tf.getmembers():
            if not member.name.endswith(".txt.gz") or "Testis_N4" in member.name:
                continue
            title = re.sub(r"^GSM\d+_", "", member.name).replace("_gene_expression_TPM.txt.gz", "")
            donor_id = developmental._gse106487_donor_id(title)
            extracted = tf.extractfile(member)
            if extracted is None:
                continue
            with gzip.open(extracted, "rt", encoding="utf-8", errors="ignore") as fh:
                df = pd.read_csv(fh, sep="\t", index_col=0)
            dfs.append(df.loc[df.index.isin(target_syms)])
            for col in df.columns:
                donor_cells[str(col)] = donor_id

    mat = pd.concat(dfs, axis=1).fillna(0.0)
    marker_vals = {s: mat.loc[s].to_numpy(dtype=np.float64) for s in marker_syms if s in mat.index}
    stages = developmental._assign_zscore_marker_stages(
        marker_vals, developmental.HUMAN_SPERMATOGENESIS_STAGE_MARKERS, mat.shape[1]
    )
    donors_arr = np.array([donor_cells[str(c)] for c in mat.columns], dtype=object)
    # Exclude ubiquitous immune/endothelial populations from germline RA evaluation
    germ_stages = [
        "SSC_UndiffSPG",
        "DiffSPG",
        "Leptotene_Zygotene",
        "Pachytene_Diplotene",
        "RoundSpermatid",
        "ElongatingSpermatid",
        "Sertoli",
        "Leydig",
    ]
    rolled = developmental.rollup_to_protein_groups(mat, species="human", unit="TPM")
    peg_meta = rolled.set_index("entity_id")[
        ["source_feature_ids", "n_members_mapped", "n_members_expected", "peg_complete"]
    ]
    peg_cells = rolled.set_index("entity_id")[list(mat.columns)]

    rows: list[dict] = []
    for r in pegs.itertuples(index=False):
        eid = str(r.entity_id)
        if eid not in peg_cells.index:
            continue
        vals = peg_cells.loc[eid].to_numpy(dtype=np.float64)
        h0 = float(r.h0_tpm)
        best: tuple[float, float, float, int, str, bool] | None = None
        for st in germ_stages:
            m = stages == st
            if int(m.sum()) < 20:
                continue
            mean_v = float(vals[m].mean())
            det = float((vals[m] >= 1.0).mean()) * 100.0
            nd = sum(
                1
                for d in set(donors_arr[m])
                if d != "D_45_pool"
                and int((m & (donors_arr == d)).sum()) >= 5
                and float(vals[m & (donors_arr == d)].mean()) >= 10.0 * h0
                and float((vals[m & (donors_arr == d)] >= 1.0).mean()) >= 0.10
            )
            fold = mean_v / h0
            qual = bool(fold >= 10.0 and det >= 10.0 and nd >= 2)
            if best is None or (qual and not best[5]) or (qual == best[5] and fold > best[0]):
                best = (fold, mean_v, det, nd, st, qual)
        if best is None or best[0] < 2.0:
            continue
        fold, max_val, det, nd, top_st, qual = best
        pm = peg_meta.loc[eid]
        rows.append(
            {
                "species": "human",
                "entity_id": r.entity_id,
                "protein_group_label": r.protein_group_label,
                "source_feature_ids": str(pm["source_feature_ids"]),
                "n_members_mapped": int(pm["n_members_mapped"]),
                "n_members_expected": int(pm["n_members_expected"]),
                "peg_complete": bool(pm["peg_complete"]),
                "baseline_category": r.category,
                "source_id": "gse106487_human_spermatogenesis",
                "developmental_window": "adult_spermatogenesis_stages",
                "unit": "TPM",
                "h0_tpm": round(h0, 4),
                "max_value": round(max_val, 3),
                "fold_over_h0": round(fold, 3),
                "top_context": f"{top_st} ({nd}/9 donors >=10x)",
                "detection_pct": round(det, 1),
                "n_embryos_at_10x": nd,
                "qualifies_10x_replicated": qual,
            }
        )
    return rows


def _eval_gse86146_human_fetal_pgc(pegs: pd.DataFrame) -> list[dict]:
    """Li et al. 2017 Cell Stem Cell (GSE86146): 2,621 W4-W26 human fetal PGC/gonad cells (Smart-seq2 TPM)."""
    raw_tar = reference_data.local_path("gse86146_human_fetal_pgc_raw")
    gidx = developmental.gene_index(species="human")
    eid_to_syms = gidx.groupby("entity_id")["symbol"].apply(list).to_dict()
    marker_syms = {s for syms in developmental.HUMAN_FETAL_PGC_STAGE_MARKERS.values() for s in syms}
    target_syms = set(pegs["protein_group_label"].astype(str).tolist()) | marker_syms
    for eid in pegs["entity_id"].astype(str):
        target_syms.update(eid_to_syms.get(eid, []))

    dfs: list[pd.DataFrame] = []
    with tarfile.open(raw_tar, "r") as tf:
        for member in tf.getmembers():
            if not member.name.endswith(".txt.gz"):
                continue
            extracted = tf.extractfile(member)
            if extracted is None:
                continue
            with gzip.open(extracted, "rt", encoding="utf-8", errors="ignore") as fh:
                df = pd.read_csv(fh, sep="\t", index_col=0)
            keep_cols = df.columns[df.sum(axis=0) > 0]
            dfs.append(df.loc[df.index.isin(target_syms), keep_cols])

    mat = pd.concat(dfs, axis=1).fillna(0.0)
    marker_vals = {s: mat.loc[s].to_numpy(dtype=np.float64) for s in marker_syms if s in mat.index}
    stages = developmental._assign_zscore_marker_stages(
        marker_vals, developmental.HUMAN_FETAL_PGC_STAGE_MARKERS, mat.shape[1]
    )
    embs = np.array(["_".join(str(c).split("_")[:3]) for c in mat.columns], dtype=object)
    fgc_stages = ["FGC_Mitotic", "FGC_RA_Leptotene", "FGC_Meiotic", "FGC_Oogenic"]
    rolled = developmental.rollup_to_protein_groups(mat, species="human", unit="TPM")
    peg_meta = rolled.set_index("entity_id")[
        ["source_feature_ids", "n_members_mapped", "n_members_expected", "peg_complete"]
    ]
    peg_cells = rolled.set_index("entity_id")[list(mat.columns)]

    rows: list[dict] = []
    for r in pegs.itertuples(index=False):
        eid = str(r.entity_id)
        if eid not in peg_cells.index:
            continue
        vals = peg_cells.loc[eid].to_numpy(dtype=np.float64)
        h0 = float(r.h0_tpm)
        best: tuple[float, float, float, int, str, bool] | None = None
        for st in fgc_stages:
            m = stages == st
            if int(m.sum()) < 20:
                continue
            mean_v = float(vals[m].mean())
            det = float((vals[m] >= 1.0).mean()) * 100.0
            ne = sum(
                1
                for emb in set(embs[m])
                if int((m & (embs == emb)).sum()) >= 5
                and float(vals[m & (embs == emb)].mean()) >= 10.0 * h0
                and float((vals[m & (embs == emb)] >= 1.0).mean()) >= 0.10
            )
            fold = mean_v / h0
            qual = bool(fold >= 10.0 and det >= 10.0 and ne >= 2)
            if best is None or (qual and not best[5]) or (qual == best[5] and fold > best[0]):
                best = (fold, mean_v, det, ne, st, qual)
        if best is None or best[0] < 2.0:
            continue
        fold, max_val, det, ne, top_st, qual = best
        pm = peg_meta.loc[eid]
        rows.append(
            {
                "species": "human",
                "entity_id": r.entity_id,
                "protein_group_label": r.protein_group_label,
                "source_feature_ids": str(pm["source_feature_ids"]),
                "n_members_mapped": int(pm["n_members_mapped"]),
                "n_members_expected": int(pm["n_members_expected"]),
                "peg_complete": bool(pm["peg_complete"]),
                "baseline_category": r.category,
                "source_id": "gse86146_human_fetal_pgc",
                "developmental_window": "fetal_pgc_W4_W26",
                "unit": "TPM",
                "h0_tpm": round(h0, 4),
                "max_value": round(max_val, 3),
                "fold_over_h0": round(fold, 3),
                "top_context": f"{top_st} ({ne} embryos >=10x)",
                "detection_pct": round(det, 1),
                "n_embryos_at_10x": ne,
                "qualifies_10x_replicated": qual,
            }
        )
    return rows


def _eval_gse142585_human_testis_scrna(pegs: pd.DataFrame) -> list[dict]:
    """Shami et al. 2020 Dev Cell (GSE142585): 4-donor adult human testis Drop-seq (UMI-CPM)."""
    meta_path = reference_data.local_path("gse142585_human_testis_meta")
    dge_path = reference_data.local_path("gse142585_human_testis_dge")
    meta_df = pd.read_csv(meta_path, sep="\t")
    umi_totals = meta_df["nUMI"].to_numpy(dtype=np.float64)
    ct_arr = meta_df["CellType"].astype(str).to_numpy()
    don_arr = meta_df["indiv"].astype(str).to_numpy()
    donors = sorted(set(don_arr))
    # Strictly exclude ubiquitous vascular/immune cell types from germline RA evaluation
    germ_cts = [
        "Spermatogonia",
        "Spermatocyte",
        "RoundSpermatid",
        "Elongating",
        "ImmLeydig",
        "Myoid",
    ]
    ct_masks = {ct: (ct_arr == ct) for ct in germ_cts}
    ct_umi_sums = {ct: float(umi_totals[m].sum()) for ct, m in ct_masks.items()}

    gidx = developmental.gene_index(species="human")
    eid_to_syms = gidx.groupby("entity_id")["symbol"].apply(list).to_dict()
    target_syms = {str(s).upper() for s in pegs["protein_group_label"].tolist()}
    for eid in pegs["entity_id"].astype(str):
        target_syms.update(s.upper() for s in eid_to_syms.get(eid, []))

    matched_rows: dict[str, np.ndarray] = {}
    with gzip.open(dge_path, "rt", encoding="utf-8", errors="ignore") as fh:
        _hdr = fh.readline()
        for line in fh:
            tab = line.find("\t")
            if tab <= 0:
                continue
            gname = line[:tab].strip('"')
            if gname.upper() not in target_syms:
                continue
            matched_rows[gname] = np.fromstring(line[tab + 1 :], sep="\t", dtype=np.float64)

    raw_df = pd.DataFrame(
        {
            g: [
                float(arr[ct_masks[ct]].sum()) * (1e6 / ct_umi_sums[ct])
                if ct_umi_sums[ct] > 0
                else 0.0
                for ct in germ_cts
            ]
            for g, arr in matched_rows.items()
        },
        index=germ_cts,
    ).T
    rolled = developmental.rollup_to_protein_groups(raw_df, species="human", unit="UMI-CPM")
    peg_meta = rolled.set_index("entity_id")[
        ["source_feature_ids", "n_members_mapped", "n_members_expected", "peg_complete"]
    ]
    peg_vals = rolled.set_index("entity_id")[germ_cts]

    rows: list[dict] = []
    for r in pegs.itertuples(index=False):
        eid = str(r.entity_id)
        if eid not in peg_vals.index:
            continue
        pm = peg_meta.loc[eid]
        feats = [f for f in str(pm["source_feature_ids"]).split(";") if f in matched_rows]
        if not feats:
            continue
        counts = np.sum([matched_rows[f] for f in feats], axis=0)
        h0 = float(r.h0_tpm)
        best: tuple[float, float, float, int, str, bool] | None = None
        for ct in germ_cts:
            m = ct_masks[ct]
            if int(m.sum()) < 20:
                continue
            pb_cpm = float(counts[m].sum()) * (1e6 / ct_umi_sums[ct])
            det = float((counts[m] > 0).mean()) * 100.0
            nd = sum(
                1
                for d in donors
                if int((m & (don_arr == d)).sum()) >= 10
                and float(umi_totals[m & (don_arr == d)].sum()) > 0
                and float(counts[m & (don_arr == d)].sum())
                * (1e6 / float(umi_totals[m & (don_arr == d)].sum()))
                >= 10.0 * h0
                and float((counts[m & (don_arr == d)] > 0).mean()) >= 0.10
            )
            fold = pb_cpm / h0
            qual = bool(fold >= 10.0 and det >= 10.0 and nd >= 2)
            if best is None or (qual and not best[5]) or (qual == best[5] and fold > best[0]):
                best = (fold, pb_cpm, det, nd, ct, qual)
        if best is None or best[0] < 2.0:
            continue
        fold, max_val, det, nd, top_ct, qual = best
        rows.append(
            {
                "species": "human",
                "entity_id": r.entity_id,
                "protein_group_label": r.protein_group_label,
                "source_feature_ids": str(pm["source_feature_ids"]),
                "n_members_mapped": int(pm["n_members_mapped"]),
                "n_members_expected": int(pm["n_members_expected"]),
                "peg_complete": bool(pm["peg_complete"]),
                "baseline_category": r.category,
                "source_id": "gse142585_human_testis_scrna",
                "developmental_window": "adult_spermatogenesis_4_donors",
                "unit": "UMI-CPM",
                "h0_tpm": round(h0, 4),
                "max_value": round(max_val, 3),
                "fold_over_h0": round(fold, 3),
                "top_context": f"{top_ct} ({nd}/4 donors >=10x)",
                "detection_pct": round(det, 1),
                "n_embryos_at_10x": nd,
                "qualifies_10x_replicated": qual,
            }
        )
    return rows


def _eval_gse107746_human_folliculogenesis(pegs: pd.DataFrame) -> list[dict]:
    """Zhang et al. 2018 Mol Cell (GSE107746): 128 QC-passing adult human oocyte/granulosa cells."""
    from oncoref.load_dataset import get_data

    mat = developmental.load_source_expression(
        "gse107746_human_folliculogenesis", map_to="native", download=False
    )
    meta_cols = {
        "source_feature_id",
        "ensembl_gene_id",
        "symbol",
        "protein_group_label",
        "entity_id",
        "unit",
    }
    sample_cols = [c for c in mat.columns if c not in meta_cols]
    # Restrict to unambiguous low-paralog-risk single-gene loci (<5% 31-mer cDNA overlap,
    # matching oncoref.reproductive_age_female) AND exclude chrY loci from XX female oocytes.
    risk_df = get_data("gene-mapping-risk")
    high_risk_gids = set(
        risk_df.loc[
            (pd.to_numeric(risk_df["shared_kmer_fraction"], errors="coerce").fillna(0.0) >= 0.05)
            | risk_df["host_overlapped"].fillna(False).astype(bool)
            | risk_df["mapping_risk"].fillna(False).astype(bool),
            "gene_id",
        ].astype(str)
    )
    chr_y_gids: set[str] = set()
    try:
        from pyensembl import EnsemblRelease

        ens = EnsemblRelease(115)
        chr_y_gids = {g.gene_id for g in ens.genes_at_locus("Y", 1, 60_000_000)}
    except Exception:
        chr_y_gids = set()

    # Map unique low-risk entity_id -> row values
    mat_mapped = mat[mat["entity_id"].ne("")].copy()
    row_by_eid: dict[str, tuple[str, pd.Series]] = {}
    for _, mrow in mat_mapped.iterrows():
        eid = str(mrow["entity_id"])
        egid = str(mrow["ensembl_gene_id"])
        if egid in high_risk_gids or egid in chr_y_gids:
            continue
        if eid not in row_by_eid:
            row_by_eid[eid] = (str(mrow["source_feature_id"]), mrow[sample_cols].astype(float))

    stage_groups: list[tuple[str, list[str]]] = []
    for pop_lbl, suffix in (("Oocyte", "O"), ("Granulosa", "G")):
        for st in (
            "Primordial_follicle",
            "Primary_follicle",
            "Secondary_follicle",
            "Antral_follicle",
            "Preovulatory_follicle_MII",
        ):
            cs = [c for c in sample_cols if c.startswith(f"{st}_") and c.endswith(suffix)]
            if len(cs) >= 2:
                stage_groups.append((f"{pop_lbl}:{st}", cs))

    rows: list[dict] = []
    for r in pegs.itertuples(index=False):
        eid = str(r.entity_id)
        all_gids = json.loads(str(r.member_gene_ids))
        if len(all_gids) != 1 or all_gids[0] in high_risk_gids or all_gids[0] in chr_y_gids:
            continue
        if eid not in row_by_eid:
            continue
        src_feat, vals_s = row_by_eid[eid]
        h0 = float(r.h0_tpm)
        best: tuple[float, float, float, int, int, str, bool] | None = None
        for st_lbl, cs in stage_groups:
            arr = vals_s[cs].to_numpy(dtype=np.float64)
            mean_v = float(arr.mean())
            det = float((arr >= 1.0).mean()) * 100.0
            n10 = int((arr >= 10.0 * h0).sum())
            fold = mean_v / h0
            qual = bool(fold >= 10.0 and det >= 10.0 and n10 >= 2)
            if best is None or (qual and not best[6]) or (qual == best[6] and fold > best[0]):
                best = (fold, mean_v, det, n10, len(cs), st_lbl, qual)
        if best is None or best[0] < 2.0:
            continue
        fold, max_val, det, n10, ntot, top_st, qual = best
        rows.append(
            {
                "species": "human",
                "entity_id": eid,
                "protein_group_label": r.protein_group_label,
                "source_feature_ids": src_feat,
                "n_members_mapped": 1,
                "n_members_expected": 1,
                "peg_complete": True,
                "baseline_category": r.category,
                "source_id": "gse107746_human_folliculogenesis",
                "developmental_window": "adult_folliculogenesis_oocyte_and_granulosa",
                "unit": "TPM",
                "h0_tpm": round(h0, 4),
                "max_value": round(max_val, 3),
                "fold_over_h0": round(fold, 3),
                "top_context": f"{top_st} ({n10}/{ntot} cells >=10x)",
                "detection_pct": round(det, 1),
                "n_embryos_at_10x": n10,
                "qualifies_10x_replicated": qual,
            }
        )
    return rows


def _eval_gse148963_human_epididymis(pegs: pd.DataFrame) -> list[dict]:
    """Leir et al. 2020 Life Sci Alliance (GSE148963): 3-donor adult human proximal epididymis UMI-CPM."""
    tar_p = reference_data.local_path("gse148963_human_epididymis_raw")
    donor_mats: list[tuple[str, dict[str, int], object, np.ndarray]] = []
    with tarfile.open(tar_p, "r") as tf:
        for prefix, label in (
            ("GSM4486714_AXH009", "AXH009"),
            ("GSM4486715_AXH012", "AXH012"),
            ("GSM4486716_AXH014", "AXH014"),
        ):
            ef_feat = tf.extractfile(f"{prefix}_genes.tsv.gz")
            ef_mtx = tf.extractfile(f"{prefix}_matrix.mtx.gz")
            if ef_feat is None or ef_mtx is None:
                continue
            with gzip.open(ef_feat, "rt", encoding="utf-8", errors="ignore") as fh:
                feats = [line.strip().split("\t") for line in fh if line.strip()]
            g2i = {f[0].split(".", 1)[0]: i for i, f in enumerate(feats)}
            with gzip.open(ef_mtx, "rb") as fh:
                mtx = mmread(io.BytesIO(fh.read())).tocsr()
            cell_umi = np.asarray(mtx.sum(axis=0)).ravel().astype(np.float64)
            keep = cell_umi >= 500.0
            donor_mats.append((label, g2i, mtx[:, keep], cell_umi[keep]))

    rows: list[dict] = []
    for r in pegs.itertuples(index=False):
        all_gids = json.loads(str(r.member_gene_ids))
        h0 = float(r.h0_tpm)
        tot_c = 0.0
        tot_pos = 0
        tot_cells = 0
        tot_umi = 0.0
        n_don10 = 0
        mapped_union: set[str] = set()
        for _lbl, g2i, mtx, cell_umi in donor_mats:
            mapped_d = [g for g in all_gids if g in g2i]
            if not mapped_d:
                continue
            mapped_union.update(mapped_d)
            idxs = [g2i[g] for g in mapped_d]
            cnt = np.asarray(mtx[idxs, :].sum(axis=0)).ravel().astype(np.float64)
            u_sum = float(cell_umi.sum())
            if u_sum <= 0:
                continue
            d_cpm = float(cnt.sum()) * (1e6 / u_sum)
            d_det = float((cnt > 0).mean())
            if d_cpm >= 10.0 * h0 and d_det >= 0.10:
                n_don10 += 1
            tot_c += float(cnt.sum())
            tot_pos += int((cnt > 0).sum())
            tot_cells += len(cnt)
            tot_umi += u_sum
        if not mapped_union or tot_umi <= 0 or tot_cells == 0:
            continue
        all_cpm = tot_c * (1e6 / tot_umi)
        all_det = (tot_pos / tot_cells) * 100.0
        fold = all_cpm / h0
        if fold < 2.0:
            continue
        qual = bool(fold >= 10.0 and all_det >= 10.0 and n_don10 >= 2)
        mapped_sorted = sorted(mapped_union)
        rows.append(
            {
                "species": "human",
                "entity_id": r.entity_id,
                "protein_group_label": r.protein_group_label,
                "source_feature_ids": ";".join(mapped_sorted),
                "n_members_mapped": len(mapped_sorted),
                "n_members_expected": len(all_gids),
                "peg_complete": bool(len(mapped_sorted) == len(all_gids)),
                "baseline_category": r.category,
                "source_id": "gse148963_human_epididymis",
                "developmental_window": "adult_proximal_epididymis_3_donors",
                "unit": "UMI-CPM",
                "h0_tpm": round(h0, 4),
                "max_value": round(all_cpm, 3),
                "fold_over_h0": round(fold, 3),
                "top_context": f"Proximal_Epididymis ({n_don10}/3 donors >=10x)",
                "detection_pct": round(all_det, 1),
                "n_embryos_at_10x": n_don10,
                "qualifies_10x_replicated": qual,
            }
        )
    return rows


def _eval_gse109033_mouse_testis_scrna(pegs: pd.DataFrame) -> list[dict]:
    """Hermann et al. 2018 Cell Rep (GSE109033): 3-replicate adult mouse testis 10x scRNA (UMI-CPM)."""
    bc_path = reference_data.local_path("gse109033_mouse_testis_barcodes")
    gene_path = reference_data.local_path("gse109033_mouse_testis_genes")
    mtx_path = reference_data.local_path("gse109033_mouse_testis_matrix")
    with gzip.open(bc_path, "rt", encoding="utf-8", errors="ignore") as fh:
        bcs = [line.strip() for line in fh if line.strip()]
    with gzip.open(gene_path, "rt", encoding="utf-8", errors="ignore") as fh:
        g_pairs = [line.strip().split("\t") for line in fh if line.strip()]
    g_ids = [p[0].split(".", 1)[0] for p in g_pairs]
    g_syms = [p[1] if len(p) > 1 else p[0] for p in g_pairs]
    mtx = mmread(mtx_path).tocsr()
    cell_umi = np.asarray(mtx.sum(axis=0)).ravel().astype(np.float64)
    reps = np.array([b.split("-")[-1] for b in bcs], dtype=object)

    sym_to_idx: dict[str, list[int]] = {}
    for i, s in enumerate(g_syms):
        sym_to_idx.setdefault(s, []).append(i)
    gid_to_idx: dict[str, int] = {g: i for i, g in enumerate(g_ids)}

    marker_syms = {
        s for syms in developmental.MOUSE_SPERMATOGENESIS_STAGE_MARKERS.values() for s in syms
    }
    marker_vals = {}
    for s in marker_syms:
        idxs = sym_to_idx.get(s, [])
        if idxs:
            c = np.asarray(mtx[idxs, :].sum(axis=0)).ravel().astype(np.float64)
            marker_vals[s] = c / np.maximum(cell_umi, 1.0) * 1e4
    stages = developmental._assign_zscore_marker_stages(
        marker_vals, developmental.MOUSE_SPERMATOGENESIS_STAGE_MARKERS, len(bcs)
    )
    germ_stages = [
        "Spermatogonia",
        "Spermatocyte",
        "RoundSpermatid",
        "ElongatingSpermatid",
        "Somatic_Sertoli_Leydig",
    ]
    st_masks = {st: (stages == st) for st in germ_stages}
    st_umi_sums = {st: float(cell_umi[m].sum()) for st, m in st_masks.items()}

    rows: list[dict] = []
    for r in pegs.itertuples(index=False):
        all_gids = json.loads(str(r.member_gene_ids))
        mapped_gids = [g for g in all_gids if g in gid_to_idx]
        if not mapped_gids:
            continue
        idxs = [gid_to_idx[g] for g in mapped_gids]
        counts = np.asarray(mtx[idxs, :].sum(axis=0)).ravel().astype(np.float64)
        h0 = float(r.h0_tpm)
        best: tuple[float, float, float, int, str, bool] | None = None
        for st in germ_stages:
            m = st_masks[st]
            if int(m.sum()) < 20 or st_umi_sums[st] <= 0:
                continue
            pb_cpm = float(counts[m].sum()) * (1e6 / st_umi_sums[st])
            det = float((counts[m] > 0).mean()) * 100.0
            nr = sum(
                1
                for rep in ("1", "2", "3")
                if int((m & (reps == rep)).sum()) >= 10
                and float(cell_umi[m & (reps == rep)].sum()) > 0
                and float(counts[m & (reps == rep)].sum())
                * (1e6 / float(cell_umi[m & (reps == rep)].sum()))
                >= 10.0 * h0
                and float((counts[m & (reps == rep)] > 0).mean()) >= 0.10
            )
            fold = pb_cpm / h0
            qual = bool(fold >= 10.0 and det >= 10.0 and nr >= 2)
            if best is None or (qual and not best[5]) or (qual == best[5] and fold > best[0]):
                best = (fold, pb_cpm, det, nr, st, qual)
        if best is None or best[0] < 2.0:
            continue
        fold, max_val, det, nr, top_st, qual = best
        rows.append(
            {
                "species": "mouse",
                "entity_id": r.entity_id,
                "protein_group_label": r.protein_group_label,
                "source_feature_ids": ";".join(mapped_gids),
                "n_members_mapped": len(mapped_gids),
                "n_members_expected": len(all_gids),
                "peg_complete": bool(len(mapped_gids) == len(all_gids)),
                "baseline_category": r.category,
                "source_id": "gse109033_mouse_testis_scrna",
                "developmental_window": "adult_spermatogenesis_3_replicates",
                "unit": "UMI-CPM",
                "h0_tpm": round(h0, 4),
                "max_value": round(max_val, 3),
                "fold_over_h0": round(fold, 3),
                "top_context": f"{top_st} ({nr}/3 replicates >=10x)",
                "detection_pct": round(det, 1),
                "n_embryos_at_10x": nr,
                "qualifies_10x_replicated": qual,
            }
        )
    return rows


def _eval_gse66582_mouse_preimplantation(pegs: pd.DataFrame) -> list[dict]:
    """Evaluate Wu et al. 2016 Nature (GSE66582) mouse preimplantation MII_oocyte..ICM TPM."""
    mat = developmental.load_source_expression(
        "gse66582_mouse_preimplantation", map_to="entity_id", download=False
    )
    stage_cols = [
        c
        for c in mat.columns
        if c
        not in {
            "entity_id",
            "protein_group_label",
            "ensembl_gene_ids",
            "source_feature_ids",
            "n_members_mapped",
            "n_members_expected",
            "peg_complete",
            "unit",
        }
    ]
    mat_by_eid = mat.set_index("entity_id")
    rows: list[dict] = []
    for r in pegs.itertuples(index=False):
        eid = str(r.entity_id)
        if eid not in mat_by_eid.index:
            continue
        mrec = mat_by_eid.loc[eid]
        vals = mrec[stage_cols].astype(float)
        h0 = float(r.h0_tpm)
        top_stage = str(vals.idxmax())
        max_val = float(vals.max())
        fold = max_val / h0
        if fold < 2.0:
            continue
        n_stages_10x = int((vals >= 10.0 * h0).sum())
        qual = bool(fold >= 10.0 and n_stages_10x >= 2)
        rows.append(
            {
                "species": "mouse",
                "entity_id": eid,
                "protein_group_label": r.protein_group_label,
                "source_feature_ids": str(mrec["source_feature_ids"]),
                "n_members_mapped": int(mrec["n_members_mapped"]),
                "n_members_expected": int(mrec["n_members_expected"]),
                "peg_complete": bool(mrec["peg_complete"]),
                "baseline_category": r.category,
                "source_id": "gse66582_mouse_preimplantation",
                "developmental_window": "preimplantation_MII_oocyte_to_ICM",
                "unit": "TPM",
                "h0_tpm": round(h0, 4),
                "max_value": round(max_val, 3),
                "fold_over_h0": round(fold, 3),
                "top_context": f"{top_stage} ({n_stages_10x}/{len(stage_cols)} stages >=10x)",
                "detection_pct": round(float((vals > 0).mean()) * 100.0, 1),
                "n_embryos_at_10x": n_stages_10x,
                "qualifies_10x_replicated": qual,
            }
        )
    return rows


def _eval_emtab6967_mouse_gastrulation(pegs: pd.DataFrame) -> list[dict]:
    """Evaluate Pijuan-Sala et al. 2019 Nature (E-MTAB-6967) mouse E6.5-E8.5 gastrulation UMI-CPM."""
    p_tar = reference_data.local_path("emtab6967_mouse_gastrulation_atlas")
    pb = developmental._load_emtab6967_pseudobulk(p_tar)
    gids = [str(x).split(".", 1)[0] for x in pb["ensembl_gene_id"].tolist()]
    gid_to_idx = {g: i for i, g in enumerate(gids)}
    celltypes = [str(x) for x in pb["celltypes"].tolist()]
    ct_cell_counts = np.asarray(pb["ct_cell_counts"], dtype=np.float64)
    ct_umi = np.asarray(pb["ct_umi"], dtype=np.float64)
    ct_pos = np.asarray(pb["ct_pos"], dtype=np.float64)
    pair_ct = np.asarray(pb["pair_ct"], dtype=np.int32)
    pair_umi = np.asarray(pb["pair_umi"], dtype=np.float64)
    pair_tot_umi = np.asarray(pb["pair_tot_umi"], dtype=np.float64)

    ct_tot = np.maximum(ct_umi.sum(axis=0), 1.0)
    ct_cpm = (ct_umi / ct_tot[None, :]) * 1e6
    ct_det = (ct_pos / np.maximum(ct_cell_counts, 1.0)[None, :]) * 100.0
    pair_cpm = (pair_umi / np.maximum(pair_tot_umi, 1.0)[None, :]) * 1e6

    eligible_cts = [
        (i, ct)
        for i, ct in enumerate(celltypes)
        if ct not in developmental.EMTAB6967_EXCLUDED_HAEM_VASCULAR_CELLTYPES
    ]
    ct_to_pair_cols = {i: np.where(pair_ct == i)[0] for i, _ in eligible_cts}

    rows: list[dict] = []
    for r in pegs.itertuples(index=False):
        all_gids = json.loads(str(r.member_gene_ids))
        mapped_gids = [g for g in all_gids if g in gid_to_idx]
        if not mapped_gids:
            continue
        idxs = [gid_to_idx[g] for g in mapped_gids]
        row_cpm = ct_cpm[idxs, :].sum(axis=0)
        row_det = ct_det[idxs, :].max(axis=0)
        row_p = pair_cpm[idxs, :].sum(axis=0)
        h0 = float(r.h0_tpm)
        best: tuple[float, float, float, int, str, bool] | None = None
        for cti, ct in eligible_cts:
            val = float(row_cpm[cti])
            det = float(row_det[cti])
            fold = val / h0
            pcols = ct_to_pair_cols[cti]
            nsmp = int((row_p[pcols] >= 10.0 * h0).sum())
            qual = bool(fold >= 10.0 and det >= 10.0 and nsmp >= 2)
            if best is None or (qual and not best[5]) or (qual == best[5] and fold > best[0]):
                best = (fold, val, det, nsmp, ct, qual)
        if best is None or best[0] < 2.0:
            continue
        fold, max_val, det, nsmp, top_ct, qual = best
        rows.append(
            {
                "species": "mouse",
                "entity_id": r.entity_id,
                "protein_group_label": r.protein_group_label,
                "source_feature_ids": ";".join(mapped_gids),
                "n_members_mapped": len(mapped_gids),
                "n_members_expected": len(all_gids),
                "peg_complete": bool(len(mapped_gids) == len(all_gids)),
                "baseline_category": r.category,
                "source_id": "emtab6967_mouse_gastrulation",
                "developmental_window": "gastrulation_E6.5_E8.5",
                "unit": "UMI-CPM",
                "h0_tpm": round(h0, 4),
                "max_value": round(max_val, 3),
                "fold_over_h0": round(fold, 3),
                "top_context": f"{top_ct} ({nsmp} samples >=10x)",
                "detection_pct": round(det, 1),
                "n_embryos_at_10x": nsmp,
                "qualifies_10x_replicated": qual,
            }
        )
    return rows


def _eval_gse92283_dog_embryonic_gonad(pegs: pd.DataFrame) -> list[dict]:
    """Evaluate Meyers-Wallen 2017 (GSE92283) healthy control canine embryonic gonads d34-d44 TPM."""
    p_fpkm = reference_data.local_path("gse92283_dog_embryonic_gonad_fpkm")
    df = pd.read_csv(p_fpkm, sep="\t")
    id_col = str(df.columns[0])
    replicated_groups = {
        k: v for k, v in developmental.GSE92283_HEALTHY_CONTROL_GROUPS.items() if len(v) >= 2
    }
    all_cols = [c for cols in developmental.GSE92283_HEALTHY_CONTROL_GROUPS.values() for c in cols]
    num = df.set_index(id_col)[all_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    num.index = num.index.astype(str).str.split(".").str[0]
    num = num.groupby(level=0).sum()
    tpm = num.div(num.sum(axis=0).replace(0.0, np.nan), axis=1).fillna(0.0) * 1e6
    gid_set = set(tpm.index)

    rows: list[dict] = []
    for r in pegs.itertuples(index=False):
        all_gids = json.loads(str(r.member_gene_ids))
        mapped_gids = [g for g in all_gids if g in gid_set]
        if not mapped_gids:
            continue
        peg_vals = tpm.loc[mapped_gids].sum(axis=0)
        h0 = float(r.h0_tpm)
        best: tuple[float, float, int, int, str, bool] | None = None
        for grp, cols in replicated_groups.items():
            sub = peg_vals[list(cols)]
            mean_v = float(sub.mean())
            n10 = int((sub >= 10.0 * h0).sum())
            fold = mean_v / h0
            qual = bool(fold >= 10.0 and n10 >= 2)
            if best is None or (qual and not best[5]) or (qual == best[5] and fold > best[0]):
                best = (fold, mean_v, n10, len(cols), grp, qual)
        if best is None or best[0] < 2.0:
            continue
        fold, max_val, n10, ntot, top_grp, qual = best
        rows.append(
            {
                "species": "dog",
                "entity_id": r.entity_id,
                "protein_group_label": r.protein_group_label,
                "source_feature_ids": ";".join(mapped_gids),
                "n_members_mapped": len(mapped_gids),
                "n_members_expected": len(all_gids),
                "peg_complete": bool(len(mapped_gids) == len(all_gids)),
                "baseline_category": r.category,
                "source_id": "gse92283_dog_embryonic_gonad",
                "developmental_window": "embryonic_gonad_d34_d44",
                "unit": "TPM",
                "h0_tpm": round(h0, 4),
                "max_value": round(max_val, 3),
                "fold_over_h0": round(fold, 3),
                "top_context": f"{top_grp} ({n10}/{ntot} controls >=10x)",
                "detection_pct": round(float((peg_vals > 0).mean()) * 100.0, 1),
                "n_embryos_at_10x": n10,
                "qualifies_10x_replicated": qual,
            }
        )
    return rows


def _eval_gse126031_dog_placenta(pegs: pd.DataFrame) -> list[dict]:
    """Evaluate Nowak et al. 2019 (GSE126031) healthy canine mid-gestation & prepartum placenta TPM."""
    mat = developmental.load_source_expression(
        "gse126031_dog_placenta", map_to="entity_id", download=False
    )
    mid_cols = [c for c in mat.columns if c.startswith("mid_gestation:")]
    pre_cols = [c for c in mat.columns if c.startswith("prepartum:")]
    all_sample_cols = mid_cols + pre_cols
    mat_by_eid = mat.set_index("entity_id")

    rows: list[dict] = []
    for r in pegs.itertuples(index=False):
        eid = str(r.entity_id)
        if eid not in mat_by_eid.index:
            continue
        mrec = mat_by_eid.loc[eid]
        h0 = float(r.h0_tpm)
        best: tuple[float, float, int, int, str, bool] | None = None
        for stage_lbl, cols in (("mid_gestation", mid_cols), ("prepartum", pre_cols)):
            vals = mrec[cols].astype(float)
            mean_v = float(vals.mean())
            n10 = int((vals >= 10.0 * h0).sum())
            fold = mean_v / h0
            qual = bool(fold >= 10.0 and n10 >= 2)
            if best is None or (qual and not best[5]) or (qual == best[5] and fold > best[0]):
                best = (fold, mean_v, n10, len(cols), stage_lbl, qual)
        if best is None or best[0] < 2.0:
            continue
        fold, max_val, n10, ntot, top_st, qual = best
        all_vals = mrec[all_sample_cols].astype(float)
        rows.append(
            {
                "species": "dog",
                "entity_id": eid,
                "protein_group_label": r.protein_group_label,
                "source_feature_ids": str(mrec["source_feature_ids"]),
                "n_members_mapped": int(mrec["n_members_mapped"]),
                "n_members_expected": int(mrec["n_members_expected"]),
                "peg_complete": bool(mrec["peg_complete"]),
                "baseline_category": r.category,
                "source_id": "gse126031_dog_placenta",
                "developmental_window": "placenta_mid_gestation_and_prepartum",
                "unit": "TPM",
                "h0_tpm": round(h0, 4),
                "max_value": round(max_val, 3),
                "fold_over_h0": round(fold, 3),
                "top_context": f"{top_st} ({n10}/{ntot} placentas >=10x)",
                "detection_pct": round(float((all_vals > 0).mean()) * 100.0, 1),
                "n_embryos_at_10x": n10,
                "qualifies_10x_replicated": qual,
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
    peg_cats = {str(r.entity_id): str(r.category) for r in pegs.itertuples(index=False)}
    rows: list[dict] = []
    for rec in existing.to_dict("records"):
        eid = str(rec["entity_id"])
        all_gids = peg_gids.get(eid, [])
        mapped_gids = [g for g in all_gids if g in gene_set]
        rec["baseline_category"] = peg_cats.get(eid, rec["baseline_category"])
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
        ("gse247382_human_placenta", lambda: _eval_gse247382_human_placenta(h_pegs)),
        ("gse89497_human_trophoblast", lambda: _eval_gse89497_human_trophoblast(h_pegs)),
        ("gse106487_human_spermatogenesis", lambda: _eval_gse106487_human_spermatogenesis(h_pegs)),
        ("gse86146_human_fetal_pgc", lambda: _eval_gse86146_human_fetal_pgc(h_pegs)),
        ("gse142585_human_testis_scrna", lambda: _eval_gse142585_human_testis_scrna(h_pegs)),
        (
            "gse107746_human_folliculogenesis",
            lambda: _eval_gse107746_human_folliculogenesis(h_pegs),
        ),
        ("gse148963_human_epididymis", lambda: _eval_gse148963_human_epididymis(h_pegs)),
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
        ("gse92283_dog_embryonic_gonad", lambda: _eval_gse92283_dog_embryonic_gonad(d_pegs)),
        ("gse126031_dog_placenta", lambda: _eval_gse126031_dog_placenta(d_pegs)),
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
        ("gse152248_mouse_placenta_snrna", lambda: _eval_gse152248_mouse_placenta_snrna(m_pegs)),
        ("gse109033_mouse_testis_scrna", lambda: _eval_gse109033_mouse_testis_scrna(m_pegs)),
        ("gse66582_mouse_preimplantation", lambda: _eval_gse66582_mouse_preimplantation(m_pegs)),
        ("emtab6967_mouse_gastrulation", lambda: _eval_emtab6967_mouse_gastrulation(m_pegs)),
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
