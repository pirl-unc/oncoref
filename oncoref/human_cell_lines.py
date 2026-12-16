# Licensed under the Apache License, Version 2.0.
"""Segregated pure in-vitro human malignant cancer cell-line purity reference.

Combines two SHA-256-pinned, ``datacache``/``reference_data``-managed public references:

1. ``hpa_cell_line_rna`` (HPA v23 + CCLE harmonized human cell lines, native linear ``TPM``
   keyed by Ensembl ``ENSG`` IDs), and
2. ``depmap_model_metadata`` (DepMap 24Q4 Public ``Model.csv``, supplying verified
   ``OncotreeLineage``, ``OncotreeCode``, ``OncotreePrimaryDisease``, ``RRID``, and
   malignant-vs-non-cancerous adjudication).

Non-cancerous, fibroblast, and normal immortalized lines (e.g. ``BJ``, ``HaCaT``, ``HEK293``,
``HUVEC/TERT2``, ``MCF-10A``, ``RPTEC/TERT1``, ``hTERT-RPE1``) are strictly excluded, and
every retained malignant cell line is checked against OncoRef's uniform ``<= 2.5%`` ectopic
olfactory-receptor ``>= 5 TPM`` gDNA QC gate.

Pure *in vitro* cancer cell lines **never** grant ``CA`` or ``CTA`` status on their own; they
strictly populate ``cell_line_max_tpm``, ``cell_line_top_model``, and ``qualifying_cell_lines``
for malignant-cell purity corroboration and preclinical model selection, matching
``canine.cell_lines()`` and ``mouse.cell_lines()``.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

from . import gene_ids, reference_data

HUMAN_CELL_LINE_POLICY_ID = "oncoref.human-cell-lines.2026-12-09.1"
OR_GENE_RE = re.compile(r"^OR\d+[A-Z]\d+$")
MAX_OR_SHARE_GE5 = 0.025
MAX_QUALIFYING_MODELS_LISTED = 25

_NON_MALIGNANT_LINEAGES = frozenset({"", "normal", "fibroblast"})
_NON_MALIGNANT_DISEASE_RE = re.compile(
    r"non-cancerous|immortalized|normal|embryonic kidney|fibroblast", re.IGNORECASE
)

CELL_LINE_REGISTRY_COLUMNS = (
    "model_id",
    "cancer_code",
    "label",
    "strain",
    "mhc_haplotype",
    "source_accession",
    "n_samples",
    "native_feature_space",
    "quantification",
    "library_selection",
    "strandedness",
    "preservation",
    "quantifier",
    "source_pmid",
    "depmap_model_id",
    "rrid",
    "oncotree_lineage",
    "oncotree_primary_disease",
    "primary_or_metastasis",
    "or_share_ge5",
)


def _normalize_cell_line_name(raw: str) -> str:
    """Strip HPA parenthetical tissue suffixes (e.g. '[Human melanoma]') and punctuation."""
    base = re.sub(r"\[.*?\]", "", str(raw)).strip()
    return re.sub(r"[^A-Z0-9]", "", base.upper())


def _clean_str(val: object, default: str = "") -> str:
    if val is None or pd.isna(val):
        return default
    text = str(val).strip()
    return default if not text or text.lower() == "nan" else text


def load_depmap_malignant_models(model_csv_path: Path | None = None) -> pd.DataFrame:
    """Load DepMap 24Q4 Model.csv filtered strictly to verified malignant human cancer models."""
    path = (
        Path(model_csv_path)
        if model_csv_path is not None
        else reference_data.ensure("depmap_model_metadata", "24Q4")
    )
    df = pd.read_csv(path, low_memory=False)
    lineage = df["OncotreeLineage"].fillna("").astype(str).str.strip()
    disease = df["OncotreePrimaryDisease"].fillna("").astype(str).str.strip()
    is_malignant = ~lineage.str.lower().isin(_NON_MALIGNANT_LINEAGES) & ~disease.str.contains(
        _NON_MALIGNANT_DISEASE_RE, na=False
    )
    out = df.loc[is_malignant].copy()
    out["norm_name"] = out["StrippedCellLineName"].fillna("").map(_normalize_cell_line_name)
    out = out[out["norm_name"].ne("")].drop_duplicates(subset=["norm_name"], keep="first")
    return out.reset_index(drop=True)


def build_human_cell_line_artifacts(
    target_selection_df: pd.DataFrame,
    *,
    hpa_tsv_path: Path | None = None,
    depmap_model_path: Path | None = None,
    max_listed_models: int = MAX_QUALIFYING_MODELS_LISTED,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Build the verified human malignant cell-line registry and per-PEG purity summary.

    Returns ``(registry_df, peg_summary_df)`` where:
    - ``registry_df`` conforms to ``oncoref/data/species/human/cell-lines.csv`` (compatible with
      :func:`oncoref.human.cell_lines`), and
    - ``peg_summary_df`` is indexed by ``entity_id`` with columns ``cell_line_max_tpm``,
      ``cell_line_top_model``, ``qualifying_cell_lines``, and ``cell_line_qualifying_count``.
    """
    tsv_path = (
        Path(hpa_tsv_path)
        if hpa_tsv_path is not None
        else reference_data.ensure("hpa_cell_line_rna", "v23")
    )
    malignant = load_depmap_malignant_models(depmap_model_path)
    malignant_by_norm = malignant.set_index("norm_name")
    malignant_norms = set(malignant_by_norm.index)

    # Map canonical Ensembl gene IDs -> integer PEG index (plus thresholds)
    eids_list = target_selection_df["entity_id"].astype(str).tolist()
    gene_to_eidx: dict[str, int] = {}
    thr_arr = np.full(len(eids_list), np.nan, dtype=np.float64)
    thr_col = (
        target_selection_df["single_tumor_threshold_tpm"].tolist()
        if "single_tumor_threshold_tpm" in target_selection_df.columns
        else [np.nan] * len(eids_list)
    )
    for i, (thr_val, member_raw) in enumerate(
        zip(thr_col, target_selection_df["member_gene_ids"].tolist())
    ):
        if pd.notna(thr_val) and float(thr_val) > 0:
            thr_arr[i] = float(thr_val)
        for gid in json.loads(str(member_raw)):
            gene_to_eidx[str(gid)] = i

    # Stream HPA v23 TSV in chunks (~50 MB peak RAM) to:
    #   (a) match malignant DepMap models & measure per-line OR >= 5 TPM gDNA share, and
    #   (b) accumulate strictly positive (entity_idx, hpa_cell_line) PEG-summed TPMs.
    hpa_norm_cache: dict[str, str] = {}
    hpa_malignant_seen: dict[str, str] = {}  # norm_name -> first hpa_cell_line
    valid_hpa_lines: set[str] = set()
    raw_gene_to_eidx_cache: dict[str, int] = {}
    measured_eidx: set[int] = set()
    or_genes_seen: set[str] = set()
    or_ge5_by_line: dict[str, set[str]] = {}
    pos_parts: list[pd.DataFrame] = []

    for chunk in pd.read_csv(
        tsv_path,
        sep="\t",
        usecols=["Gene", "Gene name", "Cell line", "TPM"],
        dtype={"Gene": "object", "Gene name": "object", "Cell line": "object", "TPM": "float64"},
        chunksize=1_000_000,
    ):
        for cl in chunk["Cell line"].dropna().unique():
            cl_s = str(cl)
            if cl_s not in hpa_norm_cache:
                norm = _normalize_cell_line_name(cl_s)
                hpa_norm_cache[cl_s] = norm
                if norm in malignant_norms and norm not in hpa_malignant_seen:
                    hpa_malignant_seen[norm] = cl_s
                    valid_hpa_lines.add(cl_s)

        sub = chunk[chunk["Cell line"].isin(valid_hpa_lines)]
        if sub.empty:
            continue

        # Track OR genes (>= 5 TPM) per malignant line for gDNA QC
        is_or = sub["Gene name"].astype(str).str.match(OR_GENE_RE, na=False)
        if is_or.any():
            or_sub = sub.loc[is_or]
            or_genes_seen.update(or_sub["Gene"].dropna().astype(str).unique())
            or_hi = or_sub.loc[or_sub["TPM"] >= 5.0]
            if not or_hi.empty:
                for cl_s, g_s in zip(or_hi["Cell line"].tolist(), or_hi["Gene"].tolist()):
                    or_ge5_by_line.setdefault(str(cl_s), set()).add(str(g_s))

        # Reconcile Ensembl gene IDs (direct + canonical_gene_id migration)
        for g in sub["Gene"].dropna().unique():
            g_s = str(g)
            if g_s not in raw_gene_to_eidx_cache:
                if g_s in gene_to_eidx:
                    raw_gene_to_eidx_cache[g_s] = gene_to_eidx[g_s]
                else:
                    canon = gene_ids.canonical_gene_id(g_s)
                    raw_gene_to_eidx_cache[g_s] = (
                        gene_to_eidx[canon] if (canon and canon in gene_to_eidx) else -1
                    )

        eidx_col = sub["Gene"].map(raw_gene_to_eidx_cache).fillna(-1).astype(np.int32)
        valid_mask = eidx_col >= 0
        if not valid_mask.any():
            continue
        measured_eidx.update(eidx_col[valid_mask].unique().tolist())

        pos_mask = valid_mask & (sub["TPM"] > 0.0)
        if pos_mask.any():
            pos_parts.append(
                pd.DataFrame(
                    {
                        "eidx": eidx_col[pos_mask].to_numpy(dtype=np.int32),
                        "hpa_line": sub.loc[pos_mask, "Cell line"].to_numpy(),
                        "TPM": sub.loc[pos_mask, "TPM"].to_numpy(dtype=np.float64),
                    }
                )
            )

    n_or_genes = len(or_genes_seen)
    matched = pd.DataFrame(
        [
            {
                "norm_name": norm,
                "hpa_cell_line": cl_s,
                "or_share_ge5": len(or_ge5_by_line.get(cl_s, ())) / max(n_or_genes, 1),
            }
            for norm, cl_s in sorted(hpa_malignant_seen.items())
        ]
    )
    qc_pass = (
        matched[matched["or_share_ge5"] <= MAX_OR_SHARE_GE5].copy().reset_index(drop=True)
        if not matched.empty
        else pd.DataFrame(columns=["norm_name", "hpa_cell_line", "or_share_ge5"])
    )

    reg_rows: list[dict[str, object]] = []
    hpa_to_model_id: dict[str, str] = {}
    for hpa_raw, norm_raw, or_raw in zip(
        qc_pass["hpa_cell_line"].tolist(),
        qc_pass["norm_name"].tolist(),
        qc_pass["or_share_ge5"].tolist(),
    ):
        hpa_name = str(hpa_raw)
        norm = str(norm_raw)
        meta = malignant_by_norm.loc[norm]
        display_name = _clean_str(meta.get("CellLineName"), hpa_name)
        hpa_to_model_id[hpa_name] = display_name
        code = _clean_str(meta.get("OncotreeCode")) or _clean_str(
            meta.get("DepmapModelType"), "UNKNOWN"
        )
        disease = _clean_str(meta.get("OncotreePrimaryDisease"))
        lineage = _clean_str(meta.get("OncotreeLineage"))
        sex = _clean_str(meta.get("Sex"), "Unknown")
        rrid = _clean_str(meta.get("RRID"))
        dep_id = _clean_str(meta.get("ModelID"))
        prim_met = _clean_str(meta.get("PrimaryOrMetastasis"))
        reg_rows.append(
            {
                "model_id": display_name,
                "cancer_code": code,
                "label": f"{display_name} ({disease})" if disease else display_name,
                "strain": sex,
                "mhc_haplotype": "",
                "source_accession": f"HPA:v23;DepMap:{dep_id}" if dep_id else "HPA:v23",
                "n_samples": 1,
                "native_feature_space": "ensembl_gene_id",
                "quantification": "HPA v23 + CCLE native linear TPM (DepMap 24Q4 malignant QC)",
                "library_selection": "polyA",
                "strandedness": "stranded",
                "preservation": "fresh_cell_line",
                "quantifier": "STAR_RSEM",
                "source_pmid": "30607026;32919918",
                "depmap_model_id": dep_id,
                "rrid": rrid,
                "oncotree_lineage": lineage,
                "oncotree_primary_disease": disease,
                "primary_or_metastasis": prim_met,
                "or_share_ge5": round(float(or_raw), 6),
            }
        )
    registry_df = (
        pd.DataFrame(reg_rows, columns=list(CELL_LINE_REGISTRY_COLUMNS))
        .sort_values(["cancer_code", "model_id"], kind="mergesort")
        .reset_index(drop=True)
    )

    # Canonical PEG gene-summing inside each QC-passing verified malignant cell line
    max_tpm_arr = np.full(len(eids_list), np.nan, dtype=np.float64)
    for eidx in measured_eidx:
        max_tpm_arr[eidx] = 0.0
    top_model_arr = [""] * len(eids_list)
    qual_models_map: dict[int, str] = {}
    qual_count_map: dict[int, int] = {}

    if pos_parts and hpa_to_model_id:
        sorted_models = sorted(set(hpa_to_model_id.values()))
        model_to_midx = {m: idx for idx, m in enumerate(sorted_models)}
        hpa_to_midx = {h: model_to_midx[m] for h, m in hpa_to_model_id.items()}

        pos_df = pd.concat(pos_parts, ignore_index=True)
        pos_df["midx"] = pos_df["hpa_line"].map(hpa_to_midx)
        pos_df = pos_df[pos_df["midx"].notna()].copy()
        pos_df["midx"] = pos_df["midx"].astype(np.int32)

        # Compact 64-bit integer key = (eidx << 16) | midx for ultra-fast PEG summing
        pos_df["key"] = (pos_df["eidx"].to_numpy(dtype=np.int64) << 16) | pos_df["midx"].to_numpy(
            dtype=np.int64
        )
        summed = pos_df.groupby("key", sort=False)["TPM"].sum()
        keys = summed.index.to_numpy(dtype=np.int64)
        eidx_out = (keys >> 16).astype(np.int32)
        midx_out = (keys & 0xFFFF).astype(np.int32)
        tpm_out = summed.to_numpy(dtype=np.float64)

        # Deterministic tie-break: highest TPM, then lowest alphabetical midx
        order = np.lexsort((midx_out, -tpm_out, eidx_out))
        eidx_s = eidx_out[order]
        midx_s = midx_out[order]
        tpm_s = tpm_out[order]

        # Peak TPM & top model per PEG (first occurrence in sorted order)
        first_mask = np.empty(len(eidx_s), dtype=bool)
        first_mask[0] = True
        first_mask[1:] = eidx_s[1:] != eidx_s[:-1]
        for ei, mi, val in zip(eidx_s[first_mask], midx_s[first_mask], tpm_s[first_mask]):
            max_tpm_arr[int(ei)] = float(val)
            top_model_arr[int(ei)] = sorted_models[int(mi)]

        # Qualifying models >= single_tumor_threshold_tpm (10x H0)
        thrs = thr_arr[eidx_s]
        q_mask = np.isfinite(thrs) & (tpm_s >= thrs)
        q_eidx = eidx_s[q_mask]
        q_midx = midx_s[q_mask]
        if len(q_eidx) > 0:
            splits = np.flatnonzero(q_eidx[1:] != q_eidx[:-1]) + 1
            starts = np.concatenate(([0], splits))
            ends = np.concatenate((splits, [len(q_eidx)]))
            for st, en in zip(starts, ends):
                ei = int(q_eidx[st])
                count = int(en - st)
                qual_count_map[ei] = count
                qual_models_map[ei] = " | ".join(
                    sorted_models[int(m)] for m in q_midx[st : min(en, st + max_listed_models)]
                )

    summary_df = pd.DataFrame(
        {
            "entity_id": eids_list,
            "cell_line_max_tpm": max_tpm_arr,
            "cell_line_top_model": top_model_arr,
            "qualifying_cell_lines": [qual_models_map.get(i, "") for i in range(len(eids_list))],
            "cell_line_qualifying_count": [qual_count_map.get(i, 0) for i in range(len(eids_list))],
        }
    ).set_index("entity_id")
    return registry_df, summary_df


__all__ = [
    "CELL_LINE_REGISTRY_COLUMNS",
    "HUMAN_CELL_LINE_POLICY_ID",
    "MAX_OR_SHARE_GE5",
    "build_human_cell_line_artifacts",
    "load_depmap_malignant_models",
]
