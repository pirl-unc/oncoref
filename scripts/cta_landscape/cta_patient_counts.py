# Licensed under the Apache License, Version 2.0.
"""Per-patient CTA prevalence, greedy coverage, and TMB/ICI/burden scatters — pirlygenes parity."""

from __future__ import annotations

import argparse
import colorsys
import json
import math
import re
import textwrap
from collections import Counter
from functools import lru_cache
from pathlib import Path
from typing import NamedTuple

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from oncoref import (
    apd1,
    cancer_types,
    coverage,
    expression,
    incidence,
    source_matrices,
    tmb,
)
from oncoref.coverage import Threshold
from oncoref.figure_export import save_figure

from ._figstyle import (
    Scale,
    add_highlight_args,
    add_style_args,
    apply_style,
    configure_from_args,
    configure_highlight_from_args,
    emphasize_tick_labels,
    fs,
    highlight_codes,
    highlight_display,
    highlight_title_suffix,
    highlighting,
    label_style,
    pct_axis,
    point_style,
    repel_labels,
    row_height,
    scale_axis,
    scale_variants,
)
from ._shared import (
    DEFAULT_CACHE,
    DEFAULT_SAMPLE_QC,
    EXCLUDED_EXPRESSION_COHORTS,
    HISTORICAL_PREPRINT_EXCLUDED_COHORTS,
    HISTORICAL_PREPRINT_SAMPLE_QC,
    apd1_alpha,
    apd1_evidence_n,
    axis_population_note,
    cdna_canonical_to_symbol,
    cdna_member_to_canonical,
    cta_specific_9mer_counts,
    display_label,
    drop_underpowered,
    fold_specific_9mer_weights,
    write_exclusion_policy,
)

THRESHOLDS = [25, 50]
PERCENTILES = [90, 95]
LEAN_THRESHOLDS = [50]
LEAN_PERCENTILES = [90, 95]
LEAN_AXES = ("tmb", "ici", "apd1", "incidence_usa", "mortality_usa")

_CRC_SUBTYPE_POOL = {
    "CRC_MSI": ["COAD_MSI", "READ_MSI"],
    "CRC_MSS": ["COAD_MSS", "READ_MSS"],
}

_FAMILY_PREFIXES = [
    "MAGEA",
    "MAGEB",
    "MAGEC",
    "XAGE",
    "GAGE",
    "PAGE",
    "SPANXN",
    "SPANX",
    "SSX",
    "CTAG",
    "CT45",
    "CT47",
    "CT83",
    "DAZ",
    "SYCP",
    "SYCE",
    "SPATA",
    "CSAG",
    "TSPY",
    "PASD",
    "HORMAD",
    "PRAME",
    "NUTM",
    "GAGE12",
    "LUZP4",
    "ACTL",
    "DPPA",
    "DPEP",
    "TKTL",
    "PHF",
    "SPO",
    "MEIOC",
    "SYCN",
]
_FAMILY_LABEL = {"MAGEA": "MAGE-A", "MAGEB": "MAGE-B", "MAGEC": "MAGE-C"}
_FAMILY_PALETTE = [
    "#e6194B",
    "#3cb44b",
    "#4363d8",
    "#f58231",
    "#911eb4",
    "#42d4f4",
    "#f032e6",
    "#bfef45",
    "#469990",
    "#9A6324",
    "#800000",
    "#808000",
    "#000075",
    "#e6beff",
    "#aaffc3",
    "#ffd8b1",
    "#a9a9a9",
    "#fabed4",
]

_LINEAGE_COLORS = {
    "sarcoma": "#e85d04",
    "embryonal": "#d00000",
    "carcinoma": "#1d4e89",
    "melanoma": "#6a040f",
    "neuroendocrine": "#2a9d8f",
    "heme": "#9d4edd",
    "CNS": "#3a86ff",
    "germ cell": "#ffb703",
    "endocrine": "#588157",
    "other": "#9a9a9a",
}

_BURDEN_COL = {
    ("incidence", "global"): "world_incidence_pct",
    ("incidence", "usa"): "us_incidence_pct",
    ("mortality", "global"): "world_mortality_pct",
    ("mortality", "usa"): "us_mortality_pct",
}


def _display_code(code: str) -> str:
    return cancer_types.format_cancer_code_label(code)


def _resolve_code(code: str) -> str:
    return cancer_types.resolve_cancer_type(code, strict=False) or code


def _axis_value_map(raw: dict) -> dict[str, float]:
    out: dict[str, float] = {}
    for c, v in raw.items():
        if v is not None and pd.notna(v):
            out.setdefault(_resolve_code(str(c)), float(v))
    return out


class _XAxis(NamedTuple):
    short: str
    title: str
    label: str
    log: bool
    values: dict[str, float]
    sweet_x_max: float
    sweet_label: str
    sweet_high: bool = False
    pct: bool = False


@lru_cache(maxsize=1)
def _tmb_axis() -> _XAxis:
    return _XAxis(
        "tmb",
        "TMB",
        "curated tumor mutational burden (mut/Mb)",
        True,
        _axis_value_map(tmb.cancer_tmb()),
        3.0,
        "antigen-rich / mutation-poor",
    )


@lru_cache(maxsize=1)
def _apd1_axis() -> _XAxis:
    return _XAxis(
        "ici",
        "immune-checkpoint (ICI) response",
        "ICI objective response rate",
        False,
        _axis_value_map(apd1.cancer_apd1_response()),
        10.0,
        "",
        pct=True,
    )


@lru_cache(maxsize=1)
def _apd1_axis_strict() -> _XAxis:
    rdf = apd1.cancer_apd1_response_df()
    drop = set(
        rdf.loc[rdf["drug_target"].isin(["PD-L1", "PD-1+CTLA-4"]), "cancer_code"].astype(str)
    )
    raw = {c: v for c, v in apd1.cancer_apd1_response().items() if c not in drop}
    return _XAxis(
        "apd1",
        "anti-PD-1 monotherapy response",
        "anti-PD-1 objective response rate",
        False,
        _axis_value_map(raw),
        10.0,
        "",
        pct=True,
    )


@lru_cache(maxsize=8)
def _burden_axis(metric: str, scope: str) -> _XAxis:
    col = _BURDEN_COL[(metric, scope)]
    burden = incidence.cancer_burden(metric=col)
    raw: dict[str, float] = {}
    for code in cancer_types.cancer_type_registry()["code"].astype(str):
        cat = incidence.burden_category(code)
        pct = burden.get(cat) if cat else None
        if pct is not None and pd.notna(pct):
            raw[code] = float(pct)
    region = "world" if scope == "global" else "US"
    band = (
        "high-incidence / large-population"
        if metric == "incidence"
        else "high-mortality / unmet-need"
    )
    return _XAxis(
        f"{metric}_{scope}",
        f"{region} {metric}",
        f"share of annual cancer {metric}, {region}",
        False,
        _axis_value_map(raw),
        5.0,
        band,
        sweet_high=True,
        pct=True,
    )


def _all_axes(*, full_sweep: bool = False) -> list[_XAxis]:
    axes = [_tmb_axis(), _apd1_axis(), _apd1_axis_strict()] + [
        _burden_axis(m, s) for m in ("incidence", "mortality") for s in ("global", "usa")
    ]
    if full_sweep:
        return axes
    return [a for a in axes if a.short in LEAN_AXES]


def _cta_family(symbol: str) -> str:
    s = symbol.upper()
    for p in _FAMILY_PREFIXES:
        if s.startswith(p):
            return _FAMILY_LABEL.get(p, p)
    stem = re.sub(r"[0-9].*$", "", s)
    return stem if len(stem) >= 3 else s


def _shade(rgb, k: float):
    r, g, b = rgb[:3]
    h, lum, s = colorsys.rgb_to_hls(r, g, b)
    return colorsys.hls_to_rgb(h, min(1.0, max(0.0, lum + k)), s)


def _family_color_map(ctas_ordered):
    ctas = list(dict.fromkeys(ctas_ordered))
    fam_of = {c: _cta_family(c) for c in ctas}
    fam_order = list(dict.fromkeys(fam_of[c] for c in ctas))
    fam_base = {f: _FAMILY_PALETTE[i % len(_FAMILY_PALETTE)] for i, f in enumerate(fam_order)}
    members: dict[str, list[str]] = {}
    for c in ctas:
        members.setdefault(fam_of[c], []).append(c)
    cta_color = {}
    for f, ms in members.items():
        base = mcolors.to_rgb(fam_base[f])
        ks = [0.0] if len(ms) == 1 else [(-0.18 + 0.36 * j / (len(ms) - 1)) for j in range(len(ms))]
        for c, k in zip(ms, ks):
            cta_color[c] = _shade(base, k)
    return cta_color, fam_order, fam_base, members


def _greedy_matrix_coverage(
    sub: pd.DataFrame, cutoff, *, inclusive: bool = False
) -> tuple[list[int], list[float], int]:
    """Co-occurrence-aware greedy marginal new-patient coverage loop."""
    arr = sub.to_numpy(dtype=float)
    n_genes, n_samples = arr.shape
    if n_genes == 0 or n_samples == 0:
        return [], [], n_samples
    if np.ndim(cutoff) == 0:
        hits = (arr >= float(cutoff)) if inclusive else (arr > float(cutoff))
    else:
        cut_arr = np.asarray(cutoff, dtype=float)[None, :]
        hits = (arr >= cut_arr) if inclusive else (arr > cut_arr)
    hits = hits & np.isfinite(arr)
    uncovered = np.ones(n_samples, dtype=bool)
    order: list[int] = []
    cum: list[float] = []
    used = np.zeros(n_genes, dtype=bool)
    covered_count = 0
    while True:
        gains = (hits & uncovered[None, :]).sum(axis=1)
        gains[used] = -1
        best = int(np.argmax(gains))
        gain = int(gains[best])
        if gain <= 0:
            break
        used[best] = True
        uncovered &= ~hits[best]
        covered_count += gain
        order.append(best)
        cum.append(covered_count / n_samples)
    return order, cum, n_samples


def owner_cta_expression(
    ctas: set[str],
    *,
    percentiles: tuple[int, ...] = tuple(PERCENTILES),
    excluded_codes: tuple[str, ...] = tuple(EXCLUDED_EXPRESSION_COHORTS),
    sample_qc: str = DEFAULT_SAMPLE_QC,
) -> tuple[pd.DataFrame, dict[str, list[str]], pd.DataFrame]:
    """Load per-sample CTA matrix + within-sample percentile cutoffs from oncoref source matrices."""
    registry = source_matrices.registry().copy()
    source_labels = registry["source_cohort"].astype(str)
    keep = source_labels.str.startswith("TREEHOUSE_") | registry["cancer_code"].astype(str).isin(
        {"NUTM", "SARC_CHOR"}
    )
    selected = registry.loc[keep & ~registry["cancer_code"].isin(excluded_codes)].sort_values(
        "cancer_code"
    )
    ctas_clean = {str(g).split(".", 1)[0] for g in ctas}
    member_to_canonical = cdna_member_to_canonical()
    canonical_ctas = {member_to_canonical.get(g, g) for g in ctas_clean}
    panel_ids = sorted(
        ctas_clean | {g for g, canon in member_to_canonical.items() if canon in canonical_ctas}
    )

    sample_vectors: dict[str, pd.Series] = {}
    cutoff_rows: dict[str, dict[str, float]] = {}
    cohorts: dict[str, list[str]] = {}

    for row in selected.itertuples(index=False):
        code = str(row.cancer_code)
        source_cohort = str(row.source_cohort)
        frame = expression.per_sample_expression(
            code, normalize="tpm_clean", sample_qc=sample_qc, scope="all"
        )
        id_cols = {"Ensembl_Gene_ID", "Symbol"}
        sample_cols = [c for c in frame.columns if c not in id_cols]
        if "Ensembl_Gene_ID" not in frame.columns or not sample_cols:
            raise ValueError(f"oncoref source matrix {code!r} has no gene/sample data")
        gene_ids = frame["Ensembl_Gene_ID"].astype(str).str.split(".", n=1).str[0]
        values = frame[sample_cols].apply(pd.to_numeric, errors="coerce")
        values.index = gene_ids
        values = values.groupby(level=0, sort=False).sum(min_count=1)

        collapsed_ids = pd.Index(
            [member_to_canonical.get(gene, gene) for gene in values.index],
            name="Ensembl_Gene_ID",
        )
        ranked = values.groupby(collapsed_ids, sort=False).sum(min_count=1)
        namespace = source_matrices.source_sample_namespace(source_cohort)
        cohort_samples: list[str] = []
        for sample in sample_cols:
            public_sample = f"{namespace}::{sample}"
            cohort_samples.append(public_sample)
            if public_sample not in sample_vectors:
                sample_vectors[public_sample] = values[sample].reindex(panel_ids)
                vec = ranked[sample].dropna().to_numpy(dtype=float)
                cutoff_rows[public_sample] = {
                    f"p{q}": float(np.percentile(vec, q)) if len(vec) else np.nan
                    for q in percentiles
                }
        cohorts[code] = list(dict.fromkeys(cohort_samples))

    matrix = pd.DataFrame(sample_vectors)
    matrix.index.name = "Ensembl_Gene_ID"
    cutoffs = pd.DataFrame.from_dict(cutoff_rows, orient="index")
    return matrix, cohorts, cutoffs


def _merge_proteins(mat: pd.DataFrame, ensg_to_sym: dict[str, str]):
    m2c = cdna_member_to_canonical()
    c2s = cdna_canonical_to_symbol()
    row_canon = [m2c.get(str(e).split(".")[0], str(e).split(".")[0]) for e in mat.index]
    merged = mat.groupby(pd.Index(row_canon, name="gene")).sum(min_count=1)
    display = {e: c2s.get(e, ensg_to_sym.get(e, e)) for e in merged.index}
    return merged, display


def _add_crc_subtype_cohorts(cohorts: dict[str, list[str]]) -> dict[str, list[str]]:
    for agg, members in _CRC_SUBTYPE_POOL.items():
        pooled, seen = [], set()
        for m in members:
            for s in cohorts.get(m, []):
                if s not in seen:
                    seen.add(s)
                    pooled.append(s)
        if pooled:
            cohorts[agg] = pooled
        for m in members:
            cohorts.pop(m, None)
    return cohorts


def _add_aggregate_cohorts(cohorts: dict[str, list[str]]) -> dict[str, list[str]]:
    for agg, members in cancer_types.cohort_aggregates().items():
        if agg in cohorts:
            continue
        pooled, seen, present = [], set(), 0
        for m in members:
            if m in cohorts:
                present += 1
                for s in cohorts[m]:
                    if s not in seen:
                        seen.add(s)
                        pooled.append(s)
        if present >= 2 and pooled:
            cohorts[agg] = pooled
    return cohorts


@lru_cache(maxsize=1)
def _subtype_collapse_map() -> dict[str, str]:
    out: dict[str, str] = {}
    for agg, members in cancer_types.cohort_aggregates().items():
        if agg == "SARC":
            continue
        for m in members:
            out[m] = agg
    for c in cancer_types.cancer_type_registry()["code"].astype(str):
        if c.count("_") >= 2 and c not in out:
            out[c] = "_".join(c.split("_")[:2])
    return out


def _add_subtype_intermediates(cohorts: dict[str, list[str]]) -> dict[str, list[str]]:
    leaves_of: dict[str, list[str]] = {}
    for leaf, inter in _subtype_collapse_map().items():
        leaves_of.setdefault(inter, []).append(leaf)
    for inter, leaves in leaves_of.items():
        if inter in cohorts:
            continue
        pooled, seen = [], set()
        for lf in leaves:
            for s in cohorts.get(lf, []):
                if s not in seen:
                    seen.add(s)
                    pooled.append(s)
        if pooled:
            cohorts[inter] = pooled
    return cohorts


def burden_sample_cohorts(cohorts: dict[str, list[str]]):
    categories: dict[str, set[str]] = {}
    members: dict[str, list[str]] = {}
    sample_categories: dict[str, str] = {}
    for code, samples in cohorts.items():
        category = incidence.burden_category(code)
        if category is None:
            raise ValueError(f"no burden category for source cohort {code!r}")
        members.setdefault(category, []).append(code)
        selected = categories.setdefault(category, set())
        for sample in samples:
            previous = sample_categories.setdefault(sample, category)
            if previous != category:
                raise ValueError(
                    f"sample {sample!r} spans burden categories {previous!r}/{category!r}"
                )
            selected.add(sample)
    return {c: sorted(s) for c, s in categories.items()}, members


def _symbols_for_index(index, ensg_to_sym: dict[str, str]) -> pd.Index:
    return pd.Index([str(ensg_to_sym.get(str(ensg), ensg)) for ensg in index])


def _mage_mask(index, ensg_to_sym: dict[str, str]):
    return (
        _symbols_for_index(index, ensg_to_sym)
        .str.upper()
        .str.startswith(("MAGEA", "MAGEB", "MAGEC"))
    )


def per_cohort_counts(
    mat: pd.DataFrame,
    cohorts: dict[str, list[str]],
    ensg_to_sym: dict[str, str],
    pctile_cutoffs: pd.DataFrame | None = None,
) -> pd.DataFrame:
    rows = []
    for code, samples in cohorts.items():
        cols = [s for s in samples if s in mat.columns]
        if not cols:
            continue
        sub = mat[cols]
        n = len(cols)
        pcuts = {}
        if pctile_cutoffs is not None:
            for q in PERCENTILES:
                pcuts[q] = Threshold("percentile", q).cutoff(cols, pctile_cutoffs)
        for ensg in mat.index:
            vals = sub.loc[ensg].to_numpy(dtype=float)
            n_available = int(np.isfinite(vals).sum())
            rec: dict[str, object] = {
                "cancer_code": code,
                "n_samples": n,
                "n_available": n_available,
                "normalization": "tpm_clean",
                "Ensembl_Gene_ID": ensg,
                "Symbol": ensg_to_sym.get(str(ensg), str(ensg)),
            }
            for t in THRESHOLDS:
                k = int(Threshold("tpm", t).compare(vals).sum())
                rec[f"n_gt{t}"] = k
                rec[f"pct_gt{t}"] = round(100 * k / n_available, 2) if n_available else np.nan
            for q, cut in pcuts.items():
                k = int(Threshold("percentile", q).compare(vals, cut).sum())
                rec[f"n_p{q}"] = k
                available = int((np.isfinite(vals) & np.isfinite(cut)).sum())
                rec[f"n_available_p{q}"] = available
                rec[f"pct_p{q}"] = round(100 * k / available, 2) if available else np.nan
            rows.append(rec)
    return pd.DataFrame(rows)


def per_cohort_union_counts(
    mat: pd.DataFrame,
    cohorts: dict[str, list[str]],
    ensg_to_sym: dict[str, str],
    pctile_cutoffs: pd.DataFrame | None = None,
) -> pd.DataFrame:
    is_mage = _mage_mask(mat.index, ensg_to_sym)
    thresholds = [Threshold("tpm", t) for t in THRESHOLDS]
    if pctile_cutoffs is not None:
        thresholds += [Threshold("percentile", q) for q in PERCENTILES]
    rows = []
    for code, samples in cohorts.items():
        cols = list(dict.fromkeys(s for s in samples if s in mat.columns))
        if not cols:
            continue
        values = mat[cols].to_numpy(dtype=float)
        rec: dict[str, object] = {
            "cancer_code": code,
            "n_samples": len(cols),
            "normalization": "tpm_clean",
        }
        for suffix, panel in (("", values), ("_nomage", values[~is_mage])):
            complete = np.isfinite(panel).all(axis=0)
            for threshold in thresholds:
                cutoff = threshold.cutoff(cols, pctile_cutoffs)
                positive = threshold.compare(panel, cutoff).any(axis=0)
                known_negative = complete & np.isfinite(cutoff)
                key = threshold.count_suffix + suffix
                rec[f"n_any_{key}"] = int(positive.sum())
                rec[f"n_unknown_{key}"] = int((~positive & ~known_negative).sum())
        rows.append(rec)
    return pd.DataFrame(rows)


@lru_cache(maxsize=1)
def _registry_family_map() -> dict[str, str]:
    df = cancer_types.cancer_type_registry()
    fam = {str(r.code): str(r.family) for r in df.itertuples()}
    for agg, members in cancer_types.cohort_aggregates().items():
        if agg not in fam:
            for m in members:
                if m in fam:
                    fam[agg] = fam[m]
                    break
    for leaf, inter in _subtype_collapse_map().items():
        if inter not in fam and leaf in fam:
            fam[inter] = fam[leaf]
    return fam


def _lineage_group(family: str) -> str:
    f = (family or "").lower()
    if f == "sarcoma":
        return "sarcoma"
    if f == "embryonal":
        return "embryonal"
    if f == "melanoma":
        return "melanoma"
    if "neuroendocrine" in f:
        return "neuroendocrine"
    if f.startswith("heme"):
        return "heme"
    if f == "cns":
        return "CNS"
    if f == "germ-cell":
        return "germ cell"
    if f == "endocrine":
        return "endocrine"
    if f.startswith("carcinoma"):
        return "carcinoma"
    return "other"


def _select_codes(cohorts, val_map, exclude, collapse_subtypes):
    agg = set(cancer_types.cohort_aggregates().keys())
    collapse = _subtype_collapse_map() if collapse_subtypes else {}
    intermediates = set(collapse.values())
    inter_x: dict[str, float] = {}
    for inter in intermediates:
        num = den = 0.0
        for leaf, tgt in collapse.items():
            if tgt != inter:
                continue
            x = val_map.get(_resolve_code(leaf))
            n = len(cohorts.get(leaf, []))
            if x is not None and n > 0:
                num += x * n
                den += n
        if den:
            inter_x[inter] = num / den
    out = []
    for code in cohorts:
        if code in exclude:
            continue
        if collapse_subtypes:
            if code in collapse:
                continue
            if code in intermediates:
                x = inter_x.get(code)
            elif code in agg:
                continue
            else:
                x = val_map.get(_resolve_code(code))
        else:
            if code in agg:
                continue
            x = val_map.get(_resolve_code(code))
        if x is None:
            continue
        out.append((code, x))
    return out


def _scatter_points(fig, ax, xs, ys, pts, color_by, alphas=None):
    if color_by is None:
        fam = _registry_family_map()
        groups = [_lineage_group(fam.get(c, "")) for c, *_ in pts]
        codes = [c for c, *_ in pts]
        if highlighting():
            styled = [point_style(c, _LINEAGE_COLORS[g], size=34) for c, g in zip(codes, groups)]
            ax.scatter(
                xs,
                ys,
                s=[st[2] for st in styled],
                c=[st[0] for st in styled],
                alpha=[
                    st[1] * (alphas[i] if alphas is not None else 1.0)
                    for i, st in enumerate(styled)
                ],
                edgecolor=[st[5] for st in styled],
                linewidth=[st[4] for st in styled],
                zorder=3,
            )
        else:
            ax.scatter(
                xs,
                ys,
                s=34,
                c=[_LINEAGE_COLORS[g] for g in groups],
                alpha=0.9 if alphas is None else alphas,
                edgecolor="white",
                linewidth=0.4,
                zorder=3,
            )
        present = [g for g in _LINEAGE_COLORS if g in set(groups)]
        handles = [
            Line2D(
                [0],
                [0],
                marker="o",
                linestyle="",
                markersize=6,
                markerfacecolor=_LINEAGE_COLORS[g],
                markeredgecolor="white",
                label=g,
            )
            for g in present
        ]
        ax.legend(
            handles=handles,
            loc="center left",
            bbox_to_anchor=(1.01, 0.5),
            fontsize=fs(7),
            title="lineage",
            frameon=False,
        )
        return
    cvals = [color_by.values.get(_resolve_code(c)) for c, *_ in pts]
    gx = [x for x, v in zip(xs, cvals) if v is None]
    gy = [y for y, v in zip(ys, cvals) if v is None]
    if gx:
        ax.scatter(
            gx,
            gy,
            s=30,
            c="#dddddd",
            edgecolor="white",
            linewidth=0.4,
            zorder=2,
            label=f"no {color_by.short}",
        )
        ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.92), fontsize=fs(7), frameon=False)
    hx = [x for x, v in zip(xs, cvals) if v is not None]
    hy = [y for y, v in zip(ys, cvals) if v is not None]
    hc = [v for v in cvals if v is not None]
    if hx:
        sc = ax.scatter(
            hx, hy, s=40, c=hc, cmap="viridis", edgecolor="white", linewidth=0.4, zorder=3
        )
        cb = fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.02)
        cb.set_label(color_by.label)


def _xlim(xs, xaxis: _XAxis, *, log: bool | None = None):
    if xaxis.log if log is None else log:
        return min(xs) * 0.7, max(xs) * 1.5
    pad = max(1.0, 0.04 * (max(xs) - min(xs)))
    return min(xs) - pad, max(xs) + pad


def _scale_note(notes, scale_stem: str) -> str:
    parts = [n for n in notes if n and (scale_stem or "symlog" in n)]
    return "; ".join(parts)


def _highlight_footnote(fig) -> None:
    if not highlighting():
        return
    lines = []
    for code in highlight_codes():
        note = axis_population_note(code)
        if note:
            lines += textwrap.wrap(note, width=110)
    if lines:
        fig.text(
            0.01, -0.015, "\n".join(lines), fontsize=fs(7), color="0.35", va="top", linespacing=1.4
        )


def _cohort_on_matrix(mat: pd.DataFrame, cols: list[str], thr: Threshold, pctile_cutoffs):
    return thr.hits(mat[cols].to_numpy(dtype=float), cols, pctile_cutoffs)


def _mean_ctas_per_sample(mat, cols, thr, pctile_cutoffs) -> float:
    on = _cohort_on_matrix(mat, cols, thr, pctile_cutoffs)
    return float(on.sum(axis=0).mean())


def _mean_total_cta_tpm(mat, cols, thr, pctile_cutoffs) -> float:
    on = _cohort_on_matrix(mat, cols, thr, pctile_cutoffs)
    vals = np.where(on, mat[cols].to_numpy(dtype=float), 0.0).astype(np.float64)
    return float(vals.sum(axis=0).mean())


def _mean_specific_9mer_load(weights: np.ndarray):
    def value_fn(mat, cols, thr, pctile_cutoffs) -> float:
        on = _cohort_on_matrix(mat, cols, thr, pctile_cutoffs)
        return float((on * weights[:, None]).sum(axis=0).mean())

    return value_fn


class _Runner:
    def __init__(
        self,
        fig_dir: Path,
        *,
        cache_dir: Path = DEFAULT_CACHE,
        apd1_min_n: float = 0.0,
        full_sweep: bool = False,
        scale_sweep: bool = False,
    ) -> None:
        self.fig_dir = fig_dir
        self.cache_dir = cache_dir
        self.apd1_min_n = apd1_min_n
        self.full_sweep = full_sweep
        self.scale_sweep = scale_sweep
        self._cov_memo: dict = {}

    def _out_path(self, group: str, name: str) -> Path:
        d = self.fig_dir / group
        d.mkdir(parents=True, exist_ok=True)
        return d / f"{name}.png"

    def greedy_coverage(
        self, mat: pd.DataFrame, samples: list[str], thr: Threshold | float, pctile_cutoffs=None
    ) -> tuple[list[int], list[float], int]:
        cols = [s for s in samples if s in mat.columns]
        slug = thr.slug if isinstance(thr, Threshold) else str(thr)
        key = (tuple(cols), slug)
        if key in self._cov_memo:
            return self._cov_memo[key]
        if isinstance(thr, Threshold):
            cut = thr.cutoff(cols, pctile_cutoffs)
            inclusive = thr.kind == "percentile"
        else:
            cut = float(thr)
            inclusive = False
        out = _greedy_matrix_coverage(mat[cols], cut, inclusive=inclusive)
        self._cov_memo[key] = out
        return out

    def _filter_response_points(self, pts, xaxis: _XAxis):
        if xaxis.short not in {"ici", "apd1"} or self.apd1_min_n <= 0:
            return pts
        values = {_resolve_code(p[0]): p[3] for p in pts}
        kept, _, _ = drop_underpowered(
            values, min_n=self.apd1_min_n, n_map=_axis_value_map(apd1_evidence_n())
        )
        return [p for p in pts if _resolve_code(p[0]) in kept]

    def _render_stacked_coverage(
        self,
        rows,
        thr: Threshold,
        *,
        view: str = "all",
        max_label_segments: int = 8,
        min_label_pct: float = 3.0,
    ) -> None:
        apply_style()
        tot: Counter[str] = Counter()
        for r in rows:
            for sym, marg in r["segs"]:
                tot[sym] += marg
        cta_color, fam_order, fam_base, _ = _family_color_map([c for c, _ in tot.most_common()])

        shown = rows[-20:] if view == "top20" else rows[:20] if view == "bottom20" else rows
        present = {_cta_family(sym) for row in shown for sym, _ in row["segs"]}
        families = [f for f in fam_order if f in present]
        ncol = 1 if view == "all" else max(1, math.ceil(len(families) / 32))
        legend_rows = math.ceil(len(families) / ncol)
        legend_width = max(1.8, 1.4 * ncol)
        hgt = max(8.5, len(shown) * row_height(0.28), legend_rows * fs(16) / 72 + 1.5)
        fig, (ax, key_ax) = plt.subplots(
            1, 2, figsize=(13 + legend_width, hgt), gridspec_kw={"width_ratios": [11, legend_width]}
        )
        key_ax.axis("off")
        labels = [f"{_display_code(r['code'])}  (n={r['n']})" for r in shown]
        segment_labels = []
        for y, r in enumerate(shown):
            left = 0.0
            for j, (sym, marg) in enumerate(r["segs"]):
                ax.barh(
                    y,
                    marg,
                    left=left,
                    color=cta_color.get(sym, "#cccccc"),
                    edgecolor="white",
                    linewidth=0.3,
                )
                if ((marg >= min_label_pct and j < max_label_segments) or j == 0) and marg >= 1.5:
                    rgb = cta_color.get(sym, (0.8, 0.8, 0.8))
                    luminance = float(np.dot(rgb[:3], [0.2126, 0.7152, 0.0722]))
                    lbl = ax.text(
                        left + marg / 2,
                        y,
                        display_label(sym),
                        va="center",
                        ha="center",
                        fontsize=fs(4.5 if view == "all" else 7),
                        clip_on=True,
                        color="white" if luminance < 0.48 else "black",
                    )
                    segment_labels.append((lbl, left, marg))
                left += marg
            if not r["segs"]:
                ax.text(0.3, y, "0% observed", va="center", fontsize=fs(7), color="0.4")
        ax.set_yticks(range(len(shown)))
        ax.set_yticklabels(labels, fontsize=fs(7 if view == "all" else 10))
        ax.set_ylim(-0.7, len(shown) - 0.3)
        emphasize_tick_labels(ax, "y", [r["code"] for r in shown])
        ax.set_xlabel(f"Patients with ≥1 CTA RNA feature {thr.xlabel}")
        xmax = (
            max(5, math.ceil(max(r["peak"] for r in shown) / 10) * 10)
            if view == "bottom20"
            else 100
        )
        ax.set_xlim(0, xmax)
        pct_axis(ax, "x")
        ax.grid(axis="x", alpha=0.3)
        handles = [Patch(color=fam_base[f], label=f) for f in families]
        if handles:
            key_ax.legend(
                handles=handles,
                loc="center left",
                fontsize=fs(9),
                title="Antigen family",
                title_fontsize=fs(10),
                ncol=ncol,
                handlelength=1.3,
                labelspacing=0.4,
                columnspacing=1.2,
                borderaxespad=0,
                frameon=False,
            )
        view_title = {
            "all": "",
            "top20": "\nTop 20 cancer types by observed patient coverage",
            "bottom20": f"\nBottom 20 cancer types by observed patient coverage (expanded 0–{xmax:g}% axis)",
        }[view]
        ax.set_title(
            f"CTA coverage by cancer type, by each CTA's new-patient share ({thr.xlabel}){view_title}",
            fontsize=fs(11),
        )
        fig.text(
            0.02,
            0.012,
            "Each segment adds previously uncovered patients; CTAs enter greedily by greatest new-patient gain. "
            "Colors group antigen families; shades distinguish members.\n"
            f"{len(shown)} of {len(rows)} measured cohorts shown; n is the cohort sample count. "
            "Coverage is observed: missing measurements cannot add hits, and parent/subtype cohorts may overlap.",
            fontsize=fs(8),
            color="0.35",
            va="bottom",
            linespacing=1.5,
        )
        fig.tight_layout(rect=(0, max(0.035, 0.6 / hgt), 1, 1))
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        for lbl, left, width in segment_labels:
            available = (
                ax.transData.transform((left + width, 0))[0] - ax.transData.transform((left, 0))[0]
            )
            if lbl.get_window_extent(renderer).width + 4 > available:
                lbl.set_visible(False)
        stem = thr.slug + (f"_{view}" if view != "all" else "")
        save_figure(fig, self._out_path("cta_stacked_coverage", stem), dpi=600)
        plt.close(fig)

    def stacked_coverage_bars(self, mat, cohorts, ensg_to_sym, thr: Threshold, pctile_cutoffs=None):
        rows = []
        for code in cohorts:
            order, cum, n = self.greedy_coverage(mat, cohorts[code], thr, pctile_cutoffs)
            cols = [s for s in cohorts[code] if s in mat.columns]
            if not n or not np.isfinite(mat[cols].to_numpy(dtype=float)).any():
                continue
            segs, prev = [], 0.0
            for i, idx in enumerate(order):
                sym = ensg_to_sym.get(str(mat.index[idx]), str(mat.index[idx]))
                marg = (cum[i] - prev) * 100
                prev = cum[i]
                if marg > 0:
                    segs.append((sym, marg))
            rows.append({"code": code, "n": n, "peak": cum[-1] * 100 if cum else 0.0, "segs": segs})
        rows.sort(key=lambda r: (r["peak"], r["code"]))
        if not rows:
            return
        self._out_path("cta_stacked_coverage", thr.slug).with_suffix(
            ".composition.json"
        ).write_text(
            json.dumps({"threshold": thr.slug, "rows": rows}, indent=2) + "\n", encoding="utf-8"
        )
        self._render_stacked_coverage(rows, thr)
        if thr.slug in {"p90", "p95"} and len(rows) > 20:
            for view in ("top20", "bottom20"):
                self._render_stacked_coverage(rows, thr, view=view)

    def cta_vs_x(
        self,
        mat,
        cohorts,
        thr: Threshold,
        pctile_cutoffs=None,
        *,
        xaxis: _XAxis,
        exclude=frozenset(),
        slug_suffix: str = "",
        collapse_subtypes: bool = False,
        color_by: _XAxis | None = None,
    ) -> None:
        apply_style()
        plan = _select_codes(cohorts, xaxis.values, exclude, collapse_subtypes)
        pts = []
        for code, val in plan:
            cols = [s for s in cohorts[code] if s in mat.columns]
            if not cols or not np.isfinite(mat[cols].to_numpy(dtype=float)).any():
                continue
            _, cum, n = self.greedy_coverage(mat, cohorts[code], thr, pctile_cutoffs)
            if not n:
                continue
            pts.append((code, n, cum[-1] * 100 if cum else 0.0, val))
        pts = [p for p in pts if np.isfinite(p[2]) and np.isfinite(p[3])]
        pts = self._filter_response_points(pts, xaxis)
        if not pts:
            return
        xs = [p[3] for p in pts]
        ys = [p[2] for p in pts]
        slug_dir = f"cta_coverage_vs_{xaxis.short}"
        if color_by is not None:
            slug_dir += f"_colorby_{color_by.short}"
        default_scale = Scale("log" if xaxis.log else "lin", "lin")

        def _render(scale: Scale, scale_stem: str):
            fig, ax = plt.subplots(figsize=(13, 8))
            x_note = scale_axis(ax, "x", scale.x, xs, lin_limits=_xlim(xs, xaxis, log=False))
            x_lo, x_hi = ax.get_xlim()
            y_note = scale_axis(ax, "y", scale.y, ys, lin_limits=(-2.5, 105))
            _, y_top = ax.get_ylim()

            sweet_cov = 50.0
            if xaxis.sweet_label:
                if xaxis.sweet_high:
                    band_x, ha = [xaxis.sweet_x_max, x_hi], "right"
                    label_x = x_hi - 0.01 * (x_hi - x_lo)
                else:
                    band_x = [x_lo, xaxis.sweet_x_max]
                    label_x = x_lo * 1.08 if scale.x == "log" else x_lo + 0.01 * (x_hi - x_lo)
                    ha = "left"
                ax.fill_between(band_x, sweet_cov, y_top, color="#ffd166", alpha=0.18, zorder=0)
                ax.text(
                    label_x,
                    sweet_cov + 0.85 * (y_top - sweet_cov),
                    xaxis.sweet_label,
                    fontsize=fs(8),
                    va="top",
                    ha=ha,
                    color="#9c6f00",
                    style="italic",
                )
            _scatter_points(fig, ax, xs, ys, pts, color_by)
            ax.set_xlabel(xaxis.label)
            ax.set_ylabel(f"Patients with ≥1 CTA RNA feature {thr.xlabel}")
            pct_axis(ax, "y")
            if xaxis.pct:
                pct_axis(ax, "x")
            ax.grid(alpha=0.3, which="both")
            texts = [
                ax.text(
                    val,
                    cov,
                    highlight_display(_display_code(code)),
                    fontsize=label_style(code)[0],
                    color=label_style(code)[1],
                    fontweight=label_style(code)[2],
                    alpha=label_style(code)[3],
                    zorder=4,
                )
                for code, _n, cov, val in pts
            ]
            repel_labels(texts, ax=ax, xs=xs, ys=ys)
            scale_note = _scale_note((x_note, y_note), scale_stem)
            ax.set_title(
                f"CTA coverage vs {xaxis.title} by cancer type{highlight_title_suffix()} "
                f"({thr.xlabel}, n={len(pts)} cohorts)" + (f"\n{scale_note}" if scale_note else ""),
                fontsize=fs(10),
            )
            _highlight_footnote(fig)
            fig.tight_layout()
            save_figure(
                fig, self._out_path(slug_dir, f"{thr.slug}{slug_suffix}{scale_stem}"), dpi=300
            )
            plt.close(fig)

        for sc in scale_variants(default_scale, self.scale_sweep):
            _render(sc, "" if sc == default_scale else f"_{sc.slug}")

    def metric_vs_x(
        self,
        mat,
        cohorts,
        thr: Threshold,
        value_fn,
        ylabel: str,
        slug_base: str,
        *,
        pctile_cutoffs=None,
        xaxis: _XAxis,
        exclude=frozenset(),
        slug_suffix: str = "",
        log_y: bool = False,
        collapse_subtypes: bool = False,
        color_by: _XAxis | None = None,
    ) -> None:
        apply_style()
        plan = _select_codes(cohorts, xaxis.values, exclude, collapse_subtypes)
        pts = []
        for code, val in plan:
            cols = [s for s in cohorts[code] if s in mat.columns]
            if not cols:
                continue
            pts.append((code, len(cols), value_fn(mat, cols, thr, pctile_cutoffs), val))
        pts = [p for p in pts if np.isfinite(p[2]) and np.isfinite(p[3])]
        pts = self._filter_response_points(pts, xaxis)
        if not pts:
            return
        xs = [p[3] for p in pts]
        ys = [p[2] for p in pts]
        slug = f"{slug_base}_vs_{xaxis.short}"
        if color_by is not None:
            slug += f"_colorby_{color_by.short}"
        default_scale = Scale("log" if xaxis.log else "lin", "log" if log_y else "lin")

        def _render(scale: Scale, scale_stem: str):
            fig, ax = plt.subplots(figsize=(13, 8))
            x_note = scale_axis(ax, "x", scale.x, xs, lin_limits=_xlim(xs, xaxis, log=False))
            finite = [y for y in ys if np.isfinite(y)]
            top = max(finite) if finite else 0.0
            y_note = scale_axis(
                ax, "y", scale.y, ys, lin_limits=(0, top * 1.08 if top > 0 else 1.0)
            )
            _scatter_points(fig, ax, xs, ys, pts, color_by)
            ax.set_xlabel(xaxis.label)
            ax.set_ylabel(ylabel)
            if xaxis.pct:
                pct_axis(ax, "x")
            ax.grid(alpha=0.3, which="both")
            texts = [
                ax.text(
                    val,
                    y,
                    highlight_display(_display_code(code)),
                    fontsize=label_style(code)[0],
                    color=label_style(code)[1],
                    fontweight=label_style(code)[2],
                    alpha=label_style(code)[3],
                    zorder=4,
                )
                for code, _n, y, val in pts
            ]
            repel_labels(texts, ax=ax, xs=xs, ys=ys)
            scale_note = _scale_note((x_note, y_note), scale_stem)
            ax.set_title(
                f"{ylabel} vs {xaxis.title} by cancer type{highlight_title_suffix()} "
                f"({thr.xlabel}, n={len(pts)} cohorts)" + (f"\n{scale_note}" if scale_note else ""),
                fontsize=fs(10),
            )
            _highlight_footnote(fig)
            fig.tight_layout()
            save_figure(fig, self._out_path(slug, f"{thr.slug}{slug_suffix}{scale_stem}"), dpi=300)
            plt.close(fig)

        for sc in scale_variants(default_scale, self.scale_sweep):
            _render(sc, ("_logy" if log_y else "") if sc == default_scale else f"_{sc.slug}")

    def tmb_vs_apd1_context(self) -> None:
        apply_style()
        tmb_vals, apd1_all = _tmb_axis().values, _apd1_axis().values
        apd1_all = {
            c: v
            for c, v in apd1_all.items()
            if c in tmb_vals and np.isfinite(v) and np.isfinite(tmb_vals[c])
        }
        n_map = apd1_evidence_n()
        apd1_kept, dropped, _ = drop_underpowered(apd1_all, min_n=self.apd1_min_n, n_map=n_map)
        pts = [(c, 0, apd1_kept[c], tmb_vals[c]) for c in apd1_kept if c in tmb_vals]
        if not pts:
            return
        xs = [p[3] for p in pts]
        ys = [p[2] for p in pts]
        alphas = [apd1_alpha(n_map.get(c)) for c, *_ in pts]
        for scale in scale_variants(Scale("log", "lin"), True):
            fig, ax = plt.subplots(figsize=(13, 8))
            x_note = scale_axis(ax, "x", scale.x, xs, lin_limits=_xlim(xs, _tmb_axis(), log=False))
            y_note = scale_axis(ax, "y", scale.y, ys, lin_limits=(0, max(ys) * 1.08), unit="%")
            _scatter_points(fig, ax, xs, ys, pts, None, alphas=alphas)
            ax.set_xlabel(_tmb_axis().label)
            ax.set_ylabel(_apd1_axis().label)
            pct_axis(ax, "y")
            ax.grid(alpha=0.3, which="both")
            texts = [
                ax.text(
                    x,
                    y,
                    highlight_display(_display_code(c)),
                    fontsize=label_style(c)[0],
                    color=label_style(c)[1],
                    fontweight=label_style(c)[2],
                    alpha=label_style(c)[3],
                    zorder=4,
                )
                for c, _n, y, x in pts
            ]
            repel_labels(texts, ax=ax, xs=xs, ys=ys)
            drop_note = (
                f"; {len(dropped)} thin cohort(s) dropped at n<{self.apd1_min_n:g}"
                if dropped
                else ""
            )
            sub = "; ".join(
                n for n in ("opacity = evaluable patients behind the ORR", x_note, y_note) if n
            )
            ax.set_title(
                f"ICI response vs TMB by cancer type{highlight_title_suffix()} "
                f"(n={len(pts)} cohorts{drop_note})\n" + "\n".join(textwrap.wrap(sub, width=88)),
                fontsize=fs(10),
            )
            _highlight_footnote(fig)
            fig.tight_layout()
            save_figure(fig, self._out_path("ici_vs_tmb", scale.slug), dpi=300)
            plt.close(fig)

    def core_plots(
        self, mat, cohorts, counts, ensg_to_sym, threshold: int = 50, focus: str = "GBM"
    ):
        apply_style()
        tcol = f"n_gt{threshold}"
        pcol = f"pct_gt{threshold}"
        piv = counts.pivot_table(index="Symbol", columns="cancer_code", values=tcol, fill_value=0)
        top_ctas = piv.sum(axis=1).sort_values(ascending=False).head(40).index
        top_cohorts = piv.sum(axis=0).sort_values(ascending=False).index
        piv = piv.loc[top_ctas, top_cohorts]
        fig, ax = plt.subplots(
            figsize=(
                max(10, len(top_cohorts) * row_height(0.34)),
                max(8, len(top_ctas) * row_height(0.26)),
            )
        )
        im = ax.imshow(piv.to_numpy(), aspect="auto", cmap="magma")
        ax.set_xticks(range(len(piv.columns)))
        ax.set_xticklabels([_display_code(c) for c in piv.columns], rotation=90, fontsize=fs(6))
        emphasize_tick_labels(ax, "x", list(piv.columns))
        ax.set_yticks(range(len(piv.index)))
        ax.set_yticklabels([display_label(s) for s in piv.index], fontsize=fs(6))
        ax.set_title(f"# patients expressing each CTA (> {threshold} TPM)", fontsize=fs(9))
        fig.colorbar(im, ax=ax, shrink=0.5, label="patients")
        fig.tight_layout()
        save_figure(fig, self._out_path("cta_patient_count_heatmap", f"t{threshold}"), dpi=300)
        plt.close(fig)

        pivp = counts.pivot(index="Symbol", columns="cancer_code", values=pcol).loc[
            top_ctas, top_cohorts
        ]
        fig, ax = plt.subplots(
            figsize=(
                max(10, len(top_cohorts) * row_height(0.34)),
                max(8, len(top_ctas) * row_height(0.26)),
            )
        )
        im = ax.imshow(pivp.to_numpy(), aspect="auto", cmap="viridis")
        ax.set_xticks(range(len(pivp.columns)))
        ax.set_xticklabels([_display_code(c) for c in pivp.columns], rotation=90, fontsize=fs(6))
        emphasize_tick_labels(ax, "x", list(pivp.columns))
        ax.set_yticks(range(len(pivp.index)))
        ax.set_yticklabels([display_label(s) for s in pivp.index], fontsize=fs(6))
        ax.set_title(f"% of cohort expressing each CTA (> {threshold} TPM)", fontsize=fs(9))
        fig.colorbar(im, ax=ax, shrink=0.5, label="% patients")
        fig.tight_layout()
        save_figure(fig, self._out_path("cta_patient_pct_heatmap", f"t{threshold}"), dpi=300)
        plt.close(fig)

        # Focus cohort bar
        fc = counts[counts["cancer_code"] == focus].sort_values(pcol, ascending=False)
        fc = fc[fc[pcol] > 0].head(35)
        if len(fc):
            fig, ax = plt.subplots(figsize=(10, max(4, len(fc) * row_height(0.28))))
            ax.barh([display_label(s) for s in fc["Symbol"]], fc[pcol], color="#b5179e")
            ax.invert_yaxis()
            ax.set_xlabel(f"{_display_code(focus)} patients > {threshold} TPM")
            pct_axis(ax, "x")
            n = int(fc["n_samples"].iloc[0])
            ax.set_title(
                f"{_display_code(focus)}: CTA expression breadth (> {threshold} TPM, n={n})",
                fontsize=fs(10),
            )
            for y, (p, k) in enumerate(zip(fc[pcol], fc[tcol])):
                ax.text(p, y, f" {k}", va="center", fontsize=fs(6))
            fig.tight_layout()
            save_figure(fig, self._out_path("cta_pct_bar", f"{focus}_t{threshold}"), dpi=300)
            plt.close(fig)

        # Multi-cohort greedy coverage curves
        curves = []
        for code in cohorts:
            _, cum, n = self.greedy_coverage(mat, cohorts[code], float(threshold))
            if cum:
                curves.append((code, n, cum))
        curves.sort(key=lambda t: t[2][-1], reverse=True)
        keep = curves[:24]
        if focus in {c for c, _, _ in curves} and focus not in {c for c, _, _ in keep}:
            keep += [t for t in curves if t[0] == focus]
        cmap = matplotlib.colormaps["tab20"]
        fig, ax = plt.subplots(figsize=(11, 7))
        for i, (code, n, cum) in enumerate(keep):
            ax.plot(
                range(1, len(cum) + 1),
                [c * 100 for c in cum],
                marker="o",
                ms=2,
                lw=1.1,
                color=cmap(i % 20),
                label=f"{_display_code(code)} (n={n})",
            )
        max_x = max(len(cum) for _, _, cum in keep) + 1
        ax.set_xlabel("# CTA RNA features in panel")
        ax.set_ylabel(f"Patients with ≥1 CTA RNA feature > {threshold} TPM")
        ax.set_title(
            f"CTA panel coverage by cancer type (> {threshold} TPM; top {len(keep)} cohorts)",
            fontsize=fs(10),
        )
        ax.set_xlim(0, max_x)
        ax.set_ylim(0, 100)
        pct_axis(ax, "y")
        ax.legend(fontsize=fs(6), ncol=3, loc="lower right")
        ax.grid(alpha=0.3)
        fig.tight_layout()
        save_figure(fig, self._out_path("cta_coverage_curves", f"t{threshold}"), dpi=300)
        plt.close(fig)


def run(
    run_dir: Path,
    *,
    cache_dir: Path = DEFAULT_CACHE,
    threshold: int = 50,
    focus: str = "GBM",
    full_sweep: bool = False,
    scale_sweep: bool = False,
    apd1_min_n: float = 0.0,
    tables_only: bool = False,
    excluded_codes: tuple[str, ...] = tuple(EXCLUDED_EXPRESSION_COHORTS),
    sample_qc: str = DEFAULT_SAMPLE_QC,
) -> dict[str, object]:
    run_dir.mkdir(parents=True, exist_ok=True)
    cache_dir.mkdir(parents=True, exist_ok=True)
    excluded_map = {
        code: HISTORICAL_PREPRINT_EXCLUDED_COHORTS.get(
            code, {"reason": "Excluded by caller configuration."}
        )
        for code in excluded_codes
    }
    write_exclusion_policy(run_dir, excluded_cohorts=excluded_map, sample_qc=sample_qc)

    ensg_to_sym = coverage.cta_gene_id_to_name()
    ctas = set(ensg_to_sym)
    print(
        f"[cta_patient_counts] loading per-sample matrices for {len(ctas)} CTA gene loci "
        f"(sample_qc={sample_qc}, excluded={list(excluded_codes)})...",
        flush=True,
    )
    mat, cohorts, pctile_cuts = owner_cta_expression(
        ctas, excluded_codes=excluded_codes, sample_qc=sample_qc
    )
    burden_cohorts, burden_members = burden_sample_cohorts(cohorts)
    cohorts = _add_crc_subtype_cohorts(cohorts)
    cohorts = _add_aggregate_cohorts(cohorts)
    if "CRC" in cohorts:
        for organ in ("COAD", "READ"):
            cohorts.pop(organ, None)
    cohorts = _add_subtype_intermediates(cohorts)
    mat, ensg_to_sym = _merge_proteins(mat, ensg_to_sym)
    print(
        f"  matrix: {mat.shape[0]} cDNA-collapsed CTA features × {mat.shape[1]} samples, {len(cohorts)} cohorts",
        flush=True,
    )

    counts = per_cohort_counts(mat, cohorts, ensg_to_sym, pctile_cuts)
    counts = counts.sort_values(["cancer_code", "n_gt25"], ascending=[True, False])
    counts.to_csv(run_dir / "cta_patient_counts.csv", index=False)

    union_df = per_cohort_union_counts(mat, cohorts, ensg_to_sym, pctile_cuts)
    union_df.to_csv(run_dir / "cta_union_counts.csv", index=False)

    for name, table in (
        (
            "cta_burden_patient_counts",
            per_cohort_counts(mat, burden_cohorts, ensg_to_sym, pctile_cuts),
        ),
        (
            "cta_burden_union_counts",
            per_cohort_union_counts(mat, burden_cohorts, ensg_to_sym, pctile_cuts),
        ),
    ):
        table = table.rename(columns={"cancer_code": "category"})
        table["source_cancer_codes"] = table["category"].map(
            lambda category: ";".join(sorted(burden_members[category]))
        )
        table.to_csv(run_dir / f"{name}.csv", index=False)

    if tables_only:
        return {
            "n_features": int(mat.shape[0]),
            "n_samples": int(mat.shape[1]),
            "n_cohorts": len(cohorts),
            "sample_qc": sample_qc,
            "excluded_codes": list(excluded_codes),
        }

    runner = _Runner(
        run_dir,
        cache_dir=cache_dir,
        apd1_min_n=apd1_min_n,
        full_sweep=full_sweep,
        scale_sweep=scale_sweep,
    )
    runner.core_plots(mat, cohorts, counts, ensg_to_sym, threshold=threshold, focus=focus)

    spec_df = cta_specific_9mer_counts(cache_dir=cache_dir)
    sym2spec = fold_specific_9mer_weights(
        dict(zip(spec_df["Symbol"].astype(str), spec_df["n_specific_9mers"].astype(float)))
    )
    weights = np.array(
        [
            float(sym2spec.get(sym.upper(), 0.0))
            for sym in _symbols_for_index(mat.index, ensg_to_sym)
        ]
    )
    load_fn = _mean_specific_9mer_load(weights)

    def _emit_threshold(thr: Threshold, cutoffs=None) -> None:
        runner.stacked_coverage_bars(mat, cohorts, ensg_to_sym, thr, cutoffs)
        for xa in _all_axes(full_sweep=full_sweep):
            runner.cta_vs_x(mat, cohorts, thr, cutoffs, xaxis=xa)
            for value_fn, ylabel, slug_base in (
                (
                    _mean_ctas_per_sample,
                    "Mean expressed CTA RNA features per sample",
                    "cta_mean_count",
                ),
                (load_fn, "mean background-subtracted CTA 9mers per sample", "cta_9mer_load"),
                (_mean_total_cta_tpm, "mean total CTA TPM per sample", "cta_total_tpm"),
            ):
                runner.metric_vs_x(
                    mat,
                    cohorts,
                    thr,
                    value_fn,
                    ylabel,
                    slug_base,
                    pctile_cutoffs=cutoffs,
                    xaxis=xa,
                )

    for tpm in LEAN_THRESHOLDS:
        _emit_threshold(Threshold("tpm", tpm))
    runner.tmb_vs_apd1_context()
    for p in LEAN_PERCENTILES:
        _emit_threshold(Threshold("percentile", p), pctile_cuts)

    return {
        "n_features": int(mat.shape[0]),
        "n_samples": int(mat.shape[1]),
        "n_cohorts": len(cohorts),
        "sample_qc": sample_qc,
        "excluded_codes": list(excluded_codes),
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE)
    ap.add_argument("--threshold", type=int, default=50)
    ap.add_argument("--cohort", default="GBM")
    ap.add_argument("--tables-only", action="store_true")
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--scale-sweep", action="store_true")
    ap.add_argument("--apd1-min-n", type=float, default=0.0)
    ap.add_argument(
        "--sample-qc",
        choices=("pass", "pass_or_warn", "all"),
        default=DEFAULT_SAMPLE_QC,
    )
    ap.add_argument(
        "--historical-preprint",
        action="store_true",
        help="Reproduce the dated 10,796-specimen preprint cohort set (NUTM excluded, sample_qc='all').",
    )
    add_style_args(ap)
    add_highlight_args(ap)
    args = ap.parse_args()
    configure_from_args(args)
    configure_highlight_from_args(args)
    excluded = (
        tuple(HISTORICAL_PREPRINT_EXCLUDED_COHORTS)
        if args.historical_preprint
        else tuple(EXCLUDED_EXPRESSION_COHORTS)
    )
    sample_qc = HISTORICAL_PREPRINT_SAMPLE_QC if args.historical_preprint else args.sample_qc
    run(
        args.out_dir,
        cache_dir=args.cache_dir,
        threshold=args.threshold,
        focus=args.cohort,
        full_sweep=args.full,
        scale_sweep=args.scale_sweep,
        apd1_min_n=args.apd1_min_n,
        tables_only=args.tables_only,
        excluded_codes=excluded,
        sample_qc=sample_qc,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
