# Licensed under the Apache License, Version 2.0.
"""CTA expression heatmaps (coarse, log, linear) and compact covering-set curves — pirlygenes parity."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.colors import LinearSegmentedColormap, LogNorm, Normalize

from oncoref import cancer_types, coverage, incidence
from oncoref.figure_export import save_figure

from ._figstyle import apply_style, fs, pct_axis
from ._shared import (
    DEFAULT_CACHE,
    cached_reference_expression,
    display_label,
    fold_to_cdna_canonical_symbol,
)

N_CANCER_TYPES = 30
N_CTAS = 30
MIN_SAMPLES = 10
MIN_DISPLAY_SAMPLES = 5
HIGH_TPM = 30.0
TPM_FLOOR = 0.01

STATS = [
    ("q1", "q1", "Q1 (25th pct) TPM"),
    ("expression", "median", "Median TPM"),
    ("q3", "q3", "Q3 (75th pct) TPM"),
]

COARSE_VMIN, COARSE_VMAX = 0.01, 1000.0
COARSE_ANCHORS = [0.01, 1, 10, 30, 100, 300, 1000]
COARSE_NODE_COLORS = [
    "#000004",
    "#1b0c41",
    "#4a0c6b",
    "#a52c60",
    "#ed6925",
    "#fbb61a",
    "#fcffa4",
]

COHORT_METRICS = [
    ("size", "cohorts by sample size"),
    ("maxcta", "cohorts by max CTA TPM"),
    ("breadth", f"cohorts by # CTA RNA features >{HIGH_TPM:g} TPM"),
]


def _cta_symbols() -> set[str]:
    names = list(coverage.cta_gene_id_to_name().values())
    return set(fold_to_cdna_canonical_symbol(names))


def _representative_source(df: pd.DataFrame) -> pd.DataFrame:
    meta = df.groupby(["cancer_code", "source_cohort"], as_index=False).agg(
        n_samples=("n_samples", "first"), n_genes=("Symbol", "nunique")
    )
    eligible = set(meta.loc[meta["n_samples"] >= MIN_SAMPLES, "cancer_code"])
    displayable = meta[
        meta["cancer_code"].isin(eligible) & (meta["n_samples"] >= MIN_DISPLAY_SAMPLES)
    ]
    return (
        displayable.sort_values(["n_genes", "n_samples"], ascending=False)
        .drop_duplicates("cancer_code", keep="first")
        .reset_index(drop=True)
    )


def _representative_cohorts(df: pd.DataFrame, metric: str, cta_syms: set[str]) -> pd.DataFrame:
    rep = _representative_source(df)
    if metric == "size":
        rep = rep.assign(metric_score=rep["n_samples"].astype(float))
    else:
        keep = set(zip(rep["cancer_code"], rep["source_cohort"]))
        cta = df[df["Symbol"].isin(cta_syms)]
        cta = cta[[(c, s) in keep for c, s in zip(cta["cancer_code"], cta["source_cohort"])]]
        if metric == "maxcta":
            score = cta.groupby("cancer_code")["expression"].max()
        elif metric == "breadth":
            score = cta.assign(hi=cta["expression"] > HIGH_TPM).groupby("cancer_code")["hi"].sum()
        else:
            raise ValueError(metric)
        rep = rep.assign(metric_score=rep["cancer_code"].map(score).fillna(0.0))
    return rep.sort_values("metric_score", ascending=False).head(N_CANCER_TYPES)


def _parent_name_by_code() -> dict[str, str]:
    reg = cancer_types.cancer_type_registry()
    name_by_code = dict(zip(reg["code"], reg["name"]))
    return {
        str(code): str(name_by_code[parent])
        for code, parent in zip(reg["code"], reg["parent_code"])
        if isinstance(parent, str) and parent in name_by_code
    }


def _row_label(code: str, n_by_code: dict, parent_name: dict) -> str:
    name = cancer_types.CANCER_TYPE_NAMES.get(code) or code
    parent = parent_name.get(code)
    if parent and parent.lower() not in name.lower() and name.lower() not in parent.lower():
        name = f"{parent} — {name}"
    return f"{name} [{code}] (n={int(n_by_code[code])})"


def _select_max_coverage_ctas(mat: pd.DataFrame, k: int) -> list[str]:
    chosen: list[str] = []
    seen: set[str] = set()
    for cohort in mat.index:
        row = mat.loc[cohort]
        if not row.notna().any():
            continue
        best = str(row.idxmax())
        if best not in seen:
            seen.add(best)
            chosen.append(best)
        if len(chosen) >= k:
            return chosen[:k]
    hi = mat > HIGH_TPM
    cohort_sets = {str(cta): set(hi.index[hi[cta]]) for cta in mat.columns}
    covered: set = set()
    for cta in chosen:
        covered |= cohort_sets.get(cta, set())
    while len(chosen) < k:
        best_cta, best_gain = None, 0
        for cta in mat.columns:
            cs = str(cta)
            if cs in seen:
                continue
            gain = len(cohort_sets[cs] - covered)
            if gain > best_gain:
                best_gain, best_cta = gain, cs
        if best_cta is None or best_gain == 0:
            break
        seen.add(best_cta)
        chosen.append(best_cta)
        covered |= cohort_sets[best_cta]
    if len(chosen) < k:
        for cta in mat.max(axis=0).sort_values(ascending=False).index:
            cs = str(cta)
            if cs not in seen:
                seen.add(cs)
                chosen.append(cs)
            if len(chosen) >= k:
                break
    return chosen[:k]


def _order_and_trim(mat: pd.DataFrame, row_order: list[str]) -> pd.DataFrame:
    cols = _select_max_coverage_ctas(mat, N_CTAS)
    mat = mat[cols]
    breadth = (mat > HIGH_TPM).sum(axis=0)
    col_order = (
        pd.DataFrame({"breadth": breadth, "peak": mat.max(axis=0)})
        .sort_values(["breadth", "peak"], ascending=False)
        .index
    )
    rows = [r for r in row_order if r in mat.index]
    return mat.loc[rows, col_order]


def _coarse_cmap() -> LinearSegmentedColormap:
    lo, hi = np.log10(COARSE_VMIN), np.log10(COARSE_VMAX)
    stops = [(np.log10(a) - lo) / (hi - lo) for a in COARSE_ANCHORS]
    return LinearSegmentedColormap.from_list("coarse_hot", list(zip(stops, COARSE_NODE_COLORS)))


def _plot_heatmap(
    mat: pd.DataFrame, stat_label: str, metric_label: str, path: Path, *, mode: str
) -> None:
    apply_style()
    mat = mat.astype(float)
    fig, ax = plt.subplots(figsize=(15, 11))
    ax.set_facecolor("0.7")
    if mode == "coarse":
        data = mat.clip(lower=COARSE_VMIN, upper=COARSE_VMAX)
        norm = LogNorm(vmin=COARSE_VMIN, vmax=COARSE_VMAX)
        sns.heatmap(
            data.rename(columns=display_label),
            ax=ax,
            cmap=_coarse_cmap(),
            norm=norm,
            cbar_kws={
                "label": f"{stat_label}  (coarse scale)",
                "shrink": 0.6,
                "ticks": COARSE_ANCHORS,
            },
            linewidths=0.3,
            linecolor="0.9",
        )
        cbar = ax.collections[0].colorbar
        cbar.set_ticks(COARSE_ANCHORS)
        cbar.set_ticklabels([f"{a:g}" for a in COARSE_ANCHORS])
        scale_txt = "coarse"
    elif mode == "log":
        data = mat.clip(lower=TPM_FLOOR)
        norm = LogNorm(vmin=TPM_FLOOR, vmax=float(np.nanmax(data.to_numpy())))
        sns.heatmap(
            data.rename(columns=display_label),
            ax=ax,
            cmap="magma",
            norm=norm,
            cbar_kws={"label": f"{stat_label}  (log scale)", "shrink": 0.6},
            linewidths=0.3,
            linecolor="0.9",
        )
        scale_txt = "log"
    else:
        norm = Normalize(vmin=0.0, vmax=float(np.nanmax(mat.to_numpy())))
        sns.heatmap(
            mat.rename(columns=display_label),
            ax=ax,
            cmap="magma",
            norm=norm,
            cbar_kws={"label": f"{stat_label}  (linear scale)", "shrink": 0.6},
            linewidths=0.3,
            linecolor="0.9",
        )
        scale_txt = "linear"
    ax.set_title(
        f"CTA expression — {stat_label} ({scale_txt} scale)\n"
        f"top {N_CANCER_TYPES} {metric_label} × {N_CTAS} CTAs",
        fontsize=fs(12),
    )
    ax.set_xlabel("Cancer-testis antigen")
    ax.set_ylabel("")
    ax.tick_params(axis="x", labelsize=fs(8), rotation=90)
    ax.tick_params(axis="y", labelsize=fs(8), rotation=0)
    fig.tight_layout()
    save_figure(fig, path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def _render_covering_sets(df: pd.DataFrame, cta_syms: set[str], out_dir: Path) -> None:
    apply_style()
    out_dir.mkdir(parents=True, exist_ok=True)
    rep = _representative_source(df)
    keep = set(zip(rep["cancer_code"], rep["source_cohort"]))
    sub = df[df["Symbol"].isin(cta_syms)]
    sub = sub[[(c, s) in keep for c, s in zip(sub["cancer_code"], sub["source_cohort"])]]

    us_inc = incidence.cancer_burden(metric="us_incidence_pct")
    all_codes = sorted(rep["cancer_code"].unique())
    # Split burden weight equally across codes sharing a burden category so the total sums cleanly
    cat_of = {c: incidence.burden_category(c) for c in all_codes}
    cat_counts: dict[str, int] = {}
    for cat in cat_of.values():
        if cat:
            cat_counts[cat] = cat_counts.get(cat, 0) + 1
    weights = {
        c: (float(us_inc.get(cat_of[c], 0.0)) / cat_counts[cat_of[c]])
        if cat_of[c] and cat_of[c] in us_inc
        else 0.0
        for c in all_codes
    }

    for col, slug, label in (
        ("expression", "median", "median"),
        ("q3", "q3", "upper-quartile (Q3)"),
    ):
        mat = sub.pivot_table(index="cancer_code", columns="Symbol", values=col, aggfunc="max")
        mat = mat.reindex(all_codes)
        hi = (mat > HIGH_TPM).fillna(False)
        coverable = int(hi.any(axis=1).sum())
        uncovered = set(all_codes)
        cum_burden, cum_types, chosen = [], [], []
        total_w = sum(weights.values()) or 100.0
        covered_w = 0.0
        covered_n = 0
        for _ in range(10):
            best_g, best_gain = None, 0.0
            for g in hi.columns:
                if g in chosen:
                    continue
                newly = [c for c in uncovered if bool(hi.at[c, g])]
                gain = sum(weights[c] for c in newly)
                if gain > best_gain or (gain == best_gain and best_g is None and newly):
                    best_gain, best_g = gain, str(g)
            if best_g is None:
                break
            newly = [c for c in uncovered if bool(hi.at[c, best_g])]
            if not newly:
                break
            chosen.append(best_g)
            uncovered -= set(newly)
            covered_w += sum(weights[c] for c in newly)
            covered_n += len(newly)
            cum_burden.append(100.0 * covered_w / total_w)
            cum_types.append(100.0 * covered_n / len(all_codes))

        if not chosen:
            continue
        fig, ax = plt.subplots(figsize=(10.5, 6.2))
        xs = list(range(1, len(chosen) + 1))
        ax.plot(
            xs, cum_burden, marker="o", lw=2.0, color="#3a0ca3", label="US annual incidence burden"
        )
        ax.plot(xs, cum_types, marker="s", lw=2.0, ls="--", color="#e07a00", label="cancer types")
        for x, (g, y_b) in enumerate(zip(chosen, cum_burden), start=1):
            ax.annotate(
                display_label(g),
                (x, y_b),
                fontsize=fs(6.5),
                xytext=(0, -14 if x % 2 else 8),
                textcoords="offset points",
                ha="center",
                color="#222222",
            )
        ax.axhline(80, color="0.6", ls=":", lw=0.8)
        ax.set_xticks(xs)
        ax.set_xlim(1, max(10, len(xs)))
        ax.set_ylim(0, 102)
        pct_axis(ax, "y")
        ax.set_xlabel(f"# genes in panel (> {HIGH_TPM:g} clean TPM at {label})")
        ax.set_ylabel("cumulative coverage")
        ax.set_title(
            "CTA covering set — how few targets reach most of the burden\n"
            f"{coverable} of {len(all_codes)} cancer types coverable; weighted by curated US annual incidence",
            fontsize=fs(11),
        )
        ax.legend(
            title="cumulative % covered",
            loc="upper right",
            fontsize=fs(8.5),
            title_fontsize=fs(8.5),
        )
        ax.grid(alpha=0.3)
        fig.tight_layout()
        save_figure(fig, out_dir / f"cta_covering_set_{slug}.png", dpi=300)
        plt.close(fig)


def run(
    run_dir: Path,
    *,
    cache_dir: Path = DEFAULT_CACHE,
    excluded_codes: tuple[str, ...] = (),
) -> dict[str, int]:
    hm_dir = run_dir / "cta_expression_heatmaps"
    hm_dir.mkdir(parents=True, exist_ok=True)
    excluded = set(excluded_codes) if excluded_codes else None
    df = cached_reference_expression(
        cache_dir=cache_dir, excluded_cohorts=excluded, collapse_cdna_identical=True
    )
    cta_syms = _cta_symbols()
    parent_name = _parent_name_by_code()
    n_png = 0

    for metric, metric_label in COHORT_METRICS:
        rep = _representative_cohorts(df, metric, cta_syms)
        keep = set(zip(rep["cancer_code"], rep["source_cohort"]))
        sub = df[df["Symbol"].isin(cta_syms)]
        sub = sub[[(c, s) in keep for c, s in zip(sub["cancer_code"], sub["source_cohort"])]]
        n_by_code = dict(zip(rep["cancer_code"], rep["n_samples"]))
        sub = sub.assign(
            row=sub["cancer_code"].map(lambda c, nbc=n_by_code: _row_label(c, nbc, parent_name))
        )
        row_order = [_row_label(c, n_by_code, parent_name) for c in rep["cancer_code"]]
        for value_col, slug, stat_label in STATS:
            full = sub.pivot_table(index="row", columns="Symbol", values=value_col, aggfunc="max")
            mat = _order_and_trim(full, row_order)
            _plot_heatmap(
                mat, stat_label, metric_label, hm_dir / f"cta_{metric}_{slug}.png", mode="log"
            )
            _plot_heatmap(
                mat,
                stat_label,
                metric_label,
                hm_dir / f"cta_{metric}_{slug}_linear.png",
                mode="linear",
            )
            n_png += 2
            if value_col == "expression":
                _plot_heatmap(
                    mat,
                    stat_label,
                    metric_label,
                    hm_dir / f"cta_{metric}_{slug}_coarse.png",
                    mode="coarse",
                )
                n_png += 1
            mat.to_csv(hm_dir / f"cta_{metric}_{slug}.csv", index_label="cohort")

    _render_covering_sets(df, cta_syms, run_dir / "cta_covering_set")
    print(
        f"  cta_expression_heatmaps ({n_png} PNGs) + cta_covering_set (2 PNGs) -> {run_dir}",
        flush=True,
    )
    return {"n_heatmaps": n_png, "n_covering_sets": 2}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", type=Path, required=True)
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE)
    args = ap.parse_args()
    run(args.run_dir, cache_dir=args.cache_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
