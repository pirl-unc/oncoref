# Licensed under the Apache License, Version 2.0.
"""ICI landscape, causal factor contributions, causal model, and antigen-OR-suppression maps."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

from oncoref import apd1, cancer_types
from oncoref.figure_export import save_figure

from ._figstyle import apply_style, fs, repel_labels
from ._shared import (
    CTA_FACTOR_METRICS,
    DEFAULT_CACHE,
    GYN_COLD,
    SECRETED_INHIBITORY_GENES,
    apd1_map,
    available_cta_metric_columns,
    cohort_gene_matrix,
    cohort_sizes,
    cta_burden,
    cta_metric_table,
    curated_exclusion_genes,
    curated_signatures,
    fold_to_cdna_canonical_symbol,
    indel_map,
    measured_response_matrix,
    signature_score,
    tmb_map,
    viral_score,
    with_parent,
    zscore,
)

_TGFB = "aPD1_exclusion_TGFb_response"
_WNT = "aPD1_exclusion_Wnt"
_MIN_RHO_N = 4
_THR = 0.5
_ANTIGEN_SOURCES = ["CTA", "TMB", "viral", "indel"]


def _lin(code: str) -> str:
    g = cancer_types.cancer_lineage_group(code)
    if g:
        return g
    return cancer_types.cancer_lineage_group(code.split("_")[0]) or "other"


def _lineage_colors(codes) -> dict[str, tuple]:
    groups = sorted({_lin(c) for c in codes})
    cmap = plt.get_cmap("tab10")
    return {g: cmap(i % 10) for i, g in enumerate(groups)}


def _orr_maps() -> tuple[dict[str, float], dict[str, float]]:
    ici = apd1_map()
    rdf = apd1.cancer_apd1_response_df()
    drop = set(
        rdf.loc[rdf["drug_target"].isin(["PD-L1", "PD-1+CTLA-4"]), "cancer_code"].astype(str)
    )
    strict = {c: v for c, v in ici.items() if c not in drop}
    return strict, ici


def _rho(factor: pd.Series, orr_map: dict[str, float]) -> float:
    orr = pd.Series({c: orr_map.get(str(c), np.nan) for c in factor.index})
    ok = factor.notna() & orr.notna()
    if int(ok.sum()) < _MIN_RHO_N:
        return float("nan")
    return float(spearmanr(factor[ok], orr[ok]).statistic)


def _run_factor_contributions(
    run_dir: Path, out_dir: Path, mat: pd.DataFrame, *, cache_dir: Path = DEFAULT_CACHE
) -> pd.DataFrame:
    apply_style()
    strict, ici = _orr_maps()
    mat_ici = mat.loc[[c for c in mat.index if c in ici]]
    reg = cancer_types.cancer_type_registry().set_index("code")
    tmb_vals = tmb_map()
    cta = cta_metric_table(run_dir, cache_dir=cache_dir)
    sig = curated_signatures()

    cols: dict[str, pd.Series] = {
        "median TMB": np.log10(pd.Series({c: tmb_vals.get(c, np.nan) for c in mat_ici.index})),
        "viral status": pd.Series({c: viral_score(c, reg) for c in mat_ici.index}),
        "TGF-beta signature": signature_score(mat_ici, sig.get(_TGFB, [])),
        "Wnt signature": signature_score(mat_ici, sig.get(_WNT, [])),
    }
    cta_cols, _ = available_cta_metric_columns(cta, mat_ici.index, min_n=_MIN_RHO_N)
    cols.update(cta_cols)
    for g in fold_to_cdna_canonical_symbol(SECRETED_INHIBITORY_GENES):
        if g in mat_ici.columns:
            cols[g] = zscore(mat_ici[g])
    df = pd.DataFrame(cols)

    cta_drivers = [label for label, _ in CTA_FACTOR_METRICS]
    drivers = ["median TMB", *cta_drivers, "viral status"]
    suppressors = ["TGF-beta signature", "Wnt signature", *SECRETED_INHIBITORY_GENES]
    factors = [f for f in (drivers + suppressors) if f in df.columns]

    rows = [
        {
            "factor": f,
            "rho_apd1": _rho(df[f], strict),
            "rho_ici": _rho(df[f], ici),
            "group": "driver" if f in drivers else "suppressor",
        }
        for f in factors
    ]
    res = pd.DataFrame(rows).set_index("factor")
    out_dir.mkdir(parents=True, exist_ok=True)
    res.to_csv(out_dir / "apd1_ici_factor_contributions.csv")

    order = list(res.index[::-1])
    y = np.arange(len(order))
    h = 0.38
    fig, ax = plt.subplots(figsize=(10.5, max(5, 0.62 * len(order))))
    ax.barh(
        y + h / 2,
        res.loc[order, "rho_apd1"],
        height=h,
        color="#1b6ca8",
        label="anti-PD-1 monotherapy ORR",
    )
    ax.barh(y - h / 2, res.loc[order, "rho_ici"], height=h, color="#f6a21e", label="broad ICI ORR")
    ax.axvline(0, color="0.3", lw=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels(order, fontsize=fs(9))
    n_supp = sum(1 for f in order if res.loc[f, "group"] == "suppressor")
    if 0 < n_supp < len(order):
        sep_y = n_supp - 0.5
        ax.axhline(sep_y, color="black", lw=1.2, ls="--")
        y_trans = ax.get_yaxis_transform()
        ax.text(
            0.99,
            sep_y + 0.18,
            "drivers (expect +)",
            transform=y_trans,
            ha="right",
            va="bottom",
            fontsize=fs(8),
            color="#1b6ca8",
            fontweight="bold",
        )
        ax.text(
            0.99,
            sep_y - 0.18,
            "suppressors (expect −)",
            transform=y_trans,
            ha="right",
            va="top",
            fontsize=fs(8),
            color="#a83232",
            fontweight="bold",
        )
    cta_labels = [f.replace("CTA ", "") for f in cta_drivers if f in factors]
    cta_text = f", {len(cta_labels)} CTA metrics" if cta_labels else ""
    ax.set_xlabel("Spearman ρ vs objective response rate (across cancer types)")
    ax.set_title(
        "Antigen & immune-exclusion associations with anti-PD-1 vs broad-ICI response\n"
        f"drivers (TMB{cta_text}, viral) vs suppressors (TGFβ / Wnt / secreted); "
        f"n={len(strict)} aPD1 / {len(ici)} ICI cohorts",
        fontsize=fs(9.5),
    )
    ax.grid(axis="x", alpha=0.3)
    ax.legend(loc="lower right", fontsize=fs(8))
    fig.tight_layout()
    save_figure(fig, out_dir / "apd1_ici_factor_contributions.png", dpi=300)
    plt.close(fig)
    return res


def _run_ici_landscape(run_dir: Path, out_dir: Path, mat: pd.DataFrame) -> None:
    apply_style()
    out_dir.mkdir(parents=True, exist_ok=True)
    ici = apd1_map()
    mat_m = measured_response_matrix(mat, ici)
    reg = cancer_types.cancer_type_registry().set_index("code")
    tmb_vals = tmb_map()
    cta = cta_burden(mat_m, run_dir)
    sig = curated_signatures()
    df = pd.DataFrame(
        {
            "ICI ORR": pd.Series({c: ici[c] for c in mat_m.index}),
            "TMB": np.log10(pd.Series({c: tmb_vals.get(c, np.nan) for c in mat_m.index})),
            "CTA burden": pd.Series({c: cta.get(c, np.nan) for c in mat_m.index}),
            "viral": pd.Series({c: viral_score(c, reg) for c in mat_m.index}),
            "TGFβ": signature_score(mat_m, sig.get(_TGFB, [])),
            "Wnt/β-catenin": signature_score(mat_m, sig.get(_WNT, [])),
        }
    )
    inhib = [
        g for g in fold_to_cdna_canonical_symbol(SECRETED_INHIBITORY_GENES) if g in mat_m.columns
    ]
    for g in inhib:
        df[g] = zscore(mat_m[g])
    df["secreted inhibitory"] = df[inhib].mean(axis=1) if inhib else np.nan

    # 1. Causal heatmap
    drivers = ["ICI ORR", "TMB", "CTA burden", "viral"]
    suppr = ["TGFβ", "Wnt/β-catenin", *inhib]
    cols = drivers + suppr
    z_df = df[cols].apply(zscore)
    order = df["ICI ORR"].sort_values(ascending=False).index
    zo = z_df.loc[order]
    fig, ax = plt.subplots(figsize=(0.7 * len(cols) + 4.5, max(8, 0.21 * len(order))))
    norm = TwoSlopeNorm(vmin=-2.0, vcenter=0.0, vmax=2.0)
    im = ax.imshow(zo.values, cmap="RdBu_r", norm=norm, aspect="auto")
    ax.set_xticks(range(len(cols)))
    rho = {k: float(spearmanr(df[k], df["ICI ORR"], nan_policy="omit").statistic) for k in cols}
    ax.set_xticklabels(
        [f"{k}\n(ρ={rho[k]:+.2f})" for k in cols], rotation=45, ha="right", fontsize=fs(8)
    )
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(order, fontsize=fs(6))
    ax.axvline(len(drivers) - 0.5, color="black", lw=2)
    ax.text(
        len(drivers) / 2 - 0.5,
        -1.2,
        "antigen / response drivers",
        ha="center",
        va="bottom",
        fontsize=fs(8),
        fontweight="bold",
    )
    ax.text(
        len(drivers) + len(suppr) / 2 - 0.5,
        -1.2,
        "suppression",
        ha="center",
        va="bottom",
        fontsize=fs(8),
        fontweight="bold",
    )
    ax.set_title(
        "ICI response causal factors (z-scored), cancers sorted by ORR", fontsize=fs(10), pad=28
    )
    fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02, label="z-score")
    save_figure(fig, out_dir / "ici_causal_heatmap.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # 2. Composite antigen load
    sub = df[["CTA burden", "TMB", "viral"]]
    load = (sub.rank(pct=True).mean(axis=1, skipna=True) * 100.0).dropna().sort_values()
    colors = _lineage_colors(load.index)
    fig, ax = plt.subplots(figsize=(9, max(6, 0.30 * len(load))))
    ax.barh(
        range(len(load)),
        load.values,
        edgecolor="white",
        color=[colors[_lin(c)] for c in load.index],
    )
    ax.set_yticks(range(len(load)))
    ax.set_yticklabels(load.index, fontsize=fs(7))
    ax.set_xlabel("antigen load  (mean percentile-rank of CTA burden, TMB, viral)")
    ax.set_xlim(0, 100)
    ax.set_title(
        "Composite tumor antigen load by cancer type\n"
        "shared antigens (CTA) + neoantigens (TMB) + viral antigens",
        fontsize=fs(10),
    )
    ax.grid(axis="x", alpha=0.3)
    handles = [
        Line2D([], [], marker="o", linestyle="", color=colors[g], label=g) for g in sorted(colors)
    ]
    ax.legend(
        handles=handles, title="lineage", fontsize=fs(6.5), title_fontsize=fs(7), loc="lower right"
    )
    save_figure(fig, out_dir / "ici_antigen_load.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # 3. Net ICI favorability
    pos = df[["CTA burden", "TMB", "viral"]].rank(pct=True)
    neg = 1.0 - df[["secreted inhibitory"]].rank(pct=True)
    score = (pd.concat([pos, neg], axis=1).mean(axis=1, skipna=True) * 100.0).dropna().sort_values()
    colors = _lineage_colors(score.index)
    fig, ax = plt.subplots(figsize=(9, max(6, 0.30 * len(score))))
    ax.barh(
        range(len(score)),
        score.values,
        edgecolor="white",
        color=[colors[_lin(c)] for c in score.index],
    )
    ax.axvline(50, color="0.5", lw=0.8, ls="--")
    ax.set_yticks(range(len(score)))
    ax.set_yticklabels(score.index, fontsize=fs(7))
    ax.set_xlabel(
        "ICI-favourability  (mean directional rank: +CTA +TMB +viral −secreted exclusion panel)"
    )
    ax.set_xlim(0, 100)
    ax.set_title(
        "Net ICI-favourability composite by cancer type\n"
        "antigen load (CTA + TMB + viral) minus secreted exclusion (TGFB1 + WNT5A + WNT11 + IL10)",
        fontsize=fs(10),
    )
    ax.grid(axis="x", alpha=0.3)
    handles = [
        Line2D([], [], marker="o", linestyle="", color=colors[g], label=g) for g in sorted(colors)
    ]
    ax.legend(
        handles=handles, title="lineage", fontsize=fs(6.5), title_fontsize=fs(7), loc="lower right"
    )
    save_figure(fig, out_dir / "ici_favorability.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # 4. CTA metrics heatmap
    union_path = run_dir / "cta_union_counts.csv"
    if union_path.is_file():
        u = pd.read_csv(union_path)
        metrics = {
            ">25 TPM": "n_any_gt25",
            ">50 TPM": "n_any_gt50",
            "≥p90": "n_any_p90",
            "≥p95": "n_any_p95",
        }
        frac = pd.DataFrame({lab: 100.0 * u[col] / u["n_samples"] for lab, col in metrics.items()})
        frac.index = u["cancer_code"]
        frac = frac.loc[frac["≥p95"].sort_values(ascending=False).index]
        fig, ax = plt.subplots(figsize=(7, max(8, 0.20 * len(frac))))
        im = ax.imshow(frac.values, cmap="viridis", aspect="auto", vmin=0, vmax=100)
        ax.set_xticks(range(len(frac.columns)))
        ax.set_xticklabels(frac.columns, rotation=45, ha="right", fontsize=fs(8))
        ax.set_yticks(range(len(frac)))
        ax.set_yticklabels(frac.index, fontsize=fs(6))
        ax.axvline(1.5, color="white", lw=1.5)
        ax.set_title(
            "CTA burden — all metrics (% patients with ≥1 CTA on)\n"
            "absolute TPM | within-sample percentile, sorted by ≥p95",
            fontsize=fs(10),
            pad=10,
        )
        fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02, label="% patients")
        save_figure(fig, out_dir / "ici_cta_metrics_heatmap.png", dpi=300, bbox_inches="tight")
        plt.close(fig)


def _run_causal_model(run_dir: Path, out_dir: Path, mat: pd.DataFrame) -> dict[str, float]:
    apply_style()
    out_dir.mkdir(parents=True, exist_ok=True)
    ici = apd1_map()
    mat_m = measured_response_matrix(mat, ici)
    orr = pd.Series({c: ici[c] for c in mat_m.index})
    reg = cancer_types.cancer_type_registry().set_index("code")
    tmb_vals = tmb_map()
    indel_vals = indel_map()
    sig = curated_exclusion_genes()
    excl_genes = [
        g
        for g in fold_to_cdna_canonical_symbol(sig["TGFb_response"] + sig["Wnt"])
        if g in mat_m.columns
    ]

    f_df = pd.DataFrame(index=mat_m.index)
    f_df["ORR"] = orr
    f_df["TMB"] = [with_parent(tmb_vals, c, np.nan) for c in mat_m.index]
    f_df["logTMB"] = np.log10(f_df["TMB"])
    f_df["CTA"] = cta_burden(mat_m, run_dir)
    f_df["viral"] = [viral_score(c, reg) for c in mat_m.index]
    f_df["indel"] = [with_parent(indel_vals, c, 0.0) for c in mat_m.index]
    has_excl = mat_m[excl_genes].notna().any(axis=1)
    f_df = f_df.assign(_has_excl=has_excl).dropna(subset=["logTMB", "CTA"])
    f_df = f_df[f_df["_has_excl"]].drop(columns="_has_excl")
    f_df["exclusion"] = mat_m.loc[f_df.index, excl_genes].apply(zscore).mean(axis=1)
    f_df["antigen"] = f_df[["logTMB", "CTA", "viral", "indel"]].apply(zscore).mean(axis=1)

    feats = ["logTMB", "CTA", "viral", "indel", "exclusion"]
    x_mat = np.column_stack([np.ones(len(f_df))] + [zscore(f_df[c]).to_numpy() for c in feats])
    y_std = zscore(f_df["ORR"]).to_numpy()
    beta, *_ = np.linalg.lstsq(x_mat, y_std, rcond=None)
    yhat = x_mat @ beta
    r2 = float(1 - ((y_std - yhat) ** 2).sum() / ((y_std - y_std.mean()) ** 2).sum())

    br, *_ = np.linalg.lstsq(x_mat, f_df["ORR"].to_numpy(), rcond=None)
    f_df["pred"] = x_mat @ br
    f_df["resid"] = f_df["ORR"] - f_df["pred"]
    f_df.to_csv(out_dir / "apd1_causal_factors.csv")

    sub = "Causal factors of anti-PD-1 response across cancer types (IFN/infiltrate markers deliberately excluded)"
    rcc = ["KIRC", "KIRP", "KICH"]

    def _finish(fig, stem: str) -> None:
        fig.text(0.01, -0.01, sub, fontsize=fs(7.5), color="0.35", va="top")
        fig.tight_layout()
        save_figure(fig, out_dir / f"{stem}.png", dpi=300, bbox_inches="tight")
        plt.close(fig)

    # A. Standardized drivers
    fig_a, ax_a = plt.subplots(figsize=(11, 7))
    ax_a.barh(feats, beta[1:], color=["#2c7fb8" if b >= 0 else "#d95f0e" for b in beta[1:]])
    ax_a.axvline(0, color="k", lw=0.8)
    ax_a.set_title(
        f"Standardized drivers of aPD1 ORR\n(in-sample OLS R2={r2:.2f}, n={len(f_df)}; descriptive, no held-out)",
        fontsize=fs(10),
    )
    ax_a.set_xlabel("standardized beta (signed)")
    for i, b in enumerate(beta[1:]):
        ax_a.annotate(
            f"{b:+.2f}", (b, i), fontsize=fs(8), va="center", ha="left" if b >= 0 else "right"
        )
    _finish(fig_a, "standardized_drivers")

    # B. Predicted vs actual
    fig_b, ax_b = plt.subplots(figsize=(13, 8.5))
    ax_b.scatter(f_df["pred"], f_df["ORR"], s=34, alpha=0.8, zorder=3)
    lim = [
        min(f_df["pred"].min(), f_df["ORR"].min()) - 3,
        max(f_df["pred"].max(), f_df["ORR"].max()) + 3,
    ]
    ax_b.plot(lim, lim, "k--", lw=0.8)
    texts = []
    for c, row in f_df.iterrows():
        hot = c in rcc or abs(row["resid"]) > 12
        texts.append(
            ax_b.text(
                row["pred"],
                row["ORR"],
                str(c),
                fontsize=fs(6),
                color="red" if c in rcc else ("black" if hot else "gray"),
                alpha=0.9 if hot else 0.55,
            )
        )
    repel_labels(texts, ax=ax_b, xs=list(f_df["pred"]), ys=list(f_df["ORR"]))
    rho = float(spearmanr(f_df["pred"], f_df["ORR"]).statistic)
    ax_b.set_title(
        f"Predicted vs actual ORR (Spearman={rho:+.2f})\nred=RCC: respond despite low TMB (indel/ERV)",
        fontsize=fs(10),
    )
    ax_b.set_xlabel("predicted ORR (%)")
    ax_b.set_ylabel("actual ORR (%)")
    ax_b.grid(alpha=0.3)
    _finish(fig_b, "predicted_vs_actual")

    # C. 2-axis antigen x exclusion map
    fig_c, ax_c = plt.subplots(figsize=(13, 8.5))
    antigen = zscore(f_df["antigen"])
    exclusion = zscore(f_df["exclusion"])
    sc = ax_c.scatter(
        antigen,
        exclusion,
        c=f_df["ORR"],
        cmap="viridis",
        s=70,
        edgecolor="k",
        linewidth=0.3,
        zorder=3,
    )
    texts = []
    for c in f_df.index:
        col = "red" if c in rcc else ("darkgreen" if c in GYN_COLD else "black")
        w = "bold" if (c in rcc or c in GYN_COLD) else "normal"
        texts.append(
            ax_c.text(
                antigen[c],
                exclusion[c],
                str(c),
                fontsize=fs(6),
                color=col,
                fontweight=w,
                alpha=0.85,
            )
        )
    repel_labels(texts, ax=ax_c, xs=list(antigen), ys=list(exclusion))
    ax_c.axhline(0, color="gray", lw=0.6, ls=":")
    ax_c.axvline(0, color="gray", lw=0.6, ls=":")
    ax_c.set_xlabel("antigen availability  (z: TMB + CTA + viral + indel)  ->")
    ax_c.set_ylabel("immune exclusion  (TGF-beta-response + Wnt)  ->")
    ax_c.set_title(
        "Antigen x exclusion map\ngreen=gyn (cold), red=RCC (low-antigen responders)",
        fontsize=fs(10),
    )
    fig_c.colorbar(sc, ax=ax_c, label="aPD1 ORR (%)")
    _finish(fig_c, "antigen_x_exclusion_map")
    return {"r2": round(r2, 3), "spearman": round(rho, 3), "n_cohorts": len(f_df)}


def _run_antigen_or_suppression(
    run_dir: Path, out_dir: Path, mat: pd.DataFrame
) -> dict[str, float]:
    apply_style()
    out_dir.mkdir(parents=True, exist_ok=True)
    orr_map = apd1_map()
    codes = [c for c in mat.index if c in orr_map]
    m_sub = mat.loc[codes]
    reg = cancer_types.cancer_type_registry().set_index("code")
    tmb_vals, ind_vals = tmb_map(), indel_map()
    ag = pd.DataFrame(
        {
            "CTA": cta_burden(m_sub, run_dir).reindex(codes).rank(pct=True),
            "TMB": pd.Series({c: np.log10(with_parent(tmb_vals, c, np.nan)) for c in codes}).rank(
                pct=True
            ),
            "viral": pd.Series({c: viral_score(c, reg) for c in codes}).rank(pct=True),
            "indel": pd.Series({c: with_parent(ind_vals, c, 0.0) for c in codes}).rank(pct=True),
        }
    ).reindex(codes)
    ex = curated_exclusion_genes()
    present = [
        g
        for g in fold_to_cdna_canonical_symbol(ex["TGFb_response"] + ex["Wnt"])
        if g in m_sub.columns
    ]
    df = ag.copy()
    df["antigen_any"] = ag[_ANTIGEN_SOURCES].max(axis=1)
    df["suppression"] = m_sub.loc[codes, present].mean(axis=1).rank(pct=True)
    df["OR_score"] = df[["antigen_any", "suppression"]].max(axis=1)
    df["ORR"] = pd.Series({c: orr_map[c] for c in codes})
    df["n_samples"] = cohort_sizes(codes).reindex(codes)
    df["quadrant"] = [
        ("antigen+suppression" if s >= _THR else "antigen-only")
        if a >= _THR
        else ("suppression-only" if s >= _THR else "NEITHER (silent)")
        for a, s in zip(df["antigen_any"], df["suppression"])
    ]
    df.sort_values("OR_score", ascending=False).to_csv(
        out_dir / "antigen_or_suppression_score.csv", index_label="cancer_code"
    )

    d = df[df["antigen_any"].notna() & df["suppression"].notna()]
    sizes = 18.0 + 2.0 * np.sqrt(d["n_samples"].fillna(1.0).to_numpy())
    fig, ax = plt.subplots(figsize=(9.2, 8.0))
    ax.add_patch(Rectangle((0, 0), _THR, _THR, color="#d62828", alpha=0.06, zorder=0))
    measured = np.isfinite(d["ORR"])
    if (~measured).any():
        ax.scatter(
            d.loc[~measured, "antigen_any"],
            d.loc[~measured, "suppression"],
            c="0.75",
            s=sizes[~measured],
            edgecolor="black",
            linewidth=0.4,
            zorder=3,
            label="ORR unavailable",
        )
        ax.legend(loc="center left", fontsize=fs(7), framealpha=0.9)
    sc = ax.scatter(
        d.loc[measured, "antigen_any"],
        d.loc[measured, "suppression"],
        c=d.loc[measured, "ORR"],
        cmap="viridis",
        s=sizes[measured],
        edgecolor="black",
        linewidth=0.4,
        zorder=3,
    )
    texts = [
        ax.text(row["antigen_any"], row["suppression"], str(c), fontsize=fs(6), alpha=0.85)
        for c, row in d.iterrows()
    ]
    repel_labels(texts, ax=ax)
    ax.axvline(_THR, color="0.4", lw=0.9, ls="--")
    ax.axhline(_THR, color="0.4", lw=0.9, ls="--")
    for x, text in (
        (
            0.12,
            "Upper left: suppression-only (induce antigen + release)\n"
            "Lower left: NEITHER — immune-silent",
        ),
        (
            0.54,
            "Upper right: antigen + suppression (ICI + brake-release)\n"
            "Lower right: antigen-only (ICI monotherapy)",
        ),
    ):
        fig.text(x, 0.025, text, fontsize=fs(7), color="#1d3557", va="bottom", linespacing=1.6)
    cov = float(100 * (d["OR_score"] >= _THR).mean())
    ax.set_xlabel("ANTIGEN from ≥1 source  (max percentile: CTA · TMB · viral · indel)")
    ax.set_ylabel("SUPPRESSION  (curated TGF-β / Wnt exclusion percentile)")
    ax.set_xlim(-0.03, 1.03)
    ax.set_ylim(-0.03, 1.03)
    ax.set_title(
        "Does a cancer type have an immune handle? antigen (≥1 source) OR suppression\n"
        f"OR-score coverage = {cov:.0f}% of {len(d)} cancer types · point size ∝ √n · colour = ORR",
        fontsize=fs(11),
    )
    fig.colorbar(sc, ax=ax, label="anti-PD-1 / ICI ORR (%)", shrink=0.7)
    ax.grid(alpha=0.25, zorder=0)
    fig.tight_layout(rect=(0, 0.085, 1, 1))
    save_figure(fig, out_dir / "antigen_or_suppression_score.png", dpi=300)
    plt.close(fig)
    return {"coverage_pct": round(cov, 1), "n_cohorts": len(d)}


def run(
    run_dir: Path,
    *,
    cache_dir: Path = DEFAULT_CACHE,
    excluded_codes: tuple[str, ...] = (),
) -> dict[str, object]:
    ici = apd1_map()
    excluded = set(excluded_codes) if excluded_codes else None
    mat = cohort_gene_matrix(list(ici), cache_dir=cache_dir, excluded_cohorts=excluded)
    contrib = _run_factor_contributions(
        run_dir, run_dir / "apd1_ici_contributions", mat, cache_dir=cache_dir
    )
    _run_ici_landscape(run_dir, run_dir / "ici_landscape", mat)
    causal = _run_causal_model(run_dir, run_dir / "apd1_causal_model" / "apd1_causal_factors", mat)
    or_stats = _run_antigen_or_suppression(run_dir, run_dir / "antigen_or_suppression", mat)
    print(f"  ici_landscape + causal + antigen_or_suppression -> {run_dir}", flush=True)
    return {
        "factor_contributions": contrib.round(3).to_dict(orient="index"),
        "causal_model": causal,
        "antigen_or_suppression": or_stats,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", type=Path, required=True)
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE)
    args = ap.parse_args()
    run(args.run_dir, cache_dir=args.cache_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
