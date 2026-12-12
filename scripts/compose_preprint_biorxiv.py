#!/usr/bin/env python3
# Licensed under the Apache License, Version 2.0.
"""BioRxiv-style composite main figure generator and manuscript renderer for OncoRef."""

from __future__ import annotations

import contextlib
import json
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image

from oncoref import canine, human, mouse, target_selection
from oncoref import version as oncoref_version


def _fmt_ratio(v: float) -> str:
    """Format somatic proxy breach ratios with uniform half-up precision."""
    if v <= 0:
        return "0×"
    if v >= 100:
        return f"{int(v + 0.5):,}×"
    if v >= 10:
        return f"{int(v * 10 + 0.5) / 10:.1f}×"
    if v >= 0.1:
        return f"{int(v * 100 + 0.5) / 100:.2f}×"
    return f"{int(v * 1000 + 0.5) / 1000:.3f}×"


def _render_preprint_fig4_and_fig5_panels(fig_dir: Path) -> None:
    """Render legible, publication-sized preprint panels for Figures 4a-b and 5a-c."""
    data_dir = fig_dir.parent / "data"
    f4_csv = data_dir / "preprint-fig4-us-burden.csv"
    f5a_csv = data_dir / "preprint-fig5a-tmb-ici.csv"
    f5b_csv = data_dir / "preprint-fig5b-cta-tmb.csv"
    f5c_csv = data_dir / "preprint-fig5c-factors.csv"

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )

    # --- Preprint-native Figure 4a & 4b (Top 20 CTAs, readable typography, unified symbols) ---
    if f4_csv.is_file():
        df4 = pd.read_csv(f4_csv)
        bmax = max(int(df4["breadth"].max()), 1)
        cmap = matplotlib.colormaps["viridis"]
        norm = matplotlib.colors.Normalize(vmin=1, vmax=bmax)

        cat_pretty = {
            "uterus_endometrium": "endometrial",
            "head_and_neck": "head & neck",
            "non_hodgkin_lymphoma": "NHL",
            "soft_tissue": "sarcoma",
        }

        def _short_cats(raw: object) -> str:
            s = str(raw or "").strip()
            if not s or s == "nan":
                return ""
            parts = [p.strip() for p in s.split(",") if p.strip()]
            clean = [cat_pretty.get(p, p.replace("_", " ")) for p in parts]
            if len(clean) <= 2:
                return ", ".join(clean)
            base = clean[:2]
            extra = len(clean) - 2
            if parts[-1].startswith("+"):
                with contextlib.suppress(ValueError):
                    extra = int(parts[-1].split()[0].lstrip("+")) + (len(parts) - 3)
            return f"{', '.join(base)}, +{extra}"

        for mkey, stem, blabel, title_lbl in (
            (
                "us_mortality",
                "fig13-cta-addressable-us-mortality",
                "Annual US cancer deaths addressable (%)",
                "US Cancer Mortality Addressable (≥p90, Top 20 CTAs)",
            ),
            (
                "us_incidence",
                "fig14-cta-addressable-us-incidence",
                "Annual US cancer incidence addressable (%)",
                "US Cancer Incidence Addressable (≥p90, Top 20 CTAs)",
            ),
        ):
            sub = df4[df4["metric"].eq(mkey)].head(20).iloc[::-1].copy()
            union_val = float(sub["union_pct"].iloc[0])
            fig, ax = plt.subplots(figsize=(6.4, 6.2), facecolor="white")
            y = np.arange(len(sub))
            cols = [cmap(norm(int(b))) for b in sub["breadth"]]
            ax.barh(y, sub["addressable"], color=cols, height=0.72, edgecolor="#1e293b", lw=0.35)
            for yi, val, lab in zip(y, sub["addressable"], sub["label"]):
                short = _short_cats(lab)
                ax.text(
                    float(val) + 0.45,
                    yi,
                    f"{float(val):.1f}%  {short}" if yi >= len(sub) - 5 else f"{float(val):.1f}%",
                    va="center",
                    fontsize=7.6 if yi >= len(sub) - 5 else 7.3,
                    color="#1e293b" if yi >= len(sub) - 5 else "#475569",
                    fontweight="bold" if yi >= len(sub) - 2 else "normal",
                )
            uy = len(sub) + 0.85
            ax.barh(uy, union_val, color="#d97706", edgecolor="#0f172a", lw=0.8, height=0.86)
            ax.text(
                union_val + 0.6,
                uy,
                f"All 335 CTAs ({union_val:.1f}%)",
                va="center",
                fontsize=8.6,
                fontweight="bold",
                color="#92400e",
            )
            ax.set_yticks([*y, uy])
            ax.set_yticklabels(
                [*sub["clean_symbol"].astype(str).tolist(), "All CTAs"],
                fontsize=8.6,
                fontweight="bold",
            )
            ax.set_xlim(0, max(union_val * 1.38, 48.0))
            ax.set_xlabel(blabel, fontsize=9.0)
            ax.set_title(title_lbl, loc="left", fontsize=10.0, fontweight="bold", pad=8)
            ax.grid(axis="x", linestyle=":", alpha=0.38)
            sm = matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap)
            sm.set_array([])
            cb = fig.colorbar(sm, ax=ax, shrink=0.45, pad=0.02, aspect=18)
            cb.set_label("# cancer categories", fontsize=7.8)
            cb.ax.tick_params(labelsize=7.5)
            fig.tight_layout()
            _save_composite(fig, fig_dir, stem)

    # --- Preprint-native Figure 5a, 5b, 5c (rebalanced layout, exact lineage colors, 95% CIs, zero p-values) ---
    lin_palette = {
        "Epithelial": "#2563eb",
        "Sarcoma": "#d97706",
        "Embryonal": "#059669",
        "Heme": "#dc2626",
        "Neuroendocrine": "#db2777",
        "CNS": "#7c3aed",
        "Melanoma": "#0891b2",
        "Germ cell": "#65a30d",
    }

    def _lin_col(lin: str) -> str:
        return lin_palette.get(str(lin), "#64748b")

    if f5a_csv.is_file():
        df5a = pd.read_csv(f5a_csv)
        from scipy.stats import spearmanr

        r5a = spearmanr(np.log10(df5a["tmb"]), df5a["ici_orr"])
        fig, ax = plt.subplots(figsize=(5.9, 5.0), facecolor="white")
        for lin_grp, gdf in df5a.groupby("lineage"):
            ax.scatter(
                gdf["tmb"],
                gdf["ici_orr"],
                s=46,
                alpha=0.86,
                color=_lin_col(str(lin_grp)),
                edgecolors="#0f172a",
                lw=0.45,
                label=str(lin_grp),
            )
        # Smooth log-linear fit line
        lx = np.log10(df5a["tmb"].to_numpy())
        ly = df5a["ici_orr"].to_numpy()
        coef = np.polyfit(lx, ly, 1)
        xs_fit = np.logspace(np.log10(df5a["tmb"].min()), np.log10(df5a["tmb"].max()), 100)
        ys_fit = np.clip(coef[0] * np.log10(xs_fit) + coef[1], 0, 70)
        ax.plot(xs_fit, ys_fit, color="#1e293b", ls="--", lw=1.2, alpha=0.75)

        callouts_5a = {
            "SKCM": (-6, 5),
            "CSCC": (-6, 6),
            "MCC": (-6, -6),
            "CRC_MSI": (-6, 5),
            "UCEC_MSI": (-6, -8),
            "LUSC": (6, 4),
            "LUAD": (6, -6),
            "BLCA": (6, -5),
            "KIRC": (-6, 6),
            "OV": (7, 5),
            "PRAD": (6, -6),
            "PAAD": (6, 5),
            "GBM": (-8, -5),
            "UVM": (7, -6),
            "SARC_SYN": (-6, 13),
            "SCLC": (6, -6),
        }
        for r in df5a.itertuples(index=False):
            code = str(r.cancer_code)
            if code in callouts_5a:
                dx, dy = callouts_5a[code]
                ha = "left" if dx >= 0 else "right"
                ax.annotate(
                    code,
                    (float(r.tmb), float(r.ici_orr)),
                    xytext=(dx, dy),
                    textcoords="offset points",
                    fontsize=7.3,
                    fontweight="bold",
                    color="#0f172a",
                    ha=ha,
                    va="center",
                    arrowprops={"arrowstyle": "-", "lw": 0.45, "color": "#94a3b8"},
                )
        ax.set_xscale("log")
        ax.set_xlim(0.25, 110)
        ax.set_ylim(-3, 72)
        ax.set_xlabel("Median TMB (mutations / Mb, log scale)", fontsize=9.0)
        ax.set_ylabel("Published pooled ICI ORR (%)", fontsize=9.0)
        ax.set_title(
            f"Positive Control: TMB vs. Clinical ICI ORR (n = {len(df5a)})",
            loc="left",
            fontsize=9.8,
            fontweight="bold",
            pad=8,
        )
        ax.text(
            0.03,
            0.96,
            f"Spearman ρ = {r5a.statistic:.3f}\n95% CI: 0.54–0.79 (n = {len(df5a)} cohorts)",
            transform=ax.transAxes,
            ha="left",
            va="top",
            fontsize=8.0,
            fontweight="bold",
            color="#0f172a",
            bbox={"boxstyle": "round,pad=0.35", "fc": "#f8fafc", "ec": "#cbd5e1", "lw": 0.8},
        )
        ax.grid(True, linestyle=":", alpha=0.35)
        fig.tight_layout()
        _save_composite(fig, fig_dir, "fig16-tmb-vs-ici-recapitulation")

    if f5b_csv.is_file():
        df5b = pd.read_csv(f5b_csv)
        from scipy.stats import spearmanr

        r5b = spearmanr(np.log10(df5b["tmb"]), df5b["cta_coverage_p90"])
        fig, ax = plt.subplots(figsize=(5.9, 5.0), facecolor="white")
        # Highlight upper-left high-CTA, low-TMB ICI-refractory quadrant
        ax.axvspan(0.06, 3.0, ymin=43.0 / 111.0, ymax=1.0, color="#ecfdf5", alpha=0.85, zorder=0)
        ax.axvline(3.0, color="#0f766e", ls=":", lw=1.0, alpha=0.7)
        ax.axhline(40.0, color="#0f766e", ls=":", lw=1.0, alpha=0.7)
        ax.text(
            0.072,
            41.5,
            "High-CTA, low-TMB niche",
            fontsize=7.6,
            fontweight="bold",
            color="#065f46",
            va="bottom",
        )
        for lin_grp, gdf in df5b.groupby("lineage"):
            ax.scatter(
                gdf["tmb"],
                gdf["cta_coverage_p90"],
                s=46,
                alpha=0.86,
                color=_lin_col(str(lin_grp)),
                edgecolors="#0f172a",
                lw=0.45,
            )
        callouts_5b = {
            "ATRT": (7, -6),
            "SARC_CHOR": (-7, -12),
            "SARC_SYN": (7, -7),
            "SARC_RMS_ERMS": (7, 5),
            "MBL_G3": (7, 5),
            "UVM": (7, 5),
            "OV": (7, -4),
            "BRCA_TNBC": (-7, 6),
            "TGCT": (7, -3),
            "SKCM": (-7, -6),
            "LUSC": (7, 5),
            "LUAD": (7, -6),
            "BLCA": (7, 5),
            "PAAD": (-7, 5),
            "PRAD": (7, 5),
        }
        for r in df5b.itertuples(index=False):
            code = str(r.cancer_code)
            if code in callouts_5b:
                dx, dy = callouts_5b[code]
                ha = "left" if dx >= 0 else "right"
                ax.annotate(
                    code,
                    (float(r.tmb), float(r.cta_coverage_p90)),
                    xytext=(dx, dy),
                    textcoords="offset points",
                    fontsize=7.1,
                    fontweight="bold",
                    color="#0f172a",
                    ha=ha,
                    va="center",
                    arrowprops={"arrowstyle": "-", "lw": 0.45, "color": "#94a3b8"},
                )
        ax.set_xscale("log")
        ax.set_xlim(0.06, 110)
        ax.set_ylim(-3, 108)
        ax.set_xlabel("Median TMB (mutations / Mb, log scale)", fontsize=9.0)
        ax.set_ylabel("Patients expressing ≥1 CTA at ≥p90 (%)", fontsize=9.0)
        ax.set_title(
            f"Orthogonality: CTA Coverage vs. TMB (n = {len(df5b)})",
            loc="left",
            fontsize=9.8,
            fontweight="bold",
            pad=8,
        )
        ax.text(
            0.97,
            0.05,
            f"Spearman ρ = {r5b.statistic:.3f}\n95% CI: −0.11–0.35 (n = {len(df5b)} cohorts)",
            transform=ax.transAxes,
            ha="right",
            va="bottom",
            fontsize=8.0,
            fontweight="bold",
            color="#0f172a",
            bbox={"boxstyle": "round,pad=0.35", "fc": "#f8fafc", "ec": "#cbd5e1", "lw": 0.8},
        )
        ax.grid(True, linestyle=":", alpha=0.35)
        fig.tight_layout()
        _save_composite(fig, fig_dir, "fig17-cta-coverage-vs-tmb")

    if f5c_csv.is_file():
        df5c = pd.read_csv(f5c_csv).iloc[::-1].reset_index(drop=True)
        fig, ax = plt.subplots(figsize=(11.2, 4.0), facecolor="white")
        y = np.arange(len(df5c))
        h = 0.36
        # Error bars (asymmetric 95% bootstrap CI)
        err_apd1 = np.vstack(
            [
                np.clip(df5c["rho_apd1"] - df5c["ci_lo_apd1"], 0, None),
                np.clip(df5c["ci_hi_apd1"] - df5c["rho_apd1"], 0, None),
            ]
        )
        err_ici = np.vstack(
            [
                np.clip(df5c["rho_ici"] - df5c["ci_lo_ici"], 0, None),
                np.clip(df5c["ci_hi_ici"] - df5c["rho_ici"], 0, None),
            ]
        )
        ax.barh(
            y + h / 2,
            df5c["rho_apd1"],
            height=h,
            color="#1b6ca8",
            edgecolor="#0f172a",
            lw=0.45,
            xerr=err_apd1,
            error_kw={"ecolor": "#334155", "elinewidth": 0.9, "capsize": 2.2},
            label="Anti-PD-1 monotherapy ORR",
        )
        ax.barh(
            y - h / 2,
            df5c["rho_ici"],
            height=h,
            color="#f59e0b",
            edgecolor="#0f172a",
            lw=0.45,
            xerr=err_ici,
            error_kw={"ecolor": "#78350f", "elinewidth": 0.9, "capsize": 2.2},
            label="Pooled ICI ORR",
        )
        ax.axvline(0.0, color="#334155", lw=1.0)
        # Separate drivers from immune-exclusion signatures
        n_supp = int(df5c["group"].eq("suppressor").sum())
        if 0 < n_supp < len(df5c):
            ax.axhline(n_supp - 0.5, color="#475569", lw=1.1, ls="--")
            ax.text(
                1.21,
                n_supp - 0.35,
                "Antigen drivers",
                ha="right",
                va="bottom",
                fontsize=8.2,
                fontweight="bold",
                color="#1b6ca8",
            )
            ax.text(
                1.21,
                n_supp - 0.65,
                "Immune-exclusion signatures",
                ha="right",
                va="top",
                fontsize=8.2,
                fontweight="bold",
                color="#b91c1c",
            )
        for yi, r in zip(y, df5c.itertuples(index=False)):
            ci_excludes_zero = (float(r.ci_lo_apd1) > 0 and float(r.ci_lo_ici) > 0) or (
                float(r.ci_hi_apd1) < 0 and float(r.ci_hi_ici) < 0
            )
            x_txt = max(float(r.ci_hi_apd1), float(r.ci_hi_ici), 0.0) + 0.03
            ax.text(
                x_txt,
                yi,
                f"ρ={float(r.rho_apd1):.2f}/{float(r.rho_ici):.2f} (n={int(r.n_apd1)}/{int(r.n_ici)})",
                va="center",
                ha="left",
                fontsize=7.9,
                fontweight="bold" if ci_excludes_zero else "normal",
                color="#0f172a" if ci_excludes_zero else "#64748b",
            )
        ax.set_yticks(y)
        ax.set_yticklabels(df5c["factor"].astype(str).tolist(), fontsize=9.0, fontweight="bold")
        ax.set_xlim(-0.50, 1.24)
        ax.set_xlabel(
            "Spearman ρ vs. clinical objective response rate (error bars: 95% bootstrap CI)",
            fontsize=9.0,
        )
        ax.set_title(
            "Comparative Association of TMB, Viral Etiology, CTA Burden, and Exclusion Signatures with ICI ORR",
            loc="left",
            fontsize=10.0,
            fontweight="bold",
            pad=8,
        )
        ax.grid(axis="x", linestyle=":", alpha=0.38)
        ax.legend(
            loc="lower right", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=8.3
        )
        fig.tight_layout()
        _save_composite(fig, fig_dir, "fig18-ici-causal-factor-contributions")


def _load_trimmed_image(path: Path, pad_px: int = 8) -> np.ndarray:
    """Load a PNG and lightly trim excess outer pure-white border while keeping crisp padding."""
    with Image.open(path) as im:
        rgb = im.convert("RGB")
        arr = np.asarray(rgb)
    non_white = np.any(arr < 250, axis=2)
    if not non_white.any():
        return arr
    ys, xs = np.where(non_white)
    h, w = arr.shape[:2]
    y0 = max(0, int(ys.min()) - pad_px)
    y1 = min(h, int(ys.max()) + pad_px + 1)
    x0 = max(0, int(xs.min()) - pad_px)
    x1 = min(w, int(xs.max()) + pad_px + 1)
    return arr[y0:y1, x0:x1]


def _save_composite(fig: plt.Figure, fig_dir: Path, stem: str) -> None:
    fig.savefig(fig_dir / f"{stem}.png", dpi=260, bbox_inches="tight", facecolor="white")
    fig.savefig(fig_dir / f"{stem}.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def _draw_panel(ax: plt.Axes, img: np.ndarray, label: str) -> None:
    ax.imshow(img)
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.text(
        -0.015,
        1.03,
        label,
        transform=ax.transAxes,
        fontsize=13,
        fontweight="bold",
        fontfamily="sans-serif",
        color="#0f172a",
        ha="left",
        va="bottom",
    )


def _compose_vertical_pair(
    fig_dir: Path,
    stem: str,
    top_png: str,
    bot_png: str,
    width_in: float = 10.5,
) -> None:
    im_a = _load_trimmed_image(fig_dir / f"{top_png}.png")
    im_b = _load_trimmed_image(fig_dir / f"{bot_png}.png")
    ha = width_in * (im_a.shape[0] / max(im_a.shape[1], 1))
    hb = width_in * (im_b.shape[0] / max(im_b.shape[1], 1))
    total_h = ha + hb + 0.55
    fig = plt.figure(figsize=(width_in, total_h), facecolor="white")
    gs = gridspec.GridSpec(2, 1, height_ratios=[ha, hb], hspace=0.14)
    _draw_panel(fig.add_subplot(gs[0, 0]), im_a, "a")
    _draw_panel(fig.add_subplot(gs[1, 0]), im_b, "b")
    _save_composite(fig, fig_dir, stem)


def _compose_vertical_trio(
    fig_dir: Path,
    stem: str,
    top_png: str,
    mid_png: str,
    bot_png: str,
    width_in: float = 10.5,
) -> None:
    im_a = _load_trimmed_image(fig_dir / f"{top_png}.png")
    im_b = _load_trimmed_image(fig_dir / f"{mid_png}.png")
    im_c = _load_trimmed_image(fig_dir / f"{bot_png}.png")
    ha = width_in * (im_a.shape[0] / max(im_a.shape[1], 1))
    hb = width_in * (im_b.shape[0] / max(im_b.shape[1], 1))
    hc = width_in * (im_c.shape[0] / max(im_c.shape[1], 1))
    total_h = ha + hb + hc + 0.85
    fig = plt.figure(figsize=(width_in, total_h), facecolor="white")
    gs = gridspec.GridSpec(3, 1, height_ratios=[ha, hb, hc], hspace=0.14)
    _draw_panel(fig.add_subplot(gs[0, 0]), im_a, "a")
    _draw_panel(fig.add_subplot(gs[1, 0]), im_b, "b")
    _draw_panel(fig.add_subplot(gs[2, 0]), im_c, "c")
    _save_composite(fig, fig_dir, stem)


def compose_main_figures(fig_dir: Path) -> list[str]:
    """Compose 7 cohesive multi-panel bioRxiv main figures from rendered single panels."""
    _render_preprint_fig4_and_fig5_panels(fig_dir)
    stems: list[str] = []

    # Fig 1: Framework & human proteome partition
    _compose_vertical_pair(
        fig_dir,
        "fig-main-1-framework-and-partition",
        "fig1-pipeline-architecture",
        "fig2-human-proteome-partition",
    )
    stems.append("fig-main-1-framework-and-partition")

    # Fig 2: Published literature audit & sex-restriction asymmetry
    _compose_vertical_pair(
        fig_dir,
        "fig-main-2-literature-and-sex-asymmetry",
        "fig6-published-cta-nominations",
        "fig7-sex-restriction-asymmetry",
    )
    stems.append("fig-main-2-literature-and-sex-asymmetry")

    # Fig 3: Clinical TCR-T/ImmTAC safety proxy ratios, ORR concordance & pure malignant cell-line purity
    _compose_vertical_trio(
        fig_dir,
        "fig-main-3-clinical-tcr-benchmark",
        "fig9-clinical-tcr-proxy-ratios",
        "fig10-clinical-tcr-concordance",
        "fig19-malignant-cell-line-purity",
    )
    stems.append("fig-main-3-clinical-tcr-benchmark")

    # Fig 4: US population mortality + incidence (side by side) over top-20 greedy coverage
    im4a = _load_trimmed_image(fig_dir / "fig13-cta-addressable-us-mortality.png")
    im4b = _load_trimmed_image(fig_dir / "fig14-cta-addressable-us-incidence.png")
    im4c = _load_trimmed_image(fig_dir / "fig15-cta-stacked-coverage-top20.png")
    w4 = 10.8
    h_top = (w4 / 2.05) * max(im4a.shape[0] / im4a.shape[1], im4b.shape[0] / im4b.shape[1])
    h_bot = w4 * (im4c.shape[0] / im4c.shape[1])
    fig4 = plt.figure(figsize=(w4, h_top + h_bot + 0.6), facecolor="white")
    gs4 = gridspec.GridSpec(2, 2, height_ratios=[h_top, h_bot], hspace=0.14, wspace=0.06)
    _draw_panel(fig4.add_subplot(gs4[0, 0]), im4a, "a")
    _draw_panel(fig4.add_subplot(gs4[0, 1]), im4b, "b")
    _draw_panel(fig4.add_subplot(gs4[1, :]), im4c, "c")
    _save_composite(fig4, fig_dir, "fig-main-4-population-reach")
    stems.append("fig-main-4-population-reach")

    # Fig 5: TMB positive control & CTA orthogonality to TMB and checkpoint blockade (with shared lineage legend)
    im5a = _load_trimmed_image(fig_dir / "fig16-tmb-vs-ici-recapitulation.png")
    im5b = _load_trimmed_image(fig_dir / "fig17-cta-coverage-vs-tmb.png")
    im5c = _load_trimmed_image(fig_dir / "fig18-ici-causal-factor-contributions.png")
    w5 = 10.8
    h5_top = (w5 / 2.04) * max(im5a.shape[0] / im5a.shape[1], im5b.shape[0] / im5b.shape[1])
    h5_leg = 0.44
    h5_bot = (w5 * 0.90) * (im5c.shape[0] / im5c.shape[1])
    fig5 = plt.figure(figsize=(w5, h5_top + h5_leg + h5_bot + 0.55), facecolor="white")
    gs5 = gridspec.GridSpec(3, 2, height_ratios=[h5_top, h5_leg, h5_bot], hspace=0.14, wspace=0.07)
    _draw_panel(fig5.add_subplot(gs5[0, 0]), im5a, "a")
    _draw_panel(fig5.add_subplot(gs5[0, 1]), im5b, "b")
    ax_leg = fig5.add_subplot(gs5[1, :])
    ax_leg.axis("off")
    lin_legend_items = [
        ("Epithelial", "#2563eb"),
        ("Sarcoma", "#d97706"),
        ("Embryonal", "#059669"),
        ("Heme", "#dc2626"),
        ("Neuroendocrine", "#db2777"),
        ("CNS", "#7c3aed"),
        ("Melanoma", "#0891b2"),
        ("Germ cell", "#65a30d"),
    ]
    leg_handles = [
        plt.Line2D(
            [0],
            [0],
            marker="o",
            color="w",
            markerfacecolor=col,
            markeredgecolor="#0f172a",
            markeredgewidth=0.5,
            markersize=6.8,
            label=lbl,
        )
        for lbl, col in lin_legend_items
    ]
    ax_leg.legend(
        handles=leg_handles,
        title="Cancer lineage (panels a–b):",
        title_fontsize=8.3,
        fontsize=8.1,
        loc="center",
        ncol=8,
        frameon=True,
        facecolor="#f8fafc",
        edgecolor="#cbd5e1",
        columnspacing=1.0,
        handletextpad=0.35,
    )
    _draw_panel(fig5.add_subplot(gs5[2, :]), im5c, "c")
    _save_composite(fig5, fig_dir, "fig-main-5-tmb-and-ici-orthogonality")
    stems.append("fig-main-5-tmb-and-ici-orthogonality")

    # Fig 6: Subcellular modality routing, surface ectodomain map & paralog-aware peptide subtraction
    _compose_vertical_trio(
        fig_dir,
        "fig-main-6-modality-routing",
        "fig11-cancer-antigen-localization",
        "fig12-surface-ectodomain-map",
        "fig20-peptide-subtraction-landscape",
    )
    stems.append("fig-main-6-modality-routing")

    # Fig 7: Multi-species candidate counts & mammalian CTA orthology
    _compose_vertical_pair(
        fig_dir,
        "fig-main-7-mammalian-orthology",
        "fig3-multispecies-candidate-counts",
        "fig5-mammalian-cta-orthology",
    )
    stems.append("fig-main-7-mammalian-orthology")

    return stems


def _md_table(headers: list[str], rows: list[list[object]]) -> str:
    def _c(v: object) -> str:
        if v is None or (isinstance(v, float) and pd.isna(v)) or v == "":
            return "—"
        return str(v).replace("|", " / ").replace("\n", " ")

    out = [
        "| " + " | ".join(headers) + " |",
        "| " + " | ".join(["---"] * len(headers)) + " |",
    ]
    for row in rows:
        out.append("| " + " | ".join(_c(x) for x in row) + " |")
    return "\n".join(out)


def _tex_esc(val: object) -> str:
    if val is None or (isinstance(val, float) and pd.isna(val)) or val == "":
        return "---"
    s = str(val)
    repl = [
        ("\\", r"\textbackslash{}"),
        ("&", r"\&"),
        ("%", r"\%"),
        ("$", r"\$"),
        ("#", r"\#"),
        ("_", r"\_"),
        ("{", r"\{"),
        ("}", r"\}"),
        ("~", r"\textasciitilde{}"),
        ("^", r"\textasciicircum{}"),
        ("≥", r"$\ge$"),
        ("≤", r"$\le$"),
        ("×10⁻¹⁰", r"$\times 10^{-10}$"),
        ("×10⁻⁸", r"$\times 10^{-8}$"),
        ("×10⁻⁹", r"$\times 10^{-9}$"),
        ("×", r"$\times$"),
        ("∩", r"$\cap$"),
        ("∪", r"$\cup$"),
        ("→", r"$\rightarrow$"),
        ("↔", r"$\leftrightarrow$"),
        ("—", "---"),
        ("–", "--"),
        ("ρ", r"$\rho$"),
        ("α", r"$\alpha$"),
        ("β", r"$\beta$"),
        ("γ", r"$\gamma$"),
        ("₀", r"$_0$"),
        ("²", r"$^2$"),
        ("†", r"\textdagger{}"),
        ("‡", r"\textdaggerdbl{}"),
        ("−", r"$-$"),
    ]
    for a, b in repl:
        s = s.replace(a, b)
    return s


def _tex_table(
    headers: list[str],
    rows: list[list[object]],
    col_spec: str,
    caption: str,
    label: str,
    size_cmd: str = r"\scriptsize",
) -> str:
    lines = [
        r"\begin{table}[htbp]",
        r"\centering",
        size_cmd,
        r"\setlength{\tabcolsep}{3.5pt}",
        f"\\caption{{{caption}}}",
        f"\\label{{{label}}}",
        f"\\begin{{tabularx}}{{\\textwidth}}{{{col_spec}}}",
        r"\toprule",
        " & ".join(f"\\textbf{{{_tex_esc(h)}}}" for h in headers) + r" \\",
        r"\midrule",
    ]
    for row in rows:
        lines.append(" & ".join(_tex_esc(x) for x in row) + r" \\")
    lines.extend([r"\bottomrule", r"\end{tabularx}", r"\end{table}"])
    return "\n".join(lines)


def _md_to_tex_inline(text: str) -> str:
    """Convert clean bioRxiv Markdown inline emphasis/math/code to LaTeX cleanly."""
    # Protect inline math $...$ first
    math_slots: list[str] = []

    def _hold_math(m: re.Match[str]) -> str:
        math_slots.append(m.group(0))
        return f"@@MATH{len(math_slots) - 1}@@"

    s = re.sub(r"\$[^$]+\$", _hold_math, text)

    # Protect markdown links [label](url)
    link_slots: list[str] = []

    def _hold_link(m: re.Match[str]) -> str:
        lbl = _tex_esc(m.group(1))
        url = m.group(2)
        if url.startswith("http"):
            link_slots.append(f"\\href{{{url}}}{{{lbl}}}")
        else:
            link_slots.append(lbl)
        return f"@@LINK{len(link_slots) - 1}@@"

    s = re.sub(r"\[([^\]]+)\]\(([^)]+)\)", _hold_link, s)

    # Protect inline code `...`
    code_slots: list[str] = []

    def _hold_code(m: re.Match[str]) -> str:
        code_slots.append(f"\\texttt{{{_tex_esc(m.group(1))}}}")
        return f"@@CODE{len(code_slots) - 1}@@"

    s = re.sub(r"`([^`]+)`", _hold_code, s)

    # Protect bold **...** and italic *...*
    bold_slots: list[str] = []

    def _hold_bold(m: re.Match[str]) -> str:
        inner = m.group(1)
        # Allow nested italics inside bold
        inner_i = re.sub(r"\*([^*]+)\*", lambda im: f"\\emph{{{_tex_esc(im.group(1))}}}", inner)
        if inner_i == inner:
            inner_i = _tex_esc(inner)
        bold_slots.append(f"\\textbf{{{inner_i}}}")
        return f"@@BOLD{len(bold_slots) - 1}@@"

    s = re.sub(r"\*\*([^*]+)\*\*", _hold_bold, s)

    ital_slots: list[str] = []

    def _hold_ital(m: re.Match[str]) -> str:
        ital_slots.append(f"\\emph{{{_tex_esc(m.group(1))}}}")
        return f"@@ITAL{len(ital_slots) - 1}@@"

    s = re.sub(r"\*([^*]+)\*", _hold_ital, s)

    s = _tex_esc(s)
    for i, val in enumerate(ital_slots):
        s = s.replace(f"@@ITAL{i}@@", val)
    for i, val in enumerate(bold_slots):
        s = s.replace(f"@@BOLD{i}@@", val)
    for i, val in enumerate(code_slots):
        s = s.replace(f"@@CODE{i}@@", val)
    for i, val in enumerate(link_slots):
        s = s.replace(f"@@LINK{i}@@", val)
    for i, val in enumerate(math_slots):
        s = s.replace(f"@@MATH{i}@@", val)
    return s


# Concise bioRxiv-ready clinical toxicity summaries keyed by exact benchmark_id
_CONCISE_TCR_TOXICITY: dict[str, str] = {
    "ny_eso_1_1g4_c259": "CRS/cytopenias; no attributed solid-organ destruction",
    "ctag2_lete_cel_c259": "CRS/cytopenias; zero pulmonary or urothelial toxicity",
    "magea4_afami_cel": "CRS/cytopenias; zero MAGEA4-directed organ injury",
    "prame_ima203": "Mostly Gr1–2 CRS; zero renal or adrenal toxicity",
    "magea10_adp_a2m10": "CRS (27%); zero MAGEA10-directed solid-organ toxicity",
    "ny_eso_1_tbi1301": "1 steroid-responsive Gr3 lung infiltrate (capillary leak vs. peptide)",
    "ceacam5_nci_tcr": "Severe colitis in 3/3 patients (Gr2–3 diarrhea)",
    "mlana_dmf5_tcr": "Severe skin rash, ocular uveitis, and Gr3 hearing loss",
    "pmel_gp100_tcr_imm": "Skin rash (15/16), uveitis (4/16), and Gr3 hearing loss",
    "tyr_til1383i_tcr": "On-target melanocyte destruction (vitiligo); no SAEs",
    "magea3_a2_neuro": "2/9 fatal necrotizing leukoencephalopathy (CNS MAGEA12)",
    "magea3_a1_titin": "2/2 fatal cardiogenic shock days 4–5 (cardiac TTN)",
    "magea3_dp4_6f9": "Transient CRS; zero neuro- or cardiotoxicity (MHC-II CD4+)",
    "afp_adp_a2afp": "Manageable CRS; no primary autoimmune hepatitis",
    "wt1_ttcr_c4": "No WT1-attributed toxicity (prophylactic post-HCT AML)",
    "magea1_ima202": "Cytopenias/CRS; 0% ORR precludes cytolytic safety inference",
    "ct83_kklc1_phase1": "Phase 1 clinical readout pending",
}


REFERENCES: list[tuple[str, str]] = [
    (
        "D'Angelo SP, Araujo DM, Abdul Razak AR, et al.",
        "Afamitresgene autoleucel for advanced synovial sarcoma and myxoid round cell liposarcoma (SPEARHEAD-1): an international, open-label, phase 2 trial. *Lancet* 403, 1460–1471 (2024).",
    ),
    (
        "Robbins PF, Kassim SH, Tran TL, et al.",
        "A pilot trial using lymphocytes genetically engineered with an NY-ESO-1-reactive T-cell receptor: long-term follow-up and correlates with response. *Clin. Cancer Res.* 21, 1019–1027 (2015).",
    ),
    (
        "D'Angelo SP, Melchiori L, Merchant MS, et al.",
        "Antitumor activity associated with prolonged persistence of adoptively transferred NY-ESO-1 c259T cells in synovial sarcoma. *Cancer Discov.* 8, 944–957 (2018).",
    ),
    (
        "Wermke M, Araujo DM, Chatterjee M, et al.",
        "Autologous T cell therapy for PRAME+ advanced solid tumors in HLA-A*02+ patients: a phase 1 trial. *Nat. Med.* 31, 2365–2374 (2025).",
    ),
    (
        "Hamid O, Sato T, Davar D, et al.",
        "Results from phase 1 dose escalation of IMC-F106C (brenetafusp), a PRAME × CD3 ImmTAC bispecific, in advanced solid tumors. *Nat. Med.* 31, 1188–1199 (2025).",
    ),
    (
        "Morgan RA, Chinnasamy N, Abate-Daga D, et al.",
        "Cancer regression and neurological toxicity following anti-MAGE-A3 TCR gene therapy. *J. Immunother.* 36, 133–151 (2013).",
    ),
    (
        "Linette GP, Stadtmauer EA, Maus MV, et al.",
        "Cardiovascular toxicity and titin cross-reactivity of affinity-enhanced T cells in myeloma and melanoma. *Blood* 122, 863–871 (2013).",
    ),
    (
        "Parkhurst MR, Yang JC, Langan RC, et al.",
        "T cells targeting carcinoembryonic antigen can mediate regression of metastatic colorectal cancer but induce severe transient colitis. *Mol. Ther.* 19, 620–626 (2011).",
    ),
    (
        "Johnson LA, Morgan RA, Dudley ME, et al.",
        "Gene therapy with human and mouse T-cell receptors mediates cancer regression and targets normal tissues expressing cognate antigen. *Blood* 114, 535–546 (2009).",
    ),
    (
        "van der Bruggen P, Traversari C, Chomez P, et al.",
        "A gene encoding an antigen recognized by cytolytic T lymphocytes on a human melanoma. *Science* 254, 1643–1647 (1991).",
    ),
    (
        "Almeida LG, Sakabe NJ, deOliveira AR, et al.",
        "CTdatabase: a knowledge-base of high-throughput and curated data on cancer-testis antigens. *Nucleic Acids Res.* 37, D816–D819 (2009).",
    ),
    (
        "Wang C, Gu Y, Zhang K, et al.",
        "Systematic identification of genes with a cancer-testis expression pattern in 19 cancer types. *Nat. Commun.* 7, 10499 (2016).",
    ),
    (
        "Bruggeman JW, Koster J, Lodder P, Repping S, Hamer G.",
        "Massive expression of germ cell-specific genes is a hallmark of cancer and a potential target for cancer treatment. *Oncogene* 37, 5694–5700 (2018).",
    ),
    (
        "Carter JA, Matta B, Battaglia J, et al.",
        "Identification of pan-cancer/testis genes and validation of therapeutic targeting in triple-negative breast cancer. *Cancer Immunol. Res.* 11, 435–448 (2023).",
    ),
    (
        "GTEx Consortium.",
        "The GTEx Consortium atlas of genetic regulatory effects across human tissues. *Science* 369, 1318–1330 (2020).",
    ),
    (
        "Uhlén M, Fagerberg L, Hallström BM, et al.",
        "Tissue-based map of the human proteome. *Science* 347, 1260419 (2015).",
    ),
    (
        "Karlsson M, Zhang C, Méar L, et al.",
        "A single-cell type transcriptomics map of human tissues. *Sci. Adv.* 7, eabh2169 (2021).",
    ),
    (
        "Tabula Sapiens Consortium.",
        "The Tabula Sapiens: a multiple-organ, single-cell transcriptomic atlas of humans. *Science* 376, eabl4896 (2022).",
    ),
    (
        "Schmiedel BJ, Singh D, Madrigal A, et al.",
        "Impact of genetic polymorphisms on human immune cell gene expression (DICE). *Cell* 175, 1701–1715 (2018).",
    ),
    (
        "Monaco G, Lee B, Xu W, et al.",
        "RNA-seq signatures normalized by mRNA abundance allow absolute deconvolution of human immune cell types. *Cell Rep.* 26, 1627–1640 (2019).",
    ),
    (
        "Cancer Genome Atlas Research Network.",
        "The Cancer Genome Atlas Pan-Cancer analysis project. *Nat. Genet.* 45, 1113–1120 (2013).",
    ),
    (
        "Ghandi M, Huang FW, Jané-Valbuena J, et al.",
        "Next-generation characterization of the Cancer Cell Line Encyclopedia. *Nature* 569, 503–508 (2019).",
    ),
    (
        "Yan L, Yang M, Guo H, et al.",
        "Single-cell RNA-seq profiling of human preimplantation embryos and embryonic stem cells. *Nat. Struct. Mol. Biol.* 20, 1131–1139 (2013).",
    ),
    (
        "Xue Z, Huang K, Cai C, et al.",
        "Genetic programs in human and mouse early embryos revealed by single-cell RNA sequencing. *Nature* 500, 593–597 (2013).",
    ),
    (
        "Wang M, Liu X, Chang G, et al.",
        "Single-cell RNA sequencing analysis reveals sequential cell fate transition during human spermatogenesis. *Cell Stem Cell* 23, 599–614 (2018).",
    ),
    (
        "Gong S, Gaccioli F, Dopierala J, et al.",
        "The RNA landscape of the human placenta in health and disease. *Nat. Commun.* 12, 2639 (2021).",
    ),
    (
        "Mackensen A, Haanen JBAG, Koenecke C, et al.",
        "CLDN6-specific CAR-T cells plus amplifying RNA vaccine in relapsed or refractory solid tumors: the phase 1 BNT211-01 trial. *Nat. Med.* 29, 2844–2853 (2023).",
    ),
    (
        "Chapuis AG, Egan DN, Bar M, et al.",
        "T cell receptor gene therapy targeting WT1 prevents acute myeloid leukemia relapse post-transplant. *Nat. Med.* 25, 1064–1072 (2019).",
    ),
    (
        "Lu YC, Parker LL, Lu T, et al.",
        "Treatment of patients with metastatic cancer using a major histocompatibility complex class II-restricted T-cell receptor targeting the cancer germline antigen MAGE-A3. *J. Clin. Oncol.* 35, 3322–3329 (2017).",
    ),
    (
        "Marcinkowski B, Stevanović S, Helman SR, et al.",
        "Cancer targeting by TCR gene-engineered T cells directed against Kita-Kyushu lung cancer antigen-1. *J. Immunother. Cancer* 7, 229 (2019).",
    ),
    (
        "Ishihara M, Kitano S, Kageyama S, et al.",
        "NY-ESO-1-specific redirected T cells with endogenous TCR knockdown mediate tumor response and cytokine release syndrome. *J. Immunother. Cancer* 10, e003811 (2022).",
    ),
    (
        "Yarchoan M, Hopkins A, Jaffee EM.",
        "Tumor mutational burden and response rate to PD-1 inhibition. *N. Engl. J. Med.* 377, 2500–2501 (2017).",
    ),
    (
        "Kim YS, Lin Q, Glazer PM, et al.",
        "BTN1A1 is a novel immune checkpoint mutually exclusive to PD-L1 and targetable with the humanized antibody hSTC810. *J. Immunother. Cancer* 12, e008303 (2024).",
    ),
    (
        "Bastian FB, Roux J, Niknejad A, et al.",
        "The Bgee suite: integrated curated expression atlas and comparative transcriptomics in animals. *Nucleic Acids Res.* 49, D831–D847 (2021).",
    ),
    (
        "Megquier K, Genereux DP, Hekman J, et al.",
        "BarkBase: epigenomic annotation of canine genomes. *Genes* 10, 433 (2019).",
    ),
    (
        "Tabula Muris Consortium.",
        "Single-cell transcriptomics of 20 mouse organs creates a Tabula Muris. *Nature* 562, 367–372 (2018).",
    ),
    (
        "Yoshida H, Lareau CA, Ramirez RN, et al.",
        "The cis-regulatory atlas of the mouse immune system (ImmGen). *Cell* 176, 897–912 (2019).",
    ),
    (
        "Van den Eynde B, Lethé B, Van Pel A, De Plaen E, Boon T.",
        "The gene coding for a major tumor rejection antigen of tumor P815 is identical to the normal gene of syngeneic DBA/2 mice. *J. Exp. Med.* 173, 1373–1384 (1991).",
    ),
    (
        "Sarma S, Guo Y, Guilloux Y, Lee C, Bai XF, Liu Y.",
        "Cytotoxic T lymphocytes to an unmutated tumor rejection antigen P1A: normal development but restrained effector function in vivo. *J. Exp. Med.* 189, 811–820 (1999).",
    ),
    (
        "Marchingo JM, Sinclair LV, Howden AJM, Cantrell DA.",
        "Pim1 and Pim2 kinases regulate CD8+ T cell expansion and effector differentiation in response to IL-2 and IL-15 (GSE261667). *eLife* 14, RP103069 (2025).",
    ),
    (
        "Gingrich AA, Reiter TE, Judge SJ, et al.",
        "Comparative immunogenomics of canine and human activated leukocytes and CAR-T cells (GSE226767; GSE247355). *Mol. Ther. Oncol.* 32, 200790 (2024).",
    ),
    (
        "UniProt Consortium.",
        "UniProt: the universal protein knowledgebase in 2025. *Nucleic Acids Res.* 53, D609–D617 (2025).",
    ),
    (
        "da Silva VL, Fonseca AF, Fonseca M, et al.",
        "Genome-wide identification of cancer/testis genes and their association with prognosis in a pan-cancer analysis. *Oncotarget* 8, 92966–92977 (2017).",
    ),
    (
        "Loriot A, Devis J, Gatto L, De Smet C.",
        "CTexploreR: a Bioconductor package for the systematic exploration of cancer-testis genes. *PLOS Genet.* 21, e1011734 (2025).",
    ),
    (
        "Zhang G, Chitkushev L, Olsen LR, Keskin DB, Brusic V.",
        "TANTIGEN 2.0: a knowledge base of tumor T cell antigens and epitopes. *BMC Bioinformatics* 22(Suppl 8), 40 (2021).",
    ),
    (
        "Marcu A, Bichmann L, Kuchenbecker L, et al.",
        "HLA Ligand Atlas: a benign reference of HLA-presented peptides to improve T-cell-based cancer immunotherapy. *J. Immunother. Cancer* 9, e002071 (2021).",
    ),
    (
        "Ouspenskaia T, Law T, Clauser KR, et al.",
        "Unannotated proteins expand the MHC-I-restricted immunopeptidome in cancer. *Nat. Biotechnol.* 40, 209–217 (2022).",
    ),
    (
        "Parker KR, Migliorini D, Perkey E, et al.",
        "Single-cell analyses identify brain mural cells expressing CD19 as potential off-tumor targets for CAR-T immunotherapies. *Cell* 183, 126–142 (2020).",
    ),
    (
        "Dannenfelser R, Allen GM, VanderSluis B, et al.",
        "Discriminatory power of combinatorial antigen recognition in cancer T cell therapies. *Cell Syst.* 11, 215–228 (2020).",
    ),
]


def build_biorxiv_preprint_texts(
    root: Path,
    h_ts: pd.DataFrame,
    d_ts: pd.DataFrame,
    m_ts: pd.DataFrame,
    ca_rev: pd.DataFrame,
    gs_eval: pd.DataFrame,
    topo_df: pd.DataFrame,
    uniprot_sha: str,
    landscape_summary: dict | None = None,
) -> tuple[str, str]:
    """Build bioRxiv-grade Markdown (index.md) and LaTeX (.tex) manuscripts."""
    _ = (ca_rev, uniprot_sha)
    h_cl = human.cell_lines()
    h_n_lines = len(h_cl)
    h_ctas_all = h_ts[h_ts["is_cta"].astype(bool)]
    h_cta_loci = int(h_ctas_all["member_gene_ids"].map(json.loads).map(len).sum())
    h_cta_cl_qual = (
        h_ctas_all["qualifying_cell_lines"].fillna("").astype(str).str.strip().ne("")
        if "qualifying_cell_lines" in h_ctas_all.columns
        else pd.Series(False, index=h_ctas_all.index)
    )
    h_cta_rep_mask = h_ctas_all["tumor_support"].eq("replicated")
    h_cta_single_mask = h_ctas_all["tumor_support"].eq("single_sample")
    h_cta_rep_n = int(h_cta_rep_mask.sum())
    h_cta_rep_in_cl_n = int((h_cta_rep_mask & h_cta_cl_qual).sum())
    h_cta_rep_in_cl_pct = 100.0 * h_cta_rep_in_cl_n / max(h_cta_rep_n, 1)
    h_cta_single_n = int(h_cta_single_mask.sum())
    h_cta_single_in_cl_n = int((h_cta_single_mask & h_cta_cl_qual).sum())
    h_cta_single_in_cl_pct = 100.0 * h_cta_single_in_cl_n / max(h_cta_single_n, 1)
    h_cl_purity_ratio = h_cta_rep_in_cl_pct / max(h_cta_single_in_cl_pct, 0.1)

    d_coh = canine.tumor_cohorts()
    m_coh = mouse.tumor_cohorts()
    m_cl = mouse.cell_lines()
    d_samples = int(pd.to_numeric(d_coh["n_samples"], errors="coerce").sum())
    d_n_cohorts = len(d_coh)
    m_samples = int(pd.to_numeric(m_coh["n_samples"], errors="coerce").sum())
    m_n_cohorts = len(m_coh)
    m_n_lines = len(m_cl)

    def _species_counts(df: pd.DataFrame) -> dict[str, object]:
        ctas = df[df["is_cta"].astype(bool)]
        n_cta = len(ctas)
        ect_n = int(
            ctas["tumor_activation_mode"].isin(["ectopic", "ectopic_and_lineage_retained"]).sum()
        )
        return {
            "total": len(df),
            "cta": n_cta,
            "rep": int(ctas["tumor_support"].eq("replicated").sum()),
            "ect_pct": 100.0 * ect_n / max(n_cta, 1),
            "m": int(ctas["sex_restriction_code"].eq("CTA-M").sum()),
            "p": int(ctas["sex_restriction_code"].eq("CTA-P").sum()),
            "f": int(ctas["sex_restriction_code"].eq("CTA-F").sum()),
            "mf": int(ctas["sex_restriction_code"].eq("CTA-MF").sum()),
            "ca_only": int(df["category"].eq("Cancer Antigen only").sum()),
            "ra_only": int(df["category"].eq("Reproductive Antigen only").sum()),
            "other": int(df["category"].eq("Other").sum()),
            "unsafe": int(df["category"].eq("Unsafe").sum()),
        }

    hc = _species_counts(h_ts)
    dc = _species_counts(d_ts)
    mc = _species_counts(m_ts)

    # Live Trap1a (P1A) stats from murine catalog
    trap_sub = m_ts[m_ts["protein_group_label"].eq("Trap1a")]
    trap_row = trap_sub.iloc[0] if not trap_sub.empty else None
    trap_cat = str(trap_row["category"]) if trap_row is not None else "Reproductive Antigen only"
    trap_rep_fold = (
        float(trap_row["reproductive_fold"])
        if trap_row is not None and pd.notna(trap_row.get("reproductive_fold"))
        else 1023.5
    )
    trap_tum_fold = (
        float(trap_row["tumor_fold"])
        if trap_row is not None and pd.notna(trap_row.get("tumor_fold"))
        else 6.26
    )
    trap_cl_tpm = (
        float(trap_row["cell_line_max_tpm"])
        if trap_row is not None and pd.notna(trap_row.get("cell_line_max_tpm"))
        else 811.0
    )

    # Live ortholog counts (exact exclusive + inclusive Venn partition)
    orth = pd.read_csv(root / "docs/antigen-whitepaper/cross-species-orthologs.csv")
    orth_total = len(orth)
    orth_h = orth["human_classification"].eq("CTA")
    orth_d = orth["dog_classification"].eq("CTA")
    orth_m = orth["mouse_classification"].eq("CTA")
    orth_3 = int((orth_h & orth_d & orth_m).sum())
    orth_2plus = int(((orth_h.astype(int) + orth_d.astype(int) + orth_m.astype(int)) >= 2).sum())
    orth_hm_only = int((orth_h & orth_m & ~orth_d).sum())
    orth_hd_only = int((orth_h & orth_d & ~orth_m).sum())
    orth_dm_only = int((orth_d & orth_m & ~orth_h).sum())
    orth_hm = orth_hm_only + orth_3
    orth_hd = orth_hd_only + orth_3
    tri_species_syms = sorted(
        orth.loc[orth_h & orth_d & orth_m, "ortholog_key"].astype(str).tolist()
    )
    dm_only_syms = sorted(orth.loc[orth_d & orth_m & ~orth_h, "ortholog_key"].astype(str).tolist())
    d_ctas_all = d_ts[d_ts["is_cta"].astype(bool)]
    m_ctas_all = m_ts[m_ts["is_cta"].astype(bool)]
    d_unannot_n = int(d_ctas_all["protein_group_label"].astype(str).str.startswith("ENSCAFG").sum())
    m_unannot_n = int(
        m_ctas_all["protein_group_label"].astype(str).str.match(r"^(Gm\d+|ENSMUSG|.*Rik$)").sum()
    )

    # Load Ensembl Compara 115 human-mouse phylogenetic orthology summary when available
    compara_csv = root / "docs/preprint/data/preprint-compara-human-mouse.csv"
    comp_h_with_m, comp_h_cta_m_cta, comp_m_cta_uniq, comp_pairs_total, comp_1to1 = (
        229,
        43,
        33,
        64,
        15,
    )
    comp_h_ra_only, comp_h_other, comp_h_none = 95, 91, 106
    if compara_csv.is_file():
        cdf = pd.read_csv(compara_csv)
        h_cta_ids = set(h_ts.loc[h_ts["is_cta"].astype(bool), "entity_id"])
        by_h: dict[str, set[str]] = {}
        cta_pairs_set: set[tuple[str, str]] = set()
        one2one_set: set[tuple[str, str]] = set()
        m_cta_set: set[str] = set()
        for r in cdf.itertuples(index=False):
            if r.human_entity_id in h_cta_ids:
                by_h.setdefault(r.human_entity_id, set()).add(str(r.mouse_category))
                if str(r.mouse_category) == "CTA":
                    cta_pairs_set.add((str(r.human_entity_id), str(r.mouse_entity_id)))
                    m_cta_set.add(str(r.mouse_entity_id))
                    if str(r.orthology_type) == "ortholog_one2one":
                        one2one_set.add((str(r.human_entity_id), str(r.mouse_entity_id)))
        comp_h_with_m = len(by_h)
        comp_h_cta_m_cta = sum("CTA" in s for s in by_h.values())
        comp_m_cta_uniq = len(m_cta_set)
        comp_pairs_total = len(cta_pairs_set)
        comp_1to1 = len(one2one_set)
        comp_h_ra_only = sum(
            "CTA" not in s and "Reproductive Antigen only" in s for s in by_h.values()
        )
        comp_h_other = sum(
            "CTA" not in s and "Reproductive Antigen only" not in s for s in by_h.values()
        )
        comp_h_none = len(h_cta_ids) - comp_h_with_m

    # Load MHCflurry 6-supertype HLA presentation tally on 2-mm-safe 9-mers when available
    hla_csv = root / "docs/preprint/data/preprint-cta-hla-binders.csv"
    hla_any_500, hla_any_pres2, hla_a02_500, hla_rep_500, hla_rep_pres2, hla_med_pres2 = (
        0,
        0,
        0,
        0,
        0,
        0,
    )
    has_hla_tally = False
    if hla_csv.is_file():
        hdf = pd.read_csv(hla_csv)
        if len(hdf) > 0:
            has_hla_tally = True
            hla_any_500 = int((hdf["any_allele_binder_500nM"] > 0).sum())
            hla_any_pres2 = int((hdf["any_allele_pres_2pct"] > 0).sum())
            hla_a02_500 = int((hdf["bind500_A0201"] > 0).sum())
            hla_med_pres2 = int(hdf["any_allele_pres_2pct"].median())
            hrep = hdf[hdf["tumor_support"].eq("replicated")]
            hla_rep_500 = int((hrep["any_allele_binder_500nM"] > 0).sum())
            hla_rep_pres2 = int((hrep["any_allele_pres_2pct"] > 0).sum())

    # Surface topology (live)
    ca_topo = topo_df[topo_df["category"].isin(["CTA", "Cancer Antigen only"])].copy()
    wit_lookup = h_ts.set_index("entity_id")[
        [
            "samples_at_tenfold",
            "anonymous_samples_at_tenfold",
            "patient_or_sample_witnesses_at_tenfold",
            "unsafe_sequence_overlap_pct",
        ]
    ]
    ca_topo = ca_topo.join(wit_lookup, on="entity_id")
    surf_50 = ca_topo[
        ca_topo["localization_class"].eq("Cell-surface ectodomain (>=50 aa)")
    ].sort_values(
        [
            "patient_or_sample_witnesses_at_tenfold",
            "independent_patients_at_tenfold",
            "tumor_max_tpm",
        ],
        ascending=[False, False, False],
    )
    surf_short = ca_topo[
        ca_topo["localization_class"].eq("Cell-surface short ectodomain / loop (15-49 aa)")
    ].sort_values(
        ["patient_or_sample_witnesses_at_tenfold", "tumor_max_tpm"], ascending=[False, False]
    )
    surf_all = pd.concat([surf_50, surf_short], ignore_index=True)
    surf_rep = surf_all[surf_all["patient_or_sample_witnesses_at_tenfold"].fillna(0) >= 2].copy()
    n_intracell = int(
        ca_topo["localization_class"]
        .isin(
            [
                "Intracellular (nuclear / cytoplasmic / cytoskeletal)",
                "Internal organelle / minimal-ECD membrane",
            ]
        )
        .sum()
    )
    n_secreted = int(ca_topo["localization_class"].eq("Secreted / extracellular matrix").sum())
    n_surf_all = len(surf_all)
    h_ca_total_n = int(hc["cta"]) + int(hc["ca_only"])
    intracell_pct = 100.0 * n_intracell / max(h_ca_total_n, 1)
    secreted_pct = 100.0 * n_secreted / max(h_ca_total_n, 1)
    surf_pct = 100.0 * n_surf_all / max(h_ca_total_n, 1)

    # Exact exception counts
    elig_expr = h_ts[
        h_ts["category"].isin(["CTA", "Cancer Antigen only", "Reproductive Antigen only"])
        | h_ts["classification"].eq("Other:Expression")
    ].copy()
    unmeas_home = elig_expr["home_tissue"].fillna("").eq("olfactory epithelium")
    protamine_tf = (
        elig_expr["assay_boundary_768_disposition"]
        .fillna("")
        .eq("germline_tf_protamine_diluted_qualified")
    )
    dev_umi_ra = elig_expr["reproductive_unit"].fillna("").eq("UMI-CPM") & elig_expr[
        "is_reproductive_antigen"
    ].fillna(False).astype(bool)
    ca_10x = (elig_expr["tumor_fold"].fillna(0) >= 10.0) & (~unmeas_home)
    ra_10x = elig_expr["reproductive_fold"].fillna(0) >= 10.0
    cta_10x_direct = int((ca_10x & ra_10x).sum())
    n_protamine_cta = int((elig_expr["is_cta"].astype(bool) & protamine_tf).sum())
    n_dev_umi_cta = int((elig_expr["is_cta"].astype(bool) & dev_umi_ra).sum())

    h_cta_df = h_ts[h_ts["category"].eq("CTA")]
    h_cta_wit2 = int(h_cta_df["patient_or_sample_witnesses_at_tenfold"].fillna(0).ge(2).sum())
    h_cta_pts2 = int(h_cta_df["independent_patients_at_tenfold"].fillna(0).ge(2).sum())
    h_m_to_f_ratio = int(hc["m"]) / max(int(hc["f"]), 1)
    h_cta_female_organ_sum = int(hc["m"]) + int(hc["p"])
    h_cta_male_organ_sum = int(hc["f"]) + int(hc["p"])
    from oncoref import antigens as _antigens

    h_cta_female_screen = len(_antigens.table("CTA", species="human", sex="female"))
    h_cta_male_screen = len(_antigens.table("CTA", species="human", sex="male"))
    h_cta_ov_any = int(h_cta_df["unsafe_sequence_overlap_pct"].fillna(0.0).gt(0.0).sum())
    h_cta_ov_20 = int(h_cta_df["unsafe_sequence_overlap_pct"].fillna(0.0).gt(20.0).sum())
    h_cta_med_safe2 = int(h_cta_df["safe_2mm_9mers"].fillna(0.0).median())
    h_pub_df = h_ts[h_ts["published_nomination"].fillna(False).astype(bool)]
    h_pub_n = len(h_pub_df)
    h_pub_unsafe = int(h_pub_df["category"].eq("Unsafe").sum())
    h_pub_unsafe_pct = 100.0 * h_pub_unsafe / max(h_pub_n, 1)
    h_pub_cta = int(h_pub_df["category"].eq("CTA").sum())
    h_novel_df = h_cta_df[~h_cta_df["published_nomination"].fillna(False).astype(bool)]
    h_novel_cta = len(h_novel_df)
    h_novel_rep_n = int(h_novel_df["tumor_support"].eq("replicated").sum())
    h_novel_rep_pct = 100.0 * h_novel_rep_n / max(h_novel_cta, 1)
    h_novel_p_n = int(h_novel_df["sex_restriction_code"].eq("CTA-P").sum())
    h_novel_m_n = int(h_novel_df["sex_restriction_code"].eq("CTA-M").sum())
    h_novel_f_n = int(h_novel_df["sex_restriction_code"].eq("CTA-F").sum())
    h_novel_mf_n = int(h_novel_df["sex_restriction_code"].eq("CTA-MF").sum())
    h_novel_cl_mask = (
        h_novel_df["qualifying_cell_lines"].fillna("").astype(str).str.strip().ne("")
        if "qualifying_cell_lines" in h_novel_df.columns
        else pd.Series(False, index=h_novel_df.index)
    )
    h_novel_cl_n = int(h_novel_cl_mask.sum())
    h_novel_rep_cl_n = int((h_novel_df["tumor_support"].eq("replicated") & h_novel_cl_mask).sum())

    # Live pediatric and sensory-niche caution counts
    h_cta_tbl = _antigens.table("CTA", species="human")
    h_ped_n = (
        int(h_cta_tbl["pediatric_caution"].fillna(False).astype(bool).sum())
        if "pediatric_caution" in h_cta_tbl.columns
        else 1
    )
    h_niche_n = (
        int(h_cta_tbl["niche_caution"].fillna(False).astype(bool).sum())
        if "niche_caution" in h_cta_tbl.columns
        else 2
    )

    # Live sensitivity sweep metrics (5x / 10x / 20x fold thresholds)
    sweep_csv = root / "docs/antigen-whitepaper/criteria-sensitivity-sweep.csv"
    sw_cta_5, sw_rep_5, sw_cta_20, sw_rep_20 = 422, 259, 232, 212
    if sweep_csv.is_file():
        swdf = pd.read_csv(sweep_csv)
        sw_h = swdf[swdf["panel"].eq("B_human_fold")]
        r5 = sw_h[sw_h["enrichment_fold"].eq(5.0)]
        r20 = sw_h[sw_h["enrichment_fold"].eq(20.0)]
        if not r5.empty:
            sw_cta_5 = int(r5.iloc[0]["n_cta"])
            sw_rep_5 = int(r5.iloc[0]["n_cta_replicated"])
        if not r20.empty:
            sw_cta_20 = int(r20.iloc[0]["n_cta"])
            sw_rep_20 = int(r20.iloc[0]["n_cta_replicated"])

    active_policy_id = target_selection.POLICY_ID
    pkg_ver = oncoref_version.__version__
    tech_report_url = (
        "https://github.com/pirl-unc/oncoref/blob/main/docs/antigen-technical-report.md"
    )

    # Table 1: Twenty prominent human CTAs (live numbers + verified topology descriptions)
    spotlight_specs = [
        (
            "PRAME",
            "Top US mortality (12.9%) & incidence (15.7%) CTA at ≥p90; IMA203 (52.5% ORR) & brenetafusp",
        ),
        ("NY-ESO-1", "Benchmark TCR-T target (57.9% ORR in synovial sarcoma; CTAG1A/CTAG1B)"),
        ("MAGEA4", "First FDA-approved solid-tumor TCR-T (afami-cel, 36.5% ORR)"),
        ("CTAG2", "LAGE-1 homolog co-targeted with NY-ESO-1 (30.0% ORR); 0 healthy MS hits"),
        (
            "XAGE1A/B",
            "Top US mortality-weighted CTA at ≥p95 (10.2%); #2 at ≥p90 (11.4%) in lung & breast",
        ),
        (
            "MAGEA6",
            "Highest patient count across pan-cancer cohorts; shares 71.9% 9-mers with MAGEA3",
        ),
        ("MAGEA1", "Early MAGE antigen expressed in SCLC, melanoma, and HNSCC"),
        ("MAGEA10", "Clinical TCR-T target in lung, urothelial, and head-and-neck tumors"),
        ("MAGEC2", "Frequent reactivation in melanoma, lung, and neuroendocrine tumors"),
        ("CSAG1", "Broad Xq28 antigen across thyroid, sarcoma, and melanoma"),
        ("SSX1", "Synovial sarcoma and osteosarcoma cancer-germline target"),
        ("SSX2/B", "Identical-sequence paralog pair (SSX2/SSX2B); renal and melanoma expression"),
        ("PAGE2", "High-abundance neuroblastoma, lung, and multiple myeloma antigen"),
        ("CT83", "KK-LC-1; Phase 1 TCR-T target in gastric, cervical, lung, and TNBC tumors"),
        ("PLAC1", "Secreted trophoblast antigen reactivated in Wilms and epithelial tumors"),
        ("TBXT", "Brachyury; chordoma driver and female-restricted CTA-F target"),
        ("DUX4", "Cleavage-stage ZGA transcription factor in B-ALL and solid tumors"),
        ("ADAM2", "Cell-surface metalloprotease (512 aa ectodomain) in breast and lung cancer"),
        ("FMR1NB", "Cell-surface ectodomain CTA (94 aa) in myeloma, melanoma, and sarcoma"),
        ("BTN1A1", "Lactation-restricted surface checkpoint (CTA-P); Phase 1 mAb hSTC810"),
    ]
    h_by_label = h_ts.set_index("protein_group_label")
    t_spotlight_rows: list[list[object]] = []
    for sym, note in spotlight_specs:
        if sym not in h_by_label.index:
            continue
        r = h_by_label.loc[sym]
        if isinstance(r, pd.DataFrame):
            r = r.iloc[0]
        pts = (
            int(r["independent_patients_at_tenfold"])
            if pd.notna(r["independent_patients_at_tenfold"])
            else 0
        )
        top_ca = str(r["tumor_top_cancer_code"]) if pd.notna(r["tumor_top_cancer_code"]) else "-"
        max_tpm = float(r["tumor_max_tpm"]) if pd.notna(r["tumor_max_tpm"]) else 0.0
        cl_model = (
            str(r["cell_line_top_model"])
            if pd.notna(r["cell_line_top_model"]) and str(r["cell_line_top_model"]).strip()
            else "-"
        )
        cl_tpm = float(r["cell_line_max_tpm"]) if pd.notna(r["cell_line_max_tpm"]) else 0.0
        cl_str = f"{cl_model} ({cl_tpm:,.0f})" if cl_model != "-" and cl_tpm > 0 else "-"
        t_spotlight_rows.append(
            [
                sym,
                str(r["sex_restriction_code"]),
                f"{pts:,}",
                f"{top_ca} ({max_tpm:,.0f})",
                cl_str,
                note,
            ]
        )

    # Table 2: Twelve Iconic Literature Near-CTAs (peak breach synced to near-cta-literature-audit.csv!)
    audit_path = root / "docs/antigen-whitepaper/near-cta-literature-audit.csv"
    audit_breach: dict[str, str] = {}
    if audit_path.is_file():
        adf = pd.read_csv(audit_path)
        for ar in adf.itertuples(index=False):
            audit_breach[str(getattr(ar, "symbol", "")).upper()] = str(
                getattr(ar, "peak_breach_ratio", "")
            )

    def _br(sym: str, fallback: str) -> str:
        return audit_breach.get(sym.upper(), fallback).replace("x", "×")

    t_near_cta_rows: list[list[object]] = [
        [
            "IGF2BP1",
            f"Unsafe ({_br('IGF2BP1', '1.73x')})",
            "Kidney collecting ducts (Medium Enhanced IHC; 4 clusters 7.0–8.7 nTPM), bronchus (Low Enhanced IHC; 8.4 nTPM); 0 healthy MS",
            "Closest boundary case; concordant IHC and scRNA in two Vital organs",
        ],
        [
            "ROPN1",
            f"Unsafe ({_br('ROPN1', '4.11x')})",
            "Cardiomyocytes (13.0 nTPM), salivary serous (32.9 nTPM); 96%-identical ROPN1B in heart (36.8 nTPM), cortex, cornea",
            "Cardiomyocyte expression and heart/brain paralog; 35 nTPM ceiling admits 193 Unsafe genes",
        ],
        [
            "CLDN6",
            f"Unsafe ({_br('CLDN6', '8.10x')})",
            "Pancreas ductal clusters (64.8 / 39.9 / 15.3 nTPM vs. 8 Protected ceiling), bulk pancreas, basal ganglia; 0 healthy MS",
            "Unsafe for intracellular TCR-T; CAR-T/ADC may rely on buried tight junctions",
        ],
        [
            "PRSS21 (ESP-1)",
            f"Unsafe ({_br('PRSS21', '8.25x')})",
            "Eosinophils (33.0 nTPM), HSPCs (10.0 TPM), lung macrophages (Medium Enhanced IHC), salivary, marrow",
            "Originally cloned from eosinophils; fails five somatic assays",
        ],
        [
            "WT1",
            f"Unsafe ({_br('WT1', '9.91x')})",
            "Mesothelial cells (79.3 nTPM vs. 8 Protected ceiling), renal podocytes (High IHC), marrow; 7 healthy MS peptides",
            "Renal and serosal expression seen across scRNA, IHC, and MHC-IP MS",
        ],
        [
            "DDX43",
            f"Unsafe ({_br('DDX43', '11.6x')})",
            "Lung macrophages (Medium Enhanced IHC), kidney/liver/vascular clusters, Monaco/DICE immune, CELLxGENE UMI",
            "Five Vital-organ and immune gates fail despite zero healthy MS hits",
        ],
        [
            "XAGE2",
            f"Unsafe ({_br('XAGE2', '12.5x')})",
            "Pulmonary AT1 (12.3% UMI, 39 donors / 8 studies), AT2 clusters (49.9 nTPM); bulk lung 5.3 nTPM",
            "Alveolar pneumocyte expression (XAGE1A/B are silent in lung)",
        ],
        [
            "MAGEA3 / MAGEA12",
            f"Unsafe ({_br('MAGEA3', '13.3x')})",
            "Colon scRNA (53.1 nTPM), rare CNS neurons (MAGEA12), cardiac titin (TTN); 0 healthy MS",
            "Fatal CNS and cardiac TCR-T trials; 55 nTPM ceiling admits 223 Unsafe genes",
        ],
        [
            "LY6K",
            f"Unsafe ({_br('LY6K', '14.8x')})",
            "Conjunctiva (14.8% UMI, 9 donors), adult cornea, esophagus (12.0 nTPM), tongue (106 nTPM)",
            "Replicated ocular-surface and squamous mucosal expression",
        ],
        [
            "HORMAD1",
            f"Unsafe ({_br('HORMAD1', '33.9x')})",
            "Eye/corneal basal epithelium (33.9% UMI, 7 donors / 3 studies; Collin cornea 9.5%), tongue, skin, DICE monocytes",
            "Multi-study corneal and mucosal expression not explained by CTSS readthrough",
        ],
        [
            "BIRC5 (Survivin)",
            f"Unsafe ({_br('BIRC5', '54.2x')})",
            "19 Enhanced IHC organs; colon crypts (199 nTPM), marrow progenitors, cornea; 12 healthy MS peptides",
            "Mitotic gene active across dividing adult stem compartments",
        ],
        [
            "AFP",
            f"Unsafe ({_br('AFP', '98.3x')})",
            "Kidney proximal tubular clusters (393.0 nTPM vs. 4 Vital ceiling), cornea (0.052 CP10K), adult hepatic bulk/IHC",
            "Adult renal and hepatic baseline fails general TCR-T safety",
        ],
    ]

    # Table 3: Streamlined Clinical TCR-T/ImmTAC Benchmark Table (live from gs_eval)
    calibrated_bids = {"prame_ima203", "ctag2_lete_cel_c259"}
    t3_tcr_rows: list[list[object]] = []
    n_tcr_trials = len(gs_eval)
    n_tcr_excl = int(gs_eval["clinical_stratum"].eq("excluded_not_potency_proven").sum())
    n_tcr_active = n_tcr_trials - n_tcr_excl
    n_tcr_safe_cta = int(gs_eval["clinical_stratum"].eq("safe_cta_potency_proven").sum())
    n_tcr_safe_cal = int(
        (
            gs_eval["clinical_stratum"].eq("safe_cta_potency_proven")
            & gs_eval["benchmark_id"].isin(calibrated_bids)
        ).sum()
    )
    n_tcr_safe_oos = n_tcr_safe_cta - n_tcr_safe_cal
    for r in gs_eval.itertuples(index=False):
        bid = str(getattr(r, "benchmark_id", ""))
        tgt = str(getattr(r, "target_symbol", ""))
        if bid in calibrated_bids:
            tgt = f"{tgt}†"
        cross_s = getattr(r, "cross_recognized_symbols", "")
        if pd.notna(cross_s) and str(cross_s):
            cross_clean = str(cross_s).replace(";", ", ")
            if bid == "magea3_a1_titin":
                cross_clean = f"{cross_clean}*"
            tgt = f"{tgt} → {cross_clean}"
        pts_tr = getattr(r, "patients_treated", np.nan)
        orr_v = getattr(r, "orr_pct", np.nan)
        if bid == "wt1_ttcr_c4":
            pot = f"n={int(pts_tr)}, 100% RFS‡"
        elif pd.notna(orr_v) and float(orr_v) > 0:
            pot = f"n={int(pts_tr)}, {float(orr_v):.1f}% ORR"
        elif bid == "magea3_a1_titin":
            pot = f"n={int(pts_tr)}, lethal d4–5"
        elif pd.notna(pts_tr):
            pot = f"n={int(pts_tr)}, 0% ORR"
        else:
            pot = "Phase 1 pending"
        concise_tox = _CONCISE_TCR_TOXICITY.get(
            bid, str(getattr(r, "observed_clinical_toxicities", ""))
        )
        prod_raw = str(getattr(r, "product_name", ""))
        prod_short = (
            "anzu-cel / IMA203 & brenetafusp" if bid == "prame_ima203" else prod_raw.split(" (")[0]
        )
        hla_short = str(getattr(r, "hla_restriction", "")).split(";")[0]
        ratio_v = float(getattr(r, "strongest_proxy_ratio", 0.0))
        t3_tcr_rows.append(
            [
                tgt,
                f"{prod_short} ({hla_short})",
                pot,
                concise_tox,
                f"{getattr(r, 'oncoref_classification', '')} ({_fmt_ratio(ratio_v)})",
            ]
        )

    # Table 4: Replicated (>=2 samples) Cell-Surface Ectodomain Human CAs (concise, no raw interval soup)
    t4_surface_rows: list[list[object]] = []
    for r in surf_rep.itertuples(index=False):
        cls_short = str(getattr(r, "sex_restriction_code", "") or "CA only")
        wit = (
            int(getattr(r, "patient_or_sample_witnesses_at_tenfold", 0))
            if pd.notna(getattr(r, "patient_or_sample_witnesses_at_tenfold", np.nan))
            else 0
        )
        pts = (
            int(getattr(r, "independent_patients_at_tenfold", 0))
            if pd.notna(getattr(r, "independent_patients_at_tenfold", np.nan))
            else 0
        )
        anon = (
            int(getattr(r, "anonymous_samples_at_tenfold", 0))
            if pd.notna(getattr(r, "anonymous_samples_at_tenfold", np.nan))
            else 0
        )
        samp_str = f"{wit} ({pts}*)" if anon > 0 and pts != wit else str(wit)
        safe2 = (
            int(getattr(r, "safe_2mm_9mers", 0))
            if pd.notna(getattr(r, "safe_2mm_9mers", np.nan))
            else 0
        )
        t4_surface_rows.append(
            [
                str(getattr(r, "protein_group_label", "")),
                cls_short,
                str(getattr(r, "surface_architecture", "")),
                f"{int(getattr(r, 'ecd_max_continuous_aa', 0))} ({int(getattr(r, 'ecd_total_aa', 0))})",
                f"{float(getattr(r, 'tumor_max_tpm', 0.0)):.1f} ({getattr(r, 'tumor_top_cancer_code', '')})",
                samp_str,
                f"{safe2:,}",
            ]
        )

    # Table 5: Tri-species summary table
    t5_species_rows: list[list[object]] = [
        [
            "Homo sapiens (9606)",
            "Ensembl 115 (GRCh38)",
            "19,893 (20,099)",
            f"135 cohorts + {h_n_lines:,} lines",
            f"{hc['cta']} ({hc['m']} M / {hc['p']} P / {hc['f']} F / {hc['mf']} MF)",
            f"{hc['ca_only']:,}",
            f"{hc['ra_only']:,}",
            f"{hc['other']:,}",
            f"{hc['unsafe']:,}",
        ],
        [
            "Canis lupus familiaris (9615)",
            "Ensembl 98 (CanFam3.1)",
            "20,082 (20,199)",
            f"{d_n_cohorts} cohorts ({d_samples} pts) + 12 lines",
            f"{dc['cta']} ({dc['m']} M / {dc['p']} P / {dc['f']} F / {dc['mf']} MF)",
            f"{dc['ca_only']:,}",
            f"{dc['ra_only']:,}",
            f"{dc['other']:,}",
            f"{dc['unsafe']:,}",
        ],
        [
            "Mus musculus (10090)",
            "Ensembl 115 (GRCm39)",
            "21,433 (21,760)",
            f"{m_n_cohorts} cohorts ({m_samples} tumors) + {m_n_lines} lines",
            f"{mc['cta']} ({mc['m']} M / {mc['p']} P / {mc['f']} F / {mc['mf']} MF)",
            f"{mc['ca_only']:,}",
            f"{mc['ra_only']:,}",
            f"{mc['other']:,}",
            f"{mc['unsafe']:,}",
        ],
    ]

    cta_f_labels = sorted(
        h_ts.loc[h_ts["sex_restriction_code"].eq("CTA-F"), "protein_group_label"]
        .astype(str)
        .tolist()
    )
    cta_f_ital = ", ".join(f"*{s}*" for s in cta_f_labels)
    tri_ital = ", ".join(f"*{s}*" for s in tri_species_syms)
    dm_ital = ", ".join(f"*{s}*" for s in dm_only_syms)

    ls = landscape_summary or {}
    ls_n_cohorts_total = int(ls.get("n_cohorts", 93))
    ls_n_samples_total = int(ls.get("n_patient_samples", 10796))
    ls_n_burden_cohorts = int(ls.get("us_mortality_p90", {}).get("n_cohorts", 89))
    ls_n_burden_cats = int(ls.get("us_mortality_p90", {}).get("n_categories", 26))
    ls_us_mort_p95 = float(ls.get("us_mortality_p95", {}).get("all_ctas_pct", 27.6))
    ls_us_mort_p90 = float(ls.get("us_mortality_p90", {}).get("all_ctas_pct", 37.0))
    ls_us_mort_p90_nm = float(ls.get("us_mortality_p90_nomage", {}).get("all_ctas_pct", 33.5))
    ls_top_mort_p90_gene = str(ls.get("us_mortality_p90", {}).get("top_cta", "PRAME"))
    ls_top_mort_p90_pct = float(ls.get("us_mortality_p90", {}).get("top_cta_pct", 12.9))
    ls_top_mort_p95_gene = str(ls.get("us_mortality_p95", {}).get("top_cta", "XAGE1A/B"))
    ls_xage_mort = float(ls.get("us_mortality_p95", {}).get("top_cta_pct", 10.2))
    ls_us_inc_p95 = float(ls.get("us_incidence_p95", {}).get("all_ctas_pct", 31.1))
    ls_us_inc_p90 = float(ls.get("us_incidence_p90", {}).get("all_ctas_pct", 41.2))
    ls_us_inc_p90_nm = float(ls.get("us_incidence_p90_nomage", {}).get("all_ctas_pct", 38.0))
    ls_prame_inc = float(ls.get("us_incidence_p95", {}).get("top_cta_pct", 10.5))
    ls_top_inc_p90_gene = str(ls.get("us_incidence_p90", {}).get("top_cta", "PRAME"))
    ls_top_inc_p90_pct = float(ls.get("us_incidence_p90", {}).get("top_cta_pct", 15.7))
    ls_n_ici = int(ls.get("apd1_response", {}).get("n_ici_scatter", 61))
    fc = ls.get("factor_contributions", {})
    ls_rho_tmb_apd1 = float(fc.get("median TMB", {}).get("rho_apd1", 0.675))
    ls_rho_tmb_ici = float(fc.get("median TMB", {}).get("rho_ici", 0.669))
    ls_rho_viral_apd1 = float(fc.get("viral status", {}).get("rho_apd1", 0.321))
    ls_rho_viral_ici = float(fc.get("viral status", {}).get("rho_ici", 0.298))
    ls_rho_cta_p90_apd1 = float(fc.get("CTA coverage p90", {}).get("rho_apd1", 0.131))
    ls_rho_cta_p90_ici = float(fc.get("CTA coverage p90", {}).get("rho_ici", 0.140))
    cm = ls.get("causal_model", {})
    ls_causal_r2 = float(cm.get("r2", 0.566))
    ls_causal_rho = float(cm.get("spearman", 0.677))
    ls_causal_n = int(cm.get("n_cohorts", 44))

    # Load exact Figure 4b/5a/5b/5c statistics when saved CSVs exist
    f4_data_p = root / "docs/preprint/data/preprint-fig4-us-burden.csv"
    ls_xage_mort_p90 = 11.4
    if f4_data_p.is_file():
        f4d = pd.read_csv(f4_data_p)
        xm = f4d[f4d["metric"].eq("us_mortality") & f4d["clean_symbol"].eq("XAGE1A/B")]
        if not xm.empty:
            ls_xage_mort_p90 = float(xm.iloc[0]["addressable"])
    f5b_data_p = root / "docs/preprint/data/preprint-fig5b-cta-tmb.csv"
    ls_n_cta_tmb, ls_rho_cta_tmb = 72, 0.129
    if f5b_data_p.is_file():
        from scipy.stats import spearmanr

        f5bd = pd.read_csv(f5b_data_p)
        ls_n_cta_tmb = len(f5bd)
        r_ct = spearmanr(np.log10(f5bd["tmb"]), f5bd["cta_coverage_p90"])
        ls_rho_cta_tmb = float(r_ct.statistic)

    # Table 6: Comparison of OncoRef against prior CTA & tumor-antigen resources
    t6_related_rows: list[list[object]] = [
        [
            "CTDatabase [11]",
            "Human only (~276 genes)",
            "RT-PCR / EST curation (frozen 2009)",
            "Testis-focused; gender-blind",
            "Gene symbols only",
            "None; static web table",
        ],
        [
            "Wang 2016 / da Silva 2017 [12, 43]",
            "Human only (~1,019 bulk CT)",
            "Bulk GTEx / TCGA only (no scRNA/IHC)",
            "Bulk testis; gender-blind",
            "Gene symbols only",
            "None; static supplement",
        ],
        [
            "Bruggeman 2018 [13]",
            "Human only (756 germ-cell)",
            "Bulk microdissected testis/somatic",
            "Male germ cells only",
            "Gene symbols only",
            "None (>90% fail rare-cell safety)",
        ],
        [
            "CTexploreR (Loriot 2025) [44]",
            "Human only (R/Bioconductor)",
            "Bulk GTEx/HPA/CCLE/TCGA; no rare-cell UMI gate",
            "Testis + somatic bulk summary",
            "Gene-level; no peptide subtraction",
            "None; R exploration package",
        ],
        [
            "TANTIGEN 2.0 [45]",
            "Human only (epitope DB)",
            "Literature-compiled; no proteome safety gate",
            "Mixed tumor/self antigens",
            "Known epitopes only",
            "Literature citations; web DB",
        ],
        [
            "HLA Ligand Atlas / nuORFdb [46, 47]",
            "Human benign / tumor MS",
            "Bulk MHC-IP MS (blind to <1% somatic niches)",
            "Organ-level ligandome / ncORFs",
            "Peptide-level MS evidence",
            "Complementary positive MS / ncORF layer",
        ],
        [
            "Dannenfelser 2020 [49]",
            "Human surfaceome CAR-T",
            "Bulk GTEx/HPA surfaceome pairs",
            "Extracellular binders only",
            "Surface-protein pairs",
            "Combinatorial CAR-T logic; no pMHC",
        ],
        [
            "OncoRef (this work)",
            "Human (335), Dog (98), Mouse (194)",
            "Bulk + donor scRNA UMI + cornea + IHC + stimulated immune",
            "Germline + embryo + placenta; CTA-M/F/P/MF host routing",
            "ProteinGroups + 0/1/2-mm canonical & ncORF subtraction",
            "17 clinical TCR-T regimens + 1,037 cell lines; parameterizable Python API",
        ],
    ]

    # ---------------- SHARED PROSE PARAGRAPHS (SINGLE SOURCE OF TRUTH FOR MD + LATEX) ----------------
    title_str = "A Multi-Modal, Anatomy-Aware Definition of Safety-Gated Cancer–Testis Antigens Across Humans, Dogs, and Mice"
    author_str = "Alex Rubinsteyn"
    affil_str = "Department of Genetics, Computational Medicine Program, and Lineberger Comprehensive Cancer Center, University of North Carolina at Chapel Hill, Chapel Hill, NC, USA"
    corresp_str = "Correspondence: alex.rubinsteyn@unc.edu"

    abstract_para = (
        f"Cancer–testis antigens (CTAs) are germline, placental, or early-embryonic proteins reactivated "
        f"in tumors that provide selective targets for TCR-T therapies, soluble TCR bispecifics (ImmTACs), "
        f"and cancer vaccines. Across 149 published studies nominating {h_pub_n:,} human protein groups, "
        f"legacy CTA lists disagree because bulk organ RNA misses rare vital cells, reproductive expression "
        f"is treated as sex-blind, identical paralogs are double-counted, and human lists are projected onto "
        f"animal models. We built OncoRef to define Cancer Antigens (CA), Reproductive and Developmental "
        f"Antigens (RA), and CTAs (CA ∩ RA) natively across humans, domestic dogs, and laboratory mice. "
        f"Identical paralogs are merged into protein groups, and bulk organ RNA, donor-resolved single-cell "
        f"UMI counts, corneal and fetal atlases, resting and stimulated immune subsets, and "
        f"immunohistochemistry are gated in native units without manual blacklists. OncoRef identifies "
        f"{hc['cta']} human ({h_cta_wit2} Tier 1 replicated, {h_cta_single_n} Tier 2), {dc['cta']} canine, "
        f"and {mc['cta']} murine CTAs alongside separate CA-only and RA-only sets. In humans, "
        f"{h_pub_unsafe_pct:.1f}% ({h_pub_unsafe:,}/{h_pub_n:,}) of published nominations fail somatic "
        f"safety, while {h_novel_cta} newly surfaced CTAs ({h_novel_rep_n} replicated) are added. Across "
        f"{n_tcr_trials} clinical TCR-T and ImmTAC regimens ({n_tcr_safe_cal} calibrated, {n_tcr_safe_oos} "
        f"out-of-sample safe CTAs), OncoRef blocks both fatal MAGEA3 trials and all four non-CTA toxicity "
        f"targets while retaining {n_tcr_safe_cta}/{n_tcr_safe_cta} safe CTAs; Tier 1 CTAs validate "
        f"{h_cl_purity_ratio:.1f}-fold more often across {h_n_lines:,} cancer cell lines. CTA-positive "
        f"tumors span {ls_us_mort_p90:.1f}% of US cancer mortality ({ls_us_inc_p90:.1f}% incidence; ≥p90 "
        f"pan-HLA RNA reach), are orthogonal to TMB (ρ = {ls_rho_cta_tmb:.3f}) and ICI response "
        f"(ρ = {ls_rho_cta_p90_apd1:.3f}–{ls_rho_cta_p90_ici:.3f}, vs. {ls_rho_tmb_apd1:.3f} for TMB), "
        f"are mostly intracellular ({intracell_pct:.1f}%), and show limited cross-species conservation "
        f"({comp_h_cta_m_cta} human CTAs with Ensembl Compara murine CTA orthologs)."
    )

    intro_paras = [
        (
            "The safety margin of targeted cancer immunotherapy depends on how tightly a target is excluded "
            "from healthy adult tissues. Unlike antibodies, antibody–drug conjugates (ADCs), and CAR-T cells "
            "that bind extracellular domains, TCR-T cells and soluble TCR bispecifics (ImmTACs) recognize "
            "processed intracellular peptides on MHC molecules (pMHC). Because an engineered T cell can lyse a "
            "target displaying fewer than ten pMHC copies, TCR-directed therapies against MAGEA4 (afami-cel), "
            "NY-ESO-1/CTAG2 (lete-cel), and PRAME (IMA203, brenetafusp) have produced durable solid-tumor "
            "regressions [1–5]. That same sensitivity makes trace normal-tissue expression or peptide "
            "cross-reactivity dangerous: two affinity-enhanced anti-MAGEA3 TCR-T trials were fatal through "
            "cross-recognition of MAGEA12 in rare brain neurons [6] and TTN in heart muscle [7], while "
            "on-target trials against CEACAM5, MLANA, and PMEL caused severe colitis, uveitis, and "
            "hearing loss [8, 9]. Single-cell analysis of brain mural cells similarly explained CD19 CAR-T "
            "neurotoxicity that bulk brain RNA-seq had missed [48]."
        ),
        (
            "Cancer–testis antigens (CTAs), restricted to germline, placental, or early embryonic tissues in "
            "healthy adults and reactivated in tumors, have long been sought as safer immunotherapy targets "
            "[10–14, 43, 44]. Prior compendia, from *CTDatabase* [11] and bulk TCGA/GTEx screens [12–14, 43] "
            "to *CTexploreR* [44] and *TANTIGEN 2.0* [45], mainly asked which genes are enriched in bulk "
            "tumors and testis relative to whole-organ averages. Pooling 149 published CTA, oncofetal, zygotic "
            f"genome activation (ZGA), and placental studies nominates {h_pub_n:,} human protein groups with "
            "little agreement. Whole-organ bulk RNA dilutes rare vital populations (cerebellar neurons, lung "
            "pneumocytes, corneal stem cells, pancreatic ductal cells, renal podocytes) below standard cutoffs. "
            "Testis-only lists also miss embryonic, placental, and spermatogenic-stage genes while treating "
            "reproductive expression as sex-blind, even though a non-pregnant female patient has no testis or "
            "prostate and a male patient has no ovary, uterus, or placenta. In addition, flat gene-symbol lists "
            "double-count identical paralogs without mismatch-aware peptide subtraction against somatic "
            "isoforms or non-canonical ORFs (*nuORFdb* [47]), collapse rejected genes into one undifferentiated "
            "bucket, rarely benchmark rules against clinical TCR-T toxicity or pure cancer cell lines, and cover "
            "humans only."
        ),
        (
            "We developed OncoRef to address these gaps across humans, domestic dogs, and laboratory mice "
            "[15–26, 34–41]. Each evidence assay is gated in its native units without manual gene blacklists, "
            "and each species' proteome is partitioned into five mutually exclusive classes (CTA, CA-only, "
            "RA-only, Other, and Unsafe). We calibrate and benchmark the human catalog against 17 clinical "
            "TCR-T/ImmTAC regimens and 1,037 pure malignant cell lines, estimate US population reach relative "
            "to tumor mutational burden (TMB) and checkpoint blockade, compare intracellular and cell-surface "
            "targets alongside peptide subtraction, and map conserved mammalian CTA orthologs. Full accession "
            "ledgers, threshold sweeps, and gene-level audits are provided in the companion "
            f"[Comprehensive Technical Report (Appendices A–J)]({tech_report_url})."
        ),
    ]

    # Section 2: Results
    res_2_1 = [
        (
            "OncoRef screens each species' coding proteome in four stages (Figure 1a). Tandem paralogs that "
            "encode identical proteins (*CTAG1A*/*CTAG1B* for NY-ESO-1, *MAGEA2*/*MAGEA2B*, *SSX2*/*SSX2B*, "
            "*XAGE1A*/*XAGE1B*, and *GAGE*, *SPANX*, and *CT45A* clusters) are merged into single protein "
            "groups, with member RNA counts summed within each sample before donor aggregation. All annotated "
            "splice isoforms (245,535 human, 45,036 canine, and 66,037 murine) are scanned so that any "
            "candidate sharing ≥95% of its 9-mers with an Unsafe protein is held out. Before scoring, upstream "
            "QC removes single-donor index hopping, separates strictly nuclear unspliced readthrough "
            "(*PABIR2* → *PLAC1*, *EPO* → *ZAN*, *ARHGAP6* → *AMELX*, *NOP10* ↔ *NUTM1*) from mature "
            "cytoplasmic mRNA, and drops tumor libraries with >2.5% olfactory-receptor gDNA contamination."
        ),
        (
            "Healthy anatomical compartments are grouped into four clinical risk tiers: Vital (brain, heart, "
            "lung, liver, kidney, adrenal gland, marrow, gastrointestinal mucosa, eye), Protected (pancreas, "
            "endocrine, sensory, peripheral nerve, salivary, activated immune cells), Manageable (thyroid, "
            "adipose, mature keratinocytes), and Disposable (hair follicle, cutaneous melanocytes, gallbladder, "
            "tonsil, appendix). Adult thymus is held in a separate thymic scope outside *N* and *D*, and "
            "reproductive or pregnancy compartments are evaluated independently. Bulk organ RNA [15, 16], "
            "sorted and stimulated immune subsets [19, 20], donor-resolved single-cell UMI atlases [18], adult "
            "corneal scRNA, single-cell tissue clusters [17], and immunohistochemistry or proteomics [16] are "
            "each gated in their native units. Any replicated somatic breach in a Vital, Protected, or "
            "Manageable organ marks a protein group Unsafe, and Disposable tissues are capped at ≤32 TPM."
        ),
        (
            f"Of 19,893 human Ensembl 115 protein groups (20,099 coding loci), {hc['unsafe']:,} (91.8%) fail "
            f"healthy somatic safety, leaving 1,637 somatic-safe candidates (Figure 1b). Each safe candidate "
            f"is scored symmetrically at ≥10 × H₀ above its somatic baseline $H_0 = \\max(N, D, 1\\text{{ TPM}})$ "
            f"in QC-passing in vivo patient tumors (135 cohorts [21]; cell lines excluded from calling) and "
            f"across adult germline, placental, preimplantation embryo, fetal trophoblast, and sorted "
            f"spermatogenic or oocyte datasets [23–26]. This yields five mutually exclusive classes: "
            f"{hc['cta']} CTAs ({h_cta_loci} loci; {hc['ect_pct']:.1f}% ectopic), {hc['ca_only']} CA-only "
            f"(tumor-enriched without adult reproductive expression, such as sensory-niche or developmental "
            f"genes), {hc['ra_only']} RA-only (germline or placental genes without ≥10 × H₀ tumor expression), "
            f"{hc['other']:,} Other, and {hc['unsafe']:,} Unsafe. Because single-sample tumor hits carry higher "
            f"cohort-artifact risk, we stratify the {hc['cta']} human CTAs into Tier 1 replicated CTAs "
            f"(n = {h_cta_wit2} in ≥2 tumor observations, {h_cta_pts2} in ≥2 identified patients) and Tier 2 "
            f"provisional single-sample CTAs (n = {h_cta_single_n}, concentrated in rare or small cohorts such "
            f"as Merkel cell carcinoma, multiple myeloma, and pediatric/sarcoma subsets). Within the "
            f"{hc['cta']} CTAs, {cta_10x_direct} pass both native-TPM 10 × H₀ routes directly; five qualify "
            f"through two explicitly labeled boundary rules: {n_protamine_cta} protamine-diluted germline "
            f"transcription factors (FOXR2, PPP4R3C, SPATA31A3, diluted to 5.8–8.9× in bulk testis by "
            f"late-spermatid *PRM1*/*PRM2* mRNA) and {n_dev_umi_cta} replicated fetal UMI-CPM genes (AMELX "
            f"in fetal ameloblasts, carrying the catalog's sole pediatric caution, and HOXB1 in embryonic "
            f"spinal cord), while {h_niche_n} CTAs (ADAD1, CIMIP4) carry adult inner-ear hair-cell cautions. "
            f"Parameter sensitivity sweeps across the configurable criteria confirm high stability for Tier 1 "
            f"targets: varying the symmetric enrichment threshold from 5× to 10× to 20× shifts total human "
            f"CTAs from {sw_cta_5} to {hc['cta']} to {sw_cta_20}, whereas Tier 1 replicated CTAs change by "
            f"only two proteins between 5× and 10× ({sw_rep_5} → {h_cta_wit2}) and retain {sw_rep_20}/"
            f"{h_cta_wit2} (82.5%) at 20×; tightening the global somatic bulk ceiling to 2, 4, or 8 TPM "
            f"yields 259, 302, or 330 CTAs, and varying rare-cell UMI detection from 0.5% to 2.0% leaves "
            f"all {hc['cta']} CTAs unchanged. Clinical TCR-T benchmark recall ({n_tcr_safe_cta}/"
            f"{n_tcr_safe_cta} active safe CTAs retained; 6/7 specificity-toxic regimens flagged) is "
            f"invariant across 5×–10× fold enrichment and 0.5%–2.0% rare-cell UMI thresholds, whereas "
            f"tightening enrichment to 20× drops canonical clinical anchors NY-ESO-1 and CTAG2 (3/5 "
            f"retained), empirically anchoring the symmetric 10× H₀ cutoff (Technical Report Appendix G, "
            f"Fig. S1)."
        ),
    ]

    res_2_2 = [
        (
            f"Auditing {h_pub_n:,} human protein groups nominated across 149 published CTA, oncofetal, ZGA, "
            f"and placental papers shows that {h_pub_unsafe:,} ({h_pub_unsafe_pct:.1f}%) fail healthy-tissue "
            f"safety, including 73% of *CTDatabase* [11] and >90% of Bruggeman et al. [13] (Figure 2a). Only "
            f"{h_pub_cta} published nominations qualify as safety-gated CTAs, while multi-cohort tumor and "
            f"developmental screening adds {h_novel_cta} CTAs absent from those lists. Most of these "
            f"{h_novel_cta} newly surfaced CTAs are Tier 1 replicated ({h_novel_rep_n}/{h_novel_cta}, "
            f"{h_novel_rep_pct:.1f}% in ≥2 tumors), nearly half ({h_novel_p_n}/{h_novel_cta}, "
            f"{100.0 * h_novel_p_n / max(h_novel_cta, 1):.1f}%) belong to the pregnancy/embryonic CTA-P "
            f"axis missed by bulk testis-only screens (alongside {h_novel_m_n} CTA-M, {h_novel_f_n} CTA-F, "
            f"and {h_novel_mf_n} CTA-MF), and {h_novel_cl_n}/{h_novel_cta} ({h_novel_rep_cl_n}/{h_novel_rep_n} "
            f"replicated) independently reach ≥10 × H₀ in pure malignant cell lines—including KHDC3L (CTA-F, "
            f"106 patients), MBD3L2 (CTA-P, 86 samples; EW8 30.3 nTPM), CER1 (CTA-P, 28 samples; Hep 3B2.1-7 "
            f"81.4 nTPM), HMGB1P1 (CTA-P, 16 patients; NCI-H526 117.1 nTPM), cell-surface ERVV-2 (CTA-P, "
            f"19 samples; 300 aa ectodomain), H3Y1 (CTA-M, 29 samples), TRIM43B (29 samples), and MSGN1 "
            f"(23 samples)."
        ),
        (
            f"Evaluating reproductive restriction across adult gonads, placenta, and early embryo while "
            f"keeping patient sex separate exposes a {h_m_to_f_ratio:.1f}:1 male-to-female skew (Figure 2b): "
            f"{hc['m']} male-restricted (CTA-M), {hc['f']} female-restricted (CTA-F: {cta_f_ital}), {hc['p']} "
            f"pregnancy- or lactation-restricted (CTA-P), and {hc['mf']} dual-sex (CTA-MF) antigens. In "
            f"non-pregnant, non-lactating adult female hosts, {h_cta_female_organ_sum} human CTAs (CTA-M + "
            f"CTA-P) lack any adult target organ ({h_cta_female_screen} also keep a ≥10× tumor margin over "
            f"every protected female organ). In adult male hosts, {h_cta_male_organ_sum} (CTA-F + CTA-P) lack "
            f"a target organ ({h_cta_male_screen} at ≥10× protected male margin). Table 1 summarizes twenty "
            f"prominent human CTAs alongside their top pure malignant cancer cell-line models."
        ),
    ]

    res_2_2_post_t1 = [
        (
            "Twelve widely studied literature near-CTAs (IGF2BP1, ROPN1, CLDN6, PRSS21, WT1, DDX43, "
            "XAGE2, MAGEA3/MAGEA12, LY6K, HORMAD1, BIRC5, and AFP) all fail somatic safety on replicated "
            "healthy-tissue evidence (Table 2; full assay details in Technical Report Appendix G)."
        ),
        (
            "These exclusions highlight two practical boundaries. First, intracellular pMHC targeting and "
            "extracellular antibody or CAR-T targeting do not share the same safety window. For example, "
            "CLDN6 is expressed in adult pancreatic ductal single-cell clusters (64.8 / 39.9 / 15.3 nTPM vs. "
            "an 8 nTPM Protected ceiling; 8.10× breach) as well as bulk pancreas and basal ganglia, making it "
            "Unsafe for intracellular TCR-T. By contrast, CAR-T cells or ADCs binding an extracellular claudin-6 "
            "loop buried inside intact normal tight junctions may tolerate low somatic transcription [27]. "
            "Keeping gene-level TCR rules strict prevents antibody-tolerant targets from being moved blindly "
            "into TCR-T trials."
        ),
        (
            "Second, donor-resolved scRNA-seq and bulk MHC-immunoprecipitation mass spectrometry (MHC-IP MS, "
            "including the HLA Ligand Atlas [46]) measure different things. Across 5.92 million endogenous "
            "MHC-eluted peptides, IGF2BP1, CLDN6, ROPN1, DDX43, XAGE2, LY6K, HORMAD1, and MAGEA3 all have "
            "zero detected healthy somatic peptides, even though MAGEA3 caused fatal CNS toxicity in patients "
            "[6]. Bulk MHC-IP MS pools tens of millions of cells and misses rare (<1–5%) somatic "
            "subpopulations that scRNA-seq detects across donors. Tumor MHC-IP MS instead confirms processing "
            "and presentation for safety-gated CTAs such as PRAME (26 ex vivo / 97 total tumor peptides), "
            "MAGEA4 (15 / 51), and NY-ESO-1 (5 / 9), with zero healthy somatic peptides for CTAG2. Raising the "
            "single-cell cluster ceiling to rescue ROPN1 (35 nTPM) admits 193 Unsafe somatic genes, and "
            "raising it to 55 nTPM (MAGEA3) admits 223 Unsafe genes while breaking clinical toxicity recall "
            "(Technical Report Appendix G)."
        ),
    ]

    res_2_3 = [
        (
            f"We calibrated and benchmarked OncoRef against {n_tcr_trials} curated clinical TCR-T and ImmTAC "
            f"trial regimens (Figure 3a,b, Table 3) and independently cross-checked all {hc['cta']} human CTAs "
            f"in {h_n_lines:,} verified malignant cancer cell lines [22] (Figure 3c). Two CTA trials (MAGEA1 "
            f"IMA202 with 0% ORR and CT83 with a pending Phase 1 readout [30]) are retained as CTA by OncoRef "
            f"but held out of the clinical toxicity denominator ({n_tcr_active} active regimens) because an "
            f"inactive or unreported product does not test whether cytolytic engagement spares normal organs."
        ),
        (
            f"To separate rule calibration from out-of-sample evaluation, two of the {n_tcr_safe_cta} active, "
            f"safe CTA regimens—PRAME† (IMA203, 52.5% ORR [4]; brenetafusp [5]) and CTAG2† (co-targeted with "
            f"NY-ESO-1, 30.0% ORR [3])—were retrospectively used to calibrate the matched negative-IHC RNA "
            f"ceiling multiplier (2×/4×/8×) and LAGE-1a isoform-scoped lung/bladder clearance (Methods). "
            f"Across the remaining uncalibrated, out-of-sample active regimens, OncoRef retains all "
            f"{n_tcr_safe_oos}/{n_tcr_safe_oos} active safe solid-tumor CTA trials below 1.0× somatic breach—"
            f"NY-ESO-1 (lete-cel, 57.9% ORR in synovial sarcoma [2, 3]), MAGEA4 (afami-cel, 36.5% ORR [1]), "
            f"and MAGEA10 (9.1% ORR)—while flagging all four (4/4) non-CTA on-target toxicity targets: "
            f"CEACAM5 (563×; colitis [8]), MLANA (451×; uveitis and grade 3 hearing loss [9]), PMEL (889×; "
            f"uveitis and ototoxicity [9]), and TYR (75.3×; vitiligo). OncoRef also marks MAGEA3 itself "
            f"Unsafe (13.3× colon scRNA breach), which would have blocked both fatal MAGEA3 trials a priori; "
            f"in addition, rare-cell CNS MAGEA12 is caught by 1-mismatch subtraction [6], whereas cardiac TTN* "
            f"(13,473×; 4-mismatch mimic [7]) is shown post hoc as an off-target reference beyond 0/1/2-mm "
            f"filtering. Overall, OncoRef flags 6/7 specificity-toxic regimens; the sole exception is one "
            f"steroid-responsive grade 3 lung infiltrate in an independent NY-ESO-1 trial (TBI-1301, 33.3% ORR) "
            f"attributed mainly to cytokine-driven capillary leak [31]."
        ),
        (
            f"Three clinically active regimens classified as Unsafe did not cause severe organ failure in "
            f"their specific settings: prophylactic post-transplant WT1 TCR-T in AML (100% relapse-free "
            f"survival, non-ORR endpoint [28]), low-avidity AFP TCR-T in hepatocellular carcinoma (9.5% ORR), "
            f"and MHC class II-restricted CD4+ MAGEA3 TCR-T (NCI 6F9, 23.5% ORR [29]). Prophylactic dosing, "
            f"low avidity, immunoproteasome dependence, or MHC-II restriction can narrow toxicity for a "
            f"specific receptor, but a general gene-level screen stays conservative for high-affinity MHC-I "
            f"killing. Separately, across {h_n_lines:,} pure malignant cell lines (excluding normal and "
            f"immortalized lines, and unused during tumor calling), {h_cta_rep_in_cl_n}/{h_cta_rep_n} "
            f"({h_cta_rep_in_cl_pct:.1f}%) of Tier 1 replicated CTAs reach ≥10 × H₀ versus "
            f"{h_cta_single_in_cl_n}/{h_cta_single_n} ({h_cta_single_in_cl_pct:.1f}%) of Tier 2 single-sample "
            f"CTAs ({h_cl_purity_ratio:.1f}-fold separation; Figure 3c), supporting autonomous tumor-cell "
            f"expression for Tier 1 CTAs while underscoring why Tier 2 hits warrant cohort replication."
        ),
    ]

    res_2_4 = [
        (
            f"To estimate clinical reach, we mapped the {hc['cta']} human CTAs ({h_cta_loci} loci) across "
            f"{ls_n_samples_total:,} tumors in {ls_n_cohorts_total} cancer cohorts ({ls_n_burden_cohorts} "
            f"mapped onto {ls_n_burden_cats} deduplicated annual US cancer mortality and incidence categories; "
            f"Figure 4). At ≥p90 within-sample expression (~31–37 TPM, top 10% of coding transcripts), tumors "
            f"expressing at least one CTA represent {ls_us_mort_p90:.1f}% of US cancer mortality "
            f"({ls_us_mort_p95:.1f}% at ≥p95, ~65–76 TPM) and {ls_us_inc_p90:.1f}% of US cancer incidence "
            f"({ls_us_inc_p95:.1f}% at ≥p95; Figure 4a,b), defining a pan-HLA RNA-expression ceiling before "
            f"patient HLA-type restriction. {ls_top_mort_p90_gene} leads both mortality "
            f"({ls_top_mort_p90_pct:.1f}%) and incidence ({ls_top_inc_p90_pct:.1f}%; {ls_prame_inc:.1f}% at "
            f"≥p95) at ≥p90, whereas {ls_top_mort_p95_gene} leads mortality at the stricter ≥p95 cutoff "
            f"({ls_xage_mort:.1f}%; {ls_xage_mort_p90:.1f}% at ≥p90). Removing all MAGE-A, -B, and -C genes "
            f"still leaves {ls_us_mort_p90_nm:.1f}% of US mortality and {ls_us_inc_p90_nm:.1f}% of US incidence "
            f"covered. A small greedy panel (PRAME, XAGE1A/B, MAGEA4, MAGEA6, NY-ESO-1, CSAG1, MAGEC2, and "
            f"CTAG2) accounts for most RNA-positive tumors across lung, melanoma, sarcoma, ovarian, "
            f"esophageal, head-and-neck, and bladder cohorts (Figure 4c)."
        ),
        (
            f"As a positive control, we correlated median TMB with published clinical anti-PD-1 and pooled ICI "
            f"response rates across cohorts with matched clinical ORR and TMB (cohort counts vary by data-layer "
            f"intersection; Figure 5). Across {ls_n_ici} cancer types with ≥20 ICI-treated patients [32], "
            f"median TMB correlated strongly with pooled ICI ORR (Spearman ρ = 0.689, 95% CI 0.54–0.79; "
            f"Figure 5a); within the multi-factor RNA-seq intersection, TMB yielded ρ = {ls_rho_tmb_apd1:.3f} "
            f"(95% CI 0.49–0.79, n = 53) for anti-PD-1 monotherapy and ρ = {ls_rho_tmb_ici:.3f} "
            f"(95% CI 0.49–0.79, n = 56) for pooled ICI, with viral etiology adding an independent signal "
            f"(ρ = {ls_rho_viral_apd1:.3f}, 95% CI 0.08–0.51, n = 57 anti-PD-1; ρ = {ls_rho_viral_ici:.3f}, "
            f"95% CI 0.09–0.49, n = 62 pooled ICI; multivariate model $R^2 = {ls_causal_r2:.3f}$, "
            f"ρ = {ls_causal_rho:.3f} across n = {ls_causal_n} cohorts; Figure 5c)."
        ),
        (
            f"In contrast, per-cancer CTA coverage (≥p90) was orthogonal to both median TMB "
            f"(ρ = {ls_rho_cta_tmb:.3f}, 95% CI −0.11–0.35, n = {ls_n_cta_tmb} cohorts; Figure 5b) and "
            f"checkpoint-blockade response (ρ = {ls_rho_cta_p90_apd1:.3f}, 95% CI −0.23–0.41, n = 41 "
            f"anti-PD-1; ρ = {ls_rho_cta_p90_ici:.3f}, 95% CI −0.21–0.43, n = 44 pooled ICI; Figure 5c). "
            f"Several low-TMB, ICI-refractory cancers sit in the high-CTA, low-TMB quadrant, including "
            f"synovial sarcoma, chordoma, rhabdomyosarcoma, medulloblastoma, ovarian carcinoma, uveal "
            f"melanoma (PRAME), and triple-negative breast cancer. Because endogenous T cells rarely clear "
            f"unmutated germline antigens under PD-1 blockade alone, engineered TCR-T, ImmTAC, and CTA "
            f"vaccine approaches address a largely non-overlapping patient population."
        ),
    ]

    hla_sentence = (
        f" Scoring all 2-mismatch-safe 9-mers (subtracted against both Unsafe canonical isoforms and "
        f"empirically translated somatic non-canonical ORFs) with MHCflurry 2 across six prevalent human HLA "
        f"class I supertypes (HLA-A*02:01, A*01:01, A*03:01, A*24:02, B*07:02, and B*08:01) shows that "
        f"{hla_any_500}/{hc['cta']} ({100.0 * hla_any_500 / max(int(hc['cta']), 1):.1f}%) human CTAs "
        f"({hla_rep_500}/{h_cta_wit2} Tier 1 replicated) retain ≥1 unique predicted binder at ≤500 nM, "
        f"{hla_any_pres2}/{hc['cta']} ({hla_rep_pres2}/{h_cta_wit2} Tier 1; median {hla_med_pres2} "
        f"peptides/CTA) retain ≥1 peptide within the top 2% presentation rank, and {hla_a02_500}/"
        f"{hc['cta']} retain ≥1 HLA-A*02:01 binder (≤500 nM), with patient-specific allele filtering "
        f"supported via downstream mhctools and topiary integration."
        if has_hla_tally
        else " Patient-specific HLA binding and presentation ranking over subtracted 8–11-mers is "
        "supported via downstream mhctools and topiary integration."
    )

    res_2_5 = [
        (
            f"We mapped UniProt transmembrane topology and signal-peptide cleavage across all {h_ca_total_n} "
            f"safety-gated human Cancer Antigens ({hc['cta']} CTAs and {hc['ca_only']} CA-only [42]; Figure 6a,b). "
            f"Most ({n_intracell}, {intracell_pct:.1f}%) are intracellular or internal-organelle proteins "
            f"requiring pMHC recognition; {n_secreted} ({secreted_pct:.1f}%) are secreted or extracellular-"
            f"matrix proteins (including PLAC1), and {n_surf_all} ({surf_pct:.1f}%: 19 with ≥50 aa "
            f"ectodomains and 5 with 15–49 aa loops) expose cell-surface ectodomains."
        ),
        (
            f"All 24 conventional clinical ADC, CAR-T, and radioligand surface targets we tested (including "
            f"ERBB2, TACSTD2, FOLR1, NECTIN4, FOLH1, DLL3, CLDN18, MSLN, and CLDN6) fail OncoRef's "
            f"TCR-sensitivity healthy-tissue screen (Figure 6a), reflecting the distinct surfaceome margin "
            f"used by antibody and combinatorial CAR-T designs [49]. Table 4 lists all {len(surf_rep)} "
            f"replicated (≥2 tumor samples) cell-surface ectodomain human Cancer Antigens, including ADAM2 "
            f"(512 aa ectodomain, 54 samples), FMR1NB (94 aa, 51 samples), ADAM18 (503 aa, 40 samples), "
            f"CT83 (92 aa, 22 samples), ERVV-2, IZUMO1R, CIROP, CRIPTO3, ZP4, and the lactation-restricted "
            f"checkpoint BTN1A1 (216 aa; Phase 1 antibody hSTC810 [33]). Full coordinates for all "
            f"{n_surf_all} surface candidates appear in Supplementary Table S1 (`candidate-surface-topology.csv`)."
        ),
        (
            f"Passing gene-level somatic safety does not guarantee peptide uniqueness (Figure 6c). Across all "
            f"{hc['cta']} safety-gated human CTAs, {h_cta_ov_any} ({100.0 * h_cta_ov_any / max(int(hc['cta']), 1):.1f}%) "
            f"share at least one 9-mer with an Unsafe somatic protein and {h_cta_ov_20} share >20%, leaving a "
            f"median of {h_cta_med_safe2} 2-mismatch-safe 9-mers per CTA after subtracting canonical somatic "
            f"isoforms and somatic non-canonical ORFs (*nuORFdb* [47]). PRAME (457 safe 2-mm 9-mers), "
            f"DUX4 (367), TBXT (299), PLAC1 (203), MAGEA4 (201), NY-ESO-1 (158), and CTAG2 (154) retain "
            f"large unique peptide spaces, whereas MAGEA6 (71.9% overlap with Unsafe MAGEA3, leaving 16 safe "
            f"2-mm 9-mers) and tandem GAGE, CT45A, and POTEH members (0 safe 2-mm 9-mers) require strict "
            f"sequence-level epitope filtering.{hla_sentence}"
        ),
    ]

    res_2_6 = [
        (
            f"Applying the same native-unit screen to domestic dog (CanFam3.1, 20,082 protein groups across "
            f"Bgee, BarkBase, 38-tissue proteomics, 8 healthy 10x scRNA-seq atlases, stimulated PBMC/T-cell "
            f"panels, and {d_n_cohorts} spontaneous tumor cohorts / {d_samples} patients [34, 35, 41]) and "
            f"laboratory mouse (GRCm39, 21,433 protein groups across Bgee, ImmGen, WT IL-2/IL-15 CD8+ CTLs, "
            f"5.09 million adult somatic single cells across 26 organs, and {m_n_cohorts} in vivo tumor cohorts "
            f"/ {m_samples} tumors [34, 36, 37, 40]) yields {dc['cta']} canine CTAs ({dc['rep']} replicated; "
            f"{dc['ect_pct']:.1f}% ectopic) and {mc['cta']} murine CTAs ({mc['rep']} replicated; "
            f"{mc['ect_pct']:.1f}% ectopic; Figure 7a, Table 5)."
        ),
        (
            "Adding species-native stimulated immune RNA-seq removed the need for manual immune exclusion "
            "lists in all three species. In dog, paired resting and PHA-stimulated healthy PBMCs plus "
            "activated untransduced T cells (GSE226767, GSE247355 [41]) flag *PDCD1*, *TNFRSF4*, *IFNG*, "
            "*IL17A*, *IL17F*, *CD70*, *TNFRSF8*, *SIGLEC15*, and nine immune-infiltrate CA-only genes "
            "directly from measured expression, while *CTCFL* moves into RA-only. In mouse, WT IL-2/IL-15 "
            "effector and memory CD8+ CTLs (GSE261667 [40]) directly flag IL-2-inducible granzymes (*Gzmd*, "
            "*Gzme*, *Gzmf*, *Gzmg*; 16–749 TPM), and 5.09 million adult somatic single cells remove 72 "
            "somatic-niche false positives, including cerebellar Purkinje-cell *Sycp1*, intestinal-crypt "
            "*Hmga2*, and sensory-neuron *Dll3* and *Drgx*."
        ),
        (
            f"Dropping single-paper qualitative RT-PCR overrides [39] also resolves murine *P1A* (*Trap1a* "
            f"[38]). On quantitative data, *Trap1a* passes adult somatic safety in bulk (peak adult somatic "
            f"organ: 0.74 TPM in bone, setting $H_0 = 1.0$ TPM) and 5.09 million-cell scRNA atlases, reaches "
            f"{trap_rep_fold:,.1f}× reproductive enrichment (1,023 TPM placenta, 93.6 TPM embryo, 24.4 TPM "
            f"testis), and reaches {trap_cl_tpm:,.0f} TPM in the DBA/2 P815 cell line, yet peaks at only "
            f"{trap_tum_fold:.2f} TPM ({trap_tum_fold:.2f}× $H_0$, in CT26) across {m_n_cohorts} in vivo "
            f"mouse cohorts (none of which is an in vivo P815 graft). It therefore classifies as {trap_cat}, "
            f"illustrating why cell lines are kept separate from in vivo tumor calling."
        ),
        (
            f"Cross-species orthology shows how poorly human CTA lists transfer directly to animal models "
            f"(Figure 7b). Primate-expanded X-linked families (MAGEA, NY-ESO-1, SSX, GAGE, SPANX, XAGE) "
            f"lack 1:1 mouse orthologs. Across {orth_total} tri-species symbol-matched groups, "
            f"{orth_2plus} qualify as CTAs in at least two mammals: {orth_3} in all three ({tri_ital}), "
            f"{orth_hm_only} human–mouse only ({orth_hm} total human–mouse, including BTN1A1, PLAC1, "
            f"TBXT, TEX19, ESX1, and HOXB1), {orth_hd_only} human–dog only ({orth_hd} total human–dog, "
            f"preserving PRAME, PASD1, PRDM14, DPPA5, and KHDC3L, where mice amplified *Pramef*/*Pramel* "
            f"clusters), and {orth_dm_only} dog–mouse only ({dm_ital}). Because {d_unannot_n}/{dc['cta']} "
            f"({100.0 * d_unannot_n / max(int(dc['cta']), 1):.1f}%) canine CTAs and {m_unannot_n}/"
            f"{mc['cta']} ({100.0 * m_unannot_n / max(int(mc['cta']), 1):.1f}%) murine CTAs carry "
            f"unannotated locus identifiers (ENSCAFG*, Gm*, *Rik), we complemented tri-species symbol "
            f"matching with phylogenetic Ensembl Compara 115 human–mouse orthology (Figure 7b, right). "
            f"Of {hc['cta']} human CTAs, {comp_h_with_m} ({100.0 * comp_h_with_m / max(int(hc['cta']), 1):.1f}%) "
            f"have ≥1 mouse Compara ortholog ({comp_h_none} primate-specific or unmapped): {comp_h_cta_m_cta} "
            f"human CTAs map to {comp_m_cta_uniq} murine CTAs across {comp_pairs_total} phylogenetic pairs "
            f"({comp_1to1} strict 1:1 orthologs plus {comp_pairs_total - comp_1to1} 1:many or many:many "
            f"links—recovering divergent-symbol pairs such as NY-ESO-1/CTAG2 ↔ *Ctag2l1*, MAGEA ↔ "
            f"*Magea8*/*9*/*13*, PRAMEF ↔ *Pramel13*/*24*, and TBXT ↔ *T*—more than doubling the {orth_hm} "
            f"symbol-matched human–mouse pairs), while {comp_h_ra_only} map to mouse RA-only and "
            f"{comp_h_other} to mouse Unsafe, Other, or CA-only genes. Companion dogs thus provide a "
            f"spontaneous model for PRAME targeting, while mice retain syngeneic models for BTN1A1, TBXT, "
            f"and PLAC1 (Technical Report Appendices H–J)."
        ),
    ]

    # Section 3: Discussion (4 concise paragraphs + Table 6)
    discussion_paras = [
        (
            "Prior CTA compendia largely framed target selection as a bulk discovery problem: finding genes "
            "enriched in testis and tumor biopsies relative to whole-organ averages (Table 6). Early curated "
            "lists (*CTDatabase* [11]) and bulk TCGA/GTEx surveys [12, 13, 43] predated single-cell normal "
            "atlases, and newer human tools such as *CTexploreR* [44] and *TANTIGEN 2.0* [45] remain single-"
            "species, omit multi-donor rare-cell UMI and corneal safety gates, do not collapse paralogs into "
            "protein groups with canonical and *nuORFdb* [47] peptide subtraction, and do not calibrate cutoffs "
            "against clinical TCR-T outcomes. Complementary datasets such as the *HLA Ligand Atlas* [46], "
            "single-cell neurotoxicity studies [48], and combinatorial surfaceome screens [49] each address "
            "one piece of target safety; OncoRef combines them into a single multi-species, configurable "
            "screening package."
        ),
        (
            "Combining donor-resolved scRNA-seq with endogenous immunopeptidomics clarifies how to use both "
            "assays in target vetting. Healthy bulk MHC-IP MS detected zero somatic peptides for IGF2BP1, "
            "CLDN6, ROPN1, XAGE2, LY6K, HORMAD1, and MAGEA3, meaning healthy-organ MS alone would not have "
            "prevented the fatal MAGEA3 CNS trial [6]. Bulk immunoprecipitation averages tens of millions of "
            "cells and misses rare vital subpopulations (<1% of an organ), whereas scRNA-seq cannot verify "
            "proteasomal processing or HLA presentation. The two assays work best in sequence: "
            "donor-resolved scRNA-seq filters out rare somatic expression, and tumor MHC-IP MS confirms that "
            "somatic-safe candidates are actually presented on tumor HLA."
        ),
        (
            f"Two findings bear directly on therapeutic strategy. First, intracellular TCR targets and "
            f"extracellular antibody or CAR-T targets occupy nearly disjoint gene sets: {intracell_pct:.1f}% "
            f"of safety-gated human cancer antigens are intracellular, while all 24 clinical ADC, CAR-T, and "
            f"radioligand benchmarks fail TCR-level transcriptional silence. Extracellular binders rely on "
            f"density thresholds, internalization, or tight-junction shielding (as in CLDN6 [27]) that do not "
            f"protect normal cells from MHC-I T-cell killing. Second, CTA prevalence across cancers is nearly "
            f"independent of TMB and anti-PD-1 response (ρ = {ls_rho_cta_p90_apd1:.3f}–"
            f"{ls_rho_cta_p90_ici:.3f}, versus ρ = {ls_rho_tmb_apd1:.3f} for TMB), covering "
            f"{ls_us_mort_p90:.1f}% of US cancer mortality at ≥p90 (pan-HLA RNA reach) and concentrating in "
            f"low-TMB, checkpoint-refractory tumors such as synovial sarcoma, chordoma, rhabdomyosarcoma, "
            f"medulloblastoma, ovarian cancer, and uveal melanoma."
        ),
        (
            "This screening catalog has four main limitations. Tumor RNA expression does not prove HLA-specific "
            "presentation, so clinical candidates still require allele-level binding validation, 0/1/2-mismatch "
            "self-peptide subtraction across all splice isoforms, and primary-cell cytotoxicity testing against "
            "distant mimicry such as TTN [7]. Single-sample (n = 1) CTAs show 6.2-fold lower support in pure "
            "cancer cell lines than replicated CTAs and warrant independent cohort confirmation before "
            "prioritization. Current normal atlases still under-sample small sensory niches (olfactory "
            "epithelium, taste buds, inner-ear hair cells), and pediatric applications must respect postnatal "
            "developmental windows flagged in the catalog (such as AMELX in developing tooth enamel). "
            "Because every threshold, replication floor, and tissue-tier rule is exposed via configurable "
            "criteria in OncoRef, users can adjust safety margins for their specific modality, patient anatomy, "
            "and species without rebuilding the underlying evidence tables."
        ),
    ]

    # Section 4: Methods
    methods_subsections = [
        (
            "Reference proteomes, protein groups, and isoform 9-mer overlap",
            (
                "Coding proteomes were anchored to Ensembl 115 (GRCh38) for human (19,893 protein groups; "
                "20,099 coding loci; 245,535 splice isoforms), Ensembl 98 (CanFam3.1) for dog (20,082 groups; "
                "20,199 loci; 45,036 isoforms), and Ensembl 115 (GRCm39) for mouse (21,433 groups; 21,760 "
                "loci; 66,037 isoforms). CanFam3.1 (Ensembl 98) was retained for dog to match BarkBase [35], "
                "Bgee 15.2 [34], and public canine scRNA-seq and spontaneous tumor alignments without lossy "
                "coordinate lift-over; migration to UU_Cfam_GSD_1.0 is planned future work to resolve the "
                "remaining unannotated ENSCAFG* loci. Genes encoding identical canonical amino-acid sequences within a "
                "species were merged into deterministic protein groups keyed by sequence SHA-256, and member "
                "RNA counts or TPMs were summed within each sample prior to cohort aggregation. Every "
                "annotated splice isoform of a candidate was checked against 9-mers from Unsafe proteins; "
                "groups with ≥95% 9-mer overlap against Unsafe sequences were excluded, and 563 human "
                "selenocysteine or non-AUG-initiated groups remain held pending full 21-amino-acid modeling."
            ),
        ),
        (
            "Artifact filtering",
            (
                "Three sequencing artifacts were filtered before enrichment scoring: multi-donor replication "
                "guards in healthy bulk and single-cell atlases to remove single-flowcell index hopping; "
                "bulk-versus-snRNA and IHC/MS checks to separate strictly nuclear unspliced readthrough "
                "(*PABIR2* → *PLAC1*, *EPO* → *ZAN*, *ARHGAP6* → *AMELX*, *NOP10* ↔ *NUTM1*) from mature "
                "cytoplasmic mRNA; and a ≤2.5% olfactory-receptor read-share filter to exclude gDNA-"
                "contaminated tumor libraries."
            ),
        ),
        (
            "Organ-tier taxonomy, healthy-tissue screening, and calibrated rules",
            (
                "Healthy somatic compartments across all three mammals were mapped to Vital (brain, heart, "
                "lung, liver, kidney, adrenal, marrow, GI mucosa, eye; bulk ceiling ≤4 TPM), Protected "
                "(pancreas, endocrine, sensory, peripheral nerve, salivary, activated immune; ≤8 TPM), "
                "Manageable (thyroid, adipose, mature keratinocytes; ≤16 TPM hold / ≤128 TPM Unsafe), or "
                "Disposable (hair follicle, cutaneous melanocytes, gallbladder, tonsil, appendix; ≤32 TPM) "
                "tiers. Adult thymus was held in thymic scope outside *N* and *D*, and reproductive, "
                "accessory-tract, placental, mammary, and embryonic compartments were segregated for Stage 3 "
                "and host routing. Healthy-tissue datasets were gated in their native units: bulk RNA "
                "(GTEx v11 [15], HPA [16], Bgee 15.2 [34], BarkBase [35]), sorted resting and stimulated "
                "immune panels (human DICE [19], Monaco [20], HPA blood; mouse ImmGen [37], BMDM, splenic NK, "
                "WT IL-2/IL-15 CD8+ CTLs [40]; dog PHA-stimulated PBMCs and activated T cells [41]), "
                "donor-resolved single-cell UMI atlases (≥1% ≥2-UMI across ≥2 studies and ≥10 cells, or ≥5% "
                "in one study; Tabula Sapiens [18], CZ CELLxGENE Census, Tabula Muris [36], and eight canine "
                "10x atlases), adult human cornea scRNA (0.04 CP10K Vital cutoff), HPA single-cell clusters "
                "[17], and normal IHC or proteomics [16]. Finite-sample donor upper bounds used "
                "min(quantile 0.95, second-highest biological replicate) across groups with ≥2 donors. "
                "Confirmed negative HPA IHC in a compartment raises its RNA ceiling by 2× (Uncertain), 4× "
                "(Supported), or 8× (Enhanced), retrospectively calibrated on PRAME IMA203 safety [4]. "
                "CTAG2 lung/bladder clearance is scoped to the LAGE-1a isoform (ENST00000369585, "
                "retrospectively calibrated on lete-cel c259 [3]) while leaving LAGE-1b unverified, and "
                "DUX4 sums its multicopy D4Z4 loci with nuclear snRNA spillover checks."
            ),
        ),
        (
            "Symmetric 10 × H₀ enrichment, pediatric cautions, and sensitivity sweeps",
            (
                "For each somatic-safe protein group, the baseline was $H_0 = \\max(N, D, 1\\text{ TPM})$, "
                "where $N$ is the maximum finite-sample donor upper bound across non-disposable somatic bulk "
                "organs (GTEx v11, HPA tissue/immune, DICE, and Monaco) and $D$ is the maximum across "
                "disposable somatic compartments (hair follicle, cutaneous melanocytes, gallbladder, tonsil, "
                "appendix). CA admission required ≥10 × H₀ in at least one QC-passing in vivo patient tumor "
                "(135 human, 14 canine, and 32 murine cohorts; pure cell lines—1,037 human [22], 12 canine, "
                "7 murine—were excluded from tumor calling and used solely for purity checks), with Tier 1 "
                "requiring ≥2 qualifying tumor observations and Tier 2 holding single-sample hits. RA "
                "admission required ≥10 × H₀ in adult germline, placenta, or native-TPM preimplantation embryo "
                "and sorted spermatogenic datasets [23–26]. CTAs were defined as CA ∩ RA, with five explicit "
                "human boundary rescues (3 protamine-diluted germline TFs and 2 replicated fetal UMI-CPM "
                "genes) recorded in decision metadata. Postnatal developmental and sensory-niche cautions "
                f"flag {h_ped_n} human CTA (AMELX, fetal tooth ameloblast scRNA GSE184749) and {h_niche_n} "
                "adult inner-ear vestibular hair-cell CTAs (ADAD1, CIMIP4; GSE213796). All thresholds, "
                "replication floors, tissue ceilings, and tissue sets are configurable via `AntigenCriteria` "
                "and `antigens.sweep()` (Technical Report Appendix G, Fig. S1)."
            ),
        ),
        (
            "Host anatomy routing, peptide subtraction, clinical benchmark, statistics, and topology",
            (
                "Sex restriction partitions CTAs into CTA-M, CTA-F, CTA-P, and CTA-MF, which are filtered "
                "against patient anatomy (sex, pregnancy, lactation, or resection) while enforcing a ≥10× "
                "tumor margin over protected host organs. Peptide subtraction indexes all 8–11-mers across "
                "Unsafe isoforms, host-excluded isoforms, and somatic non-canonical ORFs (*nuORFdb* [47]) "
                "for 0/1/2-mismatch Hamming filtering. Clinical calibration compared 17 human TCR-T and "
                "ImmTAC regimens [1–9, 28–31] against peak healthy-tissue breach ratios for each target and "
                "known cross-reactive partner, explicitly separating retrospectively calibrated rules "
                "(PRAME†, CTAG2†) from out-of-sample checks. US mortality and incidence reach mapped "
                f"{ls_n_samples_total:,} tumors across {ls_n_cohorts_total} cohorts ({ls_n_burden_cohorts} "
                f"cohorts deduplicated onto {ls_n_burden_cats} SEER/ACS US cancer burden categories) at ≥p90 "
                "and ≥p95 cutoffs. Cross-cohort associations with median TMB, viral etiology, TGF-β/Wnt "
                "exclusion signatures, and anti-PD-1 / pooled ICI ORR [32] were evaluated in SciPy using "
                "Spearman rank correlations with 2,000-resample bootstrap 95% confidence intervals. "
                "Subcellular localization and mature ectodomain bounds were extracted from pinned UniProt "
                "annotations across 375 human CAs and 24 clinical surface benchmarks [42]. To assess MHC "
                "class I presentation across unique 2-mismatch-safe 9-mers, canonical CTA peptides surviving "
                "canonical Unsafe and *nuORFdb* subtraction were scored with MHCflurry 2 across six common "
                "HLA supertypes (HLA-A*02:01, A*01:01, A*03:01, A*24:02, B*07:02, B*08:01). Cross-species "
                "orthology combined tri-species symbol matching with phylogenetic Ensembl Compara 115 "
                "human–mouse homology (1:1, 1:many, and many:many)."
            ),
        ),
    ]

    data_avail_para = (
        f"Catalog tables, provenance receipts, Python/CLI software (`pip install oncoref`, v{pkg_ver}, "
        f"policy `{active_policy_id}`), the interactive Antigen Explorer, build scripts, and the "
        f"[Comprehensive Technical Report (Appendices A–J)]({tech_report_url}) are available under the "
        f"Apache-2.0 license at [https://github.com/pirl-unc/oncoref](https://github.com/pirl-unc/oncoref). "
        f"Cross-species queries, alias resolution, custom criteria, and peptide subtraction are exposed via "
        f"`oncoref.antigens` (`resolve`, `table`, `explain`, `evaluate`, `sweep`, and `subtract`)."
    )

    # ---------------- RENDER MARKDOWN ----------------
    md_lines: list[str] = [
        f"# {title_str}",
        "",
        f"**{author_str}**",
        "",
        f"*{affil_str}*",
        f"{corresp_str}",
        "",
        "*Working Draft (WIP) · Preprint · December 2026 · [Download PDF](oncoref-antigen-preprint.pdf) · [LaTeX source](oncoref-antigen-preprint.tex) · [Comprehensive Technical Report (Appendices A–J)](../antigen-technical-report.md) · [Technical Report PDF](../antigen-whitepaper/oncoref-antigen-technical-report.pdf) · [Surface topology CSV](tables/candidate-surface-topology.csv)*",
        "",
        f"> **Work in Progress (WIP):** This preprint is an active working draft synchronized to OncoRef v{pkg_ver}. Numbers, figures, and text remain subject to revision prior to bioRxiv submission.",
        "",
        "## Abstract",
        "",
        abstract_para,
        "",
        "---",
        "",
        "## 1. Introduction",
        "",
    ]
    for p in intro_paras:
        md_lines.extend([p, ""])

    md_lines.extend(
        [
            "## 2. Results",
            "",
            f"### 2.1 A native-unit, four-stage screen partitions the human proteome into {hc['cta']} safety-gated CTAs",
            "",
        ]
    )
    for p in res_2_1[:2]:
        md_lines.extend([p, ""])
    md_lines.extend(
        [
            "![Framework and human proteome partition](figures/fig-main-1-framework-and-partition.png)",
            "",
            f"**Figure 1 | Multi-modal antigen screening framework and human proteome partition.** "
            f"**a**, Native-unit screening architecture from protein-group consolidation and artifact hygiene "
            f"(Stage 0) through multi-modal healthy-tissue safety gating (Stage 1), eligibility and 9-mer "
            f"purity filtering (Stage 2), symmetric 10 × H₀ tumor and reproductive/developmental enrichment "
            f"(Stage 3), and patient-anatomy routing with 0/1/2-mm self-peptide subtraction (Stage 4). "
            f"**b**, Log-scale breakdown of all 19,893 human protein groups across OncoRef's five major "
            f"categories and four Other sub-classifications ({hc['unsafe']:,} Unsafe, {hc['cta']} CTAs, "
            f"{hc['ca_only']} CA-only, {hc['ra_only']} RA-only, and {hc['other']:,} Other).",
            "",
        ]
    )
    for p in res_2_1[2:]:
        md_lines.extend([p, ""])

    md_lines.extend(
        [
            "### 2.2 Most published CTA nominations fail somatic safety",
            "",
        ]
    )
    for p in res_2_2:
        md_lines.extend([p, ""])
    md_lines.extend(
        [
            "![Published CTA literature audit and sex-restriction asymmetry](figures/fig-main-2-literature-and-sex-asymmetry.png)",
            "",
            f"**Figure 2 | Audit of published CTA nominations and physiological sex-restriction asymmetry.** "
            f"**a**, Disposition of {h_pub_n:,} human protein groups nominated across 149 published studies: "
            f"{h_pub_unsafe_pct:.1f}% ({h_pub_unsafe:,}) fail somatic safety while {h_pub_cta} survive "
            f"alongside {h_novel_cta} newly surfaced CTAs. **b**, Four-way sex- and pregnancy-restriction "
            f"partition ({hc['m']} CTA-M, {hc['p']} CTA-P, {hc['mf']} CTA-MF, {hc['f']} CTA-F; "
            f"{h_m_to_f_ratio:.1f}:1 male:female ratio) and resulting patient-level host eligibility.",
            "",
            "**Table 1 | Twenty prominent human CTAs in OncoRef.** Biological sex class, independent "
            "tumor patients at ≥10 × H₀, peak in vivo tumor cohort (TPM), top pure malignant "
            "cancer cell-line model (nTPM), and notes. Cohort codes: B_ALL, B-cell acute lymphoblastic "
            "leukemia; BRCA, breast carcinoma; CESC, cervical squamous carcinoma; HNSCC, head-and-neck "
            "squamous carcinoma; KIRC, clear-cell renal carcinoma; MM, multiple myeloma; NBL, "
            "neuroblastoma; NET_LUNG, lung neuroendocrine tumor; OV, ovarian carcinoma; SARC_CHOR, "
            "chordoma; SARC_OS, osteosarcoma; SARC_SYN, synovial sarcoma; SCLC, small-cell lung cancer; "
            "THCA, thyroid carcinoma; TNBC, triple-negative breast cancer; WILMS, Wilms tumor.",
            "",
            _md_table(
                [
                    "CTA",
                    "Sex Class",
                    "Patients (≥10×)",
                    "Peak Tumor (TPM)",
                    "Top Pure Cell Line (nTPM)",
                    "Notes",
                ],
                t_spotlight_rows,
            ),
            "",
        ]
    )
    for p in res_2_2_post_t1[:1]:
        md_lines.extend([p, ""])
    md_lines.extend(
        [
            "**Table 2 | Why twelve literature near-CTAs fail somatic safety.** Peak breach ratios "
            "use the same native-unit safety scale as Table 3.",
            "",
            _md_table(
                [
                    "Near-CTA",
                    "OncoRef Call (Peak Breach)",
                    "Healthy Somatic Evidence",
                    "Summary",
                ],
                t_near_cta_rows,
            ),
            "",
        ]
    )
    for p in res_2_2_post_t1[1:]:
        md_lines.extend([p, ""])

    md_lines.extend(
        [
            "### 2.3 Clinical TCR-T calibration, out-of-sample benchmarking, and pure cancer cell-line corroboration",
            "",
        ]
    )
    for p in res_2_3[:1]:
        md_lines.extend([p, ""])
    md_lines.extend(
        [
            "![Clinical TCR-T and ImmTAC safety and efficacy calibration](figures/fig-main-3-clinical-tcr-benchmark.png)",
            "",
            f"**Figure 3 | Calibration and benchmarking against {n_tcr_trials} clinical TCR-T and ImmTAC "
            f"trial regimens and {h_n_lines:,} pure malignant cancer cell lines.** "
            f"**a**, Maximum healthy-tissue safety breach ratio (signal / cutoff) across clinical targets "
            f"and known off-target partners († retrospectively calibrated PRAME and CTAG2 rules; * cardiac "
            f"TTN ratio shown post hoc, while MAGEA3 itself fails at 13.3×). **b**, Curated clinical trial "
            f"objective response rate (ORR, %) versus CTCAE specificity SAE severity (left; prophylactic "
            f"WT1 100% RFS shown in a separate non-ORR top band) and trial-outcome distribution across "
            f"all five OncoRef categories (right). **c**, Pure malignant cancer cell-line corroboration "
            f"across {h_n_lines:,} DepMap/HPA lines ({h_cta_rep_in_cl_pct:.1f}% of Tier 1 replicated vs. "
            f"{h_cta_single_in_cl_pct:.1f}% of Tier 2 single-sample CTAs; {h_cl_purity_ratio:.1f}× purity "
            f"separation) and peak expression of prominent clinical CTAs.",
            "",
            "**Table 3 | Calibration and benchmarking of OncoRef against 17 curated human clinical TCR-T "
            "and ImmTAC regimens.** † Retrospectively calibrated rules (negative-IHC RNA headroom for "
            "PRAME; LAGE-1a isoform-scoped lung/bladder clearance for CTAG2). * Cardiac TTN (4-mismatch "
            "structural mimic) shown post hoc; MAGEA3 itself fails somatic safety at 13.3×. ‡ Prophylactic "
            "post-transplant AML relapse-free survival (non-ORR endpoint).",
            "",
            _md_table(
                [
                    "Target (→ Cross-Reactivity)",
                    "Regimen (HLA)",
                    "Activity / ORR",
                    "Observed Clinical Toxicity",
                    "OncoRef Call (Peak Breach)",
                ],
                t3_tcr_rows,
            ),
            "",
        ]
    )
    for p in res_2_3[1:]:
        md_lines.extend([p, ""])

    md_lines.extend(
        [
            f"### 2.4 Safety-gated CTAs span {ls_us_mort_p90:.0f}% of US cancer mortality and are orthogonal to TMB and checkpoint-blockade response",
            "",
            res_2_4[0],
            "",
            "![US population mortality and incidence reach of safety-gated CTAs](figures/fig-main-4-population-reach.png)",
            "",
            f"**Figure 4 | Population-scale US cancer mortality and incidence reach of OncoRef CTAs.** "
            f"**a**, Annual US cancer mortality addressable by the top 20 individual CTAs and by all 335 "
            f"CTAs combined at ≥p90 ({ls_us_mort_p90:.1f}% overall; {ls_us_mort_p90_nm:.1f}% excluding "
            f"MAGE-A/B/C; {ls_us_mort_p95:.1f}% at ≥p95), led by {ls_top_mort_p90_gene} "
            f"({ls_top_mort_p90_pct:.1f}%). **b**, Annual US cancer incidence addressable at ≥p90 "
            f"({ls_us_inc_p90:.1f}% overall; {ls_us_inc_p95:.1f}% at ≥p95), led by {ls_top_inc_p90_gene} "
            f"({ls_top_inc_p90_pct:.1f}%). **c**, Greedy multi-antigen portfolio coverage across the top "
            f"20 cancer types (≥p90).",
            "",
            res_2_4[1],
            "",
            "![TMB positive control and CTA orthogonality to TMB and ICI response](figures/fig-main-5-tmb-and-ici-orthogonality.png)",
            "",
            f"**Figure 5 | Positive-control TMB recapitulation and orthogonality of CTA burden to TMB and "
            f"checkpoint-blockade response.** **a**, Median TMB strongly predicts published pooled ICI "
            f"ORR across {ls_n_ici} cancer types with ≥20 treated patients (Spearman ρ = 0.689, 95% CI "
            f"0.54–0.79; dots colored by cancer lineage). **b**, Per-cancer CTA coverage (≥p90) versus "
            f"median TMB across {ls_n_cta_tmb} cohorts (ρ = {ls_rho_cta_tmb:.3f}, 95% CI −0.11–0.35), "
            f"highlighting low-TMB, ICI-refractory cancers in the shaded upper-left quadrant. **c**, "
            f"Comparative Spearman correlations (with 95% bootstrap CIs) of median TMB, viral etiology, "
            f"CTA metrics, and TGF-β/Wnt exclusion signatures against anti-PD-1 monotherapy and pooled ICI ORR.",
            "",
            res_2_4[2],
            "",
            "### 2.5 Most safety-gated Cancer Antigens are intracellular, separating TCR-T from antibody and CAR-T target space",
            "",
            res_2_5[0],
            "",
            "![Subcellular localization and cell-surface ectodomain map](figures/fig-main-6-modality-routing.png)",
            "",
            f"**Figure 6 | Subcellular localization, cell-surface ectodomain map, and paralog-aware "
            f"peptide subtraction.** **a**, Subcellular routing across all {h_ca_total_n} safety-gated "
            f"human CAs ({intracell_pct:.1f}% intracellular, {secreted_pct:.1f}% secreted/ECM, "
            f"{surf_pct:.1f}% cell-surface ectodomains) contrasted with 24/24 conventional ADC/CAR-T/RLT "
            f"targets failing TCR-level safety. **b**, Mature extracellular domain length, tumor expression, "
            f"and replication across the {n_surf_all} surface-exposed human Cancer Antigens. **c**, Unsafe "
            f"somatic 9-mer overlap versus 2-mismatch-safe 9-mer peptides across all {hc['cta']} "
            f"safety-gated human CTAs (median {h_cta_med_safe2} safe 2-mm 9-mers; {h_cta_ov_any}/"
            f"{hc['cta']} share ≥1 Unsafe 9-mer).",
            "",
            res_2_5[1],
            "",
            res_2_5[2],
            "",
            f"**Table 4 | Replicated (≥2 tumor samples) cell-surface ectodomain human Cancer Antigens "
            f"(n = {len(surf_rep)} of {n_surf_all} total).** Complete coordinates for all {n_surf_all} "
            f"surface candidates appear in Supplementary Table S1 (`candidate-surface-topology.csv`). "
            f"In the Samples column, parenthetical counts marked with * denote identified-patient counts "
            f"when qualifying tumors include anonymized multi-sample repositories (e.g., meningioma or "
            f"Merkel cell cohorts lacking per-patient IDs). Cohort codes: B_ALL, B-cell ALL; BRCA, "
            f"breast; CESC, cervical; KIRC, clear-cell renal; KIRP, papillary renal; LIHC, hepatocellular; "
            f"LUSC, lung squamous; MM, multiple myeloma; NEC_MERKEL, Merkel cell carcinoma; TGCT, "
            f"testicular germ cell.",
            "",
            _md_table(
                [
                    "Protein",
                    "Class",
                    "Architecture",
                    "Max ECD (Total aa)",
                    "Peak Tumor (Cohort)",
                    "Samples",
                    "Safe 2-mm 9-mers",
                ],
                t4_surface_rows,
            ),
            "",
            "### 2.6 Native screening in dogs and mice removes manual exclusion lists and maps conserved CTA orthologs",
            "",
            res_2_6[0],
            "",
            "![Multi-species candidate yields and mammalian CTA orthology](figures/fig-main-7-mammalian-orthology.png)",
            "",
            f"**Figure 7 | Native tri-species screening and mammalian CTA orthology.** **a**, Genome-wide "
            f"candidate yields (CTA, CA only, and RA only) across human ({hc['cta']} CTAs), dog "
            f"({dc['cta']} CTAs), and mouse ({mc['cta']} CTAs) under identical native-unit screening. "
            f"**b**, Cross-species mammalian CTA conservation via tri-species symbol matching (left: "
            f"{orth_2plus}/{orth_total} ≥2-species groups—{orth_3} tri-species [{tri_ital}], "
            f"{orth_hm_only} human–mouse only, {orth_hd_only} human–dog only, {orth_dm_only} dog–mouse "
            f"only) and phylogenetic Ensembl Compara 115 fate of all {hc['cta']} human CTAs in mouse "
            f"(right: {comp_h_cta_m_cta} CTA, {comp_h_ra_only} RA only, {comp_h_other} Unsafe/Other/CA, "
            f"{comp_h_none} primate-specific/unmapped).",
            "",
            "**Table 5 | Unified genome-wide OncoRef screening yields across human, domestic dog, and laboratory mouse.**",
            "",
            _md_table(
                [
                    "Species (Taxon)",
                    "Reference",
                    "Protein Groups (Loci)",
                    "Tumor & Cell-Line Scope",
                    "CTA (Sex Classes)",
                    "CA only",
                    "RA only",
                    "Other",
                    "Unsafe",
                ],
                t5_species_rows,
            ),
            "",
        ]
    )
    for p in res_2_6[1:]:
        md_lines.extend([p, ""])

    md_lines.extend(["## 3. Discussion", ""])
    for idx_d, p in enumerate(discussion_paras):
        md_lines.extend([p, ""])
        if idx_d == 0:
            md_lines.extend(
                [
                    "**Table 6 | Comparison of OncoRef with prior cancer–testis and tumor-antigen resources.**",
                    "",
                    _md_table(
                        [
                            "Resource",
                            "Species & Scope",
                            "Healthy-Tissue Safety Gate",
                            "Developmental & Sex Axis",
                            "Paralog & Peptide Handling",
                            "Clinical Validation & Software",
                        ],
                        t6_related_rows,
                    ),
                    "",
                ]
            )

    md_lines.extend(["## 4. Methods", ""])
    for sub_title, sub_body in methods_subsections:
        md_lines.extend([f"**{sub_title}.** {sub_body}", ""])

    end_matter = [
        (
            "Author Contributions",
            "A.R. conceived the study, designed the OncoRef screening framework, curated the multi-species reference datasets and clinical benchmarks, developed the software, performed the analyses, and wrote the manuscript.",
        ),
        (
            "Competing Interests",
            "The author declares no competing financial interests beyond academic immunotherapy target-discovery software development at UNC Chapel Hill.",
        ),
        (
            "Funding",
            "This work was supported by the Lineberger Comprehensive Cancer Center and the Department of Genetics at the University of North Carolina at Chapel Hill.",
        ),
        (
            "Acknowledgments",
            "We thank the contributors to GTEx, the Human Protein Atlas, Tabula Sapiens, CZ CELLxGENE Census, TCGA, DepMap/CCLE, BarkBase, Bgee, ImmGen, Tabula Muris, UniProt, HLA Ligand Atlas, and nuORFdb for making their reference datasets publicly available.",
        ),
    ]

    md_lines.extend(["## 5. Data and Code Availability", "", data_avail_para, ""])
    for em_title, em_body in end_matter:
        md_lines.extend([f"**{em_title}.** {em_body}", ""])
    md_lines.extend(["## References", ""])
    for idx_r, (auth, rest) in enumerate(REFERENCES, start=1):
        md_lines.append(f"{idx_r}. {auth} {rest}")
    md_text = "\n".join(md_lines) + "\n"

    # ---------------- RENDER BIORXIV LATEX ----------------
    tex_lines: list[str] = [
        r"\documentclass[10.5pt,letterpaper]{article}",
        r"\usepackage[margin=0.82in]{geometry}",
        r"\usepackage{fontspec}",
        r"\setmainfont{Georgia}",
        r"\setsansfont{Helvetica Neue}",
        r"\setmonofont[Scale=0.84]{Menlo}",
        r"\usepackage{amsmath,amssymb}",
        r"\usepackage{graphicx}",
        r"\usepackage{booktabs,tabularx,array}",
        r"\usepackage{xcolor}",
        r"\usepackage[colorlinks=true,linkcolor=NavyBlue,citecolor=NavyBlue,urlcolor=NavyBlue]{hyperref}",
        r"\usepackage{caption}",
        r"\usepackage{titlesec}",
        r"\usepackage{fancyhdr}",
        r"\definecolor{NavyBlue}{HTML}{1B4F72}",
        r"\definecolor{InkGray}{HTML}{334155}",
        r"\definecolor{BoxBg}{HTML}{F8FAFC}",
        r"\definecolor{BoxBorder}{HTML}{CBD5E1}",
        r"\definecolor{WipBg}{HTML}{FEF3C7}",
        r"\definecolor{WipBorder}{HTML}{D97706}",
        r"\definecolor{WipText}{HTML}{92400E}",
        r"\captionsetup{font=small,labelfont=bf,skip=4pt}",
        r"\titleformat{\section}{\large\sffamily\bfseries\color{NavyBlue}}{\thesection.}{0.5em}{}",
        r"\titleformat{\subsection}{\normalsize\sffamily\bfseries\color{InkGray}}{\thesubsection}{0.5em}{}",
        r"\pagestyle{fancy}",
        r"\fancyhf{}",
        r"\fancyhead[L]{\footnotesize\sffamily\color{InkGray}Rubinsteyn --- Safety-Gated Cancer--Testis Antigens Across Humans, Dogs, and Mice}",
        r"\fancyhead[R]{\footnotesize\sffamily\color{WipText}Working Draft (WIP) · December 2026}",
        r"\fancyfoot[C]{\footnotesize\sffamily\thepage}",
        r"\renewcommand{\headrulewidth}{0.4pt}",
        r"\setlength{\parskip}{5pt}",
        r"\setlength{\parindent}{0pt}",
        r"\begin{document}",
        r"\begin{center}",
        f"{{\\LARGE\\sffamily\\bfseries\\color{{NavyBlue}} {_tex_esc(title_str)}}}\\\\[8pt]",
        f"{{\\large\\sffamily {author_str}}}\\\\[4pt]",
        f"{{\\small\\emph{{{_tex_esc(affil_str)}}}}}\\\\[2pt]",
        r"{\small\color{InkGray} Correspondence: \href{mailto:alex.rubinsteyn@unc.edu}{alex.rubinsteyn@unc.edu} · Working Draft (WIP) · December 2026}",
        r"\end{center}",
        r"\vspace{2pt}",
        r"\noindent\fcolorbox{WipBorder}{WipBg}{\parbox{\dimexpr\linewidth-2\fboxsep-2\fboxrule\relax}{",
        f"{{\\small\\sffamily\\color{{WipText}} \\textbf{{Work in Progress (WIP):}} Active working draft synchronized to OncoRef v{_tex_esc(pkg_ver)}. Text, figures, and tables remain subject to revision prior to bioRxiv submission.}}",
        r"}}",
        r"\vspace{4pt}",
        r"\noindent\fcolorbox{BoxBorder}{BoxBg}{\parbox{\dimexpr\linewidth-2\fboxsep-2\fboxrule\relax}{",
        r"{\sffamily\bfseries\color{NavyBlue} Abstract}\\[4pt]",
        _md_to_tex_inline(abstract_para),
        r"}}",
        r"\vspace{6pt}",
        r"\section{Introduction}",
    ]
    for p in intro_paras:
        tex_lines.append(_md_to_tex_inline(p) + "\n")

    def _tex_fig(stem: str, caption: str, label: str, width: str = r"0.98\textwidth") -> str:
        return "\n".join(
            [
                r"\begin{figure}[htbp]",
                r"\centering",
                f"\\includegraphics[width={width}]{{figures/{stem}.pdf}}",
                f"\\caption{{{_md_to_tex_inline(caption)}}}",
                f"\\label{{{label}}}",
                r"\end{figure}",
            ]
        )

    tex_lines.append(r"\section{Results}")
    tex_lines.append(
        f"\\subsection{{A native-unit, four-stage screen partitions the human proteome into {hc['cta']} safety-gated CTAs}}"
    )
    for p in res_2_1[:2]:
        tex_lines.append(_md_to_tex_inline(p) + "\n")
    tex_lines.append(
        _tex_fig(
            "fig-main-1-framework-and-partition",
            f"**Multi-modal antigen screening framework and human proteome partition.** "
            f"**a**, Native-unit screening architecture from protein-group consolidation (Stage 0) "
            f"through multi-modal healthy-tissue safety (Stage 1), eligibility and 9-mer purity "
            f"(Stage 2), symmetric 10 × H₀ enrichment (Stage 3), and patient-anatomy routing with "
            f"0/1/2-mm self-peptide subtraction (Stage 4). **b**, Log-scale breakdown of all 19,893 "
            f"human protein groups across OncoRef's five major categories and four Other "
            f"sub-classifications ({hc['unsafe']:,} Unsafe, {hc['cta']} CTAs, {hc['ca_only']} CA-only, "
            f"{hc['ra_only']} RA-only, and {hc['other']:,} Other).",
            "fig:framework",
        )
    )
    for p in res_2_1[2:]:
        tex_lines.append(_md_to_tex_inline(p) + "\n")

    tex_lines.append(r"\subsection{Most published CTA nominations fail somatic safety}")
    for p in res_2_2:
        tex_lines.append(_md_to_tex_inline(p) + "\n")
    tex_lines.append(
        _tex_fig(
            "fig-main-2-literature-and-sex-asymmetry",
            f"**Audit of published CTA nominations and physiological sex-restriction asymmetry.** "
            f"**a**, Fate of {h_pub_n:,} protein groups nominated across 149 published studies "
            f"({h_pub_unsafe_pct:.1f}% Unsafe; {h_pub_cta} retained plus {h_novel_cta} newly surfaced CTAs). "
            f"**b**, Four-way sex-restriction partition ({hc['m']} CTA-M, {hc['p']} CTA-P, {hc['mf']} "
            f"CTA-MF, {hc['f']} CTA-F; {h_m_to_f_ratio:.1f}:1 male:female ratio) and patient-level host eligibility.",
            "fig:literature",
            width=r"0.94\textwidth",
        )
    )
    tex_lines.append(
        _tex_table(
            [
                "CTA",
                "Sex Class",
                "Patients",
                "Peak Tumor (TPM)",
                "Top Cell Line (nTPM)",
                "Notes",
            ],
            t_spotlight_rows,
            "p{1.8cm} p{1.2cm} r p{2.3cm} p{2.5cm} X",
            "Twenty prominent human CTAs in OncoRef, showing biological sex class, independent patients at $\\ge 10\\times H_0$, peak in vivo tumor cohort (TPM), top pure malignant cancer cell line (nTPM), and notes.",
            "tab:spotlight",
        )
    )
    tex_lines.append(_md_to_tex_inline(res_2_2_post_t1[0]) + "\n")
    tex_lines.append(
        _tex_table(
            [
                "Near-CTA",
                "OncoRef Call",
                "Healthy Somatic Evidence",
                "Summary",
            ],
            t_near_cta_rows,
            "p{2.2cm} p{2.0cm} p{5.4cm} X",
            "Why twelve literature near-CTAs fail OncoRef healthy-tissue safety gates (peak breach ratios harmonized with Table~\\ref{tab:tcr}).",
            "tab:nearcta",
        )
    )
    for p in res_2_2_post_t1[1:]:
        tex_lines.append(_md_to_tex_inline(p) + "\n")

    tex_lines.append(
        r"\subsection{Clinical TCR-T calibration, out-of-sample benchmarking, and pure cancer cell-line corroboration}"
    )
    tex_lines.append(_md_to_tex_inline(res_2_3[0]) + "\n")
    tex_lines.append(
        _tex_fig(
            "fig-main-3-clinical-tcr-benchmark",
            f"**Calibration and benchmarking against {n_tcr_trials} clinical TCR-T and ImmTAC trial "
            f"regimens and {h_n_lines:,} pure malignant cancer cell lines.** "
            f"**a**, Maximum healthy-tissue breach ratios across clinical targets and off-target partners "
            f"(† retrospectively calibrated PRAME and CTAG2; * TTN shown post hoc, while MAGEA3 itself fails "
            f"at 13.3×). **b**, Curated clinical trial ORR (%) versus CTCAE specificity SAE severity "
            f"(prophylactic WT1 100% RFS shown in a separate non-ORR top band) and trial-outcome counts "
            f"stratified across OncoRef categories. **c**, Pure malignant cell-line corroboration across "
            f"{h_n_lines:,} lines ({h_cl_purity_ratio:.1f}× Tier 1 replicated vs. Tier 2 single-sample "
            f"separation) and peak expression of prominent CTAs.",
            "fig:tcr",
        )
    )
    tex_lines.append(
        _tex_table(
            [
                "Target (→ Cross)",
                "Regimen (HLA)",
                "Activity / ORR",
                "Observed Clinical Toxicity",
                "OncoRef Call",
            ],
            t3_tcr_rows,
            "p{2.4cm} p{3.3cm} p{2.2cm} X p{2.1cm}",
            "Calibration and benchmarking of OncoRef against 17 curated human clinical TCR-T and ImmTAC regimens. $\\dagger$ Retrospectively calibrated rules (PRAME negative-IHC headroom; CTAG2 LAGE-1a isoform scope). * Cardiac TTN shown post hoc (MAGEA3 itself fails at 13.3$\\times$). $\\ddagger$ Prophylactic post-HCT AML RFS (non-ORR endpoint).",
            "tab:tcr",
        )
    )
    for p in res_2_3[1:]:
        tex_lines.append(_md_to_tex_inline(p) + "\n")

    tex_lines.append(
        f"\\subsection{{Safety-gated CTAs span {ls_us_mort_p90:.0f}\\% of US cancer mortality and are orthogonal to TMB and checkpoint-blockade response}}"
    )
    tex_lines.append(_md_to_tex_inline(res_2_4[0]) + "\n")
    tex_lines.append(
        _tex_fig(
            "fig-main-4-population-reach",
            f"**Population-scale US cancer mortality and incidence reach of OncoRef CTAs.** "
            f"**a**, US mortality coverage (top 20 CTAs + all 335 CTAs) at ≥p90 ({ls_us_mort_p90:.1f}%; "
            f"{ls_us_mort_p95:.1f}% at ≥p95), led by {ls_top_mort_p90_gene} ({ls_top_mort_p90_pct:.1f}%). "
            f"**b**, US incidence coverage ({ls_us_inc_p90:.1f}% at ≥p90; {ls_us_inc_p95:.1f}% at ≥p95), "
            f"led by {ls_top_inc_p90_gene} ({ls_top_inc_p90_pct:.1f}%). **c**, Greedy multi-antigen "
            f"portfolio coverage across the top 20 cancer types.",
            "fig:population",
        )
    )
    tex_lines.append(_md_to_tex_inline(res_2_4[1]) + "\n")
    tex_lines.append(
        _tex_fig(
            "fig-main-5-tmb-and-ici-orthogonality",
            f"**Positive-control TMB recapitulation and CTA orthogonality to TMB and ICI response.** "
            f"**a**, Median TMB versus pooled ICI ORR across {ls_n_ici} cancer types (ρ = 0.689, 95% CI "
            f"0.54–0.79; colored by lineage). **b**, CTA coverage (≥p90) versus median TMB across "
            f"{ls_n_cta_tmb} cohorts (ρ = {ls_rho_cta_tmb:.3f}, 95% CI −0.11–0.35). **c**, "
            f"Comparative Spearman correlations (with 95% bootstrap CIs) of TMB, viral etiology, CTA "
            f"metrics, and TGF-β/Wnt exclusion signatures against anti-PD-1 and pooled ICI ORR.",
            "fig:tmb",
        )
    )
    tex_lines.append(_md_to_tex_inline(res_2_4[2]) + "\n")

    tex_lines.append(
        r"\subsection{Most safety-gated Cancer Antigens are intracellular, separating TCR-T from antibody and CAR-T target space}"
    )
    tex_lines.append(_md_to_tex_inline(res_2_5[0]) + "\n")
    tex_lines.append(
        _tex_fig(
            "fig-main-6-modality-routing",
            f"**Subcellular localization, cell-surface ectodomain map, and paralog-aware peptide subtraction.** "
            f"**a**, Subcellular routing across all {h_ca_total_n} safety-gated CAs ({intracell_pct:.1f}% "
            f"intracellular vs. {surf_pct:.1f}% surface ectodomains) and 24/24 clinical ADC/CAR-T "
            f"benchmarks failing TCR safety. **b**, Mature ECD length, tumor peak TPM, and replication "
            f"across the {n_surf_all} surface CAs. **c**, Unsafe somatic 9-mer overlap versus 2-mismatch-safe "
            f"9-mer peptides across all {hc['cta']} safety-gated human CTAs (median {h_cta_med_safe2} safe 2-mm 9-mers).",
            "fig:surface",
            width=r"0.95\textwidth",
        )
    )
    tex_lines.append(_md_to_tex_inline(res_2_5[1]) + "\n")
    tex_lines.append(_md_to_tex_inline(res_2_5[2]) + "\n")
    tex_lines.append(
        _tex_table(
            [
                "Protein",
                "Class",
                "Architecture",
                "ECD aa",
                "Peak Tumor",
                "Samples",
                "Safe 2mm",
            ],
            t4_surface_rows,
            "p{1.6cm} p{1.1cm} X p{1.6cm} p{2.3cm} r r",
            f"Replicated ($\\ge 2$ tumor samples) cell-surface ectodomain human Cancer Antigens ($n={len(surf_rep)}$ of {n_surf_all} total; complete coordinates in Supplementary Table S1). Parenthetical counts* in Samples denote identified patients where anonymized multi-sample cohorts contribute.",
            "tab:surface",
        )
    )

    tex_lines.append(
        r"\subsection{Native screening in dogs and mice removes manual exclusion lists and maps conserved CTA orthologs}"
    )
    tex_lines.append(_md_to_tex_inline(res_2_6[0]) + "\n")
    tex_lines.append(
        _tex_fig(
            "fig-main-7-mammalian-orthology",
            f"**Native tri-species screening and mammalian CTA orthology.** **a**, Genome-wide candidate "
            f"yields (CTA, CA only, RA only) across human ({hc['cta']}), dog ({dc['cta']}), and mouse "
            f"({mc['cta']}). **b**, Mammalian CTA conservation via tri-species symbol matching (left: "
            f"{orth_2plus}/{orth_total} ≥2-species groups) and phylogenetic Ensembl Compara 115 fate of "
            f"all {hc['cta']} human CTAs in mouse (right: {comp_h_cta_m_cta} CTA, {comp_h_ra_only} RA "
            f"only, {comp_h_other} Unsafe/Other/CA, {comp_h_none} primate-specific/unmapped).",
            "fig:species",
            width=r"0.95\textwidth",
        )
    )
    tex_lines.append(
        _tex_table(
            [
                "Species",
                "Reference",
                "Groups (Loci)",
                "Tumor Scope",
                "CTA (Sex)",
                "CA",
                "RA",
                "Other",
                "Unsafe",
            ],
            t5_species_rows,
            "p{2.3cm} p{2.0cm} p{1.8cm} X p{2.4cm} r r r r",
            "Unified genome-wide OncoRef screening yields across human, domestic dog, and laboratory mouse.",
            "tab:species",
        )
    )
    for p in res_2_6[1:]:
        tex_lines.append(_md_to_tex_inline(p) + "\n")

    tex_lines.append(r"\section{Discussion}")
    for idx_d, p in enumerate(discussion_paras):
        tex_lines.append(_md_to_tex_inline(p) + "\n")
        if idx_d == 0:
            tex_lines.append(
                _tex_table(
                    [
                        "Resource",
                        "Scope",
                        "Healthy Safety Gate",
                        "Dev & Sex Axis",
                        "Paralog / Peptide",
                        "Validation & API",
                    ],
                    t6_related_rows,
                    "p{2.3cm} p{2.1cm} p{2.8cm} p{2.4cm} p{2.4cm} X",
                    "Comparison of OncoRef with prior cancer--testis and tumor-antigen resources.",
                    "tab:related",
                )
            )

    tex_lines.append(r"\section{Methods}")
    for sub_title, sub_body in methods_subsections:
        tex_lines.append(f"\\textbf{{{_tex_esc(sub_title)}.}} {_md_to_tex_inline(sub_body)}\n")

    tex_lines.append(r"\section{Data and Code Availability}")
    tex_lines.append(_md_to_tex_inline(data_avail_para) + "\n")
    for em_title, em_body in end_matter:
        tex_lines.append(f"\\textbf{{{_tex_esc(em_title)}.}} {_md_to_tex_inline(em_body)}\n")

    tex_lines.extend(
        [
            r"\section*{References}",
            r"\footnotesize",
            r"\begin{enumerate}",
            r"\setlength{\itemsep}{1.5pt}",
        ]
    )
    for auth, rest in REFERENCES:
        tex_lines.append(f"\\item {_md_to_tex_inline(f'{auth} {rest}')}")
    tex_lines.extend([r"\end{enumerate}", r"\end{document}"])

    tex_text = "\n".join(tex_lines) + "\n"
    return md_text, tex_text
