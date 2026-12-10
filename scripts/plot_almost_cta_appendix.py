#!/usr/bin/env python3
# Licensed under the Apache License, Version 2.0.
"""Generate standalone figures for the OncoRef preprint threshold sensitivity & almost-CTA safety appendix.

Every measurement is computed directly from live OncoRef normal-tissue, single-cell,
immune, and Collin adult cornea reference tables. Each assay and native measurement
unit (TPM, HPA bulk/immune nTPM, HPA single-cell tissue-cluster nTPM) is plotted on
its own axis with cutoffs drawn only where they apply.
"""

from __future__ import annotations

import gzip
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from oncoref import antigens, hpa, reference_data  # noqa: E402

VITAL_COLOR = "#dc2626"
PROTECTED_COLOR = "#d97706"
CTA_COLOR = "#0f766e"
RA_COLOR = "#2563eb"
SLATE_COLOR = "#475569"
MUTED_COLOR = "#94a3b8"
NAVY = "#0f172a"
PURPLE = "#7c3aed"


def _apply_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.size": 9.2,
            "axes.titlesize": 10.6,
            "axes.titleweight": "bold",
            "axes.labelsize": 9.0,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )


def _save(fig: plt.Figure, fig_dir: Path, stem: str) -> None:
    fig_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(fig_dir / f"{stem}.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(fig_dir / f"{stem}.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def plot_threshold_sensitivity(
    fig_dir: Path,
    h_ts: pd.DataFrame | None = None,
    *,
    csv_out: Path | None = None,
) -> pd.DataFrame:
    """Fig. S1: Configurable 4-panel sensitivity analysis driven 100% by ``antigens.sweep()``.

    Panel A: Human symmetric fold-enrichment sweep (2x-50x H0, pure native-TPM + released 10x star).
    Panel B: Tri-species fold-enrichment robustness (Human, Mouse, Dog) from 2x to 50x H0.
    Panel C: Human tumor replication depth (``min_tumor_samples`` vs. ``min_tumor_patients``, 1-20).
    Panel D: Tissue-set, normal-ceiling, and alternate-route sensitivity via ``AntigenCriteria``.
    """
    _apply_style()
    mults = [2.0, 3.0, 4.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0, 50.0]

    # Panel A: Human direct native-TPM symmetric sweep + exact released 10x policy
    direct_base = antigens.AntigenCriteria(
        allow_developmental_umi_cpm=False,
        allow_protamine_diluted_germline_tf=False,
    )
    sw_direct = antigens.sweep("human", base=direct_base, enrichment_fold=mults)
    sw_rel_human = antigens.sweep("human", enrichment_fold=mults)
    sw_rel_mouse = antigens.sweep("mouse", enrichment_fold=mults)
    sw_rel_dog = antigens.sweep("dog", enrichment_fold=mults)

    # Exact decomposition at 10x directly from AntigenCriteria evaluations
    rel_10 = int(sw_rel_human.loc[sw_rel_human["enrichment_fold"].eq(10.0), "n_cta"].iloc[0])
    dir_10 = int(sw_direct.loc[sw_direct["enrichment_fold"].eq(10.0), "n_cta"].iloc[0])
    no_umi_10 = int(
        antigens.evaluate("human", allow_developmental_umi_cpm=False).catalog["is_cta"].sum()
    )
    no_tf_10 = int(
        antigens.evaluate("human", allow_protamine_diluted_germline_tf=False)
        .catalog["is_cta"]
        .sum()
    )
    n_dev_umi = rel_10 - no_umi_10
    n_protamine = rel_10 - no_tf_10

    # Panel C: Tumor sample vs. identified-patient replication sweeps
    rep_grid = [1, 2, 3, 5, 10, 20]
    sw_samples = antigens.sweep("human", min_tumor_samples=rep_grid)
    sw_patients = antigens.sweep("human", min_tumor_patients=rep_grid)

    # Panel D: Policy, ceiling, and tissue-set sensitivity scenarios
    scenario_map = {
        "Released policy (10× H₀)": {},
        "Protect fetal tooth": {"protected_tissues": {"fetal_tooth"}},
        "No fetal UMI-CPM route": {"allow_developmental_umi_cpm": False},
        "No germline-TF exception": {"allow_protamine_diluted_germline_tf": False},
        "Adrenal ≤ 5 TPM": {"tissue_max_tpm": {"adrenal gland": 5.0}},
        "Core germline / embryo / placenta": {
            "reproductive_tissues": {"testis", "ovary", "embryo", "placenta"}
        },
        "Disposable ≤ 10 TPM": {"disposable_max_tpm": 10.0},
        "Protect placenta": {"protected_tissues": {"placenta"}},
        "≥ 2 tumor samples": {"min_tumor_samples": 2},
        "≥ 2 tumor patients": {"min_tumor_patients": 2},
        "Normal bulk ≤ 1 TPM": {"normal_max_tpm": 1.0},
    }
    sw_scenarios = antigens.sweep("human", scenarios=scenario_map)

    if csv_out is None:
        csv_out = ROOT / "docs/antigen-whitepaper/criteria-sensitivity-sweep.csv"
    combined = pd.concat(
        [
            sw_direct.assign(panel="A_human_direct_fold"),
            sw_rel_human.assign(panel="B_human_fold"),
            sw_rel_mouse.assign(panel="B_mouse_fold"),
            sw_rel_dog.assign(panel="B_dog_fold"),
            sw_samples.assign(panel="C_human_min_tumor_samples"),
            sw_patients.assign(panel="C_human_min_tumor_patients"),
            sw_scenarios.assign(panel="D_human_policy_and_tissue_sets"),
        ],
        ignore_index=True,
    )
    csv_out.parent.mkdir(parents=True, exist_ok=True)
    combined.to_csv(csv_out, index=False)

    fig, axes = plt.subplots(2, 2, figsize=(13.8, 9.6))
    ax_a, ax_b, ax_c, ax_d = axes[0, 0], axes[0, 1], axes[1, 0], axes[1, 1]

    # --- Panel A: Human symmetric enrichment sweep (direct native-TPM + released 10x star) ---
    ax_a.set_xscale("log")
    cta_n = sw_direct["n_cta"].tolist()
    oth_n = sw_direct["n_other_expression"].tolist()
    ra_n = sw_direct["n_ra_only"].tolist()
    ca_n = sw_direct["n_ca_only"].tolist()
    for label, ys, col, mk, lw in (
        ("CTA (direct CA ∩ RA ≥ m·H₀)", cta_n, CTA_COLOR, "o", 2.4),
        ("Other:Expression (< cutoff)", oth_n, SLATE_COLOR, "s", 1.9),
        ("RA only", ra_n, RA_COLOR, "^", 1.9),
        ("CA only", ca_n, PROTECTED_COLOR, "D", 1.9),
    ):
        ax_a.plot(mults, ys, color=col, marker=mk, lw=lw, ms=5.0, label=label, zorder=4)
    idx10 = mults.index(10.0)
    ax_a.scatter(
        [10.0],
        [rel_10],
        color="#042f2e",
        marker="*",
        s=125,
        zorder=6,
        label=f"Released 10× ({rel_10} = {dir_10} + {n_protamine} TF + {n_dev_umi} UMI)",
    )
    ax_a.axvspan(8.5, 11.8, color="#ccfbf1", alpha=0.45, zorder=1)
    ax_a.axvline(10.0, color=CTA_COLOR, ls="--", lw=1.25, zorder=2)
    ax_a.annotate(
        f"{rel_10} released\n({dir_10} direct)",
        (10.0, rel_10),
        xytext=(14, 34),
        textcoords="offset points",
        fontsize=8.0,
        fontweight="bold",
        color=CTA_COLOR,
        arrowprops={"arrowstyle": "-", "lw": 0.7, "color": CTA_COLOR},
    )
    for m_pt, dy in ((5.0, 10), (20.0, 10)):
        idx = mults.index(m_pt)
        ax_a.annotate(
            f"{cta_n[idx]}",
            (m_pt, cta_n[idx]),
            xytext=(0, dy),
            textcoords="offset points",
            ha="center",
            fontsize=8.0,
            fontweight="bold",
            color=CTA_COLOR,
        )
    ax_a.set_xticks(mults, [f"{int(m)}×" for m in mults])
    ax_a.minorticks_off()
    ax_a.set_xlim(1.75, 58)
    ax_a.set_ylim(0, max(max(cta_n), max(oth_n)) * 1.18)
    ax_a.set_xlabel("Symmetric enrichment cutoff relative to H₀ = max(N, D, 1 TPM)")
    ax_a.set_ylabel("Human protein groups (PEGs)")
    ax_a.set_title("A. Human Symmetric Enrichment Cutoff Sweep", loc="left", pad=44)
    ax_a.grid(axis="y", color="#e2e8f0", lw=0.7, zorder=0)
    ax_a.legend(
        frameon=False,
        loc="lower left",
        bbox_to_anchor=(0.0, 1.01),
        fontsize=7.3,
        ncol=2,
        columnspacing=1.0,
    )

    # --- Panel B: Cross-species fold-enrichment robustness ---
    ax_b.set_xscale("log")
    for sp_lbl, sw_df, col, mk in (
        ("Human (GRCh38, 135 cohorts)", sw_rel_human, CTA_COLOR, "o"),
        ("Mouse (GRCm39, 32 cohorts)", sw_rel_mouse, RA_COLOR, "s"),
        ("Dog (CanFam3.1, 14 cohorts)", sw_rel_dog, PROTECTED_COLOR, "^"),
    ):
        ys = sw_df["n_cta"].tolist()
        ax_b.plot(mults, ys, color=col, marker=mk, lw=2.3, ms=5.0, label=sp_lbl, zorder=4)
        v10 = ys[idx10]
        ax_b.annotate(
            f"{v10}",
            (10.0, v10),
            xytext=(8, 7),
            textcoords="offset points",
            fontsize=8.2,
            fontweight="bold",
            color=col,
        )
    ax_b.axvspan(8.5, 11.8, color="#ccfbf1", alpha=0.40, zorder=1)
    ax_b.axvline(10.0, color=CTA_COLOR, ls="--", lw=1.25, zorder=2)
    ax_b.set_xticks(mults, [f"{int(m)}×" for m in mults])
    ax_b.minorticks_off()
    ax_b.set_xlim(1.75, 58)
    y_max_b = max(sw_rel_human["n_cta"].max(), sw_rel_mouse["n_cta"].max()) * 1.14
    ax_b.set_ylim(0, y_max_b)
    ax_b.set_xlabel("Symmetric enrichment cutoff relative to species H₀")
    ax_b.set_ylabel("Qualifying CTAs (PEGs)")
    ax_b.set_title("B. Tri-Species Fold-Enrichment Robustness", loc="left", pad=12)
    ax_b.grid(axis="y", color="#e2e8f0", lw=0.7, zorder=0)
    ax_b.legend(
        frameon=True,
        facecolor="white",
        edgecolor="#e2e8f0",
        loc="upper right",
        fontsize=7.8,
        ncol=1,
    )

    # --- Panel C: Human tumor sample vs. identified-patient replication depth ---
    xs_c = np.arange(len(rep_grid))
    s_vals = sw_samples["n_cta"].tolist()
    p_vals = sw_patients["n_cta"].tolist()
    ax_c.plot(
        xs_c,
        s_vals,
        color=CTA_COLOR,
        marker="o",
        lw=2.3,
        ms=5.5,
        label="min_tumor_samples (all QC-passing samples)",
        zorder=4,
    )
    ax_c.plot(
        xs_c,
        p_vals,
        color=PURPLE,
        marker="s",
        lw=2.2,
        ms=5.2,
        ls="--",
        label="min_tumor_patients (distinct identified patients)",
        zorder=4,
    )
    for i, (sv, pv) in enumerate(zip(s_vals, p_vals)):
        ax_c.annotate(
            f"{sv}",
            (xs_c[i], sv),
            xytext=(0, 8),
            textcoords="offset points",
            ha="center",
            fontsize=7.9,
            fontweight="bold",
            color=CTA_COLOR,
        )
        ax_c.annotate(
            f"{pv}",
            (xs_c[i], pv),
            xytext=(0, -14),
            textcoords="offset points",
            ha="center",
            fontsize=7.9,
            fontweight="bold",
            color=PURPLE,
        )
    ax_c.set_xticks(xs_c, [f"≥ {k}" for k in rep_grid])
    ax_c.set_ylim(0, max(s_vals) * 1.22)
    ax_c.set_xlabel("Minimum qualifying tumor replication threshold (at 10× H₀)")
    ax_c.set_ylabel("Human CTAs (PEGs)")
    ax_c.set_title("C. Tumor Sample vs. Patient Replication Depth", loc="left", pad=12)
    ax_c.grid(axis="y", color="#e2e8f0", lw=0.7, zorder=0)
    ax_c.legend(
        frameon=True,
        facecolor="white",
        edgecolor="#e2e8f0",
        loc="upper right",
        fontsize=7.7,
        ncol=1,
    )

    # --- Panel D: Policy, tissue-set & ceiling ablations ---
    sc_plot = sw_scenarios.iloc[::-1].reset_index(drop=True)
    y_pos = np.arange(len(sc_plot))
    bar_colors = [
        NAVY
        if s == "Released policy (10× H₀)"
        else (
            VITAL_COLOR
            if "Normal bulk" in s or "Protect" in s or "Adrenal" in s
            else (PURPLE if "tumor" in s else CTA_COLOR)
        )
        for s in sc_plot["scenario"]
    ]
    ax_d.barh(y_pos, sc_plot["n_cta"], color=bar_colors, height=0.66, alpha=0.90, zorder=3)
    ax_d.axvline(rel_10, color=NAVY, ls=":", lw=1.0, zorder=2)
    for idx_r, row_r in sc_plot.iterrows():
        n_v = int(row_r["n_cta"])
        delta = n_v - rel_10
        is_rel = row_r["scenario"] == "Released policy (10× H₀)"
        lbl_txt = f"{n_v}" if is_rel else (f"{n_v} (±0)" if delta == 0 else f"{n_v} ({delta:+d})")
        ax_d.text(
            n_v + 4,
            idx_r,
            lbl_txt,
            va="center",
            ha="left",
            fontsize=7.9,
            fontweight="bold" if is_rel else "normal",
            color=NAVY,
        )
    ax_d.set_yticks(y_pos, sc_plot["scenario"], fontsize=8.0)
    ax_d.set_xlim(0, rel_10 * 1.26)
    ax_d.set_xlabel("Human CTAs (PEGs)")
    ax_d.set_title(
        "D. Tissue-Set, Ceiling & Route Sensitivity (AntigenCriteria)", loc="left", pad=12
    )
    ax_d.grid(axis="x", color="#e2e8f0", lw=0.7, zorder=0)

    fig.suptitle(
        "OncoRef Parameterizable Criteria Sensitivity Analysis (Generated Directly via antigens.sweep)",
        fontsize=12.2,
        fontweight="bold",
        color=NAVY,
        y=0.992,
    )
    fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.962), h_pad=2.2, w_pad=2.4)
    _save(fig, fig_dir, "figS1-threshold-sensitivity")
    return combined


def _load_normal_tables() -> dict[str, pd.DataFrame]:
    return {
        "hpa_bulk": hpa.hpa_rna_consensus(),
        "hpa_sc": hpa.hpa_single_cell(),
        "hpa_sc_tis": pd.read_csv(
            reference_data.local_path("hpa_single_cell_tissue"), sep="\t", low_memory=False
        ),
        "gtex_bulk": pd.read_csv(
            reference_data.local_path("rna_tissue_gtex"), sep="\t", low_memory=False
        ),
        "hpa_imm": pd.read_csv(
            reference_data.local_path("hpa_immune_cell"), sep="\t", low_memory=False
        ),
        "monaco": pd.read_csv(
            reference_data.local_path("hpa_immune_monaco"), sep="\t", low_memory=False
        ),
        "dice": pd.read_csv(
            reference_data.local_path("hpa_immune_schmiedel"), sep="\t", low_memory=False
        ),
        "ihc": hpa.hpa_normal_tissue(),
        "rare_cell": pd.read_csv(ROOT / "oncoref/data/rare-cell-evidence.csv.gz"),
    }


def _lookup(df: pd.DataFrame, gene: str, key_col: str, key_val: str, val_col: str) -> float:
    sub = df[(df["Gene name"] == gene) & (df[key_col].str.lower() == key_val.lower())]
    if len(sub) == 0:
        return 0.0
    return float(sub[val_col].max())


def _lookup_cluster(df: pd.DataFrame, gene: str, tissue: str, cell_type: str) -> float:
    sub = df[
        (df["Gene name"] == gene)
        & (df["Tissue"].str.lower() == tissue.lower())
        & (df["Cell type"].str.lower() == cell_type.lower())
    ]
    if len(sub) == 0:
        return 0.0
    return float(sub["nTPM"].max())


def _native_assay_card(
    fig_dir: Path,
    stem: str,
    title: str,
    subtitle: str,
    panels: list[dict],
    *,
    callout: str,
) -> None:
    """Render a vertically faceted single-gene card with one independent x-axis per native assay unit.

    Each panel dict has keys: ``header``, ``unit``, ``items`` (list of ``(label, val, tier)``),
    ``log_x`` (bool), and optional ``draw_cutoffs`` (bool, default True).
    """
    _apply_style()
    ratios = [max(len(p["items"]), 2) + 0.7 for p in panels]
    total_h = 2.25 + sum(len(p["items"]) * 0.37 + 0.72 for p in panels)
    fig, axes = plt.subplots(
        len(panels),
        1,
        figsize=(9.0, total_h),
        gridspec_kw={"height_ratios": ratios, "hspace": 0.85},
    )
    if len(panels) == 1:
        axes = [axes]

    for ax, panel in zip(axes, panels):
        items = panel["items"]
        unit = panel["unit"]
        log_x = bool(panel.get("log_x", False))
        draw_cutoffs = bool(panel.get("draw_cutoffs", True))
        y = np.arange(len(items))[::-1]
        vals = [it[1] for it in items]
        colors = [VITAL_COLOR if it[2] == "Vital" else PROTECTED_COLOR for it in items]
        labels = [it[0] for it in items]

        bars = ax.barh(y, vals, height=0.62, color=colors, edgecolor="none", alpha=0.92, zorder=3)
        if log_x:
            ax.set_xscale("log")
            ax.set_xlim(1.0, max(max(vals), 12.0) * 2.8)
        else:
            ax.set_xlim(0.0, max(max(vals), 12.0) * 1.36)
        ax.set_ylim(-0.62, len(items) - 0.35)

        if draw_cutoffs:
            ax.axvline(
                4.0,
                color=VITAL_COLOR,
                ls="--",
                lw=1.2,
                alpha=0.88,
                zorder=2,
                label=f"Vital ≤4 {unit}",
            )
            ax.axvline(
                8.0,
                color=PROTECTED_COLOR,
                ls=":",
                lw=1.35,
                alpha=0.92,
                zorder=2,
                label=f"Protected ≤8 {unit}",
            )
            ax.legend(
                frameon=False,
                loc="lower left",
                bbox_to_anchor=(0.0, 1.005),
                ncol=2,
                fontsize=7.6,
                handlelength=1.8,
                columnspacing=1.2,
                borderaxespad=0.0,
            )

        for bar, (_, val, tier) in zip(bars, items):
            x_txt = val * 1.09 if log_x else val + max(max(vals), 12.0) * 0.018
            breached = (tier == "Vital" and val > 4.0) or (tier == "Protected" and val > 8.0)
            ax.text(
                x_txt,
                bar.get_y() + bar.get_height() / 2,
                f"{val:.1f} {unit}  [{tier}]",
                va="center",
                ha="left",
                fontsize=8.1,
                color=NAVY,
                fontweight="bold" if breached else "normal",
            )

        ax.set_yticks(y, labels)
        ax.tick_params(axis="y", labelsize=8.5)
        ax.tick_params(axis="x", labelsize=8.3)
        ax.set_title(
            panel["header"],
            loc="left",
            fontsize=9.3,
            fontweight="bold",
            color=NAVY,
            pad=19 if draw_cutoffs else 6,
        )
        ax.set_xlabel(f"Native assay scale ({unit})", fontsize=8.4, color=SLATE_COLOR, labelpad=2)
        ax.grid(axis="x", color="#e2e8f0", lw=0.7, zorder=0)

    fig.suptitle(title, x=0.02, y=0.99, ha="left", fontsize=11.3, fontweight="bold", color=NAVY)
    fig.text(0.02, 0.952, subtitle, ha="left", fontsize=8.5, color=SLATE_COLOR)

    fig.subplots_adjust(left=0.33, right=0.97, top=0.885, bottom=0.13)
    fig.text(
        0.02,
        0.015,
        callout,
        fontsize=8.1,
        color=NAVY,
        va="bottom",
        bbox={
            "boxstyle": "round,pad=0.45",
            "facecolor": "#fef2f2",
            "edgecolor": "#fecaca",
            "lw": 1.0,
        },
    )
    _save(fig, fig_dir, stem)


def plot_prss21(fig_dir: Path, tbl: dict[str, pd.DataFrame]) -> None:
    panels = [
        {
            "header": "A. Bulk & sorted immune RNA — GTEx / Monaco / DICE (native TPM)",
            "unit": "TPM",
            "log_x": False,
            "items": [
                (
                    "GTEx salivary gland (bulk)",
                    _lookup(tbl["gtex_bulk"], "PRSS21", "Tissue", "salivary gland", "TPM"),
                    "Protected",
                ),
                (
                    "Monaco basophils (sorted immune)",
                    _lookup(tbl["monaco"], "PRSS21", "Immune cell", "basophil", "TPM"),
                    "Protected",
                ),
                (
                    "Monaco hematopoietic progenitors (HSPC)",
                    _lookup(tbl["monaco"], "PRSS21", "Immune cell", "Progenitor cell", "TPM"),
                    "Vital",
                ),
                (
                    "DICE activated CD8 T cells",
                    _lookup(
                        tbl["dice"], "PRSS21", "Immune cell", "Naive CD8 T-cell activated", "TPM"
                    ),
                    "Protected",
                ),
            ],
        },
        {
            "header": "B. HPA bulk consensus & sorted immune RNA (native nTPM)",
            "unit": "nTPM",
            "log_x": False,
            "items": [
                (
                    "HPA sorted eosinophils",
                    _lookup(tbl["hpa_imm"], "PRSS21", "Immune cell", "eosinophil", "nTPM"),
                    "Protected",
                ),
                (
                    "HPA salivary gland (bulk consensus)",
                    _lookup(tbl["hpa_bulk"], "PRSS21", "Tissue", "salivary gland", "nTPM"),
                    "Protected",
                ),
                (
                    "HPA sorted basophils",
                    _lookup(tbl["hpa_imm"], "PRSS21", "Immune cell", "basophil", "nTPM"),
                    "Protected",
                ),
                (
                    "HPA bone marrow (bulk consensus)",
                    _lookup(tbl["hpa_bulk"], "PRSS21", "Tissue", "bone marrow", "nTPM"),
                    "Vital",
                ),
            ],
        },
        {
            "header": "C. HPA single-cell tissue clusters (native nTPM)",
            "unit": "nTPM",
            "log_x": False,
            "items": [
                (
                    "Pancreas macrophages (c-16)",
                    _lookup_cluster(tbl["hpa_sc_tis"], "PRSS21", "pancreas", "macrophages"),
                    "Protected",
                ),
                (
                    "Lung macrophages (c-4)",
                    _lookup_cluster(tbl["hpa_sc_tis"], "PRSS21", "lung", "macrophages"),
                    "Protected",
                ),
                (
                    "Salivary serous glandular cells (c-14)",
                    _lookup_cluster(
                        tbl["hpa_sc_tis"], "PRSS21", "salivary gland", "serous glandular cells"
                    ),
                    "Protected",
                ),
                (
                    "PBMC T cells (c-7)",
                    _lookup_cluster(tbl["hpa_sc_tis"], "PRSS21", "pbmc", "t-cells"),
                    "Protected",
                ),
            ],
        },
    ]
    _native_assay_card(
        fig_dir,
        "figS2-almost-cta-prss21",
        "PRSS21 (Testisin / ESP-1) — Native-Unit Myeloid, HSPC & Salivary Liability",
        "Originally cloned from human eosinophils (ESP-1); 30.3% of OV at ≥p95 (57.3% at ≥p90), failing five independent somatic pillars",
        panels,
        callout=(
            "Protein & descriptive scRNA corroboration: HPA Enhanced antibody IHC detects Medium staining in normal lung macrophages;\n"
            "HPA cell-type atlas also records megakaryocyte-erythroid progenitors (9.7 nCPM, not plotted on TPM/nTPM axes). Call: Unsafe."
        ),
    )


def plot_birc5(fig_dir: Path, tbl: dict[str, pd.DataFrame]) -> None:
    panels = [
        {
            "header": "A. Bulk & sorted immune RNA — GTEx / Monaco (native TPM)",
            "unit": "TPM",
            "log_x": False,
            "items": [
                (
                    "Monaco plasmablasts",
                    _lookup(tbl["monaco"], "BIRC5", "Immune cell", "Plasmablast", "TPM"),
                    "Protected",
                ),
                (
                    "GTEx esophagus (bulk)",
                    _lookup(tbl["gtex_bulk"], "BIRC5", "Tissue", "esophagus", "TPM"),
                    "Protected",
                ),
                (
                    "Monaco effector-memory CD8 T cells",
                    _lookup(
                        tbl["monaco"], "BIRC5", "Immune cell", "Effector memory CD8 T-cell", "TPM"
                    ),
                    "Protected",
                ),
                (
                    "GTEx small intestine (bulk)",
                    _lookup(tbl["gtex_bulk"], "BIRC5", "Tissue", "small intestine", "TPM"),
                    "Vital",
                ),
            ],
        },
        {
            "header": "B. HPA bulk consensus & sorted immune RNA (native nTPM)",
            "unit": "nTPM",
            "log_x": False,
            "items": [
                (
                    "HPA bone marrow (bulk consensus)",
                    _lookup(tbl["hpa_bulk"], "BIRC5", "Tissue", "bone marrow", "nTPM"),
                    "Vital",
                ),
                (
                    "HPA lymph node (bulk consensus)",
                    _lookup(tbl["hpa_bulk"], "BIRC5", "Tissue", "lymph node", "nTPM"),
                    "Protected",
                ),
                (
                    "HPA sorted T-reg cells",
                    _lookup(tbl["hpa_imm"], "BIRC5", "Immune cell", "T-reg", "nTPM"),
                    "Protected",
                ),
                (
                    "HPA esophagus (bulk consensus)",
                    _lookup(tbl["hpa_bulk"], "BIRC5", "Tissue", "esophagus", "nTPM"),
                    "Protected",
                ),
            ],
        },
        {
            "header": "C. HPA single-cell tissue clusters (native nTPM, log scale)",
            "unit": "nTPM",
            "log_x": True,
            "items": [
                (
                    "Tongue basal keratinocytes (c-7)",
                    _lookup_cluster(tbl["hpa_sc_tis"], "BIRC5", "tongue", "basal keratinocytes"),
                    "Protected",
                ),
                (
                    "Liver erythroid progenitors (c-19)",
                    _lookup_cluster(tbl["hpa_sc_tis"], "BIRC5", "liver", "erythroid cells"),
                    "Vital",
                ),
                (
                    "Colon undifferentiated crypts (c-8)",
                    _lookup_cluster(tbl["hpa_sc_tis"], "BIRC5", "colon", "undifferentiated cells"),
                    "Vital",
                ),
                (
                    "Liver T cells (c-13)",
                    _lookup_cluster(tbl["hpa_sc_tis"], "BIRC5", "liver", "t-cells"),
                    "Protected",
                ),
            ],
        },
    ]
    _native_assay_card(
        fig_dir,
        "figS3-almost-cta-birc5",
        "BIRC5 (Survivin) — Native-Unit Proliferation Across Dividing Adult Niches",
        "Archetypal mitotic cell-cycle false positive (51.0% of TNBC at ≥p90); each assay plotted strictly in its own native scale",
        panels,
        callout=(
            "Protein, ocular & descriptive scRNA corroboration: HPA Enhanced IHC stains 19 non-reproductive tissues (Medium in bone marrow,\n"
            "esophagus, lymph node; Low in colon, duodenum, bronchus); Collin cornea: 6.7% ≥2-UMI limbal progenitors; HPA cell-type atlas: 122–169 nCPM."
        ),
    )


def plot_ly6k(fig_dir: Path, tbl: dict[str, pd.DataFrame]) -> None:
    panels = [
        {
            "header": "A. GTEx healthy bulk organ RNA (native TPM)",
            "unit": "TPM",
            "log_x": False,
            "items": [
                (
                    "GTEx esophagus (bulk)",
                    _lookup(tbl["gtex_bulk"], "LY6K", "Tissue", "esophagus", "TPM"),
                    "Protected",
                ),
                (
                    "GTEx skin (bulk)",
                    _lookup(tbl["gtex_bulk"], "LY6K", "Tissue", "skin", "TPM"),
                    "Protected",
                ),
                (
                    "GTEx retina (bulk)",
                    _lookup(tbl["gtex_bulk"], "LY6K", "Tissue", "retina", "TPM"),
                    "Vital",
                ),
            ],
        },
        {
            "header": "B. HPA healthy bulk consensus RNA (native nTPM)",
            "unit": "nTPM",
            "log_x": False,
            "items": [
                (
                    "HPA esophagus (bulk consensus)",
                    _lookup(tbl["hpa_bulk"], "LY6K", "Tissue", "esophagus", "nTPM"),
                    "Protected",
                ),
                (
                    "HPA skin (bulk consensus)",
                    _lookup(tbl["hpa_bulk"], "LY6K", "Tissue", "skin", "nTPM"),
                    "Protected",
                ),
                (
                    "HPA skeletal muscle (bulk consensus)",
                    _lookup(tbl["hpa_bulk"], "LY6K", "Tissue", "skeletal muscle", "nTPM"),
                    "Vital",
                ),
            ],
        },
        {
            "header": "C. HPA single-cell tissue clusters (native nTPM)",
            "unit": "nTPM",
            "log_x": False,
            "items": [
                (
                    "Tongue suprabasal keratinocytes (c-5)",
                    _lookup_cluster(
                        tbl["hpa_sc_tis"], "LY6K", "tongue", "suprabasal keratinocytes"
                    ),
                    "Protected",
                ),
                (
                    "Tongue basal keratinocytes (c-1)",
                    _lookup_cluster(tbl["hpa_sc_tis"], "LY6K", "tongue", "basal keratinocytes"),
                    "Protected",
                ),
                (
                    "Esophagus squamous epithelium (c-5)",
                    _lookup_cluster(
                        tbl["hpa_sc_tis"], "LY6K", "esophagus", "squamous epithelial cells"
                    ),
                    "Protected",
                ),
                (
                    "Skin suprabasal keratinocytes (c-6)",
                    _lookup_cluster(tbl["hpa_sc_tis"], "LY6K", "skin", "suprabasal keratinocytes"),
                    "Protected",
                ),
            ],
        },
    ]
    _native_assay_card(
        fig_dir,
        "figS4-almost-cta-ly6k",
        "LY6K — Native-Unit Squamous Mucosal & Ocular-Surface Expression",
        "Expressed in 27.4% of TNBC at ≥p90, but breaches esophageal, oral, dermal, and conjunctival/corneal safety gates",
        panels,
        callout=(
            "Single-cell ocular & descriptive scRNA corroboration: CELLxGENE peak population reaches 184/1,246 conjunctival epithelial cells (14.8% ≥2-UMI;\n"
            "27.2% detected) in the highest-signal donor. Multi-molecule eye replication spans 9 donors across 2 studies and 4 eye cell types (Collin cornea 2.1%–5.9%; HPA esophageal apical 278.0 nCPM)."
        ),
    )


def plot_xage2_vs_family(fig_dir: Path, tbl: dict[str, pd.DataFrame], h_ts: pd.DataFrame) -> None:
    """Fig. S5: XAGE-family healthy lung comparison split strictly by native assay unit."""
    _apply_style()
    genes = ["XAGE1A", "XAGE1B", "XAGE2", "XAGE3", "XAGE5"]

    at2_vals = [
        _lookup_cluster(tbl["hpa_sc_tis"], g, "lung", "alveolar cells type 2") for g in genes
    ]
    bulk_hpa = [_lookup(tbl["hpa_bulk"], g, "Tissue", "lung", "nTPM") for g in genes]
    bulk_gtex = [_lookup(tbl["gtex_bulk"], g, "Tissue", "lung", "TPM") for g in genes]

    fig, axes = plt.subplots(1, 3, figsize=(9.6, 4.7), gridspec_kw={"wspace": 0.34})
    panels = [
        (axes[0], "A. HPA lung AT2 clusters", "nTPM", at2_vals, VITAL_COLOR, 60.0),
        (axes[1], "B. HPA healthy bulk lung", "nTPM", bulk_hpa, PROTECTED_COLOR, 7.2),
        (axes[2], "C. GTEx healthy bulk lung", "TPM", bulk_gtex, RA_COLOR, 5.2),
    ]
    short_labels = [
        "XAGE1A\n(CTA)",
        "XAGE1B\n(CTA)",
        "XAGE2\n(Unsafe)",
        "XAGE3\n(CTA)",
        "XAGE5\n(CTA)",
    ]
    x = np.arange(len(genes))

    for ax, ptitle, unit, vals, col, ymax in panels:
        bar_cols = [col if g == "XAGE2" else "#cbd5e1" for g in genes]
        bars = ax.bar(x, vals, width=0.58, color=bar_cols, edgecolor="none", zorder=3)
        ax.axhline(4.0, color=VITAL_COLOR, ls="--", lw=1.15, alpha=0.85, zorder=2)
        if ax is axes[0]:
            ax.text(
                -0.38,
                4.0 + ymax * 0.025,
                f"Vital ≤4 {unit}",
                color=VITAL_COLOR,
                fontsize=7.6,
                fontweight="bold",
                ha="left",
            )
        else:
            ax.text(
                4.42,
                4.0 + ymax * 0.025,
                f"Vital ≤4 {unit}",
                color=VITAL_COLOR,
                fontsize=7.6,
                fontweight="bold",
                ha="right",
            )
        for bar, v in zip(bars, vals):
            if v >= 0.2:
                ax.text(
                    bar.get_x() + bar.get_width() / 2,
                    v + ymax * 0.02,
                    f"{v:.1f}",
                    ha="center",
                    va="bottom",
                    fontsize=8.0,
                    fontweight="bold" if v >= 4.0 else "normal",
                    color=NAVY,
                )
        ax.set_xticks(x, short_labels)
        ax.tick_params(axis="x", labelsize=7.5)
        ax.get_xticklabels()[2].set_color(VITAL_COLOR)
        ax.get_xticklabels()[2].set_fontweight("bold")
        ax.set_ylim(0, ymax)
        ax.set_ylabel(f"Native {unit}", fontsize=8.6)
        ax.set_title(ptitle, loc="left", fontsize=9.2, fontweight="bold", color=NAVY, pad=8)
        ax.grid(axis="y", color="#e2e8f0", lw=0.7, zorder=0)

    fig.suptitle(
        "XAGE2 vs. XAGE1A/1B/3/5 in Healthy Adult Human Lung (Separated by Native Assay Unit)",
        x=0.02,
        y=0.98,
        ha="left",
        fontsize=11.0,
        fontweight="bold",
        color=NAVY,
    )
    rc_idx = tbl["rare_cell"].set_index("protein_group_label")
    x2_rc = rc_idx.loc["XAGE2"]
    n_st = int(x2_rc["finding_studies_multi_molecule"])
    n_dn = int(x2_rc["finding_donors_multi_molecule"])
    n_ct = int(x2_rc["finding_cell_types_multi_molecule"])
    n_mul = int(x2_rc["finding_top_n_multi"])
    n_cel = int(x2_rc["finding_top_n_cells"])
    pct_mm = float(x2_rc["finding_top_multi_molecule_pct"])
    pct_det = float(x2_rc["finding_top_detection_pct"])
    fig.subplots_adjust(left=0.07, right=0.98, top=0.84, bottom=0.26)
    fig.text(
        0.02,
        0.02,
        f"CELLxGENE peak population (whole-cell + nucleus UMI): {n_mul:,}/{n_cel:,} pulmonary AT1 cells ({pct_mm:.1f}% ≥2-UMI; {pct_det:.1f}% detected) in the highest-signal donor.\n"
        f"Replication breadth: multi-molecule lung expression spans {n_dn} donors across {n_st} studies and {n_ct} lung cell types (zero readthrough partner; XAGE1A/1B/3/5 silent).",
        fontsize=8.0,
        color=NAVY,
        va="bottom",
        bbox={
            "boxstyle": "round,pad=0.45",
            "facecolor": "#fef2f2",
            "edgecolor": "#fecaca",
            "lw": 1.0,
        },
    )
    _save(fig, fig_dir, "figS5-almost-cta-xage2-vs-xage1")


def plot_ropn1_vs_ropn1b(fig_dir: Path, tbl: dict[str, pd.DataFrame]) -> None:
    """Fig. S6: Paired native-unit comparison of 96%-identical paralogs ROPN1 and ROPN1B."""
    _apply_style()
    sc_rows = [
        (
            "Heart cardiomyocytes [Vital]",
            _lookup_cluster(tbl["hpa_sc_tis"], "ROPN1", "heart muscle", "cardiomyocytes"),
            _lookup_cluster(tbl["hpa_sc_tis"], "ROPN1B", "heart muscle", "cardiomyocytes"),
        ),
        (
            "Salivary serous cells [Protected]",
            _lookup_cluster(tbl["hpa_sc_tis"], "ROPN1", "salivary gland", "serous glandular cells"),
            _lookup_cluster(
                tbl["hpa_sc_tis"], "ROPN1B", "salivary gland", "serous glandular cells"
            ),
        ),
        (
            "Skin melanocytes [Disposable]",
            _lookup_cluster(tbl["hpa_sc_tis"], "ROPN1", "skin", "melanocytes"),
            _lookup_cluster(tbl["hpa_sc_tis"], "ROPN1B", "skin", "melanocytes"),
        ),
    ]
    bulk_rows = [
        (
            "Salivary gland [Protected]",
            _lookup(tbl["hpa_bulk"], "ROPN1", "Tissue", "salivary gland", "nTPM"),
            _lookup(tbl["hpa_bulk"], "ROPN1B", "Tissue", "salivary gland", "nTPM"),
        ),
        (
            "Heart muscle [Vital]",
            _lookup(tbl["hpa_bulk"], "ROPN1", "Tissue", "heart muscle", "nTPM"),
            _lookup(tbl["hpa_bulk"], "ROPN1B", "Tissue", "heart muscle", "nTPM"),
        ),
    ]

    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(9.0, 5.9), gridspec_kw={"height_ratios": [3.3, 2.3], "hspace": 0.56}
    )
    for ax, rows, ptitle, xmax in (
        (ax1, sc_rows, "A. HPA single-cell tissue clusters (native nTPM, log scale)", 520.0),
        (ax2, bulk_rows, "B. HPA healthy bulk consensus RNA (native nTPM, log scale)", 45.0),
    ):
        y = np.arange(len(rows))[::-1]
        h = 0.34
        r1 = [c[1] for c in rows]
        r1b = [c[2] for c in rows]
        ax.set_xscale("log")
        b1 = ax.barh(
            y + h / 2, [max(v, 0.15) for v in r1], height=h, color=PURPLE, label="ROPN1 (Unsafe)"
        )
        b2 = ax.barh(
            y - h / 2,
            [max(v, 0.15) for v in r1b],
            height=h,
            color=VITAL_COLOR,
            label="ROPN1B (96% identical paralog; Unsafe)",
        )
        ax.set_ylim(-0.62, len(rows) - 0.12)
        ax.axvline(4.0, color=VITAL_COLOR, ls="--", lw=1.15, alpha=0.85)
        ax.axvline(8.0, color=PROTECTED_COLOR, ls=":", lw=1.2, alpha=0.9)
        ax.text(
            3.75,
            len(rows) - 0.30,
            "Vital ≤4 nTPM",
            color=VITAL_COLOR,
            fontsize=7.6,
            fontweight="bold",
            ha="right",
        )
        ax.text(
            8.5,
            len(rows) - 0.30,
            "Protected ≤8 nTPM",
            color=PROTECTED_COLOR,
            fontsize=7.6,
            fontweight="bold",
            ha="left",
        )
        for bar, v in zip(b1, r1):
            ax.text(
                max(v, 0.15) * 1.12,
                bar.get_y() + bar.get_height() / 2,
                f"{v:.1f} nTPM",
                va="center",
                fontsize=8.0,
                color=PURPLE,
                fontweight="bold",
            )
        for bar, v in zip(b2, r1b):
            ax.text(
                max(v, 0.15) * 1.12,
                bar.get_y() + bar.get_height() / 2,
                f"{v:.1f} nTPM",
                va="center",
                fontsize=8.0,
                color=VITAL_COLOR,
                fontweight="bold",
            )
        ax.set_yticks(y, [c[0] for c in rows])
        ax.set_xlim(0.12, xmax)
        ax.set_title(ptitle, loc="left", fontsize=9.2, fontweight="bold", color=NAVY, pad=6)
        ax.set_xlabel("Native HPA nTPM (log scale)", fontsize=8.4, color=SLATE_COLOR, labelpad=2)
        ax.grid(axis="x", color="#e2e8f0", lw=0.7)

    ax1.set_title(
        "A. HPA single-cell tissue clusters (native nTPM, log scale)",
        loc="left",
        fontsize=9.2,
        fontweight="bold",
        color=NAVY,
        pad=21,
    )
    ax1.legend(
        frameon=False,
        loc="lower left",
        bbox_to_anchor=(0.0, 1.01),
        ncol=2,
        fontsize=8.1,
        borderaxespad=0.0,
    )
    fig.suptitle(
        "ROPN1 & ROPN1B — 96%-Identical Paralog Pair (Native Assay Panels)",
        x=0.02,
        y=0.985,
        ha="left",
        fontsize=11.1,
        fontweight="bold",
        color=NAVY,
    )
    fig.subplots_adjust(left=0.31, right=0.97, top=0.865, bottom=0.17)
    fig.text(
        0.02,
        0.015,
        "Sequence & scRNA nuance: ROPN1 and ROPN1B share 96% amino-acid identity (~9 divergent residues across 212 aa). Even where ROPN1 bulk RNA\n"
        "is modest, ROPN1B breaches heart cardiomyocytes (36.8 nTPM), cortical L2/3 projection neurons, salivary gland (13.7 nTPM), and corneal melanocytes (17.7% ≥2-UMI).",
        fontsize=8.1,
        color=NAVY,
        va="bottom",
        bbox={
            "boxstyle": "round,pad=0.45",
            "facecolor": "#f5f3ff",
            "edgecolor": "#ddd6fe",
            "lw": 1.0,
        },
    )
    _save(fig, fig_dir, "figS6-almost-cta-ropn1-vs-ropn1b")


def plot_hormad1_vs_ctss(fig_dir: Path, tbl: dict[str, pd.DataFrame], h_ts: pd.DataFrame) -> None:
    """Fig. S7: HORMAD1 vs upstream CTSS across adult human corneal cell types (unresolved origin)."""
    _apply_style()
    p_cnt = reference_data.local_path("cornea_collin_adult_counts")
    p_meta = reference_data.local_path("cornea_collin_adultcornea_cells")
    meta = pd.read_csv(
        p_meta, sep="\t" if str(p_meta).endswith((".tsv", ".txt", ".tsv.gz", ".txt.gz")) else ","
    ).set_index("cellName")["cluster"]

    cor: dict[str, pd.Series] = {}
    with gzip.open(p_cnt, "rt", encoding="utf-8") as fh:
        cells = [c.strip('"') for c in fh.readline().rstrip().split(",")[1:]]
        for line in fh:
            g = line.split(",", 1)[0].strip('"')
            if g in {"HORMAD1", "CTSS"}:
                cor[g] = pd.Series([float(x) for x in line.rstrip().split(",")[1:]], index=cells)
                if len(cor) == 2:
                    break

    df = pd.DataFrame({"HORMAD1": cor["HORMAD1"], "CTSS": cor["CTSS"], "cluster": meta}).dropna()
    rows = []
    for cl, grp in df.groupby("cluster"):
        n = len(grp)
        if n < 200:
            continue
        h_only_pct = float(((grp["HORMAD1"] > 0) & (grp["CTSS"] == 0)).mean() * 100.0)
        h_both_pct = float(((grp["HORMAD1"] > 0) & (grp["CTSS"] > 0)).mean() * 100.0)
        h_tot = h_only_pct + h_both_pct
        c_in_h = float(100.0 * h_both_pct / h_tot) if h_tot > 0 else 0.0
        c_pos_pct = float((grp["CTSS"] > 0).mean() * 100.0)
        rows.append((cl, n, h_only_pct, h_both_pct, h_tot, c_in_h, c_pos_pct))
    res = pd.DataFrame(
        rows, columns=["cluster", "n", "h_only", "h_both", "h_tot", "c_in_h", "c_pos"]
    )
    top_pick = [
        "corneal basal epithelium",
        "limbal neural crest progenitors",
        "corneal superficial epithelium",
        "limbal suprabasal epithelial cells",
        "corneal suprabasal epithelial cells",
        "limbal progenitor cells",
        "conjunctival basal epithelium",
        "limbal superficial epithelium",
        "conjunctival superficial epithelium",
    ]
    res = res[res["cluster"].isin(top_pick)].copy()
    res["order"] = res["cluster"].map({k: i for i, k in enumerate(top_pick)})
    res = res.sort_values("order")

    fig, ax = plt.subplots(figsize=(9.6, 5.9))
    y = np.arange(len(res))[::-1]

    ax.barh(
        y,
        res["h_only"],
        height=0.60,
        color=CTA_COLOR,
        label="HORMAD1+ cells without detected CTSS UMI",
        zorder=3,
    )
    ax.barh(
        y,
        res["h_both"],
        left=res["h_only"],
        height=0.60,
        color="#94a3b8",
        label="HORMAD1+ cells with CTSS > 0 (co-detected)",
        zorder=3,
    )

    for yi, r in zip(y, res.itertuples(index=False)):
        ax.text(
            r.h_tot + 0.22,
            yi,
            f"{r.h_tot:.1f}% HORMAD1+  |  CTSS+ in HORMAD1+: {r.c_in_h:.0f}% vs. {r.c_pos:.1f}% all",
            va="center",
            ha="left",
            fontsize=8.1,
            color=NAVY if r.h_tot >= 8.0 else SLATE_COLOR,
            fontweight="bold" if r.h_tot >= 8.0 else "normal",
        )

    ax.set_yticks(y, [f"{r.cluster} (n={r.n:,})" for r in res.itertuples(index=False)])
    ax.tick_params(axis="y", labelsize=8.5)
    ax.set_xlim(0, 21.5)
    ax.set_xlabel(
        "Percentage of single adult human corneal cells with HORMAD1 > 0 UMI (Collin et al.)"
    )
    ax.set_title(
        "HORMAD1 vs. Upstream CTSS Across Adult Human Corneal Cell Types",
        loc="left",
        pad=42,
    )
    ax.text(
        0.0,
        1.095,
        "Distinct peak clusters across cell types, yet within-cluster CTSS co-detection exceeds background — transcript origin unresolved",
        transform=ax.transAxes,
        fontsize=8.4,
        color=SLATE_COLOR,
    )
    ax.grid(axis="x", color="#e2e8f0", lw=0.7, zorder=0)
    ax.legend(
        frameon=False,
        loc="lower left",
        bbox_to_anchor=(0.0, 1.005),
        fontsize=8.3,
        ncol=2,
    )

    rc_idx = tbl["rare_cell"].set_index("protein_group_label")
    h1_rc = rc_idx.loc["HORMAD1"]
    eye_mm = float(h1_rc["finding_top_multi_molecule_pct"])
    eye_mul = int(h1_rc["finding_top_n_multi"])
    eye_cel = int(h1_rc["finding_top_n_cells"])
    eye_st = int(h1_rc["finding_studies_multi_molecule"])
    eye_dn = int(h1_rc["finding_donors_multi_molecule"])
    eye_ct = int(h1_rc["finding_cell_types_multi_molecule"])
    t_h1 = _lookup_cluster(tbl["hpa_sc_tis"], "HORMAD1", "tongue", "basal keratinocytes")
    fig.tight_layout(rect=(0.0, 0.20, 1.0, 1.0))
    fig.text(
        0.02,
        0.015,
        f"Across corneal cell types, HORMAD1 peaks in corneal basal/limbal progenitors (9.2%–9.5%) while CTSS peaks in superficial conjunctiva/limbus (84%–85%),\n"
        f"yet within-cluster CTSS co-detection exceeds background (24% vs. 20.0%; 16% vs. 8.7%) and transcript origin remains unresolved. In CELLxGENE, peak ocular\n"
        f"signal reaches {eye_mul:,}/{eye_cel:,} eye basal cells ({eye_mm:.1f}% ≥2-UMI) in the top donor; multi-molecule eye replication spans {eye_dn} donors across {eye_st} studies and {eye_ct} cell types (+ tongue basal {t_h1:.1f} nTPM).",
        fontsize=7.7,
        color=NAVY,
        va="bottom",
        bbox={
            "boxstyle": "round,pad=0.45",
            "facecolor": "#f0fdfa",
            "edgecolor": "#99f6e4",
            "lw": 1.0,
        },
    )
    _save(fig, fig_dir, "figS7-almost-cta-hormad1-vs-ctss")


def render_appendix_figures(fig_dir: Path, h_ts: pd.DataFrame | None = None) -> None:
    if h_ts is None:
        h_ts = antigens.table("all", species="human")
    plot_threshold_sensitivity(fig_dir, h_ts)
    tbl = _load_normal_tables()
    plot_prss21(fig_dir, tbl)
    plot_birc5(fig_dir, tbl)
    plot_ly6k(fig_dir, tbl)
    plot_xage2_vs_family(fig_dir, tbl, h_ts)
    plot_ropn1_vs_ropn1b(fig_dir, tbl)
    plot_hormad1_vs_ctss(fig_dir, tbl, h_ts)


def main() -> None:
    out_dir = ROOT / "docs/preprint/figures"
    render_appendix_figures(out_dir)
    print(f"Rendered 7 standalone native-unit appendix figures to {out_dir}")


if __name__ == "__main__":
    main()
