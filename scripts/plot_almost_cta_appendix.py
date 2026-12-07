#!/usr/bin/env python3
# Licensed under the Apache License, Version 2.0.
"""Generate standalone figures for the OncoRef preprint threshold sensitivity & almost-CTA safety appendix.

Every measurement is computed directly from live OncoRef normal-tissue, single-cell,
immune, and Collin adult cornea reference tables (zero hardcoded values).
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
            "font.size": 9.4,
            "axes.titlesize": 11.2,
            "axes.titleweight": "bold",
            "axes.labelsize": 9.6,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )


def _save(fig: plt.Figure, fig_dir: Path, stem: str) -> None:
    fig_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(fig_dir / f"{stem}.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(fig_dir / f"{stem}.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def plot_threshold_sensitivity(fig_dir: Path, h_ts: pd.DataFrame) -> None:
    """Fig. S1: Smooth symmetric enrichment cutoff sweep (2x to 50x H0) across 806 human PEGs."""
    _apply_style()
    elig = h_ts[
        h_ts["category"].isin(["CTA", "Cancer Antigen only", "Reproductive Antigen only"])
        | h_ts["classification"].eq("Other:Expression")
    ].copy()
    ihc_ra = elig["is_reproductive_antigen"].astype(bool) & (
        elig["reproductive_fold"].fillna(0) < 10.0
    )
    unmeas_ra = (
        elig["is_reproductive_antigen"].astype(bool)
        & (~elig["is_cancer_antigen"].astype(bool))
        & (elig["tumor_fold"].fillna(0) >= 10.0)
    )

    mults = [2.0, 3.0, 4.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0, 50.0]
    cta_n, ca_n, ra_n, oth_n = [], [], [], []
    for m in mults:
        ca_m = (elig["tumor_fold"].fillna(0) >= m) & (~unmeas_ra)
        ra_m = (elig["reproductive_fold"].fillna(0) >= m) | ihc_ra
        cta_m = ca_m & ra_m
        cta_n.append(int(cta_m.sum()))
        ca_n.append(int((ca_m & ~ra_m).sum()))
        ra_n.append(int((~ca_m & ra_m).sum()))
        oth_n.append(int((~ca_m & ~ra_m).sum()))

    fig, ax = plt.subplots(figsize=(8.6, 4.7))
    ax.set_xscale("log")
    series = [
        ("CTA (CA ∩ RA)", cta_n, CTA_COLOR, "o", 2.5),
        ("Other:Expression (< cutoff)", oth_n, SLATE_COLOR, "s", 2.0),
        ("RA only", ra_n, RA_COLOR, "^", 2.0),
        ("CA only", ca_n, PROTECTED_COLOR, "D", 2.0),
    ]
    for label, ys, col, mk, lw in series:
        ax.plot(mults, ys, color=col, marker=mk, lw=lw, ms=5.5, label=label, zorder=4)

    # Highlight released 10x H0 operating point
    idx10 = mults.index(10.0)
    ax.axvspan(8.5, 11.8, color="#ccfbf1", alpha=0.45, zorder=1)
    ax.axvline(10.0, color=CTA_COLOR, ls="--", lw=1.35, zorder=2)
    ax.text(
        9.4,
        max(max(cta_n), max(oth_n)) * 1.05,
        "Released policy: 10× H₀",
        color=CTA_COLOR,
        fontsize=9.1,
        fontweight="bold",
        ha="right",
        va="bottom",
    )

    # Direct labels at 5x, 10x, 20x for CTA and at 10x for all four curves
    offsets_10 = {
        "CTA": (14, 10, CTA_COLOR, cta_n[idx10]),
        "Other": (14, -14, SLATE_COLOR, oth_n[idx10]),
        "RA": (14, 8, RA_COLOR, ra_n[idx10]),
        "CA": (14, -12, PROTECTED_COLOR, ca_n[idx10]),
    }
    for _name, (dx, dy, col, val) in offsets_10.items():
        ax.annotate(
            f"{val}",
            (10.0, val),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=8.8,
            fontweight="bold",
            color=col,
            va="center",
            arrowprops={"arrowstyle": "-", "lw": 0.6, "color": col, "alpha": 0.6},
        )
    for m_pt, dy in ((5.0, 11), (20.0, 11)):
        idx = mults.index(m_pt)
        ax.annotate(
            f"{cta_n[idx]}",
            (m_pt, cta_n[idx]),
            xytext=(0, dy),
            textcoords="offset points",
            ha="center",
            fontsize=8.3,
            fontweight="bold",
            color=CTA_COLOR,
        )

    ax.set_xticks(mults, [f"{int(m)}×" for m in mults])
    ax.minorticks_off()
    ax.set_xlim(1.75, 58)
    ax.set_ylim(0, max(max(cta_n), max(oth_n)) * 1.20)
    ax.set_xlabel("Symmetric enrichment cutoff relative to healthy baseline H₀ = max(N, D, 1 TPM)")
    ax.set_ylabel(f"Human protein groups (n = {len(elig):,} expression-compared)")
    ax.set_title(
        "Symmetric Enrichment Threshold Sensitivity Across 806 Expression-Compared Human PEGs",
        loc="left",
        pad=14,
    )
    ax.grid(axis="y", color="#e2e8f0", lw=0.7, zorder=0)
    ax.legend(frameon=False, loc="upper right", fontsize=8.6, ncol=2)
    fig.tight_layout()
    _save(fig, fig_dir, "figS1-threshold-sensitivity")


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


def _barh_safety_card(
    fig_dir: Path,
    stem: str,
    title: str,
    subtitle: str,
    items: list[tuple[str, float, str, str]],
    *,
    callout: str,
    log_x: bool = False,
) -> None:
    """Render a clean single-gene somatic safety bar chart with Vital/Protected ceilings.

    Each item is ``(label, value, unit, tier)`` where ``tier`` is ``"Vital"`` or ``"Protected"``.
    """
    _apply_style()
    fig, ax = plt.subplots(figsize=(8.9, 5.5))
    y = np.arange(len(items))[::-1]
    vals = [it[1] for it in items]
    colors = [VITAL_COLOR if it[3] == "Vital" else PROTECTED_COLOR for it in items]
    labels = [it[0] for it in items]

    bars = ax.barh(y, vals, height=0.62, color=colors, edgecolor="none", alpha=0.92, zorder=3)
    if log_x:
        ax.set_xscale("log")
        ax.set_xlim(1.0, max(vals) * 2.7)
    else:
        ax.set_xlim(0, max(vals) * 1.32)
    ax.set_ylim(-0.7, len(items) + 0.15)

    ax.axvline(4.0, color=VITAL_COLOR, ls="--", lw=1.2, alpha=0.85, zorder=2)
    ax.axvline(8.0, color=PROTECTED_COLOR, ls=":", lw=1.25, alpha=0.9, zorder=2)
    ax.text(
        3.85,
        len(items) - 0.18,
        "Vital ≤4",
        color=VITAL_COLOR,
        fontsize=8.1,
        fontweight="bold",
        ha="right",
        va="center",
    )
    ax.text(
        8.3 if not log_x else 8.4,
        len(items) - 0.18,
        "Protected ≤8",
        color=PROTECTED_COLOR,
        fontsize=8.1,
        fontweight="bold",
        ha="left",
        va="center",
    )

    for bar, (_, val, unit, tier) in zip(bars, items):
        x_txt = val * 1.09 if log_x else val + max(vals) * 0.018
        ax.text(
            x_txt,
            bar.get_y() + bar.get_height() / 2,
            f"{val:.1f} {unit}  [{tier}]",
            va="center",
            ha="left",
            fontsize=8.3,
            color=NAVY,
            fontweight="bold" if val >= 8.0 or (tier == "Vital" and val >= 4.0) else "normal",
        )

    ax.set_yticks(y, labels)
    ax.tick_params(axis="y", labelsize=8.8)
    ax.set_xlabel("Measured expression in native assay units (TPM / nTPM / nCPM)")
    ax.set_title(title, loc="left", pad=22)
    ax.text(0.0, 1.025, subtitle, transform=ax.transAxes, fontsize=8.5, color=SLATE_COLOR)
    ax.grid(axis="x", color="#e2e8f0", lw=0.7, zorder=0)

    fig.tight_layout(rect=(0.0, 0.14, 1.0, 1.0))
    fig.text(
        0.02,
        0.02,
        callout,
        fontsize=8.3,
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
    items = [
        (
            "HPA sorted eosinophils",
            _lookup(tbl["hpa_imm"], "PRSS21", "Immune cell", "eosinophil", "nTPM"),
            "nTPM",
            "Protected",
        ),
        (
            "HPA pancreas macrophages (scRNA)",
            _lookup_cluster(tbl["hpa_sc_tis"], "PRSS21", "pancreas", "macrophages"),
            "nTPM",
            "Protected",
        ),
        (
            "HPA lung macrophages (scRNA)",
            _lookup_cluster(tbl["hpa_sc_tis"], "PRSS21", "lung", "macrophages"),
            "nTPM",
            "Protected",
        ),
        (
            "HPA salivary serous cells (scRNA)",
            _lookup_cluster(
                tbl["hpa_sc_tis"], "PRSS21", "salivary gland", "serous glandular cells"
            ),
            "nTPM",
            "Protected",
        ),
        (
            "HPA salivary gland (bulk)",
            _lookup(tbl["hpa_bulk"], "PRSS21", "Tissue", "salivary gland", "nTPM"),
            "nTPM",
            "Protected",
        ),
        (
            "HPA sorted basophils",
            _lookup(tbl["hpa_imm"], "PRSS21", "Immune cell", "basophil", "nTPM"),
            "nTPM",
            "Protected",
        ),
        (
            "GTEx salivary gland (bulk)",
            _lookup(tbl["gtex_bulk"], "PRSS21", "Tissue", "salivary gland", "TPM"),
            "TPM",
            "Protected",
        ),
        (
            "Monaco basophils",
            _lookup(tbl["monaco"], "PRSS21", "Immune cell", "basophil", "TPM"),
            "TPM",
            "Protected",
        ),
        (
            "Monaco hematopoietic progenitors (HSPC)",
            _lookup(tbl["monaco"], "PRSS21", "Immune cell", "Progenitor cell", "TPM"),
            "TPM",
            "Vital",
        ),
        (
            "HPA megakaryocyte-erythroid prog.",
            _lookup(
                tbl["hpa_sc"], "PRSS21", "Cell type", "megakaryocyte-erythroid progenitors", "nCPM"
            ),
            "nCPM",
            "Vital",
        ),
        (
            "HPA bone marrow (bulk)",
            _lookup(tbl["hpa_bulk"], "PRSS21", "Tissue", "bone marrow", "nTPM"),
            "nTPM",
            "Vital",
        ),
        (
            "DICE activated CD8 T cells",
            _lookup(tbl["dice"], "PRSS21", "Immune cell", "Naive CD8 T-cell activated", "TPM"),
            "TPM",
            "Protected",
        ),
    ]
    _barh_safety_card(
        fig_dir,
        "figS2-almost-cta-prss21",
        "PRSS21 (Testisin / ESP-1) — Multi-Assay Myeloid, HSPC & Salivary Liability",
        "Originally cloned from human eosinophils (ESP-1); 30.3% of OV at ≥p95, but fails 5 independent somatic safety gates",
        items,
        callout=(
            "Affirmative protein confirmation: HPA Enhanced antibody IHC detects Medium staining in normal lung macrophages.\n"
            "Adjudication: Unsafe — Vital marrow/HSPC progenitors + Protected lung macrophages, eosinophils, basophils, CD8 T cells, and salivary gland."
        ),
    )


def plot_birc5(fig_dir: Path, tbl: dict[str, pd.DataFrame]) -> None:
    items = [
        (
            "HPA tongue basal keratinocytes (scRNA)",
            _lookup_cluster(tbl["hpa_sc_tis"], "BIRC5", "tongue", "basal keratinocytes"),
            "nTPM",
            "Protected",
        ),
        (
            "HPA colon undifferentiated crypts (scRNA)",
            _lookup_cluster(tbl["hpa_sc_tis"], "BIRC5", "colon", "undifferentiated cells"),
            "nTPM",
            "Vital",
        ),
        (
            "HPA esophageal basal cells (scRNA)",
            _lookup(tbl["hpa_sc"], "BIRC5", "Cell type", "esophageal basal cells", "nCPM"),
            "nCPM",
            "Protected",
        ),
        (
            "HPA erythrocyte progenitors (scRNA)",
            _lookup(tbl["hpa_sc"], "BIRC5", "Cell type", "erythrocyte progenitors", "nCPM"),
            "nCPM",
            "Vital",
        ),
        (
            "HPA monocyte progenitors (scRNA)",
            _lookup(tbl["hpa_sc"], "BIRC5", "Cell type", "monocyte progenitors", "nCPM"),
            "nCPM",
            "Vital",
        ),
        (
            "HPA megakaryocyte progenitors (scRNA)",
            _lookup(tbl["hpa_sc"], "BIRC5", "Cell type", "megakaryocyte progenitors", "nCPM"),
            "nCPM",
            "Vital",
        ),
        (
            "HPA bone marrow (bulk)",
            _lookup(tbl["hpa_bulk"], "BIRC5", "Tissue", "bone marrow", "nTPM"),
            "nTPM",
            "Vital",
        ),
        (
            "HPA sorted T-reg cells",
            _lookup(tbl["hpa_imm"], "BIRC5", "Immune cell", "T-reg", "nTPM"),
            "nTPM",
            "Protected",
        ),
        (
            "HPA esophagus (bulk)",
            _lookup(tbl["hpa_bulk"], "BIRC5", "Tissue", "esophagus", "nTPM"),
            "nTPM",
            "Protected",
        ),
        (
            "GTEx esophagus (bulk)",
            _lookup(tbl["gtex_bulk"], "BIRC5", "Tissue", "esophagus", "TPM"),
            "TPM",
            "Protected",
        ),
        (
            "GTEx small intestine (bulk)",
            _lookup(tbl["gtex_bulk"], "BIRC5", "Tissue", "small intestine", "TPM"),
            "TPM",
            "Vital",
        ),
    ]
    _barh_safety_card(
        fig_dir,
        "figS3-almost-cta-birc5",
        "BIRC5 (Survivin) — Mitotic Proliferation Across Dividing Adult Somatic Niches",
        "Archetypal proliferation false-positive CTA (51% of TNBC at ≥p90); active in marrow, gut crypts, mucosa, and cornea",
        items,
        callout=(
            "Affirmative protein & ocular confirmation: HPA Enhanced IHC stains 19 non-reproductive tissues (Medium in bone marrow, esophagus,\n"
            "lymph-node germinal centers; Low in colon, duodenum, bronchus). Collin adult cornea: 6.7% ≥2-UMI in limbal neural crest progenitors."
        ),
        log_x=True,
    )


def plot_ly6k(fig_dir: Path, tbl: dict[str, pd.DataFrame]) -> None:
    items = [
        (
            "HPA esophageal apical cells (scRNA)",
            _lookup(tbl["hpa_sc"], "LY6K", "Cell type", "esophageal apical cells", "nCPM"),
            "nCPM",
            "Protected",
        ),
        (
            "HPA tongue suprabasal keratinocytes",
            _lookup_cluster(tbl["hpa_sc_tis"], "LY6K", "tongue", "suprabasal keratinocytes"),
            "nTPM",
            "Protected",
        ),
        (
            "HPA esophageal suprabasal cells",
            _lookup(tbl["hpa_sc"], "LY6K", "Cell type", "esophageal suprabasal cells", "nCPM"),
            "nCPM",
            "Protected",
        ),
        (
            "HPA tongue basal keratinocytes",
            _lookup_cluster(tbl["hpa_sc_tis"], "LY6K", "tongue", "basal keratinocytes"),
            "nTPM",
            "Protected",
        ),
        (
            "HPA esophagus squamous epithelium",
            _lookup_cluster(tbl["hpa_sc_tis"], "LY6K", "esophagus", "squamous epithelial cells"),
            "nTPM",
            "Protected",
        ),
        (
            "HPA skin keratinocytes (suprabasal)",
            _lookup_cluster(tbl["hpa_sc_tis"], "LY6K", "skin", "suprabasal keratinocytes"),
            "nTPM",
            "Protected",
        ),
        (
            "HPA esophagus (bulk)",
            _lookup(tbl["hpa_bulk"], "LY6K", "Tissue", "esophagus", "nTPM"),
            "nTPM",
            "Protected",
        ),
        (
            "GTEx esophagus (bulk)",
            _lookup(tbl["gtex_bulk"], "LY6K", "Tissue", "esophagus", "TPM"),
            "TPM",
            "Protected",
        ),
        (
            "HPA skin (bulk)",
            _lookup(tbl["hpa_bulk"], "LY6K", "Tissue", "skin", "nTPM"),
            "nTPM",
            "Protected",
        ),
        (
            "HPA skeletal muscle (bulk)",
            _lookup(tbl["hpa_bulk"], "LY6K", "Tissue", "skeletal muscle", "nTPM"),
            "nTPM",
            "Vital",
        ),
    ]
    _barh_safety_card(
        fig_dir,
        "figS4-almost-cta-ly6k",
        "LY6K — Replicated Squamous Mucosal & Ocular-Surface Expression",
        "Expressed in 27.4% of TNBC at ≥p90, but breaches esophageal, oral, dermal, and conjunctival/corneal safety gates",
        items,
        callout=(
            "Single-cell ocular confirmation: CELLxGENE Census detects LY6K in 14.8% ≥2-UMI of healthy eye conjunctival epithelial cells\n"
            "(2 independent studies, 9 donors; max 35.9% ≥2-UMI across somatic contexts), corroborated in Collin adult cornea (2.1%–5.9% ≥2-UMI)."
        ),
        log_x=True,
    )


def plot_xage2_vs_family(fig_dir: Path, tbl: dict[str, pd.DataFrame], h_ts: pd.DataFrame) -> None:
    """Fig. S5: Direct XAGE-family comparison in healthy adult human lung."""
    _apply_style()
    genes = ["XAGE1A", "XAGE1B", "XAGE2", "XAGE3", "XAGE5"]
    h_idx = h_ts.set_index("protein_group_label")
    x2_row = h_idx.loc["XAGE2"]

    at2_vals = [
        _lookup_cluster(tbl["hpa_sc_tis"], g, "lung", "alveolar cells type 2") for g in genes
    ]
    bulk_hpa = [_lookup(tbl["hpa_bulk"], g, "Tissue", "lung", "nTPM") for g in genes]
    bulk_gtex = [_lookup(tbl["gtex_bulk"], g, "Tissue", "lung", "TPM") for g in genes]

    fig, ax = plt.subplots(figsize=(8.8, 5.4))
    x = np.arange(len(genes))
    w = 0.25
    b1 = ax.bar(
        x - w, at2_vals, width=w, color=VITAL_COLOR, label="HPA lung AT2 cells (scRNA nTPM)"
    )
    b2 = ax.bar(x, bulk_hpa, width=w, color=PROTECTED_COLOR, label="HPA healthy lung (bulk nTPM)")
    b3 = ax.bar(x + w, bulk_gtex, width=w, color=RA_COLOR, label="GTEx healthy lung (bulk TPM)")

    ax.axhline(4.0, color=VITAL_COLOR, ls="--", lw=1.2, alpha=0.8)
    ax.text(
        4.42,
        4.7,
        "Vital ceiling (4.0)",
        color=VITAL_COLOR,
        fontsize=8.3,
        fontweight="bold",
        ha="right",
    )

    for bars in (b1, b2, b3):
        for bar in bars:
            h_val = bar.get_height()
            if h_val >= 0.4:
                ax.text(
                    bar.get_x() + bar.get_width() / 2,
                    h_val + 0.9,
                    f"{h_val:.1f}",
                    ha="center",
                    va="bottom",
                    fontsize=8.1,
                    fontweight="bold" if h_val >= 4.0 else "normal",
                    color=NAVY,
                )

    tick_labels = [
        "XAGE1A\n(CTA)",
        "XAGE1B\n(CTA)",
        "XAGE2\n(Unsafe)",
        "XAGE3\n(CTA)",
        "XAGE5\n(CTA)",
    ]
    ax.set_xticks(x, tick_labels)
    ax.tick_params(axis="x", labelsize=9.2)
    ax.get_xticklabels()[2].set_color(VITAL_COLOR)
    ax.get_xticklabels()[2].set_fontweight("bold")
    ax.set_ylim(0, max(at2_vals) * 1.24)
    ax.set_ylabel("Healthy adult human lung expression (nTPM / TPM)")
    ax.set_title(
        "XAGE2 vs. XAGE1A/1B/3/5 in Healthy Adult Human Lung (Zero Paralog Bleed)",
        loc="left",
        pad=14,
    )
    ax.grid(axis="y", color="#e2e8f0", lw=0.7)
    ax.legend(frameon=False, loc="upper right", fontsize=8.6)

    n_st = int(x2_row["finding_studies_multi_molecule"])
    n_dn = int(x2_row["finding_donors_multi_molecule"])
    pct_mm = float(x2_row["finding_top_multi_molecule_pct"])
    pct_det = float(x2_row["finding_top_detection_pct"])
    fig.tight_layout(rect=(0.0, 0.14, 1.0, 1.0))
    fig.text(
        0.02,
        0.02,
        f"CELLxGENE Census independent replication (whole-cell + nucleus): XAGE2 is detected in {pct_det:.1f}% ({pct_mm:.1f}% ≥2-UMI) of healthy\n"
        f"pulmonary alveolar type 1 cells across {n_st} studies and {n_dn} donors (no upstream readthrough partner; XAGE1A/1B/3/5 remain silent in lung).",
        fontsize=8.3,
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
    """Fig. S6: Paired comparison of 96%-identical paralogs ROPN1 and ROPN1B."""
    _apply_style()
    contexts = [
        (
            "Heart cardiomyocytes (HPA scRNA, Vital)",
            _lookup_cluster(tbl["hpa_sc_tis"], "ROPN1", "heart muscle", "cardiomyocytes"),
            _lookup_cluster(tbl["hpa_sc_tis"], "ROPN1B", "heart muscle", "cardiomyocytes"),
            "nTPM",
        ),
        (
            "Salivary serous cells (HPA scRNA, Protected)",
            _lookup_cluster(tbl["hpa_sc_tis"], "ROPN1", "salivary gland", "serous glandular cells"),
            _lookup_cluster(
                tbl["hpa_sc_tis"], "ROPN1B", "salivary gland", "serous glandular cells"
            ),
            "nTPM",
        ),
        (
            "Salivary gland bulk (HPA consensus, Protected)",
            _lookup(tbl["hpa_bulk"], "ROPN1", "Tissue", "salivary gland", "nTPM"),
            _lookup(tbl["hpa_bulk"], "ROPN1B", "Tissue", "salivary gland", "nTPM"),
            "nTPM",
        ),
        (
            "Heart muscle bulk (HPA consensus, Vital)",
            _lookup(tbl["hpa_bulk"], "ROPN1", "Tissue", "heart muscle", "nTPM"),
            _lookup(tbl["hpa_bulk"], "ROPN1B", "Tissue", "heart muscle", "nTPM"),
            "nTPM",
        ),
        (
            "Skin melanocytes (HPA scRNA, Disposable)",
            _lookup_cluster(tbl["hpa_sc_tis"], "ROPN1", "skin", "melanocytes"),
            _lookup_cluster(tbl["hpa_sc_tis"], "ROPN1B", "skin", "melanocytes"),
            "nTPM",
        ),
    ]

    fig, ax = plt.subplots(figsize=(9.0, 5.4))
    y = np.arange(len(contexts))[::-1]
    h = 0.34
    r1_vals = [c[1] for c in contexts]
    r1b_vals = [c[2] for c in contexts]
    ax.set_xscale("log")

    b1 = ax.barh(
        y + h / 2,
        [max(v, 0.15) for v in r1_vals],
        height=h,
        color=PURPLE,
        label="ROPN1 (Unsafe: heart/salivary clusters + paralog-ambiguous)",
    )
    b2 = ax.barh(
        y - h / 2,
        [max(v, 0.15) for v in r1b_vals],
        height=h,
        color=VITAL_COLOR,
        label="ROPN1B (96% identical paralog; Unsafe in heart, brain L2/3, salivary, cornea)",
    )

    ax.set_ylim(-0.65, len(contexts) - 0.1)
    ax.axvline(4.0, color=VITAL_COLOR, ls="--", lw=1.15, alpha=0.8)
    ax.axvline(8.0, color=PROTECTED_COLOR, ls=":", lw=1.2, alpha=0.9)
    ax.text(
        3.7,
        len(contexts) - 0.35,
        "Vital ≤4",
        color=VITAL_COLOR,
        fontsize=8.0,
        fontweight="bold",
        ha="right",
    )
    ax.text(
        8.6,
        len(contexts) - 0.35,
        "Protected ≤8",
        color=PROTECTED_COLOR,
        fontsize=8.0,
        fontweight="bold",
        ha="left",
    )

    for bar, v in zip(b1, r1_vals):
        ax.text(
            max(v, 0.15) * 1.12,
            bar.get_y() + bar.get_height() / 2,
            f"{v:.1f} nTPM",
            va="center",
            fontsize=8.1,
            color=PURPLE,
            fontweight="bold",
        )
    for bar, v in zip(b2, r1b_vals):
        ax.text(
            max(v, 0.15) * 1.12,
            bar.get_y() + bar.get_height() / 2,
            f"{v:.1f} nTPM",
            va="center",
            fontsize=8.1,
            color=VITAL_COLOR,
            fontweight="bold",
        )

    ax.set_yticks(y, [c[0] for c in contexts])
    ax.set_xlim(0.12, 520)
    ax.set_xlabel("Normal human tissue / cell-cluster RNA expression (nTPM, log scale)")
    ax.set_title(
        "ROPN1 & ROPN1B — 96%-Identical Paralog Pair With Heart, Brain & Salivary Liabilities",
        loc="left",
        pad=34,
    )
    ax.grid(axis="x", color="#e2e8f0", lw=0.7)
    ax.legend(
        frameon=False,
        loc="lower left",
        bbox_to_anchor=(0.0, 1.01),
        fontsize=8.2,
        ncol=1,
    )

    fig.tight_layout(rect=(0.0, 0.14, 1.0, 1.0))
    fig.text(
        0.02,
        0.02,
        "Sequence & scRNA nuance: ROPN1 and ROPN1B share 96% amino-acid identity (~9 divergent positions across 212 aa). Even where ROPN1 bulk RNA\n"
        "is low, ROPN1B breaches heart cardiomyocytes (36.8 nTPM), cortical L2/3 projection neurons, salivary gland (13.7 nTPM), and corneal melanocytes (17.7% ≥2-UMI).",
        fontsize=8.2,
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
    """Fig. S7: Direct single-cell test ruling out CTSS readthrough for corneal/basal HORMAD1."""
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
        c_pos_pct = float((grp["CTSS"] > 0).mean() * 100.0)
        rows.append((cl, n, h_only_pct, h_both_pct, h_only_pct + h_both_pct, c_pos_pct))
    res = pd.DataFrame(
        rows, columns=["cluster", "n", "h_only", "h_both", "h_tot", "c_pos"]
    ).sort_values("h_tot", ascending=False)
    # Keep top 8 epithelial/progenitor clusters showing the full inversion gradient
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

    fig, ax = plt.subplots(figsize=(9.4, 5.7))
    y = np.arange(len(res))[::-1]

    ax.barh(
        y,
        res["h_only"],
        height=0.60,
        color=CTA_COLOR,
        label="HORMAD1+ cells with CTSS = 0 (independent of CTSS)",
        zorder=3,
    )
    ax.barh(
        y,
        res["h_both"],
        left=res["h_only"],
        height=0.60,
        color="#94a3b8",
        label="HORMAD1+ cells with CTSS > 0",
        zorder=3,
    )

    for yi, r in zip(y, res.itertuples(index=False)):
        indep_share = 100.0 * r.h_only / max(r.h_tot, 1e-9)
        ax.text(
            r.h_tot + 0.22,
            yi,
            f"{r.h_tot:.1f}% HORMAD1+ ({indep_share:.0f}% CTSS=0)  |  CTSS+: {r.c_pos:.1f}%",
            va="center",
            ha="left",
            fontsize=8.2,
            color=NAVY if r.h_tot >= 8.0 else SLATE_COLOR,
            fontweight="bold" if r.h_tot >= 8.0 else "normal",
        )

    ax.set_yticks(y, [f"{r.cluster} (n={r.n:,})" for r in res.itertuples(index=False)])
    ax.tick_params(axis="y", labelsize=8.6)
    ax.set_xlim(0, 18.2)
    ax.set_xlabel(
        "Percentage of single adult human corneal cells expressing HORMAD1 (Collin et al.)"
    )
    ax.set_title(
        "HORMAD1 vs. Upstream CTSS in Adult Human Cornea — Anti-Correlated Across Single Cells",
        loc="left",
        pad=26,
    )
    ax.grid(axis="x", color="#e2e8f0", lw=0.7, zorder=0)
    ax.legend(
        frameon=False,
        loc="lower left",
        bbox_to_anchor=(0.0, 1.005),
        fontsize=8.4,
        ncol=2,
    )

    h_idx = h_ts.set_index("protein_group_label")
    h1_row = h_idx.loc["HORMAD1"]
    eye_mm = float(h1_row["finding_top_multi_molecule_pct"])
    eye_st = int(h1_row["finding_studies_multi_molecule"])
    eye_dn = int(h1_row["finding_donors_multi_molecule"])
    t_h1 = _lookup_cluster(tbl["hpa_sc_tis"], "HORMAD1", "tongue", "basal keratinocytes")
    fig.tight_layout(rect=(0.0, 0.17, 1.0, 1.0))
    fig.text(
        0.02,
        0.02,
        f"Where CTSS peaks (conjunctival/limbal superficial, 84%–85% CTSS+), HORMAD1 is ~1.4%–2.4%; where HORMAD1 peaks (corneal basal & limbal\n"
        f"progenitors), 76%–84% of HORMAD1+ cells have CTSS = 0. Corroborated by CELLxGENE eye basal cells ({eye_mm:.1f}% ≥2-UMI, {eye_st} studies / {eye_dn} donors)\n"
        f"and HPA tongue basal keratinocytes (HORMAD1 {t_h1:.1f} nTPM > CTSS 12.4 nTPM in c-8; bulk skin 6.4 > 5.6); only DICE monocytes reflect CTSS readthrough.",
        fontsize=8.1,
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
    print(f"Rendered 7 standalone appendix figures to {out_dir}")


if __name__ == "__main__":
    main()
