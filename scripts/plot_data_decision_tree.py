# Licensed under the Apache License, Version 2.0.
"""Generate the zoomed-out, species-agnostic Data Pillars -> Decision Tree overview figure.

Outputs:
  - docs/images/oncoref-data-decision-tree.svg
  - docs/images/oncoref-data-decision-tree.png
  - docs/images/oncoref-data-decision-tree.pdf

Usage:
    python scripts/plot_data_decision_tree.py
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

ROOT = Path(__file__).resolve().parents[1]
OUT_DIR = ROOT / "docs/images"


def _box(
    ax,
    x: float,
    y: float,
    w: float,
    h: float,
    title: str,
    body: str,
    *,
    face: str,
    edge: str,
    title_color: str = "#0F172A",
    body_color: str = "#334155",
    badge: str | None = None,
    badge_bg: str = "#1E293B",
    lw: float = 1.6,
    title_size: float = 9.4,
    body_size: float = 7.8,
) -> tuple[float, float, float, float]:
    patch = FancyBboxPatch(
        (x, y),
        w,
        h,
        boxstyle="round,pad=0.0,rounding_size=0.012",
        facecolor=face,
        edgecolor=edge,
        linewidth=lw,
        zorder=3,
    )
    ax.add_patch(patch)
    top_y = y + h - 0.016
    if badge:
        bw = max(0.025, 0.0072 * len(badge) + 0.012)
        bh = 0.022
        bpatch = FancyBboxPatch(
            (x + 0.010, top_y - bh / 2.0),
            bw,
            bh,
            boxstyle="round,pad=0.0,rounding_size=0.006",
            facecolor=badge_bg,
            edgecolor="none",
            zorder=4,
        )
        ax.add_patch(bpatch)
        ax.text(
            x + 0.010 + bw / 2.0,
            top_y,
            badge,
            ha="center",
            va="center",
            fontsize=7.6,
            fontweight="bold",
            color="white",
            zorder=5,
        )
        tx = x + 0.017 + bw
    else:
        tx = x + 0.012
    ax.text(
        tx,
        top_y,
        title,
        ha="left",
        va="center",
        fontsize=title_size,
        fontweight="bold",
        color=title_color,
        zorder=5,
    )
    if body:
        ax.text(
            x + 0.012,
            top_y - 0.018,
            body,
            ha="left",
            va="top",
            fontsize=body_size,
            color=body_color,
            linespacing=1.30,
            zorder=5,
        )
    return (x, y, w, h)


def _arrow(
    ax,
    p1: tuple[float, float],
    p2: tuple[float, float],
    *,
    color: str = "#64748B",
    rad: float = 0.0,
    lw: float = 1.6,
    ls: str = "-",
    label: str | None = None,
    label_pos: tuple[float, float] | None = None,
    label_color: str | None = None,
) -> None:
    arr = FancyArrowPatch(
        p1,
        p2,
        connectionstyle=f"arc3,rad={rad}",
        arrowstyle="-|>,head_length=6.0,head_width=3.6",
        color=color,
        linewidth=lw,
        linestyle=ls,
        zorder=2,
    )
    ax.add_patch(arr)
    if label and label_pos is not None:
        ax.text(
            label_pos[0],
            label_pos[1],
            label,
            ha="center",
            va="center",
            fontsize=7.5,
            fontweight="bold",
            color=label_color or color,
            bbox={
                "boxstyle": "round,pad=0.16",
                "facecolor": "white",
                "edgecolor": "none",
                "alpha": 0.94,
            },
            zorder=6,
        )


def build_figure() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(17.0, 10.6), dpi=220)
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 1.0)
    ax.axis("off")
    fig.patch.set_facecolor("#FFFFFF")
    ax.set_facecolor("#FFFFFF")

    # Header band
    ax.text(
        0.016,
        0.968,
        "OncoRef Data Modalities & Screening Decision Architecture (Species-Agnostic: Human · Dog · Mouse)",
        fontsize=14.6,
        fontweight="bold",
        color="#0F172A",
        ha="left",
        va="center",
    )
    ax.text(
        0.016,
        0.942,
        "How SHA-256-pinned reference datasets (cached via datacache in strict native TPM vs 3′-end UMI-CPM units) feed every gate of the OncoRef antigen decision tree",
        fontsize=9.3,
        color="#475569",
        ha="left",
        va="center",
    )

    # Column geometry (generous 0.044 horizontal gutters for arrows)
    px, pw = 0.016, 0.280
    dx, dw = 0.340, 0.365
    cx, cw = 0.748, 0.236

    col_headers = [
        (px, pw, "1. DATA PILLARS GATHERED (CROSS-SPECIES)", "#1E3A5F", "#EFF6FF"),
        (dx, dw, "2. CORE SCREENING DECISION TREE (PER PROTEIN GROUP)", "#0F5132", "#ECFDF5"),
        (cx, cw, "3. CLINICAL & PATIENT LAYERS", "#5B21B6", "#F5F3FF"),
    ]
    for hx, hw, htxt, fg, bg in col_headers:
        ax.add_patch(
            FancyBboxPatch(
                (hx, 0.896),
                hw,
                0.028,
                boxstyle="round,pad=0.0,rounding_size=0.007",
                facecolor=bg,
                edgecolor=fg,
                linewidth=1.1,
                zorder=2,
            )
        )
        ax.text(
            hx + hw / 2.0,
            0.910,
            htxt,
            ha="center",
            va="center",
            fontsize=8.4,
            fontweight="bold",
            color=fg,
            zorder=3,
        )

    # =========================================================================
    # COLUMN 1: 7 SPECIES-AGNOSTIC DATA PILLARS (clean gaps, zero overlap)
    # =========================================================================
    pillars = [
        (
            "P1",
            "Proteome, GTF & Synonyms",
            "Ensembl GTF + coding proteome · NCBI/UniProt aliases\nCanonical gene → Protein Equivalence Group (PEG)",
            "#F8FAFC",
            "#475569",
            "#334155",
        ),
        (
            "P2",
            "Adult Normal Bulk & Immune RNA",
            "Vital / Protected / Manageable / Disposable bulk TPM\nSorted & activated immune · reproductive-age split",
            "#FEF2F2",
            "#DC2626",
            "#B91C1C",
        ),
        (
            "P3",
            "Normal Single-Cell & Rare-Cell UMI",
            "Organ scRNA/snRNA · donor-replicated brain, retina,\ncornea, olfactory & hair follicle · spillover QC",
            "#FFF1F2",
            "#E11D48",
            "#BE123C",
        ),
        (
            "P4",
            "Normal IHC & Clinical Safety",
            "Tissue IHC staining · antibody specificity checks\nClinical TCR/CAR toxicity benchmarks & literature",
            "#FFF7ED",
            "#EA580C",
            "#C2410C",
        ),
        (
            "P5",
            "In Vivo Tumor RNA Cohorts",
            "Pan-cancer comparable native TPM cohorts · QC &\nbleed guards · independent patient replication",
            "#EFF6FF",
            "#2563EB",
            "#1D4ED8",
        ),
        (
            "P6",
            "Adult Reproductive & Germline",
            "Bulk testis/ovary/sex-accessory TPM · sorted oocytes\nSpermatogenic-stage scRNA (TPM & UMI-CPM)",
            "#ECFDF5",
            "#059669",
            "#047857",
        ),
        (
            "P7",
            "Embryo, Fetal PGC, Placenta & Tooth",
            "Preimplantation ZGA · gastrulation · fetal PGCs ·\n1st/3rd-tri placenta & trophoblast · fetal tooth",
            "#F0FDFA",
            "#0D9488",
            "#0F766E",
        ),
    ]
    p_coords: dict[str, tuple[float, float, float, float]] = {}
    ph = 0.094
    p_gap = 0.017
    y_cursor = 0.878 - ph
    for pid, title, body, face, edge, bbg in pillars:
        p_coords[pid] = _box(
            ax,
            px,
            y_cursor,
            pw,
            ph,
            title,
            body,
            face=face,
            edge=edge,
            badge=pid,
            badge_bg=bbg,
            title_size=8.8,
            body_size=7.4,
        )
        y_cursor -= ph + p_gap

    # =========================================================================
    # COLUMN 2: DECISION TREE STAGES
    # =========================================================================
    bx_a = _box(
        ax,
        dx,
        0.790,
        dw,
        0.088,
        "A. Canonical Gene → Protein Group (PEG) Rollup",
        "Sum identical-protein paralogs into entity_id · track member coverage\nKeep full-length native TPM strictly separate from 3′-end UMI-CPM",
        face="#F8FAFC",
        edge="#334155",
        title_size=9.1,
        body_size=7.6,
    )

    bx_b = _box(
        ax,
        dx,
        0.652,
        0.226,
        0.104,
        "B. Normal-Tissue Safety Gate",
        "Any Vital / Protected / Manageable\nbulk RNA, replicated rare-cell UMI,\nIHC, or clinical/literature exclusion?",
        face="#FEF2F2",
        edge="#DC2626",
        title_size=9.0,
        body_size=7.6,
    )
    bx_unsafe = _box(
        ax,
        dx + 0.258,
        0.658,
        0.107,
        0.092,
        "Unsafe",
        "Excluded\n(takes strict\nprecedence)",
        face="#FEE2E2",
        edge="#B91C1C",
        title_color="#991B1B",
        body_color="#7F1D1D",
        lw=2.0,
        title_size=9.4,
        body_size=7.6,
    )

    bx_c = _box(
        ax,
        dx,
        0.514,
        0.226,
        0.104,
        "C. Shared Integrity Gate",
        "Complete normal coverage, resolved\nparalog/niche identity, expression\nbounds, & clean sequence check?",
        face="#FFFBEB",
        edge="#D97706",
        title_size=9.0,
        body_size=7.6,
    )
    bx_other_rev = _box(
        ax,
        dx + 0.258,
        0.520,
        0.107,
        0.092,
        "Other",
        "Review or\nSequence\n(fail closed)",
        face="#FEF3C7",
        edge="#B45309",
        title_color="#92400E",
        body_color="#78350F",
        lw=1.8,
        title_size=9.4,
        body_size=7.6,
    )

    bx_h0 = _box(
        ax,
        dx,
        0.376,
        dw,
        0.104,
        "D. Symmetric ≥ 10× H₀ Enrichment Evaluation",
        "Shared healthy baseline:  H₀ = max(Normal N, Disposable D, 1 TPM)\n• Cancer route (CA):  ≥ 10× H₀ in QC-passing in vivo tumor TPM\n• Repro/Dev route (RA):  ≥ 10× H₀ in native TPM or UMI-CPM (≥10% cells)",
        face="#EFF6FF",
        edge="#1D4ED8",
        title_size=9.0,
        body_size=7.5,
    )

    # 4 Biological Outcomes below Step D (spacious gaps!)
    bx_cta = _box(
        ax,
        dx,
        0.194,
        0.174,
        0.138,
        "CTA  (CA ∩ RA)",
        "Passes BOTH tumor\nand reproductive /\ndevelopmental ≥10× H₀\n(core target pool)",
        face="#CCFBF1",
        edge="#0F766E",
        title_color="#115E59",
        body_color="#134E4A",
        lw=2.2,
        title_size=9.5,
        body_size=7.7,
    )
    bx_ca = _box(
        ax,
        dx + 0.190,
        0.268,
        0.175,
        0.066,
        "CA only (CA \\ RA)",
        "Tumor ≥10× H₀ only\n(somatic-silent, no RA yet)",
        face="#DBEAFE",
        edge="#1D4ED8",
        title_color="#1E3A8A",
        body_color="#1E40AF",
        lw=1.8,
        title_size=8.6,
        body_size=7.2,
    )
    bx_ra = _box(
        ax,
        dx + 0.190,
        0.194,
        0.175,
        0.066,
        "RA only (RA \\ CA)",
        "Repro/Dev ≥10× H₀ only\n(not ≥10× in tumors yet)",
        face="#D1FAE5",
        edge="#047857",
        title_color="#065F46",
        body_color="#065F46",
        lw=1.8,
        title_size=8.6,
        body_size=7.2,
    )
    bx_oexp = _box(
        ax,
        dx,
        0.106,
        dw,
        0.066,
        "Other:Expression  (neither CA nor RA ≥ 10× H₀)",
        "Safe and covered, but neither tumor nor reproductive/developmental\nRNA reaches ≥ 10× H₀ enrichment",
        face="#F1F5F9",
        edge="#64748B",
        title_color="#334155",
        body_color="#475569",
        lw=1.4,
        title_size=8.8,
        body_size=7.4,
    )

    # =========================================================================
    # COLUMN 3: DOWNSTREAM CLINICAL, HOST & PEPTIDE LAYERS (spacious gaps!)
    # =========================================================================
    bx_orig = _box(
        ax,
        cx,
        0.728,
        cw,
        0.150,
        "Origin Sub-Categories",
        "Non-disjoint biological origin:\n• G: Germline (testis/oocyte/PGC)\n• Dev: Embryo / fetal\n• Pl: Placenta / trophoblast\n• O: Adult sex-accessory organ\n(e.g. CTA-G+Dev, CTA-Dev+Pl)",
        face="#F5F3FF",
        edge="#7C3AED",
        title_color="#4C1D95",
        title_size=9.0,
        body_size=7.4,
    )
    bx_host = _box(
        ax,
        cx,
        0.556,
        cw,
        0.154,
        "HostContext Patient Safety",
        "Sex, pregnancy & lactation rules:\n• Protect / Accept loss / Absent\n• CTA-M · CTA-F · CTA-MF · CTA-P\n• Pregnant defaults fail-closed\n  (opt-in for measured embryo +\n  placenta + lactation RNA)",
        face="#ECFDF5",
        edge="#059669",
        title_color="#064E3B",
        title_size=9.0,
        body_size=7.4,
    )
    bx_ped = _box(
        ax,
        cx,
        0.402,
        cw,
        0.136,
        "Pediatric & Niche Cautions",
        "Adult-silent genes active in\npostnatal tissues (AMELX tooth\nenamel < 16 yr, pediatric thymus)\nor n = 1 inner-ear niches flagged\nexplicitly for oncology safety",
        face="#FFF7ED",
        edge="#EA580C",
        title_color="#7C2D12",
        title_size=9.0,
        body_size=7.4,
    )
    bx_filt = _box(
        ax,
        cx,
        0.246,
        cw,
        0.138,
        "6-Layer TargetFilter Knobs",
        "Post-catalog prioritization only\n(never alters Unsafe/Other):\n1. off-target TPM · 2. curated tier\n3. host profile · 4. fold & patients\n5. literature · 6. family exclusions",
        face="#EFF6FF",
        edge="#2563EB",
        title_color="#1E3A8A",
        title_size=9.0,
        body_size=7.4,
    )
    bx_pep = _box(
        ax,
        cx,
        0.106,
        cw,
        0.122,
        "PeptideIndex & ncORFs",
        "Isoform-aware 8–11-mer peptide\nsubtraction against Unsafe /\nOther + optional somatic ncORFs\n(orfdata) for TCR-T & vaccines",
        face="#F8FAFC",
        edge="#475569",
        title_color="#0F172A",
        title_size=9.0,
        body_size=7.4,
    )

    # =========================================================================
    # ARROWS: PILLARS -> DECISION TREE (routed cleanly through 0.044 gutter)
    # =========================================================================
    def rmid(b):
        return (b[0] + b[2], b[1] + b[3] / 2.0)

    def lmid(b):
        return (b[0], b[1] + b[3] / 2.0)

    # P1 -> Step A
    _arrow(ax, rmid(p_coords["P1"]), lmid(bx_a), color="#475569", lw=1.8)
    # P2 -> Step B (Unsafe) & Step D (H0 baseline dashed)
    _arrow(ax, (px + pw, p_coords["P2"][1] + 0.056), (dx, bx_b[1] + 0.072), color="#DC2626", lw=1.8)
    _arrow(
        ax,
        (px + pw, p_coords["P2"][1] + 0.024),
        (dx, bx_h0[1] + 0.082),
        color="#DC2626",
        rad=0.14,
        lw=1.3,
        ls="--",
    )
    # P3 -> Step B (Rare-cell Unsafe) & Step C (Integrity/spillover dashed)
    _arrow(ax, (px + pw, p_coords["P3"][1] + 0.058), (dx, bx_b[1] + 0.044), color="#E11D48", lw=1.8)
    _arrow(
        ax,
        (px + pw, p_coords["P3"][1] + 0.026),
        (dx, bx_c[1] + 0.058),
        color="#D97706",
        lw=1.4,
        ls="--",
    )
    # P4 -> Step B (IHC / Clinical Unsafe)
    _arrow(
        ax,
        rmid(p_coords["P4"]),
        (dx, bx_b[1] + 0.018),
        color="#EA580C",
        rad=-0.10,
        lw=1.8,
    )
    # P5 -> Step D (CA tumor route)
    _arrow(ax, rmid(p_coords["P5"]), (dx, bx_h0[1] + 0.058), color="#2563EB", lw=1.9)
    # P6 -> Step D (RA adult germline/organ route)
    _arrow(ax, rmid(p_coords["P6"]), (dx, bx_h0[1] + 0.036), color="#059669", rad=-0.06, lw=1.9)
    # P7 -> Step D (RA embryo/placenta route)
    _arrow(ax, rmid(p_coords["P7"]), (dx, bx_h0[1] + 0.016), color="#0D9488", rad=-0.12, lw=1.9)

    # =========================================================================
    # ARROWS: INTERNAL DECISION TREE FLOW
    # =========================================================================
    mid_bc = dx + 0.113
    # A -> B
    _arrow(ax, (mid_bc, bx_a[1]), (mid_bc, bx_b[1] + bx_b[3]), color="#334155", lw=1.8)
    # B -> Unsafe (YES)
    _arrow(
        ax,
        (bx_b[0] + bx_b[2], bx_b[1] + bx_b[3] / 2.0),
        (bx_unsafe[0], bx_unsafe[1] + bx_unsafe[3] / 2.0),
        color="#DC2626",
        lw=1.8,
        label="YES",
        label_pos=(dx + 0.242, bx_b[1] + bx_b[3] / 2.0 + 0.016),
    )
    # B -> C (NO)
    _arrow(
        ax,
        (mid_bc, bx_b[1]),
        (mid_bc, bx_c[1] + bx_c[3]),
        color="#0F766E",
        lw=1.8,
        label="NO",
        label_pos=(mid_bc - 0.022, 0.635),
    )
    # C -> Other (NO)
    _arrow(
        ax,
        (bx_c[0] + bx_c[2], bx_c[1] + bx_c[3] / 2.0),
        (bx_other_rev[0], bx_other_rev[1] + bx_other_rev[3] / 2.0),
        color="#D97706",
        lw=1.8,
        label="NO",
        label_pos=(dx + 0.242, bx_c[1] + bx_c[3] / 2.0 + 0.016),
    )
    # C -> D (PASS)
    _arrow(
        ax,
        (mid_bc, bx_c[1]),
        (mid_bc, bx_h0[1] + bx_h0[3]),
        color="#0F766E",
        lw=1.8,
        label="PASS",
        label_pos=(mid_bc - 0.028, 0.497),
    )
    # D -> CTA, CA only, RA only, Other:Expression
    _arrow(
        ax,
        (dx + 0.087, bx_h0[1]),
        (dx + 0.087, bx_cta[1] + bx_cta[3]),
        color="#0F766E",
        lw=2.0,
        label="CA & RA",
        label_pos=(dx + 0.087, 0.354),
    )
    _arrow(
        ax,
        (dx + 0.278, bx_h0[1]),
        (dx + 0.278, bx_ca[1] + bx_ca[3]),
        color="#2563EB",
        lw=1.8,
        label="CA only",
        label_pos=(dx + 0.278, 0.354),
    )
    # D -> RA only (routed cleanly down the central 0.016 channel between CTA and CA only)
    ch_x = dx + 0.182
    ax.plot([ch_x, ch_x], [bx_h0[1], bx_ra[1] + bx_ra[3] / 2.0], color="#059669", lw=1.6, zorder=2)
    _arrow(
        ax,
        (ch_x, bx_ra[1] + bx_ra[3] / 2.0),
        (bx_ra[0], bx_ra[1] + bx_ra[3] / 2.0),
        color="#059669",
        lw=1.6,
    )
    ax.text(
        ch_x,
        0.354,
        "RA",
        ha="center",
        va="center",
        fontsize=7.3,
        fontweight="bold",
        color="#059669",
        bbox={"boxstyle": "round,pad=0.14", "facecolor": "white", "edgecolor": "none"},
        zorder=6,
    )
    # D -> Other:Expression (dashed down left edge of CTA box)
    ax.plot(
        [dx - 0.012, dx - 0.012],
        [bx_h0[1] + 0.008, bx_oexp[1] + bx_oexp[3] / 2.0],
        color="#64748B",
        lw=1.3,
        ls="--",
        zorder=2,
    )
    ax.plot(
        [dx - 0.012, dx],
        [bx_h0[1] + 0.008, bx_h0[1] + 0.008],
        color="#64748B",
        lw=1.3,
        ls="--",
        zorder=2,
    )
    _arrow(
        ax,
        (dx - 0.012, bx_oexp[1] + bx_oexp[3] / 2.0),
        (dx, bx_oexp[1] + bx_oexp[3] / 2.0),
        color="#64748B",
        lw=1.3,
        ls="--",
    )

    # =========================================================================
    # ARROWS: TARGET CANDIDATES -> COLUMN 3 CLINICAL LAYERS (clean bus in gutter)
    # =========================================================================
    bus_x = 0.726
    ax.plot([bus_x, bus_x], [0.167, 0.803], color="#7C3AED", linewidth=1.7, zorder=2)
    # Connect CA only and RA only into bus
    ax.plot([bx_ca[0] + bx_ca[2], bus_x], [0.300, 0.300], color="#2563EB", linewidth=1.6, zorder=2)
    ax.plot([bx_ra[0] + bx_ra[2], bus_x], [0.226, 0.226], color="#059669", linewidth=1.6, zorder=2)
    # Connect CTA cleanly below RA only (at y=0.183) to bus
    ax.plot(
        [bx_cta[0] + bx_cta[2] / 2.0, bx_cta[0] + bx_cta[2] / 2.0, bus_x],
        [bx_cta[1], 0.183, 0.183],
        color="#0F766E",
        linewidth=1.9,
        zorder=2,
    )
    for target_b, col in [
        (bx_orig, "#7C3AED"),
        (bx_host, "#059669"),
        (bx_ped, "#EA580C"),
        (bx_filt, "#2563EB"),
        (bx_pep, "#475569"),
    ]:
        _arrow(
            ax,
            (bus_x, target_b[1] + target_b[3] / 2.0),
            (cx, target_b[1] + target_b[3] / 2.0),
            color=col,
            lw=1.7,
        )

    # Also show crisp small provenance badges on Column 3 cards linking back to pillars
    pill_refs = [
        (bx_orig, "P6 · P7", "#6D28D9"),
        (bx_host, "P6 · P7", "#047857"),
        (bx_ped, "P7", "#C2410C"),
        (bx_filt, "P2 · P4 · P5", "#1D4ED8"),
        (bx_pep, "P1", "#334155"),
    ]
    for b, ptxt, pcol in pill_refs:
        ax.text(
            b[0] + b[2] - 0.010,
            b[1] + 0.011,
            f"inputs: {ptxt}",
            ha="right",
            va="bottom",
            fontsize=6.9,
            fontweight="bold",
            color=pcol,
            zorder=5,
        )

    # Footer / invariants bar (2 cleanly wrapped lines inside box!)
    ax.add_patch(
        FancyBboxPatch(
            (0.016, 0.018),
            0.968,
            0.056,
            boxstyle="round,pad=0.0,rounding_size=0.008",
            facecolor="#F8FAFC",
            edgecolor="#CBD5E1",
            linewidth=1.1,
            zorder=2,
        )
    )
    ax.text(
        0.500,
        0.046,
        "Core Invariants:  (1) Strict unit separation — full-length TPM is never mixed with 3′-end droplet UMI-CPM;  "
        "(2) Fail-closed safety — Unsafe takes strict precedence over all tumor/reproductive signals;\n"
        "(3) Uniform datacache provenance — every source is SHA-256-pinned, full-gene queryable via load_source_expression(), "
        "and canonically summed across identical-protein paralogs to PEGs (human · dog · mouse).",
        fontsize=7.3,
        color="#334155",
        ha="center",
        va="center",
        linespacing=1.40,
        zorder=3,
    )

    for ext in ("svg", "png", "pdf"):
        out_path = OUT_DIR / f"oncoref-data-decision-tree.{ext}"
        fig.savefig(out_path, bbox_inches="tight", pad_inches=0.12, dpi=220)
        print(f"Wrote {out_path}")
    plt.close(fig)


if __name__ == "__main__":
    build_figure()
