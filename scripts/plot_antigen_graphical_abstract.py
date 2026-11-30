"""Illustrate antigen classification with human expression data and released catalog counts."""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyBboxPatch, Rectangle

from oncoref import antigens, target_selection

OUTPUT = Path(__file__).resolve().parents[1] / "docs/antigen-whitepaper/graphical-abstract.png"
CLASSES = {
    "Unsafe": ("Unsafe", "#964536"),
    "Other": ("Other", "#526575"),
    "Cancer Antigen only": ("CA only", "#99540E"),
    "CTA": ("CTA", "#086D62"),
    "Reproductive Antigen only": ("RA only", "#774E85"),
}
INK = "#17343B"
MUTED = "#486168"
# Offsets are in points, so the gene labels do not obscure the measured coordinates.
EXAMPLES = {
    "Other": {"WNT8B": (-8, -2), "TBX22": (6, 3), "USP26": (-8, 8)},
    "Cancer Antigen only": {"LIPJ": (36, -7), "PRDM9": (8, -19), "AMELX": (-6, 4)},
    "Reproductive Antigen only": {"PRM2": (7, 0), "PGK2": (7, 1), "NANOS2": (-6, 2)},
    "CTA": {"CTAG2": (6, -1), "MAGEA1": (-10, 12), "PRAME": (11, 4)},
}
UNSAFE_EXAMPLES = ["ERBB2", "MLANA", "MAGEA3"]
SEQUENCE_EXAMPLES = ["CGB2", "DAZ2", "CSH2"]


def enrichment_panel(fig, human):
    """Plot cases whose released labels and supported testis measurements agree."""
    ax = fig.add_axes([0.145, 0.227, 0.805, 0.249])
    ax.set_xscale("log")
    ax.set_yscale("log")
    xmin, xmax, ymin, ymax = 0.45, 1800, 0.25, 45000
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymin, ymax)
    for left, right, low, high, fill in (
        (xmin, 10, ymin, 10, "#F0F3F4"),
        (10, xmax, ymin, 10, "#FBF1E3"),
        (xmin, 10, 10, ymax, "#F4EDF6"),
        (10, xmax, 10, ymax, "#E2F1EB"),
    ):
        ax.add_patch(Rectangle((left, low), right - left, high - low, color=fill, lw=0))
    ax.axvline(10, ls="--", color=MUTED, lw=1)
    ax.axhline(10, ls="--", color=MUTED, lw=1)
    for x, y, value, category in (
        (0.54, 23000, "RA only", "Reproductive Antigen only"),
        (12, 23000, "CTA = CA ∩ RA", "CTA"),
        (0.54, 0.32, "Neither → Other", "Other"),
        (12, 0.32, "CA only", "Cancer Antigen only"),
    ):
        ax.text(x, y, value, color=CLASSES[category][1], size=15, weight="bold")
    for category, examples in EXAMPLES.items():
        for name, (dx, dy) in examples.items():
            row = human.loc[name]
            x, y = row.tumor_fold, row.reproductive_fold
            if (
                row.category != category
                or (category == "Other" and row.classification != "Other:Expression")
                or row.pending_review_category
                or not row[list(target_selection.SHARED_CHECKS)].all()
                or "testis" not in row.reproductive_supported_context.lower()
                or (x >= 10, y >= 10) != (row.is_cancer_antigen, row.is_reproductive_antigen)
                or not (xmin < x < xmax and ymin < y < ymax)
            ):
                raise ValueError(f"Recheck the plotted classification and folds for {name}")
            ax.plot(x, y, "o", color=CLASSES[category][1], ms=6, mec="white", mew=0.8)
            ax.annotate(
                f"{name} · {y:.2f}×" if name == "LIPJ" else name,
                (x, y),
                xytext=(dx, dy),
                arrowprops={"arrowstyle": "-", "lw": 0.65, "color": MUTED}
                if name in {"LIPJ", "PRAME", "MAGEA1"}
                else None,
                textcoords="offset points",
                va="center",
                ha="right" if dx < 0 else "left",
                size=14.5,
                color=INK,
            )
    ax.set_xticks([1, 10, 100, 1000], ["1×", "10×", "100×", "1,000×"])
    ax.set_yticks([1, 10, 100, 1000, 10000], ["1×", "10×", "100×", "1,000×", "10,000×"])
    ax.minorticks_off()
    ax.tick_params(colors=MUTED, labelsize=14, length=3)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_xlabel("Tumor enrichment", color=INK, size=15)
    ax.set_ylabel("Testis enrichment", color=INK, size=15)


def assay_cards(ax, label):
    """Use read alignments and a schematic tissue section to distinguish the assays."""
    for x, face in [(0.32, "#EAF3F2"), (5.62, "#F7EEE5")]:
        ax.add_patch(
            FancyBboxPatch(
                (x, 11.78),
                5.02,
                2.85,
                boxstyle="round,pad=0.04,rounding_size=0.15",
                facecolor=face,
                edgecolor="none",
            )
        )

    # A short stack of reads aligned to the same reference.
    for row, (start, length) in enumerate([(0, 0.53), (0.24, 0.57), (0.08, 0.54), (0.38, 0.45)]):
        y = 14.35 - 0.12 * row
        ax.add_patch(Rectangle((0.55 + start, y), length, 0.07, color="#297579", lw=0))
    ax.plot([0.53, 1.41], [13.89, 13.89], color=MUTED, lw=1)
    label(1.59, 14.13, "RNA sequencing", 20, bold=True)

    # A tissue section on a slide, with brown immunostain and blue counterstain.
    ax.add_patch(
        FancyBboxPatch(
            (5.86, 13.80),
            0.98,
            0.64,
            boxstyle="round,pad=0.02,rounding_size=0.04",
            facecolor="white",
            edgecolor="#907B69",
            lw=1.3,
        )
    )
    for x, y, color in [
        (6.04, 14.19, "#AA713B"),
        (6.30, 14.26, "#B98653"),
        (6.55, 14.18, "#D1CFE1"),
        (6.17, 13.98, "#B98653"),
        (6.45, 13.98, "#D1CFE1"),
    ]:
        ax.add_patch(Circle((x, y), 0.108, facecolor=color, edgecolor="none"))
        ax.add_patch(Circle((x + 0.012, y + 0.005), 0.038, facecolor="#625879", edgecolor="none"))
    label(7.04, 14.13, "Protein staining (IHC)", 18, bold=True)
    label(0.55, 13.41, "Normal tissue → baseline and screen", 15)
    label(0.55, 12.79, "Biopsy or leukemia sample → CA", 15, bold=True)
    label(0.55, 12.17, "Gonad, placenta or embryo → RA", 15)
    label(5.88, 13.38, "Normal tissue → safety screen", 15.5, bold=True)
    label(5.88, 12.80, "Tumor tissue → fraction of patients", 15)
    label(5.88, 12.37, "with detectable protein staining", 15)


def main():
    catalogs = {s: antigens.table("all", species=s) for s in ("human", "dog", "mouse")}
    counts = {}
    for species, catalog in catalogs.items():
        counts[species] = catalog.category.value_counts().reindex(CLASSES, fill_value=0)
        if counts[species].sum() != len(catalog):
            raise ValueError(f"Unrecognized category in {species} catalog")

    fig = plt.figure(figsize=(10, 14.18), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 11), ylim=(0, 15.6))
    ax.set_axis_off()

    def label(x, y, value, size, *, color=INK, bold=False, align="left"):
        ax.text(
            x,
            y,
            value,
            fontsize=size,
            color=color,
            ha=align,
            va="center",
            fontweight="bold" if bold else "normal",
        )

    human = catalogs["human"].set_index("protein_group_label")
    unsafe = human.category.eq("Unsafe")
    sequence = human.loc[SEQUENCE_EXAMPLES]
    if not (
        human.loc[UNSAFE_EXAMPLES, "category"].eq("Unsafe").all()
        and sequence.classification.eq("Other:Sequence").all()
        and sequence.unsafe_sequence_overlap_pct.ge(95).all()
    ):
        raise ValueError("Recheck the normal-tissue and sequence examples")
    label(0.32, 15.13, "How OncoRef classifies antigens", 24, bold=True)
    assay_cards(ax, label)

    label(0.34, 11.31, f"Screen {len(human):,} human protein groups", 20, bold=True)
    label(0.34, 10.79, f"{unsafe.sum():,} Unsafe", 17, color=CLASSES["Unsafe"][1], bold=True)
    label(10.64, 10.79, f"{(~unsafe).sum():,} remain", 17, align="right", bold=True)
    bar_width = 10.29
    ax.add_patch(Rectangle((0.35, 10.25), bar_width, 0.26, facecolor="#7EACAB", lw=0))
    ax.add_patch(
        Rectangle(
            (0.35, 10.25), bar_width * unsafe.mean(), 0.26, facecolor=CLASSES["Unsafe"][1], lw=0
        )
    )
    label(0.35, 9.91, "Above a tissue limit or confirmed in vital or protected cells", 15)
    label(0.35, 9.49, " · ".join(UNSAFE_EXAMPLES), 15, color=CLASSES["Unsafe"][1], bold=True)
    label(0.35, 8.93, "Sequence check", 17, bold=True)
    for i in range(20):
        ax.add_patch(
            Rectangle(
                (0.35 + 0.132 * i, 8.30),
                0.108,
                0.32,
                facecolor="#526575" if i < 19 else "white",
                edgecolor="#526575",
                lw=0.7,
            )
        )
    label(3.28, 8.62, "≥95% of 9-mers match Unsafe proteins → Other", 15, bold=True)
    label(3.28, 8.22, " · ".join(SEQUENCE_EXAMPLES), 15, color=MUTED)
    label(0.35, 7.85, "Human examples after tissue and sequence screening", 19, bold=True)
    enrichment_panel(fig, human)
    ax.plot([0.35, 10.60], [2.64, 2.64], color="#B7C6C4", lw=1)
    label(0.35, 2.28, "Protein groups by species", 20, bold=True)
    # Candidate bars share one absolute scale, so lengths compare across both axes.
    candidate_classes = ("Cancer Antigen only", "Reproductive Antigen only", "CTA")
    peak_count = max(row.loc[list(candidate_classes)].max() for row in counts.values())
    candidates_x = [5.45, 7.25, 9.07]
    for x, category in zip(candidates_x, candidate_classes):
        name, color = CLASSES[category]
        label(x, 1.78, name, 15, color=color, bold=True)
    for x, name in ((2.20, "Total"), (3.57, "Unsafe"), (4.82, "Other")):
        label(x, 1.78, name, 15, bold=True, align="right")
    for i, (species, row) in enumerate(counts.items()):
        y = 1.32 - i * 0.50
        label(0.38, y, species.title(), 14.5, bold=True)
        for x, value in ((2.20, row.sum()), (3.57, row["Unsafe"]), (4.82, row["Other"])):
            label(x, y, f"{value:,}", 15, align="right")
        for x, category in zip(candidates_x, candidate_classes):
            value = row[category]
            width = 0.95 * value / peak_count if peak_count else 0
            ax.add_patch(Rectangle((x, y - 0.09), width, 0.18, color=CLASSES[category][1], lw=0))
            label(x + width + 0.08, y, f"{value:,}", 15)
    fig.savefig(OUTPUT, dpi=180, facecolor=fig.get_facecolor())
    plt.close(fig)


if __name__ == "__main__":
    main()
