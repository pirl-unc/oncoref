"""Illustrate antigen classification with human expression data and released catalog counts."""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

from oncoref import antigens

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
EXAMPLES = ("CABS1", "CTAG2", "LIPJ")


def enrichment_panel(fig, human):
    """Plot measured folds for three groups with supported testis expression."""
    ax = fig.add_axes([0.485, 0.492, 0.466, 0.319])
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.7, 180)
    ax.set_ylim(0.7, 120)
    for left, right, low, high, fill in (
        (0.7, 10, 0.7, 10, "#F0F3F4"),
        (10, 180, 0.7, 10, "#FBF1E3"),
        (0.7, 10, 10, 120, "#F4EDF6"),
        (10, 180, 10, 120, "#E2F1EB"),
    ):
        ax.add_patch(Rectangle((left, low), right - left, high - low, color=fill, lw=0))
    ax.axvline(10, ls="--", color=MUTED, lw=1)
    ax.axhline(10, ls="--", color=MUTED, lw=1)
    for x, y, value, category in (
        (0.86, 88, "RA only", "Reproductive Antigen only"),
        (13, 88, "Both · CTA", "CTA"),
        (0.86, 1.1, "Neither → Other", "Other"),
        (13, 1.1, "CA only", "Cancer Antigen only"),
    ):
        ax.text(x, y, value, color=CLASSES[category][1], size=12, weight="bold")

    examples = human.set_index("protein_group_label").loc[list(EXAMPLES)]
    for name, row in examples.iterrows():
        if "testis" not in row.reproductive_supported_context.lower():
            raise ValueError(f"Verify the reproductive tissue plotted for {name}")
        x, y = row.tumor_fold, row.reproductive_fold
        ax.plot(x, y, "o", color=CLASSES[row.category][1], ms=8, mec="white", mew=1)
        ax.annotate(
            f"{name} · {y:.2f}×" if name == "LIPJ" else name,
            (x, y),
            xytext=(7, -12 if name == "LIPJ" else 5),
            textcoords="offset points",
            size=11,
            color=INK,
            ha="right" if name == "CTAG2" else "left",
        )
    ticks = [1, 10, 100]
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_ticks(ticks, ["1×", "10×", "100×"])
    ax.minorticks_off()
    ax.tick_params(colors=MUTED, labelsize=10, length=3)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_xlabel("Tumor enrichment", color=INK, size=12)
    ax.set_ylabel("Testis enrichment", color=INK, size=12)


def main():
    catalogs = {s: antigens.table("all", species=s) for s in ("human", "dog", "mouse")}
    counts = {}
    for species, catalog in catalogs.items():
        counts[species] = catalog.category.value_counts().reindex(CLASSES, fill_value=0)
        if counts[species].sum() != len(catalog):
            raise ValueError(f"Unrecognized category in {species} catalog")

    fig = plt.figure(figsize=(11, 7.2), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 11), ylim=(0, 7.2))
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

    label(0.38, 6.84, "How OncoRef classifies antigens", 23, bold=True)
    label(0.38, 6.19, "Screen each protein group", 15, bold=True)
    label(5.33, 6.19, "Human examples", 15, bold=True)
    # Decision arrows carry the reading order. Side branches are terminal outcomes.
    for y, gate, reason, outcome in [
        (5.47, "Normal tissues", "Tissue liability", "Unsafe"),
        (4.43, "Eligibility", "Group-wide hold", "Other"),
    ]:
        ax.plot(0.52, y, "o", color=INK, ms=7)
        label(0.72, y, gate, 14, bold=True)
        label(0.73, y - 0.32, reason + " → " + outcome, 12, color=CLASSES[outcome][1])
        ax.annotate(
            "",
            (0.52, y - 0.84),
            (0.52, y - 0.10),
            arrowprops={"arrowstyle": "-|>", "lw": 1.2, "color": "#93ABA9"},
        )
    ax.plot(0.52, 3.47, "o", color=INK, ms=7)
    label(0.72, 3.47, "Tumor & reproductive enrichment", 14, bold=True)
    label(0.72, 3.16, "Standard cutoff ≥10× healthy reference", 11, color=MUTED)
    enrichment_panel(fig, catalogs["human"])

    ax.plot([0.38, 10.62], [2.79, 2.79], color="#C1D1CE", lw=1)
    label(0.38, 2.47, "Protein groups by species", 16, bold=True)
    # Candidate bars share one absolute scale, so lengths compare across both axes.
    candidate_classes = ("Cancer Antigen only", "CTA", "Reproductive Antigen only")
    peak_count = max(row.loc[list(candidate_classes)].max() for row in counts.values())
    candidates_x = [5.18, 7.04, 8.9]
    for x, category in zip(candidates_x, candidate_classes):
        name, color = CLASSES[category]
        label(x, 1.99, name, 12, color=color, bold=True)
    for x, name in ((1.95, "Total"), (3.13, "Unsafe"), (4.39, "Other")):
        label(x, 1.99, name, 12, bold=True, align="right")
    for i, (species, row) in enumerate(counts.items()):
        y = 1.57 - i * 0.53
        label(0.38, y, species.title(), 13, bold=True)
        for x, value in ((1.95, row.sum()), (3.13, row["Unsafe"]), (4.39, row["Other"])):
            label(x, y, f"{value:,}", 13, align="right")
        for x, category in zip(candidates_x, candidate_classes):
            value = row[category]
            width = 1.10 * value / peak_count if peak_count else 0
            ax.add_patch(Rectangle((x, y - 0.09), width, 0.18, color=CLASSES[category][1], lw=0))
            label(x + width + 0.08, y, f"{value:,}", 12)
    fig.savefig(OUTPUT, dpi=180, facecolor=fig.get_facecolor())
    plt.close(fig)


if __name__ == "__main__":
    main()
