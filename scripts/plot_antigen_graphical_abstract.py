"""Render the shared decision gates and the five released classes for each species."""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle

from oncoref import antigens

OUTPUT = Path(__file__).resolve().parents[1] / "docs/antigen-whitepaper/graphical-abstract.png"
CLASSES = {
    "Unsafe": ("Unsafe", "#994437"),
    "Other": ("Other", "#596575"),
    "Cancer Antigen only": ("CA only", "#A05A15"),
    "Reproductive Antigen only": ("RA only", "#784B88"),
    "CTA": ("CTA", "#17695E"),
}


def main():
    counts = {}
    for species in ("human", "dog", "mouse"):
        catalog = antigens.table("all", species=species)
        counts[species] = catalog.category.value_counts().reindex(CLASSES, fill_value=0)
        if counts[species].sum() != len(catalog):
            raise ValueError(f"Unrecognized category in {species} catalog")

    fig = plt.figure(figsize=(12, 8), facecolor="#faf9f5")
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 12), ylim=(0, 8))
    ax.set_axis_off()
    ink = "#21343A"
    muted = "#4E6066"

    def label(x, y, value, size, *, color=ink, bold=False, align="left"):
        ax.text(
            x,
            y,
            value,
            fontsize=size,
            color=color,
            ha=align,
            va="center",
            fontweight="bold" if bold else "normal",
            linespacing=1.35,
        )

    def arrow(start, end):
        ax.add_patch(
            FancyArrowPatch(
                start,
                end,
                arrowstyle="-|>",
                mutation_scale=14,
                lw=1.3,
                color=muted,
                shrinkA=1,
                shrinkB=1,
            )
        )

    label(0.48, 7.50, "How OncoRef assigns antigen labels in humans, dogs, and mice", 20, bold=True)
    label(
        0.48,
        7.04,
        "One released category per protein-equivalence group, assessed within each species.",
        12,
        color=muted,
    )
    label(0.50, 6.37, "Screen normal tissues", 16, bold=True)
    label(
        0.50,
        5.69,
        "Evaluate RNA and protein\nevidence in healthy tissues\nunder the organ-specific rules.",
        12,
    )
    label(0.50, 4.67, "Confirmed liability → Unsafe", 12, color=CLASSES["Unsafe"][1], bold=True)
    arrow((3.44, 6.36), (3.93, 6.36))
    label(4.02, 6.37, "Check eligibility", 16, bold=True)
    label(
        4.02,
        5.69,
        "Check coverage, sequence\nidentity and the normal tissue\nwhere expression is expected.",
        12,
    )
    label(4.02, 4.67, "Group-wide hold → Other", 12, color=CLASSES["Other"][1], bold=True)
    arrow((6.82, 6.36), (7.32, 6.36))
    label(7.45, 6.37, "Which routes qualify?", 16, bold=True)
    for j, (route, cat) in enumerate(
        [
            ("Tumor only", "Cancer Antigen only"),
            ("Reproductive only", "Reproductive Antigen only"),
            ("Both", "CTA"),
            ("Neither", "Other"),
        ]
    ):
        y = 5.95 - 0.37 * j
        label(7.48, y, route, 11.5)
        label(9.68, y, CLASSES[cat][0], 12, color=CLASSES[cat][1], bold=True)
    label(
        0.50,
        3.95,
        "The standard enrichment threshold is 10× the healthy reference. The policy also specifies assay-specific adjudications.",
        11,
        color=muted,
    )
    ax.plot([0.5, 11.5], [3.56, 3.56], color="#bac5c4", lw=1)
    label(0.50, 3.17, "Protein groups by antigen category", 17, bold=True)
    label(11.51, 3.17, "Protein groups", 11, color=muted, align="right")
    cols = [3.0, 4.67, 6.32, 8.0, 9.50]
    for x, (name, color) in zip(cols, CLASSES.values()):
        ax.add_patch(Rectangle((x - 0.60, 2.57), 1.20, 0.045, color=color, lw=0))
        label(x, 2.80, name, 11.5, color=color, bold=True, align="center")
    label(11.1, 2.80, "Total", 12, bold=True, align="center")
    for i, (species, row) in enumerate(counts.items()):
        y = 2.20 - 0.57 * i
        label(0.5, y + 0.06, species.title(), 13, bold=True)
        start = 0.50
        for (_, color), value in zip(CLASSES.values(), row):
            width = 1.76 * value / row.sum()
            ax.add_patch(Rectangle((start, y - 0.15), width, 0.055, color=color, lw=0))
            start += width
        for x, value in zip(cols, row):
            label(x, y, f"{value:,}", 14, align="center")
        label(11.1, y, f"{row.sum():,}", 14, bold=True, align="center")
        ax.plot([0.5, 11.5], [y - 0.28, y - 0.28], color="#d8dedb", lw=0.7)
    label(
        0.50,
        0.46,
        "CA = cancer antigen    •    RA = reproductive antigen    •    CTA = CA ∩ RA",
        11,
        color=muted,
    )
    fig.savefig(OUTPUT, dpi=180, facecolor=fig.get_facecolor())
    plt.close(fig)


if __name__ == "__main__":
    main()
