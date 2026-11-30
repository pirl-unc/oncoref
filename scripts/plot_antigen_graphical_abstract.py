"""Render the shared decision gates and the five released classes for each species."""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, Rectangle

from oncoref import antigens

OUTPUT = Path(__file__).resolve().parents[1] / "docs/antigen-whitepaper/graphical-abstract.png"
CLASSES = {
    "Unsafe": ("Unsafe", "#994437"),
    "Other": ("Other", "#596575"),
    "Cancer Antigen only": ("CA only", "#A05A15"),
    "CTA": ("CTA", "#17695E"),
    "Reproductive Antigen only": ("RA only", "#784B88"),
}


def main():
    counts = {}
    for species in ("human", "dog", "mouse"):
        catalog = antigens.table("all", species=species)
        counts[species] = catalog.category.value_counts().reindex(CLASSES, fill_value=0)
        if counts[species].sum() != len(catalog):
            raise ValueError(f"Unrecognized category in {species} catalog")

    fig = plt.figure(figsize=(12, 5), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 12), ylim=(0, 5))
    ax.set_axis_off()
    ink = "#20353A"
    muted = "#4E6066"
    unsafe, other, ca, cta, ra = [color for _, color in CLASSES.values()]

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
            linespacing=1.2,
        )

    def arrow(start, end):
        ax.annotate(
            "",
            xy=end,
            xytext=start,
            arrowprops={"arrowstyle": "-|>", "lw": 1.35, "color": muted},
        )

    label(0.35, 4.66, "How OncoRef assigns antigen labels in humans, dogs, and mice", 20, bold=True)

    # The two early exits branch off the shared screening path.
    for x, gate, reason, outcome, color, background in [
        (0.36, "Normal tissues", "Confirmed liability", "Unsafe", unsafe, "#F6E9E5"),
        (3.54, "Eligibility", "Group-wide hold", "Other", other, "#EBEEF1"),
    ]:
        ax.add_patch(Rectangle((x, 3.55), 2.36, 0.52, facecolor="#EDF3F2", lw=0))
        label(x + 1.18, 3.81, gate, 15, bold=True, align="center")
        arrow((x + 1.18, 3.54), (x + 1.18, 3.18))
        label(x + 1.18, 3.02, reason, 11, color=muted, align="center")
        ax.add_patch(Rectangle((x + 0.53, 2.53), 1.30, 0.35, facecolor=background, lw=0))
        label(x + 1.18, 2.70, outcome, 13, color=color, bold=True, align="center")
    arrow((2.76, 3.81), (3.50, 3.81))
    arrow((5.94, 3.81), (6.68, 3.81))

    # Clip the CTA fill to the actual intersection of the two qualifying routes.
    tumor = Ellipse((8.30, 3.59), 3.08, 1.10, facecolor="#F7E4C6", edgecolor=ca)
    reproductive = Ellipse((10.08, 3.59), 3.08, 1.10, facecolor="#EDE2F1", edgecolor=ra)
    ax.add_patch(tumor)
    ax.add_patch(reproductive)
    overlap = Ellipse(tumor.center, tumor.width, tumor.height, facecolor=cta, lw=0)
    ax.add_patch(overlap)
    overlap.set_clip_path(reproductive)
    label(7.83, 3.74, "Tumor", 12, color=ca, align="center")
    label(7.83, 3.43, "CA only", 14, color=ca, bold=True, align="center")
    label(9.19, 3.59, "CTA", 15, color="white", bold=True, align="center")
    label(10.53, 3.74, "Reproductive", 12, color=ra, align="center")
    label(10.53, 3.43, "RA only", 14, color=ra, bold=True, align="center")
    label(9.19, 2.83, "Neither route qualifies → Other", 11, color=other, align="center")

    label(0.36, 2.24, "Standard enrichment threshold ≥10× the healthy reference", 11, color=muted)
    ax.plot([0.35, 11.67], [2.04, 2.04], color="#BFCDCB", lw=1)
    label(0.35, 1.78, "Protein groups by antigen category", 16, bold=True)

    cols = [4.61, 5.97, 7.32, 8.60, 9.90]
    label(1.40, 1.36, "Among candidates", 11, color=muted)
    for x, (name, color) in zip(cols, CLASSES.values()):
        label(x, 1.36, name, 12, color=color, bold=True, align="center")
    label(11.58, 1.36, "Total", 12, bold=True, align="right")
    for i, (species, row) in enumerate(counts.items()):
        y = 1.02 - 0.36 * i
        label(0.36, y, species.title(), 12, bold=True)
        candidates = row.loc[["Cancer Antigen only", "CTA", "Reproductive Antigen only"]]
        total_candidates = candidates.sum()
        start = 1.40
        for category, value in candidates.items():
            width = 2.45 * value / total_candidates if total_candidates else 0
            ax.add_patch(
                Rectangle((start, y - 0.09), width, 0.18, color=CLASSES[category][1], lw=0)
            )
            start += width
        for x, value in zip(cols, row):
            label(x, y, f"{value:,}", 12, align="center")
        label(11.58, y, f"{row.sum():,}", 12, bold=True, align="right")

    fig.savefig(OUTPUT, dpi=180, facecolor=fig.get_facecolor())
    plt.close(fig)


if __name__ == "__main__":
    main()
