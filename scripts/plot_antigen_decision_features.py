"""Plot measured evidence per human protein-equivalence group in the frozen catalog."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

from oncoref import target_selection

OUTPUT = Path(__file__).resolve().parents[1] / "docs/antigen-whitepaper/decision-features.png"
GROUPS = {
    "Other": ("Other", "#888888"),
    "Reproductive Antigen only": ("RA only", "#825796"),
    "Cancer Antigen only": ("CA only", "#d07824"),
    "CTA": ("CTA", "#11766d"),
}


def main():
    catalog = target_selection.results()
    measured = catalog.dropna(subset=["reproductive_fold", "tumor_fold"])
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.8))
    support, enrich, joint = axes
    for i, (category, (_label, color)) in enumerate(GROUPS.items()):
        group = measured[measured.category.eq(category)]
        values = np.sort(group.reproductive_fold)
        enrich.step(values, np.arange(1, len(values) + 1) / len(values), where="post", color=color)
        joint.scatter(
            group.tumor_fold, group.reproductive_fold, s=12, linewidths=0, alpha=0.65, color=color
        )
        if category in ("CTA", "Cancer Antigen only"):
            counts, _ = np.histogram(group.samples_at_tenfold, bins=[1, 2, 5, 10, 50, np.inf])
            bars = support.bar(np.arange(5) + (i - 2.5) * 0.37, counts, 0.37, color=color)
            support.bar_label(bars, fontsize=9, padding=2)
    support.set_xticks(np.arange(5), ["1", "2–4", "5–9", "10–49", "50+"])
    support.set(xlabel="Qualifying tumor samples per group", ylabel="Protein groups")
    support.set_ylim(0, support.get_ylim()[1] * 1.1)
    support.text(
        0.02, 0.97, "Minimum support = 1 sample", transform=support.transAxes, va="top", fontsize=9
    )
    ticks = [0, 1, 10, 100, 1000, 10000]
    for axis in (enrich, joint):
        axis.set_xscale("symlog", linthresh=1)
        axis.set_xticks(ticks, ["0", "1", "10", "100", "1k", "10k"])
        axis.axvline(10, ls="--", color="#222222", lw=1)
    enrich.set(
        xlabel="Supported reproductive enrichment (fold)", ylabel="Fraction at or below fold"
    )
    joint.set(xlabel="Tumor enrichment (fold)", ylabel="Supported reproductive enrichment (fold)")
    joint.set_yscale("symlog", linthresh=1)
    joint.set_yticks(ticks, ["0", "1", "10", "100", "1k", "10k"])
    joint.axhline(10, ls="--", color="#222222", lw=1)
    lipj = measured.loc[measured.protein_group_label.eq("LIPJ")].iloc[0]
    xy = (lipj.tumor_fold, lipj.reproductive_fold)
    joint.scatter(*xy, s=58, facecolor="none", edgecolor="black")
    joint.annotate(
        f"LIPJ · {xy[1]:.2f}×",
        xy,
        xytext=(0.5, 0.07),
        textcoords="axes fraction",
        arrowprops={"arrowstyle": "->"},
        bbox={"fc": "white", "ec": "none", "pad": 1.5},
    )
    for axis, title in zip(
        axes, ["A   Tumor sample support", "B   Reproductive enrichment", "C   Intersection"]
    ):
        axis.set_title(title, loc="left", fontweight="bold", pad=10)
        axis.spines[["right", "top"]].set_visible(False)
    handles = [
        Line2D(
            [],
            [],
            color=color,
            marker="o",
            ls="",
            label=f"{label} (n={sum(measured.category.eq(category))})",
        )
        for category, (label, color) in GROUPS.items()
    ]
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False)
    fig.subplots_adjust(left=0.06, right=0.985, bottom=0.22, top=0.88, wspace=0.38)
    fig.savefig(OUTPUT, dpi=170, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
