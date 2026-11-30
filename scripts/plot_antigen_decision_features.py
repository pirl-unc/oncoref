"""Plot measured evidence per human protein-equivalence group in the frozen catalog."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

from oncoref import target_selection

OUTPUT = Path(__file__).resolve().parents[1] / "docs/antigen-whitepaper"
GROUPS = {
    "Other": ("Other", "#888888"),
    "Reproductive Antigen only": ("RA only", "#825796"),
    "Cancer Antigen only": ("CA only", "#d07824"),
    "CTA": ("CTA", "#11766d"),
}


def main():
    catalog = target_selection.results()
    measured = catalog.dropna(subset=["reproductive_fold", "tumor_fold"])
    support, enrich, joint = [plt.subplots(figsize=(7.6, 4.8))[1] for _ in range(3)]
    for category, (_, color) in GROUPS.items():
        group = measured[measured.category.eq(category)]
        values = np.sort(group.reproductive_fold)
        enrich.step(values, np.arange(1, len(values) + 1) / len(values), where="post", color=color)
        joint.scatter(
            group.tumor_fold, group.reproductive_fold, s=12, linewidths=0, alpha=0.65, color=color
        )
    support_handles = []
    for category, offset in (("Cancer Antigen only", -0.185), ("CTA", 0.185)):
        label, color = GROUPS[category]
        samples = catalog.loc[catalog.category.eq(category), "samples_at_tenfold"]
        counts, _ = np.histogram(samples, bins=[1, 2, 5, 10, 50, np.inf])
        bars = support.bar(
            np.arange(5) + offset, counts, 0.37, color=color, label=f"{label} (n={len(samples)})"
        )
        support.bar_label(bars, fontsize=9, padding=2)
        support_handles.append(bars)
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
    for axis, title, stem, legend in [
        (
            support,
            "Tumor samples supporting each cancer antigen",
            "tumor-sample-support",
            support_handles,
        ),
        (
            enrich,
            "Reproductive enrichment by released category",
            "reproductive-fold-distribution",
            handles,
        ),
        (joint, "Tumor and reproductive enrichment", "joint-enrichment", handles),
    ]:
        axis.set_title(title, loc="left", weight="bold", pad=10)
        axis.spines[["right", "top"]].set_visible(False)
        axis.legend(
            handles=legend,
            loc="upper center",
            bbox_to_anchor=(0.5, -0.19),
            ncol=len(legend),
            fontsize=9,
            frameon=False,
        )
        axis.figure.savefig(OUTPUT / f"{stem}.png", dpi=180, bbox_inches="tight", pad_inches=0.16)
        plt.close(axis.figure)


if __name__ == "__main__":
    main()
