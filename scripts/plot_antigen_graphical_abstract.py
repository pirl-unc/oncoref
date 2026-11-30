"""Illustrate antigen classification with human expression data and released catalog counts."""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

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
    "Other": {"WNT8B": (-5, -9), "TBX22": (6, 3), "USP26": (-5, 5)},
    "Cancer Antigen only": {"LIPJ": (36, -7), "PRDM9": (6, -17), "AMELX": (-6, 4)},
    "Reproductive Antigen only": {"PRM2": (7, 0), "PGK2": (7, 1), "NANOS2": (-6, 2)},
    "CTA": {"CTAG2": (6, -1), "MAGEA1": (-8, 9), "PRAME": (8, 3)},
}
UNSAFE_EXAMPLES = ["ERBB2", "MLANA", "MAGEA3"]
SEQUENCE_EXAMPLES = ["CGB2", "DAZ2", "CSH2"]


def enrichment_panel(fig, human):
    """Plot cases whose released labels and supported testis measurements agree."""
    ax = fig.add_axes([0.135, 0.285, 0.817, 0.326])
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
        ax.text(x, y, value, color=CLASSES[category][1], size=12, weight="bold")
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
                size=10.5,
                color=INK,
            )
    ax.set_xticks([1, 10, 100, 1000], ["1×", "10×", "100×", "1,000×"])
    ax.set_yticks([1, 10, 100, 1000, 10000], ["1×", "10×", "100×", "1,000×", "10,000×"])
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

    fig = plt.figure(figsize=(11, 11.0), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 11), ylim=(0, 11.0))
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
    bulk = unsafe & human.Unsafe_reasons.fillna("").str.split(" | ", regex=False).map(
        lambda r: "Normal bulk" in r
    )
    sequence = human.loc[SEQUENCE_EXAMPLES]
    if not (
        human.loc[UNSAFE_EXAMPLES, "category"].eq("Unsafe").all()
        and sequence.classification.eq("Other:Sequence").all()
        and sequence.unsafe_sequence_overlap_pct.ge(95).all()
    ):
        raise ValueError("Recheck the normal-tissue and sequence examples")
    label(0.38, 10.60, "How OncoRef classifies antigens", 23, bold=True)
    label(0.38, 10.03, "Human evidence", 16, bold=True)
    for x, title, line1, line2 in [
        (0.38, "Normal tissues", "Bulk RNA · GTEx, HPA", "CELLxGENE · DICE · HPA staining"),
        (4.32, "Tumors", "Patient tumor RNA", "TCGA · TARGET · BEAT-AML"),
        (
            7.62,
            "Reproductive tissues",
            "GTEx and HPA reproductive RNA",
            "Petropoulos, Tyser and Molè embryos",
        ),
    ]:
        label(x, 9.62, title, 13, bold=True)
        label(x, 9.32, line1, 11, color=MUTED)
        label(x, 9.08, line2, 11, color=MUTED)
    ax.plot([0.38, 10.55], [8.84, 8.84], color="#C1D1CE", lw=1)
    label(0.38, 8.56, "Normal-tissue screen", 15, bold=True)
    label(0.38, 8.29, "Above a tissue limit or confirmed in vital or protected cells", 10.4)
    label(
        0.38,
        7.99,
        f"{len(human):,} groups screened → {unsafe.sum():,} Unsafe",
        13,
        bold=True,
        color=CLASSES["Unsafe"][1],
    )
    label(
        0.38,
        7.72,
        f"{bulk.sum():,} flagged by bulk RNA · {(unsafe & ~bulk).sum():,} more by other evidence",
        10.5,
    )
    label(0.38, 7.45, ", ".join(UNSAFE_EXAMPLES), 11, color=MUTED)
    label(6.06, 8.54, "Sequence check", 15, bold=True)
    label(6.06, 8.22, "≥95% of nine-amino-acid fragments", 12)
    label(6.06, 7.94, "also occur in Unsafe proteins → Other", 12, bold=True)
    label(6.06, 7.52, ", ".join(SEQUENCE_EXAMPLES), 11, color=MUTED)
    label(
        0.38,
        7.13,
        "Human examples that passed the normal-tissue and eligibility screens",
        15,
        bold=True,
    )
    enrichment_panel(fig, human)
    ax.plot([0.38, 10.62], [2.45, 2.45], color="#C1D1CE", lw=1)
    label(0.38, 2.18, "Protein groups by species", 16, bold=True)
    # Candidate bars share one absolute scale, so lengths compare across both axes.
    candidate_classes = ("Cancer Antigen only", "Reproductive Antigen only", "CTA")
    peak_count = max(row.loc[list(candidate_classes)].max() for row in counts.values())
    candidates_x = [5.18, 7.04, 8.9]
    for x, category in zip(candidates_x, candidate_classes):
        name, color = CLASSES[category]
        label(x, 1.78, name, 12, color=color, bold=True)
    for x, name in ((1.95, "Total"), (3.13, "Unsafe"), (4.39, "Other")):
        label(x, 1.78, name, 12, bold=True, align="right")
    for i, (species, row) in enumerate(counts.items()):
        y = 1.36 - i * 0.50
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
