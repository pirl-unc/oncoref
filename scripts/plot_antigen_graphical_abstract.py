"""Illustrate antigen classification with human expression data and released catalog counts."""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import Rectangle

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from oncoref import antigens, target_selection  # noqa: E402
from oncoref.audit_archive import audit_dir  # noqa: E402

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
    "Other": {"SEBOX": (-8, -2), "TBX22": (6, 3), "USP26": (-8, 8)},
    "Cancer Antigen only": {"CLDN34": (36, -4), "H2BW1": (8, -16), "DBX1": (-6, 4)},
    "Reproductive Antigen only": {"PRM2": (7, 0), "PGK2": (7, 1), "NANOS2": (-6, 2)},
    "CTA": {"CTAG2": (6, -1), "MAGEA1": (-10, 12), "PRAME": (11, 4)},
}
UNSAFE_EXAMPLES = {"TTN": "titin", "INS": "insulin", "ERBB2": "HER2"}
MICROGRAPH = Path(__file__).parent / "cta_evidence_assets/her2-breast-ihc.png"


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
                f"{name} · {y:.2f}×" if name == "CLDN34" else name,
                (x, y),
                xytext=(dx, dy),
                arrowprops={"arrowstyle": "-", "lw": 0.65, "color": MUTED}
                if name in {"CLDN34", "PRAME", "MAGEA1"}
                else None,
                textcoords="offset points",
                va="center",
                ha="right" if dx < 0 else "left",
                size=14.5,
                fontstyle="italic",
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


def assay_examples(fig, ax, label, human):
    """Show published tissue abundances, cell coordinates and a histology image."""
    label(0.35, 14.37, "Tissue RNA", 18, bold=True)
    label(4.22, 14.37, "Single-cell RNA", 18, bold=True)
    label(8.22, 14.37, "IHC", 18, bold=True)
    review = audit_dir("antigen-evidence-review-20261118", root=OUTPUT.parents[2])
    data = pd.read_csv(review / "hpa-assay-measurements.csv.gz", low_memory=False)
    selected = (
        data.loc[
            data.entity_id.eq(human.loc["PRDM9", "entity_id"])
            & data.source_id.eq("hpa_rna_consensus:v23")
            & data.unit.eq("nTPM")
            & data.measured.eq(1)
        ]
        .set_index("source_context")
        .loc[["testis", "epididymis", "skin"]]
    )
    label(0.35, 13.90, r"$\mathit{PRDM9}$ · nTPM", 14, color=MUTED)
    for i, row in enumerate(selected.itertuples()):
        y = 13.30 - 0.56 * i
        label(0.35, y, row.Index.title(), 13)
        width = 1.05 * row.value / selected.value.max()
        ax.barh(y, width, left=1.70, height=0.22, color="#387C81")
        label(1.79 + width, y, f"{row.value:g}", 14)

    # Original Tabula Muris droplet kidney embedding; color denotes cell identity.
    cells = pd.read_csv(MICROGRAPH.with_name("tabula-muris-kidney.csv.gz"))
    tubule = cells.cell_ontology_class.eq("kidney proximal straight tubule epithelial cell")
    scatter = fig.add_axes([0.381, 0.761, 0.242, 0.129])
    for subset, color in ((cells[~tubule], "#A2AFB4"), (cells[tubule], "#24796D")):
        scatter.scatter(subset.tSNE_1, subset.tSNE_2, s=2.2, color=color, linewidths=0)
    scatter.set_aspect("equal")
    scatter.set_axis_off()
    label(4.22, 11.75, "Mouse kidney", 14, color=MUTED)
    crop = plt.imread(MICROGRAPH)[120:555, 740:1270]
    ax.imshow(crop, extent=(8.22, 10.64, 11.90, 13.91), aspect="auto", zorder=2)


def render_graphical_abstract(
    output_png: Path = OUTPUT,
    output_pdf: Path | None = None,
) -> None:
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
    examples = human.loc[list(UNSAFE_EXAMPLES)]
    if not (examples.category.eq("Unsafe") & examples.pending_review_category.eq("")).all():
        raise ValueError("Recheck the released Unsafe examples")
    label(0.32, 15.13, "How OncoRef classifies antigens", 24, bold=True)
    assay_examples(fig, ax, label, human)

    label(0.34, 11.12, f"Screen {len(human):,} human protein groups", 20, bold=True)
    label(0.34, 10.70, f"{unsafe.sum():,} Unsafe", 17, color=CLASSES["Unsafe"][1], bold=True)
    label(10.64, 10.70, f"{(~unsafe).sum():,} remain", 17, align="right", bold=True)
    bar_width = 10.29
    ax.add_patch(Rectangle((0.35, 10.25), bar_width, 0.26, facecolor="#7EACAB", lw=0))
    ax.add_patch(
        Rectangle(
            (0.35, 10.25), bar_width * unsafe.mean(), 0.26, facecolor=CLASSES["Unsafe"][1], lw=0
        )
    )
    label(
        0.35,
        9.86,
        "Bulk RNA cutoffs in healthy tissue:  >4 TPM in vital organs,  >8 in protected organs",
        15,
    )
    label(0.35, 9.35, "Cell measurements and tissue staining can also flag Unsafe proteins.", 15)
    examples_text = ",  ".join(
        f"$\\it{{{gene}}}$ ({name})" for gene, name in UNSAFE_EXAMPLES.items()
    )
    label(0.35, 8.82, f"e.g., {examples_text}", 16, color=CLASSES["Unsafe"][1])
    label(0.35, 7.93, "Human examples that passed the normal-tissue screen", 19, bold=True)
    label(
        0.35,
        7.58,
        "CA: enriched in tumors     RA: enriched in reproductive tissue or embryos",
        14,
        color=MUTED,
    )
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
    output_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(
        output_png,
        dpi=180,
        facecolor=fig.get_facecolor(),
        metadata={
            "Description": "HER2 IHC, cropped. M. Urezkova, CC BY 4.0. https://commons.wikimedia.org/wiki/File:HER2_IHC_happy_stain.png"
        },
    )
    if output_pdf is not None:
        output_pdf.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(output_pdf, facecolor=fig.get_facecolor())
    plt.close(fig)


def main():
    render_graphical_abstract(OUTPUT)


if __name__ == "__main__":
    main()
