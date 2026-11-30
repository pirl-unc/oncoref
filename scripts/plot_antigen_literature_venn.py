"""Compare released CA and RA membership with curated human CTA nominations."""

import json
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import Circle
from matplotlib_venn import venn3

from oncoref import antigens

DOCS = Path(__file__).resolve().parents[1] / "docs"
OUT = DOCS / "antigen-whitepaper"
SOURCES = DOCS / "audits/target-selection-20261110/rebuild/summary/literature-sources.csv"


# Each tag selects one published list, even when a paper supplied several supplements.
PAPERS = {
    "Wang2016_CT": "Wang (2016)",
    "daSilva2017_CT": "da Silva (2017)",
    "Bruggeman2018_GC": "Bruggeman (2018)",
}


def plot_three_papers(catalog):
    claims = pd.read_csv(DOCS.parent / "oncoref/data/cta-publication-membership.csv")
    genes = catalog.member_gene_ids.map(json.loads).explode()
    group_by_gene = pd.Series(genes.index, index=genes.to_numpy())
    if not group_by_gene.index.is_unique:
        raise ValueError("A human locus belongs to multiple protein groups")

    flags = pd.DataFrame(index=catalog.index)
    for tag in PAPERS:
        source = claims.loc[claims.source_tag.eq(tag) & claims.protein_candidate_eligible]
        mapped = source.Ensembl_Gene_ID.map(group_by_gene)
        if source.empty or mapped.isna().any():
            raise ValueError(f"Check protein-group mapping for {tag}")
        flags[tag] = flags.index.isin(mapped)
    flags = flags[flags.any(axis=1)].sort_index()
    flags.join(catalog.protein_group_label).to_csv(OUT / "three-paper-cta-membership.csv")

    fig, ax = plt.subplots(figsize=(8.0, 6.1))
    sets = [set(flags.index[flags[tag]]) for tag in PAPERS]
    diagram = venn3(
        sets,
        set_labels=[f"{name}\n{len(group):,} groups" for name, group in zip(PAPERS.values(), sets)],
        set_colors=("#df9c49", "#5699a8", "#9880ae"),
        alpha=0.72,
        ax=ax,
    )
    for label in diagram.set_labels:
        label.set(size=14, weight="bold", color="#243943")
    for label in diagram.subset_labels:
        if label is not None:
            label.set(size=16, weight="bold", color="#172e38")
    # The da Silva–Bruggeman lens is too narrow to hold a large label.
    narrow_lens = diagram.get_label_by_id("011")
    if narrow_lens is not None:
        ax.annotate(
            narrow_lens.get_text(),
            xy=narrow_lens.get_position(),
            xytext=(42, -8),
            textcoords="offset points",
            va="center",
            size=16,
            weight="bold",
            color="#172e38",
            arrowprops={"arrowstyle": "-", "color": "#425963"},
        )
        narrow_lens.set_visible(False)
    ax.set_title("CTA nominations in three published gene lists", size=18, pad=18, weight="bold")
    fig.savefig(OUT / "three-paper-cta-overlap.png", dpi=190, bbox_inches="tight", pad_inches=0.22)
    plt.close(fig)


def main():
    catalog = antigens.table("all", species="human").set_index("entity_id")
    if not catalog.index.is_unique:
        raise ValueError("Literature overlap requires one row per protein group")
    plot_three_papers(catalog)
    sources = pd.read_csv(SOURCES)
    eligible = set(sources.loc[sources.antigen_class.eq("CTA / cancer-germline"), "source_id"])
    members = catalog[
        ["protein_group_label", "category", "is_cancer_antigen", "is_reproductive_antigen"]
    ].copy()
    members["cta_nomination_source_ids"] = catalog.nomination_source_ids.map(
        lambda value: sorted(eligible.intersection(json.loads(value)))
    )
    members["literature_cta_nomination"] = members.cta_nomination_source_ids.astype(bool)
    ca, ra, literature = (
        members.is_cancer_antigen,
        members.is_reproductive_antigen,
        members.literature_cta_nomination,
    )
    if not (ca & ra).equals(catalog.category.eq("CTA")):
        raise ValueError("Released CTA membership must equal the CA and RA intersection")
    regions = members.groupby([ca, ra, literature]).size()
    members["cta_nomination_source_ids"] = members.cta_nomination_source_ids.map(json.dumps)
    members[ca | ra | literature].sort_index().to_csv(OUT / "literature-cta-overlap.csv")

    fig, ax = plt.subplots(figsize=(8.1, 6.3))
    ax.set_aspect("equal")
    ax.set_xlim(-2.4, 2.4)
    ax.set_ylim(-2.23, 1.97)
    ax.axis("off")
    ca_circle = Circle((-0.64, 0.40), 1.26, facecolor="#FAE7CF", edgecolor="#99540E")
    ra_circle = Circle((0.64, 0.40), 1.26, facecolor="#F1E7F4", edgecolor="#774E85")
    ax.add_patch(ca_circle)
    ax.add_patch(ra_circle)
    lens = Circle(ca_circle.center, ca_circle.radius, facecolor="#096A61", lw=0)
    ax.add_patch(lens)
    lens.set_clip_path(ra_circle)
    ax.add_patch(Circle((0, -0.60), 1.26, fill=False, ls="--", lw=2.3, edgecolor="#22394A"))
    for in_ca, in_ra, nominated, x, y in [
        (1, 0, 0, -1.14, 0.75),
        (0, 1, 0, 1.14, 0.75),
        (1, 1, 0, 0, 0.93),
        (1, 0, 1, -0.84, -0.25),
        (0, 1, 1, 0.84, -0.25),
        (1, 1, 1, 0, 0.08),
        (0, 0, 1, 0, -1.23),
    ]:
        n = regions.get((bool(in_ca), bool(in_ra), bool(nominated)), 0)
        ax.text(
            x,
            y,
            f"{n:,}",
            ha="center",
            va="center",
            size=17,
            weight="bold",
            color="white" if in_ca and in_ra else "#233E42",
        )
    ax.text(-1.75, 1.63, f"CA · {ca.sum():,}", color="#884706", ha="center", weight="bold", size=14)
    ax.text(1.75, 1.63, f"RA · {ra.sum():,}", color="#754580", ha="center", weight="bold", size=14)
    ax.text(0, -2.03, f"Literature nominations · {literature.sum():,}", ha="center", size=12)
    fig.suptitle(
        f"OncoRef CTA = CA ∩ RA   ·   {(ca & ra).sum():,} protein groups", weight="bold", size=16
    )
    fig.savefig(OUT / "literature-cta-overlap.png", dpi=180, bbox_inches="tight", pad_inches=0.16)
    plt.close(fig)


if __name__ == "__main__":
    main()
