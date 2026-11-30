"""Compare released CA and RA membership with curated human CTA nominations."""

import json
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import Circle

from oncoref import antigens

DOCS = Path(__file__).resolve().parents[1] / "docs"
OUT = DOCS / "antigen-whitepaper"
SOURCES = DOCS / "audits/target-selection-20261110/rebuild/summary/literature-sources.csv"


def main():
    catalog = antigens.table("all", species="human").set_index("entity_id")
    if not catalog.index.is_unique:
        raise ValueError("Literature overlap requires one row per protein group")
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
