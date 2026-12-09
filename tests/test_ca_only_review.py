"""Tests for the 66-protein CA-only functional biology & adult micro-niche review."""

from __future__ import annotations

import oncoref
from oncoref import ca_only_review, human, target_selection


def test_ca_only_functional_review_integrity_and_counts():
    meta = ca_only_review.ca_only_review_metadata()
    df = ca_only_review.ca_only_functional_review()
    assert len(df) == meta["total_reviewed_proteins"] == 66
    assert df["entity_id"].is_unique
    assert df["protein_group_label"].is_unique
    assert set(df["adjudication_disposition"]) == set(ca_only_review.CA_ONLY_DISPOSITIONS)
    assert set(df["functional_class"]) == set(ca_only_review.CA_ONLY_FUNCTIONAL_CLASSES)
    assert df["primary_citations"].str.len().gt(5).all()
    assert df["primary_urls"].str.startswith("https://").all()
    assert df["molecular_function_summary"].str.len().gt(25).all()

    counts = df["adjudication_disposition"].value_counts().to_dict()
    assert counts == {
        "retained_ca_only": 53,
        "adjudicated_unsafe_adult_human": 7,
        "adjudicated_review_niche_or_paralog": 6,
    }

    adj = human.ca_only_niche_adjudications()
    assert len(adj) == 13
    summary = human.ca_only_class_summary()
    assert int(summary["n_proteins"].sum()) == 66


def test_ca_only_adjudications_match_active_human_catalog():
    cat = target_selection.results().set_index("entity_id")
    df = oncoref.ca_only_review.ca_only_functional_review()

    dev_promoted_to_cta = {
        "AMELX",
        "DCAF8L1",
        "FAM90A7",
        "HOXB1",
        "LIPJ",
        "PGAM4",
        "PKDREJ",
        "PRDM9",
        "PRR20A/B/C/D/E",
        "PRR23C",
        "RBMY1B",
        "RBMY1E",
        "ZNF705D",
    }
    for r in df.itertuples(index=False):
        got_cls = cat.loc[r.entity_id, "classification"]
        expected_cls = (
            "CTA"
            if r.protein_group_label in dev_promoted_to_cta
            else r.post_adjudication_classification
        )
        assert got_cls == expected_cls, r.protein_group_label
        assert cat.loc[r.entity_id, "ca_only_review_disposition"] == r.adjudication_disposition
        assert cat.loc[r.entity_id, "ca_only_functional_class"] == r.functional_class

    galp = ca_only_review.ca_only_functional_review("GALP").iloc[0]
    assert galp["post_adjudication_classification"] == "Unsafe"
    assert "39910309" in galp["primary_citations"]

    ocm2 = ca_only_review.ca_only_functional_review("OCM2").iloc[0]
    assert ocm2["post_adjudication_classification"] == "Other:Review"
    assert int(ocm2["safe_2mm_9mers"]) == 0

    csag3 = ca_only_review.ca_only_functional_review("CSAG3").iloc[0]
    assert csag3["post_adjudication_classification"] == "Cancer Antigen only"
    assert csag3["functional_class"] == "sub_10x_ctx_cancer_germline_paralog"

    # Zero empty string columns for tumor cancer codes & reproductive context, and exact 9-mer parity
    assert df["tumor_top_cancer_code"].astype(str).str.len().gt(0).all()
    assert df["qualifying_cancer_codes"].astype(str).str.len().gt(0).all()
    assert df["reproductive_top_context"].astype(str).str.len().gt(0).all()
    for col in (
        "uniprot_accession",
        "reproductive_top_context",
        "tumor_top_cancer_code",
        "qualifying_cancer_codes",
        "hpa_v25_top_cell_ncpm",
        "home_panel_735_highlight",
    ):
        assert df[col].isna().sum() == 0, col

    non_unsafe = df[df["post_adjudication_classification"].ne("Unsafe")]
    for r in non_unsafe.itertuples(index=False):
        assert int(r.exact_unique_9mers) == int(cat.loc[r.entity_id, "exact_unique_9mers"]), (
            r.protein_group_label
        )
        assert int(r.safe_2mm_9mers) == int(cat.loc[r.entity_id, "safe_2mm_9mers"]), (
            r.protein_group_label
        )

    from pathlib import Path

    audit_md = (
        Path(__file__).resolve().parents[1]
        / "docs/audits/ca-only-functional-review-20261127/index.md"
    ).read_text(encoding="utf-8")
    assert "``" not in audit_md
