"""Tests for the 2,540-gene CTA nomination completeness ledger and unmapped guards (#638)."""

from __future__ import annotations

import gzip

import build_cta_nomination_ledger as builder

import oncoref
from oncoref import cta_nomination_ledger, human


def test_cta_nomination_ledger_reexports_and_summary_invariants():
    assert oncoref.cta_nomination_ledger is cta_nomination_ledger
    assert human.cta_nomination_ledger is cta_nomination_ledger
    assert human.cta_nomination_adjudications is cta_nomination_ledger.nomination_ledger
    assert human.cta_unmapped_nominations is cta_nomination_ledger.unmapped_nominations
    assert human.cta_alias_collisions is cta_nomination_ledger.alias_collisions
    assert (
        human.cta_nomination_completeness_summary
        is cta_nomination_ledger.nomination_completeness_summary
    )

    summary = cta_nomination_ledger.nomination_completeness_summary()
    assert summary["mapped_nominations"] == 2540
    assert summary["unmapped_nomination_rows"] == 140
    assert summary["surrogate_paralog_mappings"] == 0

    search = summary["search_completeness"]
    assert search["genes_searched"] == 2540
    assert search["total_queries"] == 6013
    assert search["failed_queries"] == 0
    assert search["truncated_queries"] == 1688
    assert search["genes_with_no_hits_in_either_topic_query"] == 160
    assert search["zero_hits_not_safety_evidence"] is True

    adj = summary["adjudication_completion"]
    assert (
        adj["individually_adjudicated_genes"]
        + adj["excluded_by_quantitative_normal_screen"]
        + adj["unassessed_pending_primary_adjudication"]
        == 2540
    )
    assert adj["individually_adjudicated_genes"] == 754
    assert adj["excluded_by_quantitative_normal_screen"] == 1786
    assert adj["unassessed_pending_primary_adjudication"] == 0
    assert adj["non_unsafe_adjudication_complete"] is True
    assert adj["issue_638_complete"] is True

    cats = summary["category_reconciliation"]
    assert cats["oct25_categories"] == {"Unsafe": 1580, "Neither": 561, "CTA": 399}
    assert cats["oct25_proposed_categories"] == {"Unsafe": 1585, "Neither": 564, "CTA": 391}
    assert sum(cats["current_categories"].values()) == 2540
    assert sum(cats["adjudicated_proposed_categories"].values()) == 2540
    assert cats["adjudicated_changes_proposed"] == 8


def test_mapped_ledger_preserves_separate_memberships_and_primary_adjudications():
    df = cta_nomination_ledger.nomination_ledger()
    assert len(df) == 2540
    assert df["gene_id"].is_unique
    assert df["limitations_and_controls"].astype(bool).all()
    assert df["reconsideration_evidence"].astype(bool).all()

    abcc11 = cta_nomination_ledger.nomination_ledger("ABCC11").iloc[0]
    assert abcc11["gene_id"] == "ENSG00000121270"
    assert abcc11["oct25_category"] == "CTA"
    assert abcc11["oct25_proposed_category"] == "Unsafe"
    assert bool(abcc11["oct25_change_proposed"]) is True
    assert abcc11["current_category"] == "Unsafe"
    assert abcc11["adjudication_status"] == "adjudicated_primary_literature"

    for boundary_sym in ("ROPN1", "TDRD1", "BRDT", "HORMAD1", "DAZL", "FOXR2", "XAGE5", "CTAG2"):
        row = cta_nomination_ledger.nomination_ledger(boundary_sym).iloc[0]
        assert bool(row["boundary_flag"]) is True
        assert row["adjudication_status"] != "unassessed_pending_primary_adjudication"

    # Multi-gene PEG PRR20A-E links to ca_only_review via JSON-list member_gene_ids parsing.
    for prr_sym in ("PRR20A", "PRR20B", "PRR20C", "PRR20D", "PRR20E"):
        prr = cta_nomination_ledger.nomination_ledger(prr_sym).iloc[0]
        assert bool(prr["has_ca_only_functional_review"]) is True

    # Newly discovered primary-paper safety proposals stay distinct from current_category.
    trim49 = cta_nomination_ledger.nomination_ledger("TRIM49").iloc[0]
    assert trim49["current_category"] == "CTA"
    assert trim49["adjudicated_proposed_category"] == "Unsafe"
    assert bool(trim49["adjudicated_change_proposed"]) is True
    assert trim49["review_depth"] == "full_text_or_structured_section"

    pending = cta_nomination_ledger.nomination_ledger(
        adjudication_status="unassessed_pending_primary_adjudication"
    )
    assert pending.empty


def test_unmapped_nominations_and_alias_collision_guards():
    mapped_ids = set(cta_nomination_ledger.nomination_ledger()["gene_id"])
    unmapped = cta_nomination_ledger.unmapped_nominations()
    assert len(unmapped) == 140
    assert (unmapped["included_in_mapped_2540"] == False).all()  # noqa: E712
    assert (unmapped["surrogate_paralog_mapping"] == False).all()  # noqa: E712

    symbols = set(unmapped["source_symbol"].dropna())
    assert {"BAGE", "GAGE2B", "GAGE2", "PRY2"} <= symbols
    bage = cta_nomination_ledger.unmapped_nominations("Boel1995_BAGE")
    assert len(bage) == 1
    assert bage.iloc[0]["source_gene_id"] == "574"
    assert bage.iloc[0]["unmapped_reason"] == "multi_copy_family_locus_unresolved"
    # Ensure BAGE2 (ENSG00000187268) did not silently absorb Boel1995_BAGE.
    assert "ENSG00000187268" in mapped_ids
    bage2 = cta_nomination_ledger.nomination_ledger("ENSG00000187268").iloc[0]
    assert "Boel1995_BAGE" not in bage2["nomination_sources"]

    mrp8 = cta_nomination_ledger.alias_collisions("MRP8")
    assert len(mrp8) == 1
    assert mrp8.iloc[0]["primary_symbol"] == "ABCC11"
    assert mrp8.iloc[0]["colliding_symbols"] == ["S100A8"]
    assert cta_nomination_ledger.alias_collisions("S100A8").iloc[0]["alias"] == "MRP8"


def test_checked_in_cta_nomination_ledger_reproduces():
    built = builder.build_ledger()
    assert built["summary"] == cta_nomination_ledger.nomination_completeness_summary()
    assert builder.canonical_ledger_bytes(built) == gzip.decompress(
        builder.DEFAULT_OUTPUT.read_bytes()
    )
