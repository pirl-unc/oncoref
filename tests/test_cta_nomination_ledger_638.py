"""Tests for the 2,540-gene CTA nomination completeness ledger and unmapped guards (#638)."""

from __future__ import annotations

import csv
import gzip
from pathlib import Path

import build_cta_nomination_ledger as builder

import oncoref
from oncoref import cta_nomination_ledger, human
from oncoref.audit_archive import audit_path

ROOT = Path(__file__).resolve().parents[1]
NOV29_ADJ_CSV = audit_path("cta-nomination-adjudications-20261129/adjudications.csv")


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

    ft = summary["full_text_access"]
    assert sum(ft["review_depth_counts"].values()) == 2540
    assert (
        ft["genes_with_full_text_or_structured_section"]
        + ft["genes_with_abstract_only_or_annotation"]
        + ft["genes_with_functional_literature_review"]
        + ft["genes_with_carried_forward_or_antibody_review"]
        + ft["genes_with_nomination_and_atlas_only"]
        + ft["genes_with_source_flags_only"]
        == 2540
    )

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

    # Multi-gene PEG PRR20A-E links symmetrically to ca_only_review via pipe-delimited member_gene_ids.
    for prr_sym in ("PRR20A", "PRR20B", "PRR20C", "PRR20D", "PRR20E"):
        prr = cta_nomination_ledger.nomination_ledger(prr_sym).iloc[0]
        assert bool(prr["has_ca_only_functional_review"]) is True
        assert prr["adjudication_status"] == "adjudicated_functional_review"
        assert prr["review_depth"] == "functional_literature_review"

    # Clinical TCR-T / ImmTAC benchmark & product regimens link strictly by Ensembl gene_id.
    ctag1b = cta_nomination_ledger.nomination_ledger("ENSG00000184033").iloc[0]
    assert ctag1b["symbol"] == "CTAG1B"
    assert ctag1b["clinical_trial_regimen_ids"] == ["ny_eso_1_1g4_c259", "ny_eso_1_tbi1301"]
    magea4 = cta_nomination_ledger.nomination_ledger("ENSG00000147381").iloc[0]
    assert magea4["clinical_trial_regimen_ids"] == ["magea4_afami_cel"]
    magea3 = cta_nomination_ledger.nomination_ledger("ENSG00000221867").iloc[0]
    assert magea3["clinical_trial_regimen_ids"] == [
        "magea3_a1_titin",
        "magea3_a2_neuro",
        "magea3_dp4_6f9",
    ]
    assert int(df["clinical_trial_regimen_ids"].map(bool).sum()) == 13

    # Every row in the 459-gene primary adjudication table matches nomination_ledger() 1:1.
    by_gid = df.set_index("gene_id")
    with NOV29_ADJ_CSV.open(encoding="utf-8", newline="") as handle:
        nov29_rows = list(csv.DictReader(handle))
    assert len(nov29_rows) == 459
    for r in nov29_rows:
        lrow = by_gid.loc[r["gene_id"]]
        assert lrow["adjudication_status"] == r["adjudication_status"]
        assert lrow["review_depth"] == r["review_depth"]
        if str(r.get("adjudicated_change_proposed", "")).strip().lower() == "true":
            assert lrow["adjudicated_proposed_category"] == r["adjudicated_proposed_category"]
        else:
            assert lrow["adjudicated_proposed_category"] == lrow["current_category"]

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

    cres = cta_nomination_ledger.alias_collisions("CRES")
    assert len(cres) == 1
    assert cres.iloc[0]["primary_symbol"] == "CST8"
    assert cres.iloc[0]["colliding_symbols"] == ["CST3"]

    trim49 = cta_nomination_ledger.alias_collisions("TRIM49")
    assert len(trim49) == 1
    assert "TRIM49D2" in trim49.iloc[0]["colliding_symbols"]


def test_checked_in_cta_nomination_ledger_reproduces():
    built = builder.build_ledger()
    assert built["summary"] == cta_nomination_ledger.nomination_completeness_summary()
    assert builder.canonical_ledger_bytes(built) == gzip.decompress(
        builder.DEFAULT_OUTPUT.read_bytes()
    )


def test_pending_reviews_follow_release_ids_in_catalog_explorer_and_exports():
    import json
    import re

    import pandas as pd

    from oncoref import antigens, target_selection

    reviews = cta_nomination_ledger.nomination_ledger()
    pending = reviews[reviews.adjudicated_change_proposed].set_index("entity_id")
    actual = antigens.table("all").set_index("entity_id")
    expected = actual[actual.pending_review_category.ne("")]
    assert set(expected.index) == set(pending.index)
    for eid, row in pending.iterrows():
        call = actual.loc[eid]
        assert call.category == row.current_category
        assert call.pending_review_category == row.adjudicated_proposed_category
        assert call.pending_review_reason == row.limitations_and_controls
        assert call.pending_review_date == "2026-11-29"
        assert call.pending_review_sources == "|".join(row.reviewed_source_urls)
    assert antigens.explain("TRIM49")["pending_review_category"] == "Unsafe"
    assert antigens.explain("TRIM49D2")["pending_review_category"] == ""
    cols = ["category", *cta_nomination_ledger.REVIEW_FIELDS]
    source = target_selection.results().set_index("entity_id")
    pd.testing.assert_frame_equal(source[cols].sort_index(), actual[cols].sort_index())
    html = (ROOT / "docs/antigen-explorer.html").read_text()
    match = re.search(
        r'<script id="explorerData" type="application/json">(.*?)</script>', html, re.S
    )
    payload = json.loads(match[1])
    explorer = {r["eid"]: r for r in payload["human"]["rows"] if r.get("pending_review_category")}
    assert set(explorer) == set(pending.index)
    for eid, record in explorer.items():
        assert record["cat"] == actual.loc[eid, "category"]
        for col in cta_nomination_ledger.REVIEW_FIELDS:
            assert record[col] == actual.loc[eid, col]
    for name in ("tumor-ranks", "sex-restricted-antigens", "studied-proteins"):
        exported = pd.read_csv(ROOT / f"docs/antigen-whitepaper/{name}.csv", keep_default_na=False)
        assert set(cols) <= set(exported)
        pd.testing.assert_frame_equal(
            exported.set_index("entity_id")[cols],
            actual.loc[exported.entity_id, cols],
            check_dtype=False,
        )
