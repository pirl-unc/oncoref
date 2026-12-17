# Licensed under the Apache License, Version 2.0.
"""Regression tests for centralized ProteinGroup resolution and API polish (#863-#868)."""

from __future__ import annotations

import json
import types

import pandas as pd
import pytest

import oncoref
from oncoref import (
    antigens,
    cta_literature,
    developmental,
    dog,
    human,
    mouse,
    species_policies,
    species_synonyms,
    species_target_selection,
    target_selection,
)
from oncoref.species import SpeciesDataGroup


def test_human_aliases_case_hyphens_and_versioned_ensembl_resolve_uniformly():
    expected_map = {
        "NY-ESO-1": "NY-ESO-1",
        "ny-eso-1": "NY-ESO-1",
        "CTAG1A": "NY-ESO-1",
        "CTAG1B": "NY-ESO-1",
        "LAGE-2": "NY-ESO-1",
        "ESO1": "NY-ESO-1",
        "ENSG00000184033.10": "NY-ESO-1",
        "LAGE-1": "CTAG2",
        "LAGE1": "CTAG2",
        "MAGE-A4": "MAGEA4",
        "magea4": "MAGEA4",
        "MAGE-A3": "MAGEA3",
        "KK-LC-1": "CT83",
        "CXorf61": "CT83",
        "Brachyury": "TBXT",
        "T": "TBXT",
        "Survivin": "BIRC5",
        "ESP-1": "PRSS21",
        "MART-1": "MLANA",
        "gp100": "PMEL",
        "prame": "PRAME",
    }
    explain_and_lit_subset = {
        "LAGE-1",
        "MAGE-A4",
        "ENSG00000184033.10",
        "KK-LC-1",
        "Survivin",
    }
    catalog = target_selection.results()
    for query, expected_name in expected_map.items():
        pgs = antigens.resolve(query, species="human")
        assert pgs, f"antigens.resolve({query!r}) returned empty"
        primary = pgs[0]
        assert isinstance(primary, antigens.ProteinGroup)
        assert primary.name == expected_name, (
            f"{query!r} resolved to {primary.name!r} (via {primary.matched_via}), expected {expected_name!r}"
        )

        # Packaged species results, target_selection, and developmental all agree
        psr = species_target_selection.packaged_species_results("human", query)
        assert not psr.empty and psr.iloc[0]["entity_id"] == primary.id

        ts = target_selection.results(query)
        assert not ts.empty and ts.iloc[0]["entity_id"] == primary.id

        dev = developmental.resolve_gene_queries([query], species="human")
        assert bool(dev.iloc[0]["matched"]) is True
        assert dev.iloc[0]["entity_id"] == primary.id

        if query in explain_and_lit_subset:
            exp = antigens.explain(query, species="human")
            assert exp["entity_id"] == primary.id
            assert exp["query"] == query
            assert exp["matched_via"] == primary.matched_via
            assert exp["protein_group"]["name"] == expected_name

            # cta_literature.current_attestations uses the same resolver when filtering a supplied catalog
            lit = cta_literature.current_attestations(query, catalog=catalog)
            if not lit.empty:
                assert primary.id in set(lit["entity_id"])


def test_dog_and_mouse_synonyms_and_all_ctas_resolve_cleanly():
    # Dog RefSeq/VGNC symbols previously unresolvable through packaged_species_results / explain (#863)
    for sym in ("LOC100856762", "SLC39A11", "SEPN1", "PRAME", "PASD1"):
        pgs = antigens.resolve(sym, species="dog")
        assert pgs, f"dog query {sym!r} failed to resolve"
        exp = antigens.explain(sym, species="dog")
        assert exp["entity_id"] == pgs[0].id
        assert exp["query"] == sym

    # All dog CTAs resolve cleanly by protein_group_label and member Ensembl ID
    dog_ctas = antigens.table("CTA", species="dog")
    assert len(dog_ctas) >= 98
    for lbl in dog_ctas["protein_group_label"].tolist():
        assert antigens.resolve(lbl, species="dog"), f"dog CTA {lbl!r} failed"

    # Mouse curated immunology & MGI synonyms previously missing due to absent symbol_index (#863)
    mouse_checks = {
        "P1A": "Trap1a",
        "p1a": "Trap1a",
        "Trap1a": "Trap1a",
        "Rhox2": "Rhox2a/Rhox2e",
        "4930539I12Rik": "Rhox2a/Rhox2e",
        "4933403O08Rik": "Tex16",
        "Tex16": "Tex16",
    }
    for query, expected in mouse_checks.items():
        pgs = antigens.resolve(query, species="mouse")
        assert pgs, f"mouse query {query!r} failed"
        assert any(p.name == expected for p in pgs), (
            f"mouse {query!r} -> {[p.name for p in pgs]}, expected {expected!r}"
        )

    # All mouse CTAs resolve cleanly
    mouse_ctas = antigens.table("CTA", species="mouse")
    assert len(mouse_ctas) == 194
    for lbl in mouse_ctas["protein_group_label"].tolist():
        assert antigens.resolve(lbl, species="mouse"), f"mouse CTA {lbl!r} failed"

    # Batch resolve_many returns a tidy DataFrame preserving order and unmatched rows
    batch = antigens.resolve_many(["LAGE-1", "Survivin", "NONEXISTENT_SYMBOL_XYZ"])
    assert list(batch["query"]) == ["LAGE-1", "Survivin", "NONEXISTENT_SYMBOL_XYZ"]
    assert list(batch["matched"]) == [True, True, False]
    assert list(batch["protein_group_name"]) == ["CTAG2", "BIRC5", ""]


def test_explain_surfaces_duplicate_protein_group_ambiguity():
    # Known duplicate protein_group_labels across distinct loci (#864)
    for sp, label in (("human", "DUSP13B"), ("mouse", "Fam90a1b"), ("mouse", "Tex16")):
        pgs = antigens.resolve(label, species=sp)
        assert len(pgs) >= 2
        exp = antigens.explain(label, species=sp)
        assert json.dumps(exp, allow_nan=False)
        assert exp["ambiguous"] is True
        assert exp["entity_id"] == pgs[0].id
        assert exp["other_matching_entity_ids"] == [p.id for p in pgs[1:]]
        assert len(exp["other_matching_protein_groups"]) == len(pgs) - 1

    # Unambiguous queries report ambiguous=False and empty other_matching_entity_ids
    prame = antigens.explain("PRAME", species="human")
    assert prame["ambiguous"] is False
    assert prame["other_matching_entity_ids"] == []
    assert prame["other_matching_protein_groups"] == []


def test_indexed_lookup_speed_and_subtract_peptide_index_caching(monkeypatch):
    # O(1) indexed resolution across all 335 human CTAs (#865, #874): verify structural caching
    cta_names = antigens.table("CTA", species="human")["protein_group_label"].tolist()
    _ = antigens.resolve(cta_names[0])
    idx_hits_before = oncoref.protein_groups.load_protein_group_index.cache_info().hits
    for nm in cta_names:
        assert antigens.resolve(nm)
    idx_hits_after = oncoref.protein_groups.load_protein_group_index.cache_info().hits
    assert idx_hits_after - idx_hits_before >= len(cta_names)

    _ = species_target_selection.packaged_species_results("human", cta_names[0])
    real_read_csv = pd.read_csv
    csv_reads = {"count": 0}

    def counting_read_csv(*args, **kwargs):
        csv_reads["count"] += 1
        return real_read_csv(*args, **kwargs)

    monkeypatch.setattr(pd, "read_csv", counting_read_csv)
    for nm in cta_names:
        assert not species_target_selection.packaged_species_results("human", nm).empty
    assert csv_reads["count"] == 0

    # Background PeptideIndex is cached across subtract() calls (#865)
    antigens._cached_peptide_index.cache_clear()
    bg_calls = {"count": 0}
    bg_df = pd.DataFrame({"gene_id": ["bg1"], "sequence": ["LLLLLLLLL"]})

    def fake_bg_sequences(*args, **kwargs):
        bg_calls["count"] += 1
        return bg_df

    monkeypatch.setattr(oncoref.antigen_sets, "sequences", fake_bg_sequences)
    monkeypatch.setattr(
        oncoref.antigen_sets,
        "_sequences",
        lambda rows, *a, **kw: pd.DataFrame(
            {"transcript_id": ["ENST_1"], "sequence": ["MAGEAFIRSTSEQ"]}
        ),
    )
    try:
        sub1 = antigens.subtract("MAGE-A4", species="human", lengths=[9])
        sub2 = antigens.subtract("LAGE-1", species="human", lengths=[9])
        assert not sub1.empty and not sub2.empty
        assert bg_calls["count"] == 1
    finally:
        antigens._cached_peptide_index.cache_clear()


def test_criteria_supported_directly_in_table_funnel_and_sequences(monkeypatch):
    crit = antigens.AntigenCriteria(enrichment_fold=20.0, min_tumor_samples=2)
    eval_res = antigens.evaluate("human", criteria=crit)
    expected_ctas = eval_res.select("CTA").proteins()

    tbl = antigens.table("CTA", species="human", criteria=crit)
    assert list(tbl["entity_id"]) == list(expected_ctas["entity_id"])
    assert len(tbl) < len(antigens.table("CTA", species="human"))

    fun = antigens.funnel("human", criteria=crit)
    cand_stage = fun.loc[fun["stage"].str.startswith("Candidate antigens"), "stage"].iloc[0]
    assert "20x H0" in cand_stage
    cta_remaining = int(
        fun.loc[fun["stage"].str.startswith("Cancer-Testis Antigens"), "remaining"].iloc[0]
    )
    assert cta_remaining == len(tbl)

    # Verify antigens.sequences() passes the criteria-evaluated subset without requiring external GTF/bundles
    seen_eids: list[str] = []

    def fake_sequences(rows, *args, **kwargs):
        seen_eids.extend(rows["entity_id"].astype(str).tolist())
        return pd.DataFrame(
            {
                "entity_id": rows["entity_id"].astype(str).tolist(),
                "sequence": ["MAGEASEQUENCE"] * len(rows),
            }
        )

    monkeypatch.setattr(oncoref.antigen_sets, "_sequences", fake_sequences)
    seqs = antigens.sequences("CTA", species="human", criteria=crit)
    assert not seqs.empty
    assert seen_eids == list(tbl["entity_id"])
    assert set(seqs["entity_id"]) == set(tbl["entity_id"])

    # Works symmetrically for dog and mouse
    for sp in ("dog", "mouse"):
        sp_crit = antigens.AntigenCriteria(enrichment_fold=25.0)
        sp_tbl = antigens.table("CTA", species=sp, criteria=sp_crit)
        sp_eval = antigens.evaluate(sp, criteria=sp_crit).select("CTA").proteins()
        assert list(sp_tbl["entity_id"]) == list(sp_eval["entity_id"])


def test_human_species_synonyms_and_cross_species_parity():
    for sp in ("human", "dog", "mouse"):
        idx = species_synonyms.load_species_synonyms(sp)
        via_species = oncoref.for_species(sp).references.sequence_synonyms()
        assert idx.species == sp
        assert via_species.species == sp
        assert idx.summary["canonical_pegs"] > 19_000

    hsyn = species_synonyms.load_species_synonyms("human")
    assert hsyn.summary["canonical_pegs"] == 19_893
    gid, eid, tier = hsyn.resolve_one("CTAG1A")
    assert gid == "ENSG00000268903" or gid == "ENSG00000184033" or gid is not None
    assert eid is not None
    assert tier == "canonical_symbol"

    gid_lage, eid_lage, _ = hsyn.resolve_one("LAGE-1")
    assert gid_lage is not None and eid_lage is not None

    gid_ver, eid_ver, tier_ver = hsyn.resolve_one("ENSG00000184033.10")
    assert gid_ver == "ENSG00000184033"
    assert eid_ver is not None
    assert tier_ver == "canonical_gene_id"


def test_api_polish_exports_and_disposable_max_tpm_aliases():
    assert isinstance(antigens, types.ModuleType)
    assert isinstance(human.antigens, SpeciesDataGroup)
    assert isinstance(dog.antigens, SpeciesDataGroup)
    assert isinstance(mouse.antigens, SpeciesDataGroup)

    assert "antigen_annotations" not in antigens.__all__
    for expected_export in ("ProteinGroup", "resolve", "resolve_many", "AntigenCriteria"):
        assert expected_export in antigens.__all__

    # disposable_max_tpm alias aligns SpeciesScreeningSpec and SpeciesThresholdConfig (#868)
    for sp in ("human", "dog", "mouse"):
        pol = species_policies.species_policy(sp)
        assert pol.thresholds.disposable_max_tpm == pol.thresholds.disposable_cap
        spec = pol.to_screening_spec()
        assert spec.disposable_max_tpm == spec.disposable_cap


def test_consistency_audit_criteria_parity_policy_ids_and_resolver_wiring(monkeypatch):
    from oncoref import antigen_sets, ca_only_review, developmental
    from oncoref.antigen_criteria import AntigenCriteria

    # 1. enrichment_fold < 10 agrees across evaluate(), table(criteria=), table(min_fold=), select()
    c5 = AntigenCriteria(enrichment_fold=5.0)
    ev5 = antigens.evaluate("human", criteria=c5)
    n_ev5 = int(ev5.catalog["is_cta"].astype(bool).sum())
    assert n_ev5 == 422
    assert len(antigens.table("CTA", criteria=c5)) == n_ev5
    assert len(antigens.table("CTA", min_fold=5.0)) == n_ev5
    assert len(ev5.select("CTA").proteins()) == n_ev5
    assert int(antigens.funnel(criteria=c5).iloc[-1]["remaining"]) == n_ev5

    # 2. Unsupported AntigenCriteria fields on dog/mouse fail loudly instead of silently no-oping
    for bad_crit in (
        AntigenCriteria(exempt_tissues={"liver"}),
        AntigenCriteria(disposable_tissues={"skin"}),
        AntigenCriteria(rare_cell_detection_pct=5.0),
    ):
        with pytest.raises(NotImplementedError):
            antigens.evaluate("dog", criteria=bad_crit)

    # 3. Non-human & custom selections preserve species/custom policy_id instead of hardcoding human
    dog_sel = antigen_sets.select("CTA", species="dog")
    assert dog_sel.metadata["catalog_policy_id"] == dog_sel.metadata["policy_id"]
    assert "species-screening-policy" in dog_sel.metadata["catalog_policy_id"]

    # 4. developmental_evidence() and ca_only_functional_review() resolve aliases via protein_groups
    assert not developmental.developmental_evidence("CTAG1B", species="human").empty
    assert not developmental.developmental_evidence("MAGE-A4", species="human").empty
    assert not developmental.developmental_evidence("Tbxt", species="mouse").empty
    assert not developmental.developmental_evidence("plac1", species="mouse").empty
    assert not ca_only_review.ca_only_functional_review("galp").empty
    assert not ca_only_review.ca_only_functional_review("ENSG00000197487.5").empty

    # 5. RA-*-only, sequences("CTA-G"), explain(criteria=), entity_id column, and top-level exports
    ra_m_only = antigens.table("RA-M-only", species="human")
    assert len(ra_m_only) == 135
    assert (ra_m_only["sex_restriction_code"] == "RA-M-only").all()
    monkeypatch.setattr(
        oncoref.antigen_sets,
        "_sequences",
        lambda rows, *a, **kw: pd.DataFrame(
            {
                "entity_id": rows["entity_id"].astype(str).tolist(),
                "sequence": ["MAGEASEQUENCE"] * len(rows),
            }
        ),
    )
    seqs_g = antigens.sequences("CTA-G", species="human")
    assert not seqs_g.empty
    assert len(seqs_g) == len(antigens.table("CTA-G", species="human"))
    exp_strict = antigens.explain(
        "PRAME", criteria=AntigenCriteria(tissue_max_tpm={"adrenal gland": 5.0})
    )
    assert exp_strict["category"] == "Unsafe"
    resolved_df = antigens.resolve_many(["NY-ESO-1", "MAGE-A4"], species="human")
    assert "entity_id" in resolved_df.columns
    assert hasattr(oncoref, "antigen_criteria")
    assert hasattr(oncoref, "protein_groups")
    assert callable(human.host_exposure)
    assert callable(human.screening_sources)


def test_issue_918_nomination_aliases_match_cta_snapshot_and_skip_full_snapshot_build(monkeypatch):
    from oncoref import human_cta_snapshot, protein_groups, reference_identity, species_antigens

    # Lightweight nomination_aliases() must match cta_snapshot().candidates() identically across all 3 species
    for sp in ("human", "dog", "mouse"):
        snap = species_antigens.cta_snapshot(sp)
        expected = tuple((c["id"], c["label"], tuple(c["gene_ids"])) for c in snap.candidates())
        assert species_antigens.nomination_aliases(sp) == expected

    # Building ProteinGroupIndex must never construct or validate CTAEvidenceSnapshot (#918)
    def _forbid(*args, **kwargs):
        raise AssertionError("load_protein_group_index must not invoke cta_snapshot")

    monkeypatch.setattr(species_antigens, "cta_snapshot", _forbid)
    monkeypatch.setattr(human_cta_snapshot, "human_cta_snapshot", _forbid)
    protein_groups.load_protein_group_index.cache_clear()
    try:
        for sp, query, expected_name in (
            ("human", "NY-ESO-1", "NY-ESO-1"),
            ("dog", "PRAME", "PRAME"),
            ("mouse", "P1A", "Trap1a"),
        ):
            hits = antigens.resolve(query, species=sp)
            assert hits and hits[0].name == expected_name
    finally:
        protein_groups.load_protein_group_index.cache_clear()

    # Fast-path validators in reference_identity preserve exact rejection semantics
    for bad in ("", " lead", "trail ", "bad\x00char", "bad\nline", "bad\x7fdel", 123):
        with pytest.raises(ValueError):
            reference_identity._label(bad, "field")
    cyclic: dict = {}
    cyclic["self"] = cyclic
    assert reference_identity._json_value(cyclic) is False
    assert reference_identity._json_value({"x": float("nan")}) is False
    assert reference_identity._json_value({"x": float("inf")}) is False
    assert reference_identity._json_value({1: "non-string-key"}) is False
    assert reference_identity._json_value({"ok": [1, 2.5, True, None, "txt"]}) is True
