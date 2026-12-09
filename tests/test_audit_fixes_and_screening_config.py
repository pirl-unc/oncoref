"""Regression tests for audit issues #854-#859 and parameterizable ScreeningConfig API."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

from oncoref import (
    antigens,
    curation,
    human,
    human_screening_inputs,
    repeat_family_equivalence,
    species_target_selection,
    target_selection,
)
from oncoref.screening_config import DEFAULT_SCREENING_CONFIG, ScreeningConfig
from oncoref.species import resolve_species
from oncoref.species_policies import species_policy


def _one_protein_inputs(
    *,
    enrichment_fold: float = 10.0,
    detection_floor: float = 1.0,
    normal_tpm: float = 1.0,
    tumor_tpm: float = 15.0,
    repro_tpm: float | None = 15.0,
    dev_umi: pd.DataFrame | None = None,
    config: ScreeningConfig | None = None,
):
    ref = species_policy("human").primary_reference
    spec = species_target_selection.SpeciesScreeningSpec(
        species=resolve_species("human"),
        reference=ref,
        policy_id=target_selection.POLICY_ID,
        comparison_id="test.comp.v1",
        comparability_reference="test.ref.v1",
        comparison_unit="TPM",
        required_normal_contexts=frozenset({"brain"}),
        enrichment_fold=enrichment_fold,
        detection_floor=detection_floor,
        config=config,
    )
    proteins = pd.DataFrame(
        [
            {
                "entity_id": "test",
                "protein_group_label": "TEST1",
                "member_gene_ids": json.dumps(["ENSG00000000001"]),
                "representative_gene_id": "ENSG00000000001",
                "member_count": 1,
                "representative_sequence_sha256s": "[]",
                "identity_translation_pass": True,
                "required_coverage_complete": True,
                "unresolved_evidence": False,
                "readthrough_locus": False,
                "nested_unqualified": False,
                "unsafe_sequence_overlap_pct": 0.0,
                "disposable_max_ntpm": 0.0,
                "developmental_mean_tpm": float("nan"),
                "home_tissue": "",
                "home_tissue_unmeasured": False,
                "published_nomination": False,
            }
        ]
    )
    normals = pd.DataFrame(
        [
            {
                "entity_id": "test",
                "source_id": "norm_panel",
                "context_id": "brain",
                "tissue": "brain",
                "scope": "normal",
                "value": normal_tpm,
                "comparison_id": "test.comp.v1",
                "unit": "TPM",
                "qc_pass": True,
                "identity_resolved": True,
            }
        ]
    )
    tumors = pd.DataFrame(
        [
            {
                "entity_id": "test",
                "source_id": "tum_panel",
                "sample_id": "S1",
                "participant_id": "P1",
                "cancer_code": "LUAD",
                "value": tumor_tpm,
                "comparison_id": "test.comp.v1",
                "unit": "TPM",
                "qc_pass": True,
                "identity_resolved": True,
            }
        ]
    )
    repro = (
        pd.DataFrame(
            [
                {
                    "entity_id": "test",
                    "source_id": "rep_panel",
                    "sample_id": "R1",
                    "participant_id": "RP1",
                    "scope": "reproductive",
                    "compartment": "testis",
                    "source_context": "testis",
                    "value": repro_tpm,
                    "comparison_id": "test.comp.v1",
                    "unit": "TPM",
                    "qc_pass": True,
                    "identity_resolved": True,
                }
            ]
        )
        if repro_tpm is not None
        else None
    )
    return species_target_selection.evaluate_species_catalog(
        spec,
        proteins,
        comparison_normals=normals,
        comparison_tumors=tumors,
        comparison_reproductive=repro,
        comparison_developmental_umi_cpm=dev_umi,
    )


def test_issue_854_developmental_umi_requires_explicit_contract_and_support():
    # 1. Two-column reproduction must be rejected at the input boundary (never default to 100% / True)
    bare = pd.DataFrame([{"entity_id": "test", "value": 12.0}])
    with pytest.raises(ValueError, match="explicit support columns"):
        _one_protein_inputs(repro_tpm=None, dev_umi=bare)

    # 2. Complete schema with inadequate support (low detection, 0 replicates, or False flag) fails closed
    for bad_row in (
        {
            "entity_id": "test",
            "source_id": "src1",
            "unit": "UMI-CPM",
            "compartment": "embryo",
            "value": 50.0,
            "detection_pct": 5.0,
            "n_replicates_at_10x": 2,
            "qualifies_cell_supported": True,
        },
        {
            "entity_id": "test",
            "source_id": "src1",
            "unit": "UMI-CPM",
            "compartment": "embryo",
            "value": 50.0,
            "detection_pct": 80.0,
            "n_replicates_at_10x": 0,
            "qualifies_cell_supported": True,
        },
        {
            "entity_id": "test",
            "source_id": "src1",
            "unit": "UMI-CPM",
            "compartment": "embryo",
            "value": 50.0,
            "detection_pct": 80.0,
            "n_replicates_at_10x": 2,
            "qualifies_cell_supported": False,
        },
        {
            "entity_id": "test",
            "source_id": "",
            "unit": "UMI-CPM",
            "compartment": "embryo",
            "value": 50.0,
            "detection_pct": 80.0,
            "n_replicates_at_10x": 2,
            "qualifies_cell_supported": True,
        },
        {
            "entity_id": "test",
            "source_id": "src1",
            "unit": "TPM",
            "compartment": "embryo",
            "value": 50.0,
            "detection_pct": 80.0,
            "n_replicates_at_10x": 2,
            "qualifies_cell_supported": True,
        },
    ):
        res_bad = _one_protein_inputs(repro_tpm=None, dev_umi=pd.DataFrame([bad_row]))
        row = res_bad.catalog.iloc[0]
        assert row["classification"] != "CTA"
        assert row["reproductive_evidence"] != "qualifies"

    # 3. Qualifying source-backed UMI-CPM observation admits CTA with full route provenance
    good = pd.DataFrame(
        [
            {
                "entity_id": "test",
                "source_id": "xu_GSE157329",
                "unit": "UMI-CPM",
                "compartment": "embryo",
                "value": 222.8,
                "detection_pct": 71.4,
                "n_replicates_at_10x": 1,
                "qualifies_cell_supported": True,
                "top_context": "dI4 (n=21)",
            }
        ]
    )
    res_good = _one_protein_inputs(repro_tpm=None, dev_umi=good)
    row = res_good.catalog.iloc[0]
    assert row["classification"] == "CTA"
    assert row["reproductive_qualifying_route"] == "developmental_umi_cpm"
    assert row["reproductive_qualifying_source"] == "xu_GSE157329"
    assert "dI4 (n=21)" in row["reproductive_supported_context"]

    # 4. Human developmental TPM adapter carries real summary fields (zero synthetic cells=25/10)
    inputs = human_screening_inputs.build_human_screening_inputs()
    rep_df = inputs["comparison_reproductive"]
    pregraded = rep_df[rep_df.get("pregraded_summary", False).fillna(False).astype(bool)]
    assert not pregraded.empty
    assert not pregraded["participant_id"].astype(str).str.endswith(":replicated").any()
    assert "detection_pct" in pregraded.columns and pregraded["detection_pct"].ge(10.0).all()


def test_issue_857_enrichment_threshold_and_floor_are_consistent_across_routes():
    # 15x evidence with 20x configured threshold must NOT qualify as CTA (reproduces #857)
    res20 = _one_protein_inputs(
        enrichment_fold=20.0, normal_tpm=1.0, tumor_tpm=15.0, repro_tpm=15.0
    )
    row20 = res20.catalog.iloc[0]
    assert row20["classification"] == "Other:Expression"
    assert row20["cancer_evidence"] == "does_not_qualify"
    assert row20["reproductive_evidence"] == "does_not_qualify"
    assert row20["reproductive_qualifying_compartments"] == ""
    assert res20.spec.policy_id != target_selection.POLICY_ID

    # Exact boundary 20.0x evidence at 20x threshold qualifies cleanly in both compartments
    res20_exact = _one_protein_inputs(
        enrichment_fold=20.0, normal_tpm=1.0, tumor_tpm=20.0, repro_tpm=20.0
    )
    row20_exact = res20_exact.catalog.iloc[0]
    assert row20_exact["classification"] == "CTA"
    assert row20_exact["cancer_evidence"] == "qualifies"
    assert row20_exact["reproductive_evidence"] == "qualifies"
    assert row20_exact["reproductive_qualifying_compartments"] == "testis"

    # Custom denominator floor=2.0 with 10x threshold requires >= 20.0 TPM
    res_floor_fail = _one_protein_inputs(
        enrichment_fold=10.0, detection_floor=2.0, normal_tpm=0.5, tumor_tpm=15.0, repro_tpm=15.0
    )
    assert res_floor_fail.catalog.iloc[0]["classification"] == "Other:Expression"
    res_floor_pass = _one_protein_inputs(
        enrichment_fold=10.0, detection_floor=2.0, normal_tpm=0.5, tumor_tpm=20.0, repro_tpm=20.0
    )
    assert res_floor_pass.catalog.iloc[0]["classification"] == "CTA"


def test_issue_858_human_policy_switches_resolve_once_and_identify_ablations(monkeypatch):
    released = human_screening_inputs.human_screening_spec()
    no_dev = human_screening_inputs.human_screening_spec(include_developmental_and_placental=False)
    assert released.policy_id == target_selection.POLICY_ID
    assert no_dev.policy_id != target_selection.POLICY_ID
    assert no_dev.comparison_id != released.comparison_id

    # Extra tumor observations do not silently turn on unrelated default layers
    rp_extra_only = human_screening_inputs.resolve_human_policy(
        include_home_panels=False,
        include_adjudications=False,
        include_737_cohorts=False,
        include_multiplex_bleed_qc=False,
        include_nuclear_spillover_qc=False,
        include_clinical_clearances=False,
        include_repeat_family_equivalence=False,
        include_assay_boundary_fixes=False,
        has_extra_tumor_observations=True,
    )
    assert not rp_extra_only.include_developmental_and_placental
    assert not rp_extra_only.include_ca_only_niche_adjudications
    assert rp_extra_only.policy_id != target_selection.POLICY_ID
    assert rp_extra_only.policy_id != target_selection.BASELINE_2026_11_20_POLICY_ID

    # Missing enabled sidecar file raises FileNotFoundError instead of silently skipping
    class _FakePath:
        def joinpath(self, *_args):
            return self

        def is_file(self) -> bool:
            return False

    monkeypatch.setattr(human_screening_inputs, "files", lambda _pkg: _FakePath())
    with pytest.raises(FileNotFoundError, match=r"ca-only-functional-review\.csv"):
        human_screening_inputs.build_human_screening_inputs(
            include_home_panels=False,
            include_adjudications=False,
            include_737_cohorts=False,
            include_multiplex_bleed_qc=False,
            include_nuclear_spillover_qc=False,
            include_clinical_clearances=False,
            include_repeat_family_equivalence=False,
            include_assay_boundary_fixes=False,
            include_ca_only_niche_adjudications=True,
        )


def test_issue_855_scoped_clearances_preserve_unrelated_baseline_findings():
    # Inject an unrelated second baseline Unsafe finding on PLAC1, MAGEB6, CSN2, and CTAG2
    base = target_selection._baseline_2026_11_20_frame().copy()
    by_lbl = base.set_index("protein_group_label")
    for sym, injected in (
        ("PLAC1", "Established rare normal-cell RNA | Normal bulk"),
        ("MAGEB6", "HPA normal protein | Normal bulk"),
        ("CSN2", "HPA tissue clusters | HPA normal protein"),
        ("CTAG2", "Normal bulk"),
    ):
        eid = str(by_lbl.loc[sym, "entity_id"])
        mask = base["entity_id"].eq(eid)
        base.loc[mask, "category"] = "Unsafe"
        base.loc[mask, "Unsafe_reasons"] = injected

    res = human_screening_inputs.evaluate_human_catalog(baseline_frame=base)
    cat = res.catalog.set_index("protein_group_label")
    for sym, expected_surviving in (
        ("PLAC1", "Normal bulk"),
        ("MAGEB6", "Normal bulk"),
        ("CSN2", "HPA normal protein"),
        ("CTAG2", "Normal bulk"),
    ):
        assert cat.loc[sym, "classification"] == "Unsafe"
        assert expected_surviving in str(cat.loc[sym, "Unsafe_reasons"])

    # Structured repeat-family host measurement supersession replaces literal PEG-ID exclusions
    sup = repeat_family_equivalence.superseded_host_measurements()
    assert ("PEG:480888ecf4b591dc9c7f", "hpa_single_cell_tissue") in sup


def test_issue_856_full_19893_evaluator_to_packaged_status_and_route_parity():
    pkg = target_selection.results().set_index("entity_id")
    ev_res = human.evaluate_integrated_catalog()
    ev = ev_res.catalog.set_index("entity_id").reindex(pkg.index)

    for col in (
        "classification",
        "category",
        "is_cta",
        "is_cancer_antigen",
        "is_reproductive_antigen",
        "cancer_evidence",
        "reproductive_evidence",
        "rare_cell_status",
        "reproductive_qualifying_route",
        "reproductive_qualifying_source",
    ):
        assert (pkg[col].fillna("").astype(str) == ev[col].fillna("").astype(str)).all(), (
            f"Parity mismatch in column {col!r}"
        )

    # AMY1A/B/C is unassessed in both packaged catalog and evaluator
    amy_pkg = pkg[pkg["protein_group_label"].eq("AMY1A/B/C")].iloc[0]
    amy_ev = ev[ev["protein_group_label"].eq("AMY1A/B/C")].iloc[0]
    assert amy_pkg["cancer_evidence"] == amy_ev["cancer_evidence"] == "unassessed"
    assert amy_pkg["reproductive_evidence"] == amy_ev["reproductive_evidence"] == "unassessed"

    # Evaluator records resolved_policy and supplied_inputs metadata
    assert ev_res.summary["resolved_policy"]["mode"] == "released"
    assert ev_res.summary["resolved_policy"]["policy_id"] == target_selection.POLICY_ID


def test_issue_859_single_catalog_writer_in_curation_manifest():
    manifest = curation.manifest()
    steps = manifest["steps"]
    assert steps["catalog"]["argv"] == ["scripts/promote_integrated_human_catalog.py"]
    assert "developmental_evidence" in set(steps["catalog"]["needs"])
    assert "host_exposure" not in steps
    order = curation.ordered_steps(steps)
    assert order.index("developmental_evidence") < order.index("catalog")

    # No module-global reader monkey-patching remains in promote_integrated_human_catalog.py
    root = Path(__file__).resolve().parents[1]
    promo_src = (root / "scripts/promote_integrated_human_catalog.py").read_text(encoding="utf-8")
    assert "target_selection._baseline_2026_11_20_frame =" not in promo_src
    assert "species_target_selection.packaged_species_host_exposure =" not in promo_src


def test_parameterizable_screening_config_and_antigens_screen_api():
    cfg_def = antigens.default_screening_config()
    assert cfg_def == DEFAULT_SCREENING_CONFIG
    assert cfg_def.is_default()
    assert cfg_def.policy_id_for(target_selection.POLICY_ID) == target_selection.POLICY_ID

    cfg_custom = ScreeningConfig(
        enrichment_fold=20.0,
        min_tumor_witnesses=2,
        normal_max_tpm_cap=1.0,
        allow_developmental_umi_cpm=False,
    )
    assert not cfg_custom.is_default()
    assert ScreeningConfig.from_dict(cfg_custom.to_dict()) == cfg_custom
    assert cfg_custom.policy_id_for(target_selection.POLICY_ID).startswith(
        f"{target_selection.POLICY_ID}+custom."
    )

    # Human custom screening through simple antigens.screen() API
    res_strict = antigens.screen("human", config=cfg_custom)
    assert res_strict.spec.policy_id != target_selection.POLICY_ID
    ctas_strict = res_strict.catalog[res_strict.catalog["is_cta"].astype(bool)]
    assert 0 < len(ctas_strict) < 335
    assert "AMELX" not in set(ctas_strict["protein_group_label"])
    assert "HOXB1" not in set(ctas_strict["protein_group_label"])
    assert (ctas_strict["normal_reference_tpm"] <= 1.0).all()

    # Dog and mouse custom screening also work seamlessly via antigens.screen()
    for sp, base_ctas in (("dog", 98), ("mouse", 194)):
        res_sp = antigens.screen(sp, enrichment_fold=20.0, min_tumor_witnesses=2)
        n_sp = int(res_sp.catalog["is_cta"].astype(bool).sum())
        assert 0 < n_sp < base_ctas
        assert "+custom." in res_sp.spec.policy_id
