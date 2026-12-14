"""Regression tests for audit issues #854-#859 and parameterizable AntigenCriteria API."""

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
from oncoref.antigen_criteria import DEFAULT_CRITERIA, AntigenCriteria
from oncoref.species import resolve_species
from oncoref.species_policies import species_policy


def _one_protein_inputs(
    *,
    enrichment_fold: float = 10.0,
    detection_floor: float = 1.0,
    normal_tpm: float = 1.0,
    extra_normals: list[dict] | None = None,
    tumor_tpm: float = 15.0,
    extra_tumors: list[dict] | None = None,
    repro_tpm: float | None = 15.0,
    repro_compartment: str = "testis",
    dev_umi: pd.DataFrame | None = None,
    criteria: AntigenCriteria | None = None,
):
    ref = species_policy("human").primary_reference
    req_contexts = {"brain"}
    norm_rows = [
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
    for en in extra_normals or []:
        row = {
            "entity_id": "test",
            "source_id": "norm_panel",
            "comparison_id": "test.comp.v1",
            "unit": "TPM",
            "qc_pass": True,
            "identity_resolved": True,
            **en,
        }
        norm_rows.append(row)
        if row.get("scope") == "normal":
            req_contexts.add(str(row["context_id"]))

    spec = species_target_selection.SpeciesScreeningSpec(
        species=resolve_species("human"),
        reference=ref,
        policy_id=target_selection.POLICY_ID,
        comparison_id="test.comp.v1",
        comparability_reference="test.ref.v1",
        comparison_unit="TPM",
        required_normal_contexts=frozenset(req_contexts),
        enrichment_fold=enrichment_fold,
        detection_floor=detection_floor,
        criteria=criteria,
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
    normals = pd.DataFrame(norm_rows)
    tumor_rows = [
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
    for et in extra_tumors or []:
        tumor_rows.append(
            {
                "entity_id": "test",
                "source_id": "tum_panel",
                "cancer_code": "LUAD",
                "comparison_id": "test.comp.v1",
                "unit": "TPM",
                "qc_pass": True,
                "identity_resolved": True,
                **et,
            }
        )
    tumors = pd.DataFrame(tumor_rows)
    repro = (
        pd.DataFrame(
            [
                {
                    "entity_id": "test",
                    "source_id": "rep_panel",
                    "sample_id": "R1",
                    "participant_id": "RP1",
                    "scope": "reproductive",
                    "compartment": repro_compartment,
                    "source_context": repro_compartment,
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


def test_antigen_criteria_validation_and_tissue_sets_on_synthetic_panel():
    # Protected and exempt overlap is rejected up front
    with pytest.raises(ValueError, match="both protected and exempt"):
        AntigenCriteria(protected_tissues={"heart"}, exempt_tissues={"Heart"})
    with pytest.raises(ValueError, match="min_tumor_samples"):
        AntigenCriteria(min_tumor_samples=0)
    with pytest.raises(ValueError, match="min_tumor_patients"):
        AntigenCriteria(min_tumor_patients=-1)
    with pytest.raises(ValueError, match="normal_max_tpm"):
        AntigenCriteria(normal_max_tpm=-0.5)
    with pytest.raises(ValueError, match="tissue_max_tpm"):
        AntigenCriteria(tissue_max_tpm={"heart": -1.0})

    # Sample vs patient distinction: 2 samples from same participant P1 passes min_tumor_samples=2
    # but fails min_tumor_patients=2
    extra_same_patient = [{"sample_id": "S2", "participant_id": "P1", "value": 25.0}]
    res_s2 = _one_protein_inputs(
        tumor_tpm=20.0,
        repro_tpm=20.0,
        extra_tumors=extra_same_patient,
        criteria=AntigenCriteria(min_tumor_samples=2, min_tumor_patients=0),
    )
    assert res_s2.catalog.iloc[0]["classification"] == "CTA"
    res_p2 = _one_protein_inputs(
        tumor_tpm=20.0,
        repro_tpm=20.0,
        extra_tumors=extra_same_patient,
        criteria=AntigenCriteria(min_tumor_samples=2, min_tumor_patients=2),
    )
    assert res_p2.catalog.iloc[0]["classification"] == "Reproductive Antigen only"

    # Multi-tissue normal panel: colon=5.0 blocks normal_max_tpm=2.0 unless exempted or made disposable
    extra_colon = [{"context_id": "colon", "tissue": "colon", "scope": "normal", "value": 5.0}]
    res_blocked = _one_protein_inputs(
        normal_tpm=0.2,
        extra_normals=extra_colon,
        tumor_tpm=60.0,
        repro_tpm=60.0,
        criteria=AntigenCriteria(normal_max_tpm=2.0),
    )
    assert res_blocked.catalog.iloc[0]["classification"] == "Unsafe"

    res_exempt = _one_protein_inputs(
        normal_tpm=0.2,
        extra_normals=extra_colon,
        tumor_tpm=60.0,
        repro_tpm=60.0,
        criteria=AntigenCriteria(normal_max_tpm=2.0, exempt_tissues={"colon"}),
    )
    assert res_exempt.catalog.iloc[0]["classification"] == "CTA"

    res_disp = _one_protein_inputs(
        normal_tpm=0.2,
        extra_normals=extra_colon,
        tumor_tpm=60.0,
        repro_tpm=60.0,
        criteria=AntigenCriteria(
            normal_max_tpm=2.0, disposable_tissues={"colon"}, disposable_max_tpm=10.0
        ),
    )
    assert res_disp.catalog.iloc[0]["classification"] == "CTA"

    # Explicit disposable_tissues=set() re-scopes skin back to strict normal
    extra_skin = [{"context_id": "skin", "tissue": "skin", "scope": "disposable", "value": 8.0}]
    res_no_disp = _one_protein_inputs(
        normal_tpm=0.2,
        extra_normals=extra_skin,
        tumor_tpm=100.0,
        repro_tpm=100.0,
        criteria=AntigenCriteria(normal_max_tpm=5.0, disposable_tissues=set()),
    )
    assert res_no_disp.catalog.iloc[0]["classification"] == "Unsafe"

    # Per-tissue tissue_max_tpm limit marks protein Unsafe with clear reason
    res_tlim = _one_protein_inputs(
        normal_tpm=0.2,
        extra_normals=extra_colon,
        tumor_tpm=60.0,
        repro_tpm=60.0,
        criteria=AntigenCriteria(tissue_max_tpm={"colon": 2.0}),
    )
    assert res_tlim.catalog.iloc[0]["classification"] == "Unsafe"
    assert "colon" in str(res_tlim.catalog.iloc[0]["Unsafe_reasons"])


def test_parameterizable_antigen_criteria_and_evaluate_api_across_species():
    crit_def = antigens.default_criteria()
    assert crit_def == DEFAULT_CRITERIA
    assert crit_def.is_default()
    assert crit_def.policy_id_for(target_selection.POLICY_ID) == target_selection.POLICY_ID

    crit_custom = AntigenCriteria(
        enrichment_fold=20.0,
        min_tumor_samples=2,
        min_tumor_patients=2,
        normal_max_tpm=1.0,
        reproductive_tissues={"testis", "ovary", "embryo", "placenta"},
        protected_tissues={"fetal_tooth"},
        tissue_max_tpm={"adrenal gland": 5.0},
        allow_developmental_umi_cpm=False,
    )
    assert not crit_custom.is_default()
    assert AntigenCriteria.from_dict(crit_custom.to_dict()) == crit_custom
    assert crit_custom.policy_id_for(target_selection.POLICY_ID).startswith(
        f"{target_selection.POLICY_ID}+custom."
    )

    # Human custom evaluation through simple antigens.evaluate() API
    res_strict = antigens.evaluate("human", criteria=crit_custom)
    assert res_strict.spec.policy_id != target_selection.POLICY_ID
    ctas_strict = res_strict.catalog[res_strict.catalog["is_cta"].astype(bool)]
    assert 0 < len(ctas_strict) < 335
    strict_syms = set(ctas_strict["protein_group_label"])
    assert "ADAM2" in strict_syms
    # NY-ESO-1 has 16.88 TPM in testis (< 20x floor), so it moves to Cancer Antigen only at 20x
    idx_strict = res_strict.catalog.set_index("protein_group_label")
    assert idx_strict.loc["NY-ESO-1", "category"] == "Cancer Antigen only"
    assert "20x" in str(idx_strict.loc["NY-ESO-1", "decision_reason"])
    assert "AMELX" not in strict_syms
    assert "HOXB1" not in strict_syms
    assert "SEMG2" not in strict_syms
    assert "CSN2" not in strict_syms
    assert (ctas_strict["normal_reference_tpm"] <= 1.0).all()

    # Fast vectorized path and full human rebuild agree 100% on CTA/CA/RA/Unsafe categories
    # across tissue sets, normal ceilings, sample/patient replication, and route toggles
    crit_parity = AntigenCriteria(
        min_tumor_samples=2,
        min_tumor_patients=2,
        normal_max_tpm=1.0,
        reproductive_tissues={"testis", "ovary", "embryo", "placenta"},
        protected_tissues={"fetal_tooth"},
        tissue_max_tpm={"adrenal gland": 5.0},
        allow_developmental_umi_cpm=False,
    )
    res_p_fast = antigens.evaluate("human", criteria=crit_parity)
    res_p_full = antigens.evaluate("human", criteria=crit_parity, full_rebuild=True)
    assert (res_p_fast.catalog["category"].values == res_p_full.catalog["category"].values).all()
    assert (res_p_fast.catalog["is_cta"].values == res_p_full.catalog["is_cta"].values).all()

    # Targeted human tissue-set sanity checks:
    # 1. reproductive_tissues={"testis", "ovary", "embryo", "placenta"} excludes accessory & fetal_tooth
    res_core = antigens.evaluate(
        "human", reproductive_tissues={"testis", "ovary", "embryo", "placenta"}
    )
    idx_core = res_core.catalog.set_index("protein_group_label")
    assert idx_core.loc["NY-ESO-1", "category"] == "CTA"
    assert idx_core.loc["PLAC1", "category"] == "CTA"
    assert idx_core.loc["AMELX", "category"] == "Cancer Antigen only"
    assert idx_core.loc["SEMG2", "category"] == "Cancer Antigen only"
    assert idx_core.loc["CSN2", "category"] == "Cancer Antigen only"

    # 2. protected_tissues={"fetal_tooth"} -> AMELX Unsafe; protected_tissues={"placenta"} -> PLAC1 Unsafe
    res_tooth = antigens.evaluate("human", protected_tissues={"fetal_tooth"})
    idx_tooth = res_tooth.catalog.set_index("protein_group_label")
    assert idx_tooth.loc["AMELX", "category"] == "Unsafe"
    assert "fetal tooth" in str(idx_tooth.loc["AMELX", "decision_reason"]).lower()

    res_plac = antigens.evaluate("human", protected_tissues={"placenta"})
    idx_plac = res_plac.catalog.set_index("protein_group_label")
    assert idx_plac.loc["PLAC1", "category"] == "Unsafe"
    assert "placenta" in str(idx_plac.loc["PLAC1", "decision_reason"]).lower()

    # 3. tissue_max_tpm={"adrenal gland": 5.0} -> PRAME (10.93 TPM in adrenal) Unsafe, NY-ESO-1 CTA
    res_adr = antigens.evaluate("human", tissue_max_tpm={"adrenal gland": 5.0})
    idx_adr = res_adr.catalog.set_index("protein_group_label")
    assert idx_adr.loc["PRAME", "category"] == "Unsafe"
    assert "adrenal gland" in str(idx_adr.loc["PRAME", "decision_reason"]).lower()
    assert idx_adr.loc["NY-ESO-1", "category"] == "CTA"

    # 4. Dog and mouse custom evaluation via antigens.evaluate() (including reproductive_tissues)
    for sp in ("dog", "mouse"):
        base_ctas = len(antigens.table("CTA", species=sp))
        res_sp = antigens.evaluate(sp, enrichment_fold=20.0, min_tumor_samples=2)
        n_sp = int(res_sp.catalog["is_cta"].astype(bool).sum())
        assert 0 < n_sp < base_ctas
        assert "+custom." in res_sp.spec.policy_id

        res_testis = antigens.evaluate(sp, reproductive_tissues={"testis"})
        n_testis = int(res_testis.catalog["is_cta"].astype(bool).sum())
        assert 0 < n_testis <= base_ctas

    # 5. Structured sensitivity sweep via antigens.sweep() (axis grid & named scenarios)
    sw_fold = antigens.sweep("human", enrichment_fold=[5.0, 10.0, 20.0])
    assert list(sw_fold["enrichment_fold"]) == [5.0, 10.0, 20.0]
    assert sw_fold.loc[sw_fold["enrichment_fold"].eq(10.0), "n_cta"].iloc[0] == 335
    assert sw_fold["n_cta"].iloc[0] > sw_fold["n_cta"].iloc[1] > sw_fold["n_cta"].iloc[2] > 0

    sw_named = antigens.sweep(
        "human",
        scenarios={
            "Released": {},
            "No fetal UMI-CPM": {"allow_developmental_umi_cpm": False},
            "No germline TF": {"allow_protamine_diluted_germline_tf": False},
            "Protect fetal tooth": {"protected_tissues": {"fetal_tooth"}},
        },
    ).set_index("scenario")
    assert sw_named.loc["Released", "n_cta"] == 335
    assert sw_named.loc["No fetal UMI-CPM", "n_cta"] == 333
    assert sw_named.loc["No germline TF", "n_cta"] == 332
    assert sw_named.loc["Protect fetal tooth", "n_cta"] == 334


def test_evaluate_human_catalog_cache_is_detached_and_sweeps_are_monotonic():
    first = human_screening_inputs.evaluate_human_catalog()
    second = human_screening_inputs.evaluate_human_catalog()
    assert first.catalog is not second.catalog
    first.catalog.loc[first.catalog.index[0], "classification"] = "MUTATED"
    first.summary["mutated_flag"] = True
    third = human_screening_inputs.evaluate_human_catalog()
    assert third.catalog.loc[third.catalog.index[0], "classification"] != "MUTATED"
    assert "mutated_flag" not in third.summary

    for sp in ("dog", "mouse"):
        counts = [
            int(antigens.evaluate(sp, enrichment_fold=f).catalog["is_cta"].astype(bool).sum())
            for f in (2.0, 10.0, 50.0)
        ]
        assert counts == sorted(counts, reverse=True)
        assert counts[0] > counts[-1] > 0
