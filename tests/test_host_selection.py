"""Protection follows evidence and declared anatomy, without named-gene exemptions."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parents[1] / "scripts"))
from types import SimpleNamespace

import pandas as pd
import pytest

from oncoref import antigen_sets
from oncoref import host_context as hc
from oncoref import target_filters as tf


def context(protect=("ovary",), **kwargs):
    return hc.HostContext(protect=protect, **kwargs)


def observation(value=0, **kwargs):
    return {
        "coverage": "measured",
        "max_tpm": value,
        "scope_complete": True,
        "max_ntpm": None,
        "protein_status": "not_detected",
        **kwargs,
    }


@pytest.fixture
def rows(monkeypatch):
    # These are already measured rows; evidence joins are tested on the real catalog elsewhere.
    monkeypatch.setattr(tf, "measures", lambda table=None: table.copy())
    return pd.DataFrame(
        [
            {
                "entity_id": "a",
                "protein_group_label": "PRAME",
                "member_gene_ids": '["ga"]',
                "category": "CTA",
                "classification": "CTA",
                "cta_tier": "core",
                "is_cta": True,
                "is_cancer_antigen": True,
                "is_reproductive_antigen": True,
                "is_target_candidate": True,
                "normal_reference_tpm": 1.0,
                "disposable_max_tpm": 0.0,
                "off_target_tpm": 1.0,
                "tumor_fold": 50.0,
                "tumor_max_tpm": 50.0,
                "reproductive_fold": 30.0,
                "curated_tier": "",
                "papers_counted": 10,
                "independent_patient_tumor_folds": "[50, 20]",
            }
        ]
    )


@pytest.mark.parametrize(
    "item,status",
    [
        (None, "unresolved"),
        ({}, "unresolved"),
        (observation(0), "eligible"),
        (observation(None), "unresolved"),
        (observation(float("nan")), "unresolved"),
        (observation(float("inf")), "unresolved"),
        (observation(-1), "unresolved"),
        (observation(True), "unresolved"),
        (observation(7, protein_status="unassessed"), "eligible"),
        (observation(8, protein_status="unassessed"), "excluded"),
        (observation(12, protein_status="not_detected"), "eligible"),
        (observation(16, protein_status="not_detected"), "excluded"),
        (observation(0, scope_complete=False), "unresolved"),
        (observation(0, protein_status="unresolved"), "unresolved"),
        (observation(0, max_ntpm=9, protein_status="unassessed"), "excluded"),
        (observation(0, max_ntpm=12, protein_status="not_detected"), "eligible"),
        (observation(0, max_ntpm=16, protein_status="not_detected"), "excluded"),
    ],
)
def test_missing_is_not_zero_and_native_assays_remain_separate(rows, item, status):
    result = hc.assess(rows, context(), evidence={"a": {"ovary": item}}).iloc[0]
    assert result.host_status == status
    assert result.pass_host == (status == "eligible")
    # Non-human species without routine cell-resolved IHC validation default to 1.0x multiplier
    mouse_host = hc.HostContext(protect=("ovary",), species="mouse")
    assert mouse_host.negative_ihc_multiplier == 1.0
    mouse_res = hc.assess(
        rows, mouse_host, evidence={"a": {"ovary": observation(9, protein_status="not_detected")}}
    ).iloc[0]
    assert mouse_res.host_status == "excluded"


def test_anatomy_presets_leave_protection_opt_in():
    assert hc.HostContext().protected == ()
    assert set(hc.HostContext().states().values()) == {"Not protected"}
    for profile, gonad in (("male-patient", "testis"), ("female-patient", "ovary")):
        host = hc.from_legacy(profile)
        assert host.protected == () and not host.accept_loss
        assert host.states()[gonad] == "Not protected"
        assert host.states()["resting_breast"] == "Not protected"
        assert hc.from_legacy(profile, protect_tissues=(gonad,)).protected == (gonad,)
        assert host.assumptions
    pregnant = hc.from_legacy("female-patient", pregnant=True)
    assert {"embryo", "placenta", "lactating_breast"} <= set(pregnant.protected)
    for sp, fem_expected, male_expected in (
        ("human", {"ovary", "uterus", "resting_breast"}, {"testis", "prostate", "resting_breast"}),
        (
            "dog",
            {"ovary", "uterus", "uterine_horn", "resting_mammary"},
            {"testis", "prostate", "resting_mammary"},
        ),
        (
            "mouse",
            {"ovary", "uterus", "uterine_horn", "resting_mammary"},
            {"testis", "prostate", "coagulating_gland"},
        ),
    ):
        fem_ctx = hc.for_host(sex="female", species=sp)
        male_ctx = hc.for_host(sex="male", species=sp)
        assert fem_expected <= set(fem_ctx.protected)
        assert "testis" in fem_ctx.absent
        assert male_expected <= set(male_ctx.protected)
        assert "ovary" in male_ctx.absent
    assert "resting_mammary" in hc.for_host(sex="male", species="mouse").absent
    with pytest.raises(ValueError, match="sex must be"):
        hc.for_host(sex="unknown")
    with pytest.raises(ValueError, match="biological origin"):
        tf.TargetFilter(host_profile="core")
    with pytest.raises(ValueError, match="both absent"):
        hc.HostContext(absent=("ovary",), accept_loss=("ovary",))
    for incompatible in ({"absent": ("ovary",)}, {"accept_loss": ("ovary",)}):
        with pytest.raises(ValueError, match="protected compartment"):
            hc.HostContext(protect=("ovary",), **incompatible)


def test_unprotected_default_needs_no_exposure_and_creates_no_background(rows, monkeypatch):
    def unexpected_read():
        raise AssertionError("A context with no protected tissue needs no exposure lookup")

    monkeypatch.setattr(hc, "_evidence", unexpected_read)
    selected = antigen_sets.select(table=rows, host=hc.HostContext())
    assert selected.proteins().entity_id.tolist() == ["a"]
    assert selected.background_proteins().empty
    assert selected.decisions().host_status.item() == "eligible"


@pytest.mark.parametrize(
    "kwargs",
    [
        {"max_tpm": float("nan")},
        {"max_ntpm": -1},
        {"max_tpm": True},
        {"absent": ["ovary"]},
        {"negative_ihc_multiplier": 0.5},
        {"negative_ihc_multiplier": float("nan")},
        {"negative_ihc_multiplier": True},
    ],
)
def test_invalid_contexts_fail(kwargs):
    with pytest.raises(ValueError):
        hc.HostContext(**kwargs)


def test_host_protection_can_exclude_positive_control_without_relabeling(rows):
    d = tf.apply(
        tf.TargetFilter(host=context()), rows, host_evidence={"a": {"ovary": observation(18.65)}}
    )
    assert not d.keep.item() and d.host_status.item() == "excluded"
    assert d.category.item() == d.filtered_category.item() == "CTA"
    assert d.is_cta.item() and d.filtered_cancer_antigen.item()


def test_off_target_and_patient_thresholds_include_host_expression(rows):
    ev = {"a": {"ovary": observation(2)}}
    d = tf.apply(
        tf.TargetFilter(host=context(max_tpm=20), max_off_target_tpm=2), rows, host_evidence=ev
    )
    assert not d.pass_off_target.item()
    # Two patients at 20x the baseline do not mean two at 20x the enlarged host reference.
    f = tf.TargetFilter(host=context(), min_tumor_fold=20, min_tumor_patients=2)
    d = tf.apply(f, rows, host_evidence=ev)
    assert d.filtered_cancer_antigen.item() and not d.pass_host.item()
    assert d.effective_tumor_fold.item() == 25
    assert not tf.apply(tf.TargetFilter(host=context()), rows, host_evidence={}).keep.item()


def test_protecting_more_tissues_or_lowering_limits_cannot_add_candidates(rows):
    ev = {"a": {"ovary": observation(3), "testis": observation(18)}}
    permissive = tf.apply(tf.TargetFilter(host=context()), rows, host_evidence=ev)
    assert permissive.keep.item()
    assert not tf.apply(
        tf.TargetFilter(host=context(max_tpm=1)), rows, host_evidence=ev
    ).keep.item()
    assert not tf.apply(
        tf.TargetFilter(host=context(("ovary", "testis"))), rows, host_evidence=ev
    ).keep.item()
    # Absence and accepted loss have distinct provenance even with the same local exposure mask.
    absent = context(())
    accepted = hc.HostContext(
        absent=tuple(c for c in hc.COMPARTMENTS if c != "ovary"), accept_loss=("ovary",)
    )
    assert absent.protected == accepted.protected == ()
    assert absent.states() != accepted.states()


def test_selection_views_and_host_background_share_one_decision(rows):
    second = rows.iloc[0].to_dict() | {
        "entity_id": "b",
        "member_gene_ids": '["gb"]',
        "protein_group_label": "second",
    }
    table = pd.concat([rows, pd.DataFrame([second])], ignore_index=True)
    selected = antigen_sets.select(
        host=context(),
        table=table,
        host_evidence={"a": {"ovary": observation(0)}, "b": {"ovary": observation(18)}},
    )
    proteins = selected.proteins()
    assert proteins.entity_id.tolist() == ["a"]
    assert proteins.is_cta.all() and proteins.classification.eq(proteins.category).all()
    assert selected.background_proteins().entity_id.tolist() == ["b"]
    assert selected.gene_ids() == frozenset({"ga"})

    def gene(g):
        return SimpleNamespace(
            transcripts=[
                SimpleNamespace(
                    id=g + "t",
                    biotype="protein_coding",
                    protein_sequence="LLLLLLLL" if g == "gb" else "IIIIIIII",
                )
            ]
        )

    genome = SimpleNamespace(
        release=115, species=SimpleNamespace(latin_name="homo_sapiens"), gene_by_id=gene
    )
    sequences = selected.sequences(genome=genome)
    assert set(sequences.gene_id) == selected.gene_ids()
    assert sequences.matches_representative_sequence.isna().all()
    assert sequences.attrs["host_context"] == selected.metadata["host_context"]
    from oncoref.peptide_subtraction import MatchPolicy

    index = selected.background_index(
        genome=genome, policy=MatchPolicy(equivalence_groups=("ILV",)), lengths=(8,)
    )
    matches = index.matches("IIIIIIII")
    assert len(matches) == 1
    assert matches.catalog_category.item() == "CTA"
    assert matches.background_reason.item() == "Host: excluded"
    # Returned frames/metadata must not mutate the captured decision.
    detached = selected.decisions()
    detached.loc[:, "keep"] = False
    meta = selected.metadata
    meta["host_context"]["max_tpm"] = 999
    assert len(selected.proteins()) == 1 and selected.metadata["host_context"]["max_tpm"] == 8


def test_empty_selection_keeps_schema(rows):
    selection = antigen_sets.select(table=rows.iloc[:0], host=context(), host_evidence={})
    assert selection.proteins().empty and selection.background_proteins().empty
    assert "host_status" in selection.decisions()


def test_exposure_builder_ignores_positive_ra_support_for_negative_reference():
    from build_host_exposure import summarize

    data = pd.DataFrame(
        {
            "identity_resolved": [True, True, False],
            "value": [0, 3, 99],
            "qc_pass": [False, False, False],
            "library_qc_review": ["", "", ""],
            "source_id": ["x", "x", "x"],
        }
    )
    adult = summarize(data, compartment="ovary")
    assert adult["max_tpm"] == 3 and adult["measured_observations"] == 2
    assert summarize(data, compartment="embryo")["scope_complete"] is False
    assert summarize(data.iloc[:0], compartment="ovary")["max_tpm"] is None


def test_tightened_biological_membership_updates_all_views_consistently(rows):
    selection = antigen_sets.select("RA", min_tumor_fold=60, table=rows)
    protein = selection.proteins().iloc[0]
    assert protein.category == protein.classification == "CTA"
    assert protein.filtered_category == "Reproductive Antigen only"
    assert protein.is_cta and protein.is_cancer_antigen
    assert not protein.filtered_is_cta and not protein.filtered_cancer_antigen
    assert protein.is_reproductive_antigen and protein.is_target_candidate
    assert protein.catalog_category == "CTA" and protein.catalog_is_cta
    assert (
        protein.filtered_cta_tier == "" and protein.cta_tier == protein.catalog_cta_tier == "core"
    )
    assert selection.decisions().category.item() == "CTA"


def test_host_background_keeps_global_exclusions_but_not_paper_only_failures(rows):
    second = rows.iloc[0].to_dict() | {
        "entity_id": "other",
        "category": "Other",
        "classification": "Other:Review",
        "is_cta": False,
        "is_cancer_antigen": False,
        "is_reproductive_antigen": False,
        "is_target_candidate": False,
    }
    table = pd.concat([rows, pd.DataFrame([second])], ignore_index=True)
    selection = antigen_sets.select(table=table, min_papers=100)
    assert selection.proteins().empty
    assert selection.background_proteins().entity_id.tolist() == ["other"]
    assert selection.background_proteins("Unsafe").empty


def test_flagged_normal_library_cannot_lower_host_exposure_and_clear_coverage():
    from build_host_exposure import summarize

    data = pd.DataFrame(
        {
            "identity_resolved": [True, True],
            "value": [0, 20],
            "library_qc_review": ["", "unrelated tissue signatures"],
            "source_id": ["x", "x"],
        }
    )
    result = summarize(data, compartment="ovary")
    assert result["max_tpm"] == 20
    assert result["qc_review_observations"] == 1
    assert not result["scope_complete"]


def test_convenience_views_preserve_filter_host_choices(rows, monkeypatch):
    monkeypatch.setattr(tf, "measures", lambda table=None: rows.copy())
    monkeypatch.setattr(
        hc, "_evidence", lambda: {"a": {c: observation(0) for c in hc.COMPARTMENTS}}
    )
    f = tf.TargetFilter(host_profile="male-patient", protect_tissues=("ovary",))
    expected = antigen_sets.select(mode=f)
    assert antigen_sets.proteins(mode=f).attrs["host_context"] == expected.metadata["host_context"]
    assert antigen_sets.gene_ids(mode=f) == expected.gene_ids()
    # Explicit neutral arguments may override a filter; omitted ones cannot.
    assert (
        antigen_sets.proteins(mode=f, profile="all", protect_tissues=()).attrs["host_context"]
        is None
    )
    monkeypatch.setattr(
        hc, "_evidence", lambda: {"a": {c: observation(18) for c in hc.COMPARTMENTS}}
    )
    assert antigen_sets.proteins(mode=f).empty
    assert not antigen_sets.gene_ids(mode=f)
    genome = SimpleNamespace(release=115, species=SimpleNamespace(latin_name="homo_sapiens"))
    assert antigen_sets.sequences(mode=f, genome=genome).empty


@pytest.mark.parametrize("filters", [{"min_tumor_fold": 60}, {"min_tumor_patients": 3}])
def test_no_protected_tissue_is_neutral_when_cancer_evidence_tightens(rows, filters):
    without = antigen_sets.select("RA", table=rows, **filters)
    with_context = antigen_sets.select("RA", table=rows, host=context(()), **filters)
    assert with_context.gene_ids() == without.gene_ids() == frozenset({"ga"})
    assert with_context.proteins().category.item() == "CTA"
    assert with_context.proteins().filtered_category.item() == "Reproductive Antigen only"
    assert with_context.decisions().host_status.item() == "eligible"
    assert with_context.background_proteins().empty


def test_host_protein_panels_include_native_aliases_and_preserve_positive_findings():
    from build_host_exposure import catalog_compartments, protein_evidence

    assert catalog_compartments("endometrium 1") == ("endometrium",)
    assert catalog_compartments("endometrium 2") == ("endometrium",)
    assert catalog_compartments("lactating breast") == ("lactating_breast",)
    assert set(catalog_compartments("breast")) == {"lactating_breast", "resting_breast"}
    panels = pd.DataFrame(
        [
            {
                "Gene": "g",
                "Tissue": "endometrium 1",
                "Cell type": "glandular",
                "Level": "High",
                "Reliability": "Enhanced",
            },
            {
                "Gene": "g",
                "Tissue": "endometrium 2",
                "Cell type": "glandular",
                "Level": "Not detected",
                "Reliability": "Enhanced",
            },
        ]
    )
    result = protein_evidence(panels)
    assert result["protein_status"] == "unresolved"
    assert result["protein_findings"][0]["Tissue"] == "endometrium 1"


def test_resting_breast_sex_stratification_in_host_context(rows):
    ev = {
        "a": {
            "resting_breast": observation(
                176.7,
                female_max_tpm=0.87,
                male_max_tpm=176.7,
            )
        }
    }
    fem = hc.from_legacy("female-patient", protect_tissues=("resting_breast",))
    fem_ooph = hc.from_legacy(
        "female-patient", protect_tissues=("resting_breast",), absent_tissues=("ovary",)
    )
    fem_all_absent = hc.from_legacy(
        "female-patient",
        protect_tissues=("resting_breast",),
        absent_tissues=("ovary", "uterus", "vagina", "cervix", "endometrium", "fallopian tube"),
    )
    male = hc.from_legacy("male-patient", protect_tissues=("resting_breast",))
    male_castrated = hc.from_legacy(
        "male-patient",
        protect_tissues=("resting_breast",),
        absent_tissues=("testis", "prostate"),
    )
    male_all_absent = hc.from_legacy(
        "male-patient",
        protect_tissues=("resting_breast",),
        absent_tissues=("testis", "prostate", "epididymis", "seminal vesicle"),
    )
    bare_prostate_absent = hc.HostContext(absent=("prostate",), protect=("resting_breast",))
    unstrat = hc.HostContext(protect=("resting_breast",))
    assert hc.assess(rows, fem, evidence=ev).iloc[0].host_status == "eligible"
    assert hc.assess(rows, fem_ooph, evidence=ev).iloc[0].host_status == "eligible"
    assert hc.assess(rows, fem_all_absent, evidence=ev).iloc[0].host_status == "eligible"
    assert hc.assess(rows, male, evidence=ev).iloc[0].host_status == "excluded"
    assert hc.assess(rows, male_castrated, evidence=ev).iloc[0].host_status == "excluded"
    assert hc.assess(rows, male_all_absent, evidence=ev).iloc[0].host_status == "excluded"
    assert hc.assess(rows, bare_prostate_absent, evidence=ev).iloc[0].host_status == "excluded"
    assert hc.assess(rows, unstrat, evidence=ev).iloc[0].host_status == "excluded"
