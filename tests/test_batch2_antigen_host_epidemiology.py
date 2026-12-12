"""Regression tests for Batch 2 antigen, host, target-selection and epidemiology fixes."""

import math

import numpy as np
import pandas as pd
import pytest

from oncoref import antigens, host_context, ici, target_filters, target_selection, tmb
from oncoref.antigen_criteria import AntigenCriteria
from oncoref.scalars import clean_text, finite_number, whole_number
from oncoref.species_target_selection import (
    _check_tissue_safety_violations,
    developmental_umi_admissible,
)

BAD_NUMBERS = [float("nan"), float("inf"), -float("inf"), True, "10"]


# --- shared scalar contract -------------------------------------------------------------


def test_clean_text_never_returns_literal_nan():
    assert clean_text(float("nan")) == ""
    assert clean_text(None) == ""
    assert clean_text(pd.NA) == ""
    assert clean_text("  LUAD ") == "LUAD"


@pytest.mark.parametrize("value", BAD_NUMBERS)
def test_finite_number_rejects_nan_inf_bool_and_text(value):
    with pytest.raises(ValueError):
        finite_number(value, "x")


def test_whole_number_accepts_integral_floats_only():
    assert whole_number(np.int64(3), "n") == 3
    assert whole_number(2.0, "n") == 2
    with pytest.raises(ValueError, match="whole number"):
        whole_number(1.5, "n")


# --- AntigenCriteria --------------------------------------------------------------------


@pytest.mark.parametrize(
    "field",
    [
        "enrichment_fold",
        "cancer_enrichment_fold",
        "detection_floor",
        "min_tumor_samples",
        "min_tumor_patients",
        "normal_max_tpm",
        "disposable_max_tpm",
        "rare_cell_detection_pct",
        "rare_cell_protected_factor",
        "dev_umi_min_detection_pct",
        "protamine_diluted_max_normal_tpm",
    ],
)
@pytest.mark.parametrize("value", [float("nan"), float("inf"), True])
def test_criteria_reject_non_finite_and_boolean_thresholds(field, value):
    with pytest.raises(ValueError, match=field):
        AntigenCriteria(**{field: value})


def test_criteria_reject_bad_tissue_limits_and_conflicting_aliases():
    with pytest.raises(ValueError, match="finite"):
        AntigenCriteria(tissue_max_tpm={"heart": float("nan")})
    with pytest.raises(ValueError, match="conflicting"):
        AntigenCriteria(tissue_max_tpm={"Heart": 1.0, "heart": 2.0})


def test_criteria_normalize_integral_counts_and_keep_fingerprints_stable():
    assert AntigenCriteria(min_tumor_patients=2.0).fingerprint() == (
        AntigenCriteria(min_tumor_patients=2).fingerprint()
    )
    assert AntigenCriteria().fingerprint() == "default"


# --- antigens API -----------------------------------------------------------------------


@pytest.mark.parametrize("value", BAD_NUMBERS)
def test_table_rejects_bad_min_fold(value):
    with pytest.raises(ValueError, match="min_fold"):
        antigens.table("CTA", min_fold=value)


def test_explain_never_reports_literal_nan_strings():
    for gene in ("TP53", "PRAME"):
        record = antigens.explain(gene)
        text_values = [v for v in record.values() if isinstance(v, str)]
        assert "nan" not in {v.strip().lower() for v in text_values}, gene


def test_replication_filter_falls_back_to_counts_without_tumor_support():
    rows = pd.DataFrame(
        {
            "independent_patients_at_tenfold": [0, 2, np.nan, 1],
            "samples_at_tenfold": [1, 0, 3, 1],
        }
    )
    kept = antigens.filter_tumor_activation(rows, replicated_only=True)
    assert kept["samples_at_tenfold"].tolist() == [0, 3]


# --- target_selection -------------------------------------------------------------------


def rare_cell_rows(**overrides):
    row = {
        "gene_id": "ENSG00000000001",
        "source_id": "study-a",
        "donor_id": "d1",
        "tissue": "heart",
        "cell_type": "cardiomyocyte",
        "tier": "vital",
        "n_cells": 1000,
        "n_positive": 10,
        "n_multi": 5,
    }
    row.update(overrides)
    return pd.DataFrame([row])


def assess_rare(rows, **kwargs):
    return target_selection.assess_rare_cell_rna(
        rows,
        mapping_risk=False,
        confirmed_tissues=set(),
        provenance_resolver=lambda source, donor: (source, donor),
        **kwargs,
    )


@pytest.mark.parametrize(
    "kwargs",
    [
        {"detection_pct": 0.0},
        {"detection_pct": float("nan")},
        {"detection_pct": 101.0},
        {"single_study_pct": float("inf")},
        {"protected_factor": 0.0},
        {"min_cells": 0},
        {"min_cells": True},
    ],
)
def test_rare_cell_rejects_invalid_thresholds(kwargs):
    with pytest.raises(ValueError):
        assess_rare(rare_cell_rows(), **kwargs)


@pytest.mark.parametrize(
    "overrides",
    [{"n_cells": float("inf")}, {"n_positive": 10.5}, {"n_multi": float("inf")}],
)
def test_rare_cell_rejects_non_finite_or_fractional_counts(overrides):
    with pytest.raises(ValueError, match="whole numbers"):
        assess_rare(rare_cell_rows(**overrides))


def test_rare_cell_missing_gene_id_cannot_pool_rows():
    rows = pd.concat(
        [rare_cell_rows(), rare_cell_rows(gene_id=np.nan, source_id="study-b")],
        ignore_index=True,
    )
    with pytest.raises(ValueError, match="one gene at a time"):
        assess_rare(rows)


# --- host context -----------------------------------------------------------------------


def test_host_unparseable_ntpm_is_unresolved_not_a_type_error():
    rows = pd.DataFrame({"entity_id": ["a"], "tumor_max_tpm": [50.0]})
    host = host_context.for_host(sex="male")
    observation = {
        "coverage": "measured",
        "max_tpm": 0.0,
        "max_ntpm": "high",
        "scope_complete": True,
        "protein_status": "unresolved",
    }
    evidence = {"a": {tissue: dict(observation, max_ntpm=0.0) for tissue in host.protected}}
    evidence["a"]["resting_breast"] = observation
    result = host_context.assess(rows, host, evidence=evidence).iloc[0]
    assert result.host_status == "unresolved"
    assert not result.pass_host


# --- target filters ---------------------------------------------------------------------


@pytest.fixture(scope="module")
def human_results():
    return target_selection.results()


def test_measures_keeps_row_count_with_repeated_index_labels(human_results):
    subset = human_results.head(4).copy()
    subset.index = [0, 0, 1, 1]
    measured = target_filters.measures(subset)
    assert len(measured) == 4
    assert measured["entity_id"].tolist() == subset["entity_id"].tolist()


def test_stricter_filter_fold_never_loosens_a_stricter_table(human_results):
    ctas = human_results[human_results["is_cancer_antigen"].astype(bool)]
    between = ctas[ctas["tumor_fold"].between(15, 20, inclusive="left")]
    assert not between.empty
    table = ctas.copy()
    table.attrs["criteria_cancer_fold"] = 20.0
    applied = target_filters.apply(target_filters.TargetFilter(min_tumor_fold=15.0), table)
    kept = applied[applied["filtered_cancer_antigen"]]
    assert kept["tumor_fold"].ge(20.0).all()
    assert (
        not applied.set_index("entity_id")
        .loc[between["entity_id"], "filtered_cancer_antigen"]
        .any()
    )


def test_host_margin_reason_has_no_leading_separator(human_results):
    table = human_results[human_results["is_cta"].astype(bool)].copy()
    applied = target_filters.apply(
        target_filters.TargetFilter(min_tumor_fold=50.0, host_profile="female-patient"), table
    )
    reasons = applied["host_reasons"].map(clean_text)
    assert not reasons.str.startswith("|").any()
    assert not reasons.str.startswith(" |").any()


# --- species tissue gates ---------------------------------------------------------------


def normal_rows(value):
    return pd.DataFrame(
        {
            "qc_pass": [True],
            "identity_resolved": [True],
            "value": [value],
            "context_id": ["heart"],
            "tissue": ["heart"],
        }
    )


def test_protected_tissue_limit_is_inclusive_like_any_tissue_limit():
    criteria = AntigenCriteria(protected_tissues={"heart"}, tissue_max_tpm={"heart": 2.0})
    assert _check_tissue_safety_violations(criteria, normal_df=normal_rows(2.0)) == []
    assert _check_tissue_safety_violations(criteria, normal_df=normal_rows(2.01))
    unlimited = AntigenCriteria(protected_tissues={"heart"})
    assert _check_tissue_safety_violations(unlimited, normal_df=normal_rows(1.0))


def test_developmental_umi_admissibility_is_per_row():
    rows = pd.DataFrame(
        {
            "compartment": ["embryo", "fetal_tooth", "placenta"],
            "anatomical_compartment": ["embryo", "", np.nan],
            "detection_pct": [50.0, 5.0, np.nan],
            "n_replicates_at_10x": [2, 3, 2],
            "value": [100.0, 100.0, 100.0],
        }
    )
    default = developmental_umi_admissible(rows, AntigenCriteria())
    assert default.tolist() == [True, False, False]
    embryo_only = developmental_umi_admissible(
        rows, AntigenCriteria(reproductive_tissues={"placenta"}, dev_umi_min_detection_pct=1.0)
    )
    assert embryo_only.tolist() == [False, False, False]


# --- epidemiology -----------------------------------------------------------------------


def ici_rows():
    base = ici.cancer_ici_response_estimates_df()
    eligible = base[
        base["metric"].astype(str).str.upper().eq("ORR")
        & base["regimen"].eq("PD-1")
        & base["role"].eq("primary")
        & base["source_verified"].map(ici._truthy).astype(bool)
    ]
    if "value_basis" in eligible.columns:
        eligible = eligible[~eligible["value_basis"].astype(str).isin(ici.NON_POOLABLE_VALUE_BASIS)]
    row = eligible.iloc[0]
    rows = pd.DataFrame([row, row]).reset_index(drop=True)
    rows["ref"] = np.nan
    rows["trial_nct"] = np.nan
    rows["trial_name"] = ["Study one", "Study two"]
    rows["responders"] = [10, 20]
    rows["metric_n"] = [100, 100]
    rows["value"] = [10.0, 20.0]
    rows["ci_low"] = [float("inf"), np.nan]
    return rows


def test_missing_ici_refs_stay_missing_and_do_not_block_pooling(monkeypatch):
    rows = ici_rows()
    monkeypatch.setattr(ici, "cancer_ici_response_estimates_df", lambda: rows)
    result = ici.pooled_ici_response(rows["cancer_code"].iloc[0], regimen="PD-1")
    assert all(source["ref"] is None for source in result["sources"])
    assert all(source["ci_low"] is None for source in result["sources"])
    assert result.get("pooling_block_reason") != "potentially_overlapping_cohorts"
    assert result["pooled_pct"] == pytest.approx(15.0)


def test_ici_reports_missing_regimens_distinctly(monkeypatch):
    rows = ici_rows()
    rows["regimen"] = np.nan
    monkeypatch.setattr(ici, "cancer_ici_response_estimates_df", lambda: rows)
    with pytest.raises(ValueError, match="no regimen recorded"):
        ici.pooled_ici_response(rows["cancer_code"].iloc[0])


def test_tmb_record_bulk_map_accepts_include_inherited():
    direct = tmb.cancer_tmb_record()
    expanded = tmb.cancer_tmb_record(include_inherited=True)
    assert set(direct) < set(expanded)
    assert not any(r["is_inherited_evidence"] for r in direct.values())
    assert any(r["is_inherited_evidence"] for r in expanded.values())
    assert all(math.isfinite(r["tmb_mut_mb"]) for r in expanded.values())
