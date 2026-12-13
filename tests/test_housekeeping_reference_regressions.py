"""Regression tests for housekeeping reference/panel identity handling (#889, #890, #891)."""

import pandas as pd
import pytest

from oncoref.normalization import normalize_to_housekeeping, tpm_to_housekeeping_normalized

PANEL = ["ENSG00000000001", "ENSG00000000002", "ENSG00000000003"]
REFERENCE = pd.Series({"ENSG00000000001": 10.0, "ENSG00000000002": 20.0, "ENSG00000000003": 40.0})


def _frame(ids, values):
    return pd.DataFrame(
        {
            "Symbol": [f"G{i}" for i in range(len(ids))],
            "Ensembl_Gene_ID": ids,
            "s1": values,
        }
    )


def _denominator(df, *, reference=REFERENCE, panel=PANEL):
    _, info = tpm_to_housekeeping_normalized(
        df, panel_ids=panel, reference_profile=reference, value_cols=["s1"]
    )
    return info["columns"]["s1"]


def test_reference_conflicting_duplicate_ids_raise_order_independently():
    # #889: two positive values for one normalized ID must not silently keep "first".
    conflicting = pd.Series([10.0, 99.0, 20.0, 40.0], index=["ENSG00000000001.1", *PANEL])
    df = _frame(PANEL, [10.0, 20.0, 40.0])
    for reference in (
        conflicting,
        conflicting.iloc[::-1],
        pd.DataFrame(
            {"Ensembl_Gene_ID": conflicting.index, "reference_tpm": conflicting.to_numpy()}
        ),
    ):
        with pytest.raises(ValueError, match="Conflicting housekeeping reference"):
            _denominator(df, reference=reference)


def test_reference_identical_duplicate_ids_coalesce():
    duplicated = pd.Series([10.0, 10.0, 20.0, 40.0], index=["ENSG00000000001.7", *PANEL])
    info = _denominator(_frame(PANEL, [20.0, 40.0, 80.0]), reference=duplicated)
    assert info["denominator"] == pytest.approx(2.0)


def test_par_y_suffix_is_not_collapsed_onto_x_copy():
    # #890: ENSG..._PAR_Y must stay distinct from the X-linked primary ID.
    x_id, y_id = "ENSG00000169093", "ENSG00000169093_PAR_Y"
    reference = pd.Series({x_id: 10.0, f"{y_id}": 1000.0})
    df = _frame([f"{x_id}.15", "ENSG00000169093.15_PAR_Y"], [20.0, 0.0])
    _, info = tpm_to_housekeeping_normalized(
        df, panel_ids=[x_id], reference_profile=reference, value_cols=["s1"]
    )
    column = info["columns"]["s1"]
    assert column["panel_genes_present"] == 1
    assert column["panel_genes_measured"] == 1
    assert column["denominator"] == pytest.approx(2.0)


def test_identical_repeated_sample_rows_count_once():
    # #891: a repeated panel gene must not inflate counts or median weight.
    ids = [PANEL[0], PANEL[0], PANEL[0], PANEL[1], PANEL[2]]
    values = [100.0, 100.0, 100.0, 20.0, 40.0]
    info = _denominator(_frame(ids, values))
    assert info["panel_genes_present"] == 3
    assert info["panel_genes_measured"] == 3
    assert info["panel_genes_detected"] == 3
    # Ratios are 10, 1, 1 -> median 1 (a triple-counted gene would give median 10).
    assert info["denominator"] == pytest.approx(1.0)


def test_conflicting_repeated_sample_rows_raise():
    ids = [PANEL[0], f"{PANEL[0]}.2", PANEL[1], PANEL[2]]
    with pytest.raises(ValueError, match="conflicting duplicate sample measurements"):
        _denominator(_frame(ids, [10.0, 30.0, 20.0, 40.0]))


def test_normalize_to_housekeeping_par_y_only_reference_does_not_match_unsuffixed_sample():
    # #890: a versioned _PAR_Y reference must not match an unsuffixed primary locus.
    df = pd.DataFrame({"Ensembl_Gene_ID": ["ENSG00000123456.1", "B"], "TPM": [10.0, 100.0]})
    ref = pd.Series([100.0], index=["ENSG00000123456.1_PAR_Y"])
    with pytest.raises(ValueError, match="no housekeeping panel genes present"):
        normalize_to_housekeeping(df, value_cols=["TPM"], reference_profile=ref)


def test_normalize_to_housekeeping_duplicate_rows_do_not_pass_min_panel_detected():
    # #891: two rows for one panel gene count as 1 detected gene, not 2.
    df = pd.DataFrame({"Ensembl_Gene_ID": ["A", "A", "B"], "TPM": [10.0, 10.0, 100.0]})
    with pytest.raises(ValueError, match="housekeeping normalization failed"):
        normalize_to_housekeeping(
            df,
            value_cols=["TPM"],
            reference_profile={"A": 5.0, "C": 10.0},
            min_panel_detected=2,
        )
