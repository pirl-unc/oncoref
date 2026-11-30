"""Replay the frozen human policy with and without explicit clinical clearances."""

from pathlib import Path
from unittest.mock import patch

import pandas as pd

from oncoref import clinical_organ_clearance, human_screening_inputs, target_selection, tcr_trials

OUTPUT = (
    Path(__file__).resolve().parents[1] / "docs/antigen-whitepaper/clinical-clearance-ablation.csv"
)


def main():
    released = target_selection.results().set_index("entity_id").classification.sort_index()
    calls = {}
    for enabled in (True, False):
        catalog = human_screening_inputs.evaluate_human_catalog(
            include_clinical_clearances=enabled
        ).catalog
        calls[enabled] = catalog.set_index("entity_id").classification.sort_index()
    pd.testing.assert_series_equal(released, calls[True], check_dtype=False)
    aligned = calls[False].reindex(released.index)
    if aligned.isna().any() or len(calls[False]) != len(released):
        raise ValueError("Ablated evaluation changed the protein-group universe")
    trials = tcr_trials.gold_standard()[
        [
            "benchmark_id",
            "entity_id",
            "target_symbol",
            "product_name",
            "linked_product_id",
            "clinical_stratum",
            "specificity_grade_band",
            "observed_clinical_toxicities",
            "cross_recognized_symbols",
            "source_url",
        ]
    ].copy()
    ledger = clinical_organ_clearance.clearances_table()
    trials["clinical_ledger_entries_for_product"] = trials.linked_product_id.map(
        ledger.groupby("product_id").clearance_id.agg("|".join)
    ).fillna("")
    trials["released_primary_call"] = trials.entity_id.map(released)
    trials["without_clinical_clearances"] = trials.entity_id.map(aligned)
    if trials[["released_primary_call", "without_clinical_clearances"]].isna().any().any():
        raise ValueError("Unmapped clinical target")
    # Mask only the held-out product's entries. Do not split shared receptors by target.
    # Products absent from this ledger already have no explicit clearance to withhold.
    doc = clinical_organ_clearance.ledger()
    trials["primary_call_without_product_clearances"] = trials.released_primary_call
    for product in trials.linked_product_id.dropna().unique():
        entries = [entry for entry in doc["entries"] if entry["product_id"] != product]
        if len(entries) == len(doc["entries"]):
            continue
        with patch.object(
            clinical_organ_clearance, "ledger", return_value={**doc, "entries": entries}
        ):
            fold = human_screening_inputs.evaluate_human_catalog().catalog.set_index("entity_id")
        rows = trials.linked_product_id.eq(product)
        trials.loc[rows, "primary_call_without_product_clearances"] = trials.loc[
            rows, "entity_id"
        ].map(fold.classification)
    trials["policy_id"] = target_selection.POLICY_ID
    trials.to_csv(OUTPUT, index=False)
    print(f"{released.ne(aligned).sum()} of {len(released)} classifications changed")


if __name__ == "__main__":
    main()
