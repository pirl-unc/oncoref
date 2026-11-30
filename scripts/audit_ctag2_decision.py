"""Replay the released human policy with each of CTAG2's two adjudication inputs masked."""

from itertools import product
from pathlib import Path
from unittest.mock import patch

import pandas as pd

from oncoref import clinical_organ_clearance, human_screening_inputs, target_selection

OUTPUT = Path(__file__).resolve().parents[1] / "docs/antigen-whitepaper/ctag2-decision-replay.csv"


def main():
    ledger = clinical_organ_clearance.ledger()
    released = target_selection.results().set_index("entity_id").classification.sort_index()
    entity = ledger["locus_attributions"]["CTAG2"]["entity_id"]
    clearance_id = "COC-20261123-CTAG2-LETE-CEL"
    if sum(entry["clearance_id"] == clearance_id for entry in ledger["entries"]) != 1:
        raise ValueError("Expected exactly one CTAG2 lete-cel clearance record")
    rows = []
    for lung, locus in product((True, False), repeat=2):
        masked = {
            **ledger,
            "entries": [
                entry
                for entry in ledger["entries"]
                if lung or entry["clearance_id"] != clearance_id
            ],
            "locus_attributions": {
                gene: record
                for gene, record in ledger["locus_attributions"].items()
                if locus or gene != "CTAG2"
            },
        }
        with patch.object(clinical_organ_clearance, "ledger", return_value=masked):
            evaluated = human_screening_inputs.evaluate_human_catalog().catalog
        calls = evaluated.set_index("entity_id").classification.sort_index()
        pd.testing.assert_index_equal(calls.index, released.index)
        if lung and locus:
            pd.testing.assert_series_equal(calls, released, check_dtype=False)
        rows.append(
            {
                "policy_id": target_selection.POLICY_ID,
                "entity_id": entity,
                "ctag2_lete_cel_entry": lung,
                "ctag2_xq28_attribution": locus,
                "classification": calls.at[entity],
                "other_groups_changed": int(calls.drop(entity).ne(released.drop(entity)).sum()),
            }
        )
    pd.DataFrame(rows).to_csv(OUTPUT, index=False)


if __name__ == "__main__":
    main()
