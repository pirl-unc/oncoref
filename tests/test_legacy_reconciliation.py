# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.

from __future__ import annotations

import subprocess
import sys
from textwrap import dedent

import pandas as pd

import oncoref
from oncoref import normal_expression_categories, target_selection


def run_in_fresh_python(code: str) -> None:
    # Other tests import the historical modules during collection.
    subprocess.run([sys.executable, "-c", dedent(code)], check=True)


def test_active_queries_leave_cta_unloaded_until_first_explicit_import():
    run_in_fresh_python(
        """
        import sys
        import warnings

        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", DeprecationWarning)
            import oncoref
            assert "oncoref.cta" not in sys.modules
            assert "oncoref._legacy.cta" not in sys.modules

            import oncoref.cli
            from oncoref import antigens
            assert len(antigens.table("CTA", species="human")) == 335
            assert antigens.gene_ids("CTA")
            assert antigens.resolve("MAGE-A4")[0].name == "MAGEA4"
            assert antigens.resolve("nomination:9606:ENSG00000147381")[0].name == "MAGEA4"
            assert "oncoref.cta" not in sys.modules
            assert "oncoref._legacy.cta" not in sys.modules
            assert "oncoref.cta_selection" not in sys.modules
            assert "oncoref._legacy.cta_selection" not in sys.modules
            assert not [w for w in caught if w.category is DeprecationWarning]

            import oncoref.cta
            assert len([w for w in caught if w.category is DeprecationWarning]) == 1
            from oncoref import cta
            assert oncoref.cta is cta is sys.modules["oncoref._legacy.cta"]
            assert len(cta.cta_gene_ids()) > 500

        messages = [str(w.message) for w in caught if w.category is DeprecationWarning]
        assert len(messages) == 1, messages
        assert "'oncoref.cta'" in messages[0]
        assert "2.0.0" in messages[0]
        assert "oncoref.antigens.table('CTA')" in messages[0]
        """
    )


def test_legacy_accessors_do_not_consume_module_warnings():
    run_in_fresh_python(
        """
        import sys
        import warnings
        import oncoref

        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", DeprecationWarning)
            fn = oncoref.cta_gene_ids
            assert fn is oncoref.cta_gene_ids
            upper_fn = oncoref.CTA_gene_ids
            assert not oncoref.human.cta_selection(category="CTA").empty
            assert oncoref.canine.cta_selection(category="CTA").empty
            assert oncoref.mouse.cta_selection(category="CTA").empty
            assert "oncoref.cta" not in sys.modules
            assert "oncoref.cta_selection" not in sys.modules

            from oncoref import cta, cta_selection
            assert fn is cta.cta_gene_ids
            assert upper_fn is cta.CTA_gene_ids
            assert not cta_selection.results(category="CTA").empty

        messages = [str(w.message) for w in caught if w.category is DeprecationWarning]
        for name in (
            "cta_gene_ids", "CTA_gene_ids", "human.cta_selection", "dog.cta_selection",
            "mouse.cta_selection", "cta", "cta_selection",
        ):
            matches = [m for m in messages if f"'oncoref.{name}'" in m]
            assert len(matches) == 1, messages
            assert "2.0.0" in matches[0] and "oncoref.antigens" in matches[0]
        assert "antigen_sets.gene_ids('CTA')" in messages[0]
        assert oncoref.target_selection.POLICY_ID in messages[0]
        """
    )


def test_legacy_api_migrations_covers_all_cta_generations():
    table = oncoref.legacy_api_migrations()
    assert not table.empty
    assert set(table.columns) == {
        "legacy_surface",
        "generation",
        "current_status",
        "replacement_surface",
        "active_policy_id",
        "notes",
    }
    assert oncoref.legacy_api_migration("cta_gene_ids") is not None
    assert oncoref.legacy_api_migration("oncoref.target_sets")["active_policy_id"] == (
        target_selection.POLICY_ID
    )
    assert oncoref.legacy_api_migration("oncoref.normal_expression_categories") is not None
    assert oncoref.legacy_api_migration("nonexistent_module") is None


def test_reconcile_with_target_selection_preserves_unsafe_precedence_and_disposable_cap():
    catalog = target_selection.results()
    reconciled = normal_expression_categories.reconcile_with_target_selection(catalog)
    assert len(reconciled) == len(catalog)
    assert reconciled.attrs["policy_id"] == target_selection.POLICY_ID
    assert set(reconciled["reconciled_normal_profile"]) <= set(
        normal_expression_categories.RECONCILED_NORMAL_PROFILES
    )

    # Every catalog Unsafe row stays unsafe_normal regardless of Disposable values.
    unsafe_mask = catalog["category"].eq("Unsafe")
    assert (reconciled.loc[unsafe_mask, "reconciled_normal_profile"] == "unsafe_normal").all()

    # Review / Sequence / Unscreened tissue never collapse into below_threshold_silent.
    unscreened_mask = catalog["classification"].isin(
        ["Other:Review", "Other:Sequence", "Other:Unscreened tissue"]
    )
    assert (
        reconciled.loc[unscreened_mask, "reconciled_normal_profile"] == "review_or_unscreened"
    ).all()

    # Every Other row remains in the default sequence-subtraction background.
    other_mask = catalog["category"].eq("Other")
    assert reconciled.loc[other_mask, "in_default_subtraction_background"].all()

    disposable = normal_expression_categories.adult_disposable_only_proteins(catalog)
    assert (disposable["target_selection_classification"] == "Other:Expression").all()
    assert (
        (disposable["disposable_max_tpm"] >= target_selection.DETECTION_FLOOR)
        | (disposable["disposable_max_ntpm"] >= target_selection.DETECTION_FLOOR)
    ).all()
    assert (disposable["disposable_max_tpm"] <= target_selection.DISPOSABLE_CAP).all()
    assert (disposable["disposable_max_ntpm"] <= target_selection.DISPOSABLE_CAP).all()
    assert (disposable["normal_reference_tpm"] < target_selection.DETECTION_FLOOR).all()
    assert (disposable["healthy_maximum_ntpm"] < target_selection.DETECTION_FLOOR).all()

    # Synthetic check for disposable_above_cap vs unsafe_normal precedence.
    synthetic = catalog.iloc[:2].copy()
    synthetic.loc[synthetic.index[0], "category"] = "Unsafe"
    synthetic.loc[synthetic.index[0], "classification"] = "Unsafe"
    synthetic.loc[synthetic.index[0], "disposable_max_tpm"] = 10.0
    synthetic.loc[synthetic.index[1], "category"] = "Other"
    synthetic.loc[synthetic.index[1], "classification"] = "Other:Expression"
    synthetic.loc[synthetic.index[1], "is_target_candidate"] = False
    for col in (
        "normal_screen_pass",
        "required_coverage_complete",
        "identity_translation_pass",
        "evidence_resolved",
        "sequence_pass",
    ):
        synthetic.loc[synthetic.index[1], col] = True
    synthetic.loc[synthetic.index[1], "expression_bounds_pass"] = False
    synthetic.loc[synthetic.index[1], "disposable_max_tpm"] = 50.0
    synthetic.loc[synthetic.index[1], "disposable_max_ntpm"] = 0.0
    synthetic.loc[synthetic.index[1], "normal_reference_tpm"] = 0.0
    synthetic.loc[synthetic.index[1], "healthy_maximum_ntpm"] = 0.0

    syn_rec = normal_expression_categories.reconcile_with_target_selection(synthetic)
    assert list(syn_rec["reconciled_normal_profile"]) == [
        "unsafe_normal",
        "disposable_above_cap",
    ]
    assert pd.Series(syn_rec["in_default_subtraction_background"]).all()
