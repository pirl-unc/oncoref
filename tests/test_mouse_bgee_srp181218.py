# Licensed under the Apache License, Version 2.0.
"""Regression tests for Bgee 15.2 mouse SRP181218 Heart/colon anatomy reconciliation (#979)."""

from __future__ import annotations

import build_mouse_target_catalog as bmtc
import pandas as pd
import pytest

MISLABELED_HEART_IDS = (
    "SRX5279912",
    "SRX5279922",
    "SRX5279929",
    "SRX5279939",
    "SRX5279948",
    "SRX5279958",
)
TRUE_COLON_IDS = (
    "SRX5279911",
    "SRX5279921",
    "SRX5279928",
    "SRX5279938",
    "SRX5279947",
    "SRX5279957",
)


def test_srp181218_mislabeled_heart_libraries_route_to_heart_and_true_colon_stays_colon():
    rows = [
        {
            "Experiment ID": "SRP181218",
            "Library ID": lid,
            "Anatomical entity name": "colon",
            "Anatomical entity author annotation": "Heart",
            "Stage name": "8-week-old stage (mouse)",
        }
        for lid in MISLABELED_HEART_IDS
    ] + [
        {
            "Experiment ID": "SRP181218",
            "Library ID": lid,
            "Anatomical entity name": "colon",
            "Anatomical entity author annotation": "Colon",
            "Stage name": "8-week-old stage (mouse)",
        }
        for lid in TRUE_COLON_IDS
    ]
    selected = bmtc.select_bgee_experiment_libraries(pd.DataFrame(rows), "SRP181218")

    assert set(selected) == set(MISLABELED_HEART_IDS) | set(TRUE_COLON_IDS)
    for lid in MISLABELED_HEART_IDS:
        assert selected[lid] == ("normal", "heart", "8-week-old stage (mouse)")
    for lid in TRUE_COLON_IDS:
        assert selected[lid] == ("normal", "colon", "8-week-old stage (mouse)")


def test_unreconciled_bgee_anatomy_author_conflict_raises():
    with pytest.raises(ValueError, match="Unreconciled Bgee anatomy conflict"):
        bmtc.resolve_bgee_library_anatomy("SRP181218", "SRX9999999", "colon", "Heart")

    with pytest.raises(ValueError, match="Unreconciled Bgee anatomy conflict"):
        bmtc.resolve_bgee_library_anatomy("GSE41637", "SRX0000001", "liver", "Brain")


def test_non_conflicting_bgee_anatomy_and_author_annotations_pass():
    assert (
        bmtc.resolve_bgee_library_anatomy("GSE41637", "SRX123", "adult mammalian kidney", "kidney")
        == "adult mammalian kidney"
    )
    assert (
        bmtc.resolve_bgee_library_anatomy("SRP013027", "SRX124", "sigmoid colon", "sigmoid colon")
        == "sigmoid colon"
    )
    assert (
        bmtc.resolve_bgee_library_anatomy("DRP003810", "DRX125", "embryo", "10 pooled embryos")
        == "embryo"
    )
