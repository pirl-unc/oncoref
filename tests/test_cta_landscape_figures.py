"""Unit tests for the pirlygenes-parity CTA landscape, TMB, and ICI plotting suite."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scripts.cta_landscape import _figstyle, _shared, cta_patient_counts

ROOT = Path(__file__).resolve().parents[1]


def test_proteoform_id_and_display_aliases():
    assert _shared.proteoform_id(["CTAG1B", "CTAG1A"]) == "CTAG1A/B"
    assert _shared.display_label("CTAG1A/B") == "NY-ESO-1"
    assert _shared.display_label("MAGEA4") == "MAGE-A4"
    assert _shared.proteoform_id(["XAGE1B", "XAGE1A"]) == "XAGE1A/B"
    assert _shared.proteoform_id(["PRAMEF26", "PRAMEF25"]) == "PRAMEF25/26"
    ct47 = _shared.proteoform_id([f"CT47A{i}" for i in range(1, 13)])
    assert ct47 == "CT47A1/2/3/4/5/6/7/8/9/10/11/12"
    assert _shared.display_label(ct47) == "CT47A"


def test_cdna_collapse_includes_ct47a_override():
    m2c = _shared.cdna_member_to_canonical()
    c2s = _shared.cdna_canonical_to_symbol()
    # CTAG1A + CTAG1B share a canonical ID and compact symbol CTAG1A/B
    assert m2c["ENSG00000184033"] == m2c["ENSG00000268651"]
    assert c2s[m2c["ENSG00000184033"]] == "CTAG1A/B"
    # CT47A override collapses all 12 loci onto ENSG00000224089 -> CT47A1/2/.../12
    assert c2s["ENSG00000224089"] == "CT47A1/2/3/4/5/6/7/8/9/10/11/12"


def test_colorectal_pooling_and_evidence_opacity():
    pooled = _shared.pool_colorectal_axis(
        {"COAD_MSI": 44.0, "READ_MSI": 44.0, "SKCM": 44.0}, keep_source_codes=False
    )
    assert pooled == {"CRC_MSI": 44.0, "SKCM": 44.0}

    pooled_n = _shared.pool_colorectal_n({"COAD_MSI": 153.0, "READ_MSI": 153.0, "SKCM": 316.0})
    assert pooled_n == {"CRC_MSI": 153.0, "SKCM": 316.0}

    assert _shared.apd1_alpha(None) == _shared._ALPHA_FLOOR
    assert _shared.apd1_alpha(10.0) == _shared._ALPHA_FLOOR
    assert _shared.apd1_alpha(200.0) == 1.0
    assert _shared._ALPHA_FLOOR < _shared.apd1_alpha(40.0) < 1.0


def test_scale_axis_symlog_preserves_zeros():
    fig, ax = plt.subplots()
    try:
        note = _figstyle.scale_axis(ax, "y", "log", [0.0, 4.0, 20.0, 44.0], unit="%")
        assert ax.get_yscale() == "symlog"
        assert "symlog below 4%" in note
        assert "1 zero values" in note
    finally:
        plt.close(fig)


def test_greedy_matrix_coverage_marginal_gain():
    mat = pd.DataFrame(
        {
            "s1": [100.0, 0.0, 100.0],
            "s2": [100.0, 100.0, 0.0],
            "s3": [0.0, 100.0, 100.0],
            "s4": [0.0, 0.0, 0.0],
        },
        index=["g0", "g1", "g2"],
    )
    order, cum, n = cta_patient_counts._greedy_matrix_coverage(mat, 50.0, inclusive=False)
    assert n == 4
    assert len(order) == 2
    assert np.isclose(cum[0], 0.5)
    assert np.isclose(cum[1], 0.75)


def test_cta_landscape_outline_doc_exists():
    outline = ROOT / "docs/cta-landscape-figures/index.md"
    assert outline.is_file()
    text = outline.read_text(encoding="utf-8")
    for token in (
        "fig13-cta-addressable-us-mortality.png",
        "fig18-matched-checkpoint-response.png",
        "scripts/build_cta_landscape_figures.py",
    ):
        assert token in text


def test_tmb_map_uses_colorectal_tier_medians():
    values = _shared.tmb_map()
    assert values["CRC"] == 4.5
    assert values["CRC_MSI"] == 46.8
    assert "COAD" not in values and "READ" not in values
