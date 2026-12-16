"""Cross-species zero-drift regression tests for cancer-code compartment and native-panel maps."""

from __future__ import annotations

import pandas as pd

from oncoref import canine, human, library_qc, mouse
from oncoref import species_target_selection as sts


def _live_cancer_codes() -> set[str]:
    from importlib.resources import files

    reg = pd.read_csv(files("oncoref").joinpath("data/cancer-type-registry.csv"))
    codes = set(reg["code"].dropna().astype(str).str.strip())
    for mod in (human, canine, mouse):
        tc = mod.tumor_cohorts()
        if "cancer_code" in tc.columns:
            codes.update(tc["cancer_code"].dropna().astype(str).str.strip())
        cl = mod.cell_lines()
        if "cancer_code" in cl.columns:
            codes.update(cl["cancer_code"].dropna().astype(str).str.strip())
    return {c for c in codes if c}


def test_no_stale_codes_in_homologous_cancer_codes_by_compartment():
    live = _live_cancer_codes()
    referenced = set().union(*sts.HOMOLOGOUS_CANCER_CODES_BY_COMPARTMENT.values())
    stale = sorted(referenced - live)
    assert stale == [], f"Stale/unknown codes in HOMOLOGOUS_CANCER_CODES_BY_COMPARTMENT: {stale}"


def test_no_stale_codes_in_cancer_code_native_panels():
    live = _live_cancer_codes()
    stale = sorted(set(library_qc.CANCER_CODE_NATIVE_PANELS) - live)
    assert stale == [], f"Stale/unknown codes in CANCER_CODE_NATIVE_PANELS: {stale}"


def test_homologous_cancer_codes_subtype_inheritance_and_species_scoping():
    breast_h = sts.homologous_cancer_codes("resting_breast", species="human")
    assert {"BRCA", "BRCA_HER2", "BRCA_TNBC", "BRCA_Basal"} <= breast_h
    assert "BRCA_Her2" not in breast_h

    uterus_h = sts.homologous_cancer_codes("uterus", species="human")
    assert {"UCEC", "UCEC_CNH", "UCEC_POLE", "UCS", "SARC_ESS_HG", "SARC_ESS_LG"} <= uterus_h

    # Species scoping prevents mouse/dog prostate codes from inflating human pigeonhole denominators
    assert sts.homologous_cancer_codes("prostate", species="human") == frozenset({"PRAD"})
    assert sts.homologous_cancer_codes("prostate", species="mouse") == frozenset(
        {"RM1", "NEPC_GEMM"}
    )
    assert sts.homologous_cancer_codes("prostate", species="dog") == frozenset({"PRAD"})

    # Canine mammary/osteosarcoma/glioma codes resolve cleanly
    assert {"CMT", "CMT_2026", "CMT_CPMV"} <= sts.homologous_cancer_codes(
        "lactating_mammary", species="dog"
    )
    assert {"OSA", "OSA_NCI", "OSA_PM", "OSA_GR", "OSA_BON"} <= sts.homologous_cancer_codes(
        "bone", species="dog"
    )
    assert {"GLIOMA", "GLIOMA_G23"} <= sts.homologous_cancer_codes("brain", species="dog")

    # Mouse live tumor cohort codes resolve cleanly
    assert {
        "GL261_TUMOR",
        "CT2A_TUMOR",
        "SB28_TUMOR",
        "MADR_GLIOMA",
    } <= sts.homologous_cancer_codes("brain", species="mouse")
    assert {"LLC", "KP_LUAD", "SCLC_GEMM"} <= sts.homologous_cancer_codes("lung", species="mouse")
    assert {"MC38", "CT26", "CRC_AOMDSS"} <= sts.homologous_cancer_codes("colon", species="mouse")

    # Subtypes inherit parent homologous compartment in classify_tumor_activation_mode
    assert (
        sts.classify_tumor_activation_mode(
            is_cancer_antigen=True,
            qualifying_cancer_codes=["BRCA_HER2"],
            reproductive_qualifying_compartments="lactating_breast",
        )
        == "lineage_retained"
    )
    assert (
        sts.classify_tumor_activation_mode(
            is_cancer_antigen=True,
            qualifying_cancer_codes=["UCEC_CNH", "SARC_ESS_HG"],
            reproductive_qualifying_compartments="endometrium",
        )
        == "lineage_retained"
    )


def test_native_panels_for_cancer_code_walks_parent_ontology():
    assert library_qc.native_panels_for_cancer_code("WILMS") == frozenset({"kidney"})
    assert library_qc.native_panels_for_cancer_code("HEPB") == frozenset({"liver"})
    assert library_qc.native_panels_for_cancer_code("NET_PANCREAS") == frozenset({"pancreas"})
    assert library_qc.native_panels_for_cancer_code("NEC_LUNG_LARGECELL") == frozenset({"lung"})
    assert library_qc.native_panels_for_cancer_code("SGC") == frozenset(
        {"salivary_gland", "squamous_epithelium"}
    )
    # Subtype inheritance via parent_code in cancer-type-registry.csv
    assert library_qc.native_panels_for_cancer_code("MBL_WNT") == frozenset({"brain"})
    assert library_qc.native_panels_for_cancer_code("NBL_MYCNamp") == frozenset(
        {"brain", "adrenal_gland"}
    )
    assert library_qc.native_panels_for_cancer_code("SARC_RMS_ERMS") == frozenset(
        {"striated_muscle"}
    )
    assert library_qc.native_panels_for_cancer_code("LUAD_EGFR") == frozenset({"lung"})
    assert library_qc.native_panels_for_cancer_code("HNSC_HPVpos") == frozenset(
        {"squamous_epithelium", "salivary_gland"}
    )
