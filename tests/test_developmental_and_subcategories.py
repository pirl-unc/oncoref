# Licensed under the Apache License, Version 2.0.
"""Tests for managed developmental sources, CTA-O sub-categories, top-20% tissues, and pediatric cautions."""

from __future__ import annotations

import pandas as pd
import pytest

from oncoref import antigen_annotations, antigens, developmental, human, reference_data


def test_developmental_sources_registered_in_reference_data():
    expected_artifacts = {
        "xue_2013_preimplantation": 9606,
        "yan_2013_preimplantation_series_matrix": 9606,
        "xu_2023_organogenesis_cells": 9606,
        "xu_2023_organogenesis_genes": 9606,
        "xu_2023_organogenesis_counts": 9606,
        "alghadeer_2023_tooth_cells": 9606,
        "alghadeer_2023_tooth_genes": 9606,
        "alghadeer_2023_tooth_counts": 9606,
        "cao_2020_fetal_genes": 9606,
        "cao_2020_fetal_tissue_expr": 9606,
        "cao_2020_fetal_celltype_expr": 9606,
        "cao_2020_fetal_celltype_frac": 9606,
        "gse200470_mammalian_oocytes_tpm": 9615,
        "gse256514_mammalian_oocytes_tpm": 9615,
        "gse347336_canine_prenatal_brain": 9615,
    }
    for name, expected_tax in expected_artifacts.items():
        assert name in reference_data.REFERENCE_SOURCES, f"Missing {name} in REFERENCE_SOURCES"
        spec = reference_data.REFERENCE_SOURCES[name]
        assert spec["taxonomy_id"] == expected_tax
        assert spec["sha256"]

    all_src = developmental.developmental_sources(species="all")
    assert len(all_src) == 11
    assert set(developmental.DEVELOPMENTAL_SOURCE_ORDER) <= set(all_src["source_id"])
    assert len(developmental.developmental_sources(species="human")) == 7
    assert len(developmental.developmental_sources(species="dog")) == 3
    assert len(developmental.developmental_sources(species="mouse")) == 1


def test_developmental_evidence_receipt_and_key_promotions():
    meta = developmental.developmental_evidence_metadata()
    ev_all = developmental.developmental_evidence(species="all")
    assert len(ev_all) == meta["row_count"]
    assert len(ev_all) > 100

    ev_human = developmental.developmental_evidence(species="human")
    # Native units are strictly separated (TPM vs CPM)
    assert set(ev_human[ev_human["source_id"].isin(["yan_GSE36552", "xue_GSE44183"])]["unit"]) == {
        "TPM"
    }
    assert set(
        ev_human[
            ev_human["source_id"].isin(["xu_GSE157329", "alghadeer_GSE184749", "cao_GSE156793"])
        ]["unit"]
    ) == {"CPM"}

    promos_human = developmental.developmental_promotions(species="human")
    promo_labels = set(promos_human["protein_group_label"])
    # Native-TPM 4-cell/8-cell ZGA promotions (multi-embryo replicated)
    for sym in ("PRR20A/B/C/D/E", "FAM90A7", "PGAM4", "ZNF705D", "RBMY1B", "RBMY1E", "PRR23C"):
        assert sym in promo_labels, f"Expected {sym} in developmental promotions"

    # Native-CPM post-gastrulation organogenesis / fetal tooth promotions
    assert "HOXB1" in promo_labels
    assert "AMELX" in promo_labels

    # Native-TPM-only filter excludes CPM-only organogenesis/tooth hits
    promos_tpm = developmental.developmental_promotions(species="human", native_tpm_only=True)
    tpm_labels = set(promos_tpm["protein_group_label"])
    assert "PRR20A/B/C/D/E" in tpm_labels
    assert "PGAM4" in tpm_labels
    assert "AMELX" not in tpm_labels
    assert "HOXB1" not in tpm_labels

    # Dog developmental promotions: native-TPM isolated oocytes + native-CPM prenatal brain
    promos_dog_all = developmental.developmental_promotions(species="dog")
    dog_all_labels = set(promos_dog_all["protein_group_label"])
    for sym in ("KHDC3L", "LIN28A", "RFPL4B", "ZNF334"):
        assert sym in dog_all_labels, f"Expected canine promotion {sym}"
    promos_dog_tpm = developmental.developmental_promotions(species="dog", native_tpm_only=True)
    dog_tpm_labels = set(promos_dog_tpm["protein_group_label"])
    assert {"KHDC3L", "LIN28A", "RFPL4B"} <= dog_tpm_labels
    assert "ZNF334" not in dog_tpm_labels

    # Mouse native-TPM oocyte promotion
    promos_mouse = developmental.developmental_promotions(species="mouse", native_tpm_only=True)
    assert "C130073F10Rik" in set(promos_mouse["protein_group_label"])


def test_composite_origin_subcategories_and_filtering():
    ctas = antigens.table("CTA", species="human")
    assert len(ctas) == 322
    for col in (
        "dominant_origin_class",
        "reproductive_origin_class",
        "reproductive_origin_classes",
        "cta_origin_code",
        "qualifying_sex_tissues",
        "top_normal_tissues_within_20pct",
        "top_sex_tissues_within_20pct",
        "pediatric_caution",
        "pediatric_caution_niche",
        "pediatric_caution_reason",
    ):
        assert col in ctas.columns

    # Exact 8 adult sex-accessory organ-only differentiation antigens (CTA-O)
    cta_o = antigens.table("CTA-O", species="human")
    expected_cta_o = {
        "LALBA",
        "CSN2",
        "BTN1A1",
        "TGM4",
        "RLN1",
        "SEMG2",
        "POTEH",
        "LCN9",
    }
    assert set(cta_o["protein_group_label"]) == expected_cta_o

    # SCGB1D4 qualifies in both germline (testis) and sex_organ (prostate/breast), dominated by sex_organ
    scgb = antigens.explain("SCGB1D4", species="human")
    assert scgb["cta_origin_code"] == "CTA-G+O"
    assert scgb["dominant_origin_class"] == "sex_organ"
    assert scgb["reproductive_origin_classes"] == "germline+sex_organ"

    # Non-disjoint composite placental codes: CTA-Pl (2), CTA-Dev+Pl (4), CTA-G+Pl (1), CTA-G+Dev+Pl (1)
    assert set(antigens.table("CTA-Pl", species="human")["protein_group_label"]) == {
        "PLAC1",
        "MAGEA10",
    }
    assert set(antigens.table("CTA-Dev+Pl", species="human")["protein_group_label"]) == {
        "XAGE3",
        "ERVV-1",
        "ERVV-2",
        "LGALS16",
    }
    assert set(antigens.table("CTA-G+Pl", species="human")["protein_group_label"]) == {"MAGEA8"}
    assert set(antigens.table("CTA-G+Dev+Pl", species="human")["protein_group_label"]) == {"MAGEA4"}

    # Component filter origin="placenta" (or "Pl") returns ALL 8 CTAs qualifying in placenta
    pl_all = antigens.table("CTA", species="human", origin="placenta")
    pl_short = antigens.table("CTA", species="human", origin="Pl")
    assert set(pl_all["protein_group_label"]) == {
        "PLAC1",
        "MAGEA10",
        "XAGE3",
        "ERVV-1",
        "ERVV-2",
        "LGALS16",
        "MAGEA8",
        "MAGEA4",
    }
    assert set(pl_short["entity_id"]) == set(pl_all["entity_id"])

    # Excluding exact CTA-O removes the 8 organ-only CTAs while keeping dual CTA-G+O (314 remaining)
    core_ctas = antigens.table("CTA", species="human", exclude_origin="CTA-O")
    assert len(core_ctas) == 322 - len(expected_cta_o)
    assert not (set(core_ctas["protein_group_label"]) & expected_cta_o)
    assert "SCGB1D4" in set(core_ctas["protein_group_label"])

    # Excluding component "sex_organ" removes every CTA qualifying in adult sex-accessory organs
    no_organ = antigens.table("CTA", species="human", exclude_origin="sex_organ")
    assert "SCGB1D4" not in set(no_organ["protein_group_label"])
    assert not (set(no_organ["protein_group_label"]) & expected_cta_o)

    # Legacy CTA-E still resolves to Pregnancy / peripartum-only without collision
    assert not antigen_annotations.is_origin_code("CTA-E")
    assert not antigen_annotations.is_origin_code("CTA-P")
    assert antigen_annotations.is_origin_code("CTA-Dev+Pl")
    cta_e_legacy = antigens.table("CTA-E", species="human")
    cta_p = antigens.table("CTA-P", species="human")
    assert set(cta_e_legacy["entity_id"]) == set(cta_p["entity_id"])


def test_within_20pct_top_tissues_pediatric_caution_and_multispecies_explain():
    amelx = antigens.explain("AMELX", species="human")
    assert amelx["pediatric_caution"] is True
    assert amelx["pediatric_caution_niche"] == "developing_tooth_enamel"
    assert "alghadeer_GSE184749" in str(amelx["extended_developmental_hits"])
    assert "amygdala" in str(amelx["top_normal_tissues_within_20pct"])

    tgm4 = antigens.explain("TGM4", species="human")
    assert tgm4["cta_origin_code"] == "CTA-O"
    assert tgm4["dominant_origin_class"] == "sex_organ"
    assert tgm4["reproductive_origin_classes"] == "sex_organ"
    assert "prostate" in str(tgm4["top_sex_tissues_within_20pct"])
    assert "resting_breast" in str(tgm4["qualifying_sex_tissues"])
    assert tgm4["pediatric_caution"] is False

    prame = antigens.explain("PRAME", species="human")
    assert prame["cta_origin_code"] == "CTA-G"
    assert prame["dominant_origin_class"] == "germline"
    assert "testis" in str(prame["top_sex_tissues_within_20pct"])

    # Multi-species explain surfaces canine oocyte evidence for KHDC3L
    dog_khdc3l = antigens.explain("KHDC3L", species="dog")
    assert "gse200470_dog_oocyte" in str(dog_khdc3l["extended_developmental_hits"])

    # Verify exact 80%-of-max formatting behavior directly
    fmt = antigen_annotations._format_within_20pct(
        {"prostate": 100.0, "seminal vesicle": 82.0, "testis": 79.9}, unit="TPM"
    )
    assert "prostate (100.0 TPM)" in fmt
    assert "seminal vesicle (82.0 TPM)" in fmt
    assert "testis" not in fmt


@pytest.mark.parametrize("species", ["human", "dog", "mouse"])
def test_origin_summary_works_across_all_species(species: str):
    summary = antigen_annotations.origin_summary(species=species)
    assert isinstance(summary, pd.DataFrame)
    assert not summary.empty
    assert "CTA-G" in set(summary["cta_origin_code"])
    assert "reproductive_origin_classes" in summary.columns
    assert set(summary["dominant_origin_class"]) <= set(
        antigen_annotations.REPRODUCTIVE_ORIGIN_CLASSES
    )


def test_human_module_exports():
    assert human.developmental is developmental
    assert human.antigen_annotations is antigen_annotations
    assert callable(human.developmental_promotions)
    assert callable(human.origin_summary)
    assert callable(human.pediatric_cautions)
