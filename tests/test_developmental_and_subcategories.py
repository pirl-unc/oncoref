# Licensed under the Apache License, Version 2.0.
"""Tests for managed developmental sources, CTA-O sub-categories, top-20% tissues, and pediatric cautions."""

from __future__ import annotations

from pathlib import Path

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
        "gse247382_human_placenta_tpm": 9606,
        "gse247382_human_placenta_matrix": 9606,
        "gse89497_human_trophoblast_tpm": 9606,
        "gse89497_human_trophoblast_matrix": 9606,
        "gse152248_mouse_placenta_snrna_matrix": 10090,
        "gse152248_mouse_placenta_snrna_clusters": 10090,
        "gse106487_human_spermatogenesis_meta": 9606,
        "gse106487_human_spermatogenesis_raw": 9606,
        "gse86146_human_fetal_pgc_raw": 9606,
        "gse142585_human_testis_meta": 9606,
        "gse142585_human_testis_dge": 9606,
        "gse109033_mouse_testis_barcodes": 10090,
        "gse109033_mouse_testis_genes": 10090,
        "gse109033_mouse_testis_matrix": 10090,
        "gse66582_mouse_preimplantation_fpkm": 10090,
        "emtab6967_mouse_gastrulation_atlas": 10090,
        "gse92283_dog_embryonic_gonad_fpkm": 9615,
        "gse126031_dog_placenta_raw": 9615,
        "gse213796_human_inner_ear_raw": 9606,
        "gse142653_human_pituitary_cellinfo": 9606,
        "gse142653_human_pituitary_counts": 9606,
        "gse107746_human_folliculogenesis_fpkm": 9606,
        "gse148963_human_epididymis_raw": 9606,
        "gse144870_human_postnatal_thymus_raw": 9606,
    }
    for name, expected_tax in expected_artifacts.items():
        assert name in reference_data.REFERENCE_SOURCES, f"Missing {name} in REFERENCE_SOURCES"
        spec = reference_data.REFERENCE_SOURCES[name]
        assert spec["taxonomy_id"] == expected_tax
        assert spec["sha256"]

    all_src = developmental.developmental_sources(species="all")
    assert len(all_src) == 27
    assert set(developmental.DEVELOPMENTAL_SOURCE_ORDER) <= set(all_src["source_id"])
    assert len(developmental.developmental_sources(species="human")) == 17
    assert len(developmental.developmental_sources(species="dog")) == 5
    assert len(developmental.developmental_sources(species="mouse")) == 5
    niche_src = developmental.safety_niche_sources(species="all")
    assert set(niche_src["source_id"]) == {
        "gse213796_human_inner_ear",
        "gse142653_human_fetal_pituitary",
        "gse144870_human_postnatal_thymus",
    }
    # Protected safety-niche atlases must never enter developmental RA promotion order
    assert not (set(niche_src["source_id"]) & set(developmental.DEVELOPMENTAL_SOURCE_ORDER))
    assert set(developmental.placental_sources(species="all")["source_id"]) == {
        "gse247382_human_placenta",
        "gse89497_human_trophoblast",
        "gse152248_mouse_placenta_snrna",
        "gse126031_dog_placenta",
    }
    assert set(developmental.germline_sources(species="all")["source_id"]) == {
        "yan_GSE36552",
        "xue_GSE44183",
        "gse106487_human_spermatogenesis",
        "gse86146_human_fetal_pgc",
        "gse142585_human_testis_scrna",
        "gse107746_human_folliculogenesis",
        "gse200470_dog_oocyte",
        "gse256514_dog_oocyte",
        "gse92283_dog_embryonic_gonad",
        "gse200470_mouse_oocyte",
        "gse109033_mouse_testis_scrna",
        "gse66582_mouse_preimplantation",
    }


def test_developmental_evidence_receipt_and_key_promotions():
    meta = developmental.developmental_evidence_metadata()
    ev_all = developmental.developmental_evidence(species="all")
    assert len(ev_all) == meta["row_count"]
    assert len(ev_all) > 100

    ev_human = developmental.developmental_evidence(species="human")
    # Native units are strictly separated (TPM vs CPM/UMI-CPM)
    assert set(
        ev_human[
            ev_human["source_id"].isin(
                [
                    "yan_GSE36552",
                    "xue_GSE44183",
                    "gse247382_human_placenta",
                    "gse89497_human_trophoblast",
                    "gse106487_human_spermatogenesis",
                    "gse86146_human_fetal_pgc",
                ]
            )
        ]["unit"]
    ) == {"TPM"}
    assert set(ev_human[ev_human["source_id"].eq("gse142585_human_testis_scrna")]["unit"]) == {
        "UMI-CPM"
    }
    assert set(
        ev_human[
            ev_human["source_id"].isin(["xu_GSE157329", "alghadeer_GSE184749", "cao_GSE156793"])
        ]["unit"]
    ) == {"CPM"}
    # Dog prenatal brain is upgraded to exonic-union TPM; mouse placental & testis scRNA stay UMI-CPM
    ev_dog = developmental.developmental_evidence(species="dog")
    assert set(ev_dog["unit"]) == {"TPM"}
    ev_mouse_pl = developmental.placental_evidence(species="mouse", qualifying_only=True)
    assert not ev_mouse_pl.empty and set(ev_mouse_pl["unit"]) == {"UMI-CPM"}
    ev_mouse_germ = developmental.germline_evidence(species="mouse", qualifying_only=True)
    assert set(
        ev_mouse_germ[ev_mouse_germ["source_id"].eq("gse109033_mouse_testis_scrna")]["unit"]
    ) == {"UMI-CPM"}

    # Phase 1-3 promoted all developmental, placental, and germline CA-only genes into CTA
    assert developmental.developmental_promotions(species="all").empty
    h_cta = antigens.table("CTA", species="human").set_index("protein_group_label")
    for sym in (
        "PRR20A/B/C/D/E",
        "FAM90A7",
        "PGAM4",
        "ZNF705D",
        "RBMY1B",
        "RBMY1E",
        "PRR23C",
        "DCAF8L1",
        "LIPJ",
        "PKDREJ",
        "PRDM9",
    ):
        assert sym in h_cta.index
        assert h_cta.loc[sym, "reproductive_unit"] == "TPM"
    # PRDM9 is independently replicated across adult spermatogenesis and fetal PGCs -> CTA-G+Dev
    assert h_cta.loc["PRDM9", "cta_origin_code"] == "CTA-G+Dev"
    for sym in ("HOXB1", "AMELX"):
        assert sym in h_cta.index
        assert h_cta.loc[sym, "reproductive_unit"] == "UMI-CPM"

    m_cta = antigens.table("CTA", species="mouse").set_index("protein_group_label")
    for sym in ("Sohlh1", "Luzp4", "Dcaf8l", "Zglp1", "Rhox2a/Rhox2e", "Gsc"):
        assert sym in m_cta.index
        assert m_cta.loc[sym, "reproductive_unit"] == "UMI-CPM"
    for sym in ("C130073F10Rik", "Eif1ad10/Eif1ad8"):
        assert sym in m_cta.index
        assert m_cta.loc[sym, "reproductive_unit"] == "TPM"

    d_cta = antigens.table("CTA", species="dog").set_index("protein_group_label")
    for sym in (
        "ENSCAFG00000013842",
        "LIN28A",
        "RFPL4B",
        "ZNF334",
        "ENSCAFG00000000485",
        "ENSCAFG00000001473",
    ):
        assert sym in d_cta.index
        assert d_cta.loc[sym, "reproductive_unit"] == "TPM"
    # KHDC3L retains oocyte TPM RA support; its former unstranded LYM_CHOP signal was OOEP antisense bleed (#900)
    d_ra = antigens.table("RA", species="dog").set_index("protein_group_label")
    assert "KHDC3L" in d_ra.index
    assert d_ra.loc["KHDC3L", "reproductive_unit"] == "TPM"

    # Tri-species placental evidence table spans human, mouse, and dog
    pl_all_sp = developmental.placental_evidence(species="all", qualifying_only=True)
    assert set(pl_all_sp["species"]) == {"human", "dog", "mouse"}

    # Synthetic counts_to_exonic_union_tpm unit check (exact TPM scaling & length normalization)
    synth_counts = pd.DataFrame(
        {"s1": [100.0, 200.0], "s2": [50.0, 400.0]},
        index=["G_SHORT", "G_LONG"],
    )
    synth_lens = pd.Series({"G_SHORT": 1000.0, "G_LONG": 2000.0})
    synth_tpm = developmental.counts_to_exonic_union_tpm(
        synth_counts, species="human", lengths_bp=synth_lens
    )
    assert synth_tpm.attrs["unit"] == "TPM"
    assert abs(float(synth_tpm.loc["G_SHORT", "s1"]) - 500_000.0) < 1e-6
    assert abs(float(synth_tpm.loc["G_LONG", "s1"]) - 500_000.0) < 1e-6
    assert abs(float(synth_tpm["s2"].sum()) - 1_000_000.0) < 1e-6


def test_composite_origin_subcategories_and_filtering():
    ctas = antigens.table("CTA", species="human")
    assert len(ctas) == 335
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

    # Pure adult sex-accessory organ-only differentiation antigens (CTA-O); BTN1A1, LALBA, POTEH, RLN1
    # now also qualify in Yan/Xue preimplantation embryo (CTA-Dev+O)
    cta_o = antigens.table("CTA-O", species="human")
    expected_cta_o = {
        "CSN2",
        "TGM4",
        "SEMG2",
        "LCN9",
    }
    assert set(cta_o["protein_group_label"]) == expected_cta_o
    cta_dev_o = antigens.table("CTA-Dev+O", species="human")
    assert {"BTN1A1", "LALBA", "POTEH", "RLN1"} <= set(cta_dev_o["protein_group_label"])

    # SCGB1D4 qualifies in both germline (testis) and sex_organ (prostate/breast), dominated by sex_organ
    scgb = antigens.explain("SCGB1D4", species="human")
    assert scgb["cta_origin_code"] == "CTA-G+O"
    assert scgb["dominant_origin_class"] == "sex_organ"
    assert scgb["reproductive_origin_classes"] == "germline+sex_organ"

    # Non-disjoint composite placental codes (including Phase 2 placenta + Phase 3 spermatogenesis/PGC!)
    assert set(antigens.table("CTA-Dev+Pl", species="human")["protein_group_label"]) == {
        "XAGE3",
        "ERVV-1",
        "ERVV-2",
        "LGALS16",
    }
    assert set(antigens.table("CTA-G+Pl", species="human")["protein_group_label"]) == {
        "MAGEA8",
        "MAGEA10",
        "MAGEA9/B",
        "NY-ESO-1",
    }
    assert set(antigens.table("CTA-G+Dev+Pl", species="human")["protein_group_label"]) == {
        "MAGEA4",
        "MAGEA11",
        "PLAC1",
        "DPPA2",
        "PAGE2",
    }

    # Component filter origin="placenta" (or "Pl") returns ALL 13 CTAs qualifying in placenta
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
        "NY-ESO-1",
        "PAGE2",
        "MAGEA11",
        "MAGEA9/B",
        "DPPA2",
    }
    assert set(pl_short["entity_id"]) == set(pl_all["entity_id"])

    # Excluding exact CTA-O removes the 8 organ-only CTAs while keeping dual CTA-G+O (327 remaining)
    core_ctas = antigens.table("CTA", species="human", exclude_origin="CTA-O")
    assert len(core_ctas) == 335 - len(expected_cta_o)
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
    assert prame["cta_origin_code"] == "CTA-G+Dev"
    assert prame["dominant_origin_class"] == "germline"
    assert "testis" in str(prame["top_sex_tissues_within_20pct"])

    # Multi-species explain surfaces canine oocyte evidence for KHDC3L
    dog_khdc3l = antigens.explain("KHDC3L", species="dog")
    assert "gse200470_dog_oocyte" in str(dog_khdc3l["extended_developmental_hits"])

    # Verify expanded multi-species pediatric & sensory-niche cautions
    ped_h = antigen_annotations.pediatric_cautions(species="human")
    assert {"AMELX", "AMELY"} <= set(ped_h["protein_group_label"])
    ped_d = antigen_annotations.pediatric_cautions(species="dog")
    assert {"LIN28A", "LIN28B", "IGF2BP1"} <= set(ped_d["protein_group_label"])

    niche_h = antigen_annotations.sensory_niche_cautions(species="human")
    assert {"CCDC195", "C1orf232", "CTXND2", "ADAD1", "CIMIP4", "DBX1"} <= set(
        niche_h["protein_group_label"]
    )
    niche_d = antigen_annotations.sensory_niche_cautions(species="dog")
    assert "TECTA" in set(niche_d["protein_group_label"])

    adad1 = antigens.explain("ADAD1", species="human")
    assert adad1["niche_caution"] is True
    assert adad1["niche_caution_compartment"] == "inner_ear_hair_cells"
    assert "GSE213796" in str(adad1["niche_caution_reason"])

    dbx1 = antigens.explain("DBX1", species="human")
    assert dbx1["niche_caution"] is True
    assert dbx1["niche_caution_compartment"] == "brainstem_prebotzinger_respiratory_neurons"

    dog_tecta = antigens.explain("TECTA", species="dog")
    assert dog_tecta["niche_caution"] is True
    assert dog_tecta["niche_caution_compartment"] == "inner_ear_tectorial_membrane"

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
    assert callable(human.sensory_niche_cautions)


def test_developmental_provenance_datacache_contract_and_gene_mapping(monkeypatch, tmp_path):
    # All sources expose complete structured provenance from developmental-sources.json
    src_df = developmental.developmental_sources(species="all")
    for col in (
        "species",
        "taxon_id",
        "source_id",
        "accession",
        "pmid",
        "doi",
        "study",
        "anatomical_compartment",
        "developmental_window",
        "age_convention",
        "assay_type",
        "unit",
        "normalization_note",
        "gene_id_namespace",
        "n_samples_or_cells",
        "n_donors_or_embryos",
        "status",
        "license",
        "publication_url",
        "caveats",
    ):
        assert col in src_df.columns, f"Missing provenance column {col}"

    meta = developmental.source_metadata("xue_GSE44183")
    assert meta["accession"] == "GSE44183"
    assert meta["pmid"] == "23892778"
    assert meta["unit"] == "TPM"
    assert meta["artifacts"] == ["xue_2013_preimplantation"]

    # Ensure developmental.py routes downloads through oncoref._downloads / datacache (never urlretrieve)
    dev_src = Path(developmental.__file__).read_text(encoding="utf-8")
    assert "urlretrieve" not in dev_src
    assert "_downloads.fetch_file" in dev_src

    # Enriched v3 developmental-evidence schema is also loadable via get_data()
    from oncoref.load_dataset import get_data

    ev_gd = get_data("developmental-evidence")
    for col in (
        "taxon_id",
        "member_gene_ids",
        "source_feature_ids",
        "pmid",
        "anatomical_compartment",
        "n_replicates_total",
    ):
        assert col in ev_gd.columns

    # Bidirectional gene mapping across human, dog, and mouse (Ensembl ID, symbol, synonym, PEG)
    h_idx = developmental.gene_index(species="human")
    assert len(h_idx) >= 19_000
    prame_row = h_idx[h_idx["symbol"].eq("PRAME")].iloc[0]
    q_h = developmental.resolve_gene_queries(
        [
            str(prame_row["ensembl_gene_id"]),
            f"{prame_row['ensembl_gene_id']}.99",
            "PRAME",
            str(prame_row["entity_id"]),
            "PRR20A",
            "NONEXISTENT_GENE_XYZ",
        ],
        species="human",
    )
    assert q_h["matched"].tolist() == [True, True, True, True, True, False]
    assert set(q_h.iloc[:4]["entity_id"]) == {str(prame_row["entity_id"])}
    assert q_h.iloc[4]["protein_group_label"] == "PRR20A/B/C/D/E"

    q_d = developmental.resolve_gene_queries(["KHDC3L", "LIN28A"], species="dog")
    assert q_d["matched"].all()
    q_m = developmental.resolve_gene_queries(["C130073F10Rik", "Sycp1"], species="mouse")
    assert q_m["matched"].all()

    # Regression: abbreviated multi-copy PEG labels & custom aliases (NY-ESO-1 -> CTAG1A/CTAG1B,
    # BPY2/B/C -> BPY2B/BPY2C, MAGEA2/B -> MAGEA2B, SSX2/B -> SSX2B, CT47A10..12, VCY1B, TSPY3)
    # must resolve every canonical member gene symbol accurately (zero lost/scrambled symbols).
    tricky = [
        ("CTAG1A", "NY-ESO-1"),
        ("CTAG1B", "NY-ESO-1"),
        ("NY-ESO-1", "NY-ESO-1"),
        ("BPY2B", "BPY2/B/C"),
        ("BPY2C", "BPY2/B/C"),
        ("MAGEA2B", "MAGEA2/B"),
        ("MAGEA9B", "MAGEA9/B"),
        ("SSX2B", "SSX2/B"),
        ("SSX4B", "SSX4/B"),
        ("CT47A10", "CT47A1/10/11/12/2/3/4/5/6/7/8/9"),
        ("CXorf49B", "CXorf49/B"),
        ("TSPY3", "TSPY10/3"),
        ("VCY1B", "VCY/1B"),
    ]
    q_tricky = developmental.resolve_gene_queries([g for g, _ in tricky], species="human")
    assert q_tricky["matched"].all()
    assert q_tricky["protein_group_label"].tolist() == [lbl for _, lbl in tricky]

    # Every human/dog/mouse member Ensembl ID with a canonical symbol must map accurately
    from oncoref import gene_ids
    from oncoref.species_synonyms import load_species_synonyms

    h_by_gid = dict(zip(h_idx["ensembl_gene_id"].astype(str), h_idx["symbol"].astype(str)))
    for gid, sym in h_by_gid.items():
        canon = gene_ids.canonical_gene_symbol(gid)
        if canon:
            assert sym.upper() == canon.upper(), f"human mismatch {gid}: {sym} != {canon}"
    for sp in ("dog", "mouse"):
        sp_idx = developmental.gene_index(species=sp)
        sp_by_gid = dict(zip(sp_idx["ensembl_gene_id"].astype(str), sp_idx["symbol"].astype(str)))
        syn = load_species_synonyms(sp)
        for sym, (gid, tier) in syn.symbol_exact_map.items():
            if tier == "canonical_symbol" and gid in sp_by_gid:
                assert sp_by_gid[gid].upper() == sym.upper(), (
                    f"{sp} mismatch {gid}: {sp_by_gid[gid]} != {sym}"
                )

    # General-purpose full-gene expression loader works offline on verified cached files
    sample_tsv = tmp_path / "xue.tsv.gz"
    pd.DataFrame(
        {
            "Oocyte1": [100.0, 900.0, 0.0],
            "8_cell_1": [500.0, 500.0, 200.0],
        },
        index=["PRAME", "GAPDH", "UNMAPPED_SYNTH"],
    ).to_csv(sample_tsv, sep="\t", compression="gzip")

    monkeypatch.setattr(
        developmental,
        "ensure_source",
        lambda sid, download=False, verbose=False: {"xue_2013_preimplantation": sample_tsv},
    )
    ens_df = developmental.load_source_expression(
        "xue_GSE44183", genes=["PRAME"], map_to="ensembl", download=False
    )
    assert len(ens_df) == 1
    assert ens_df.iloc[0]["symbol"] == "PRAME"
    assert ens_df.iloc[0]["unit"] == "TPM"
    assert ens_df.iloc[0]["Oocyte1"] == pytest.approx(100_000.0)

    nat_df = developmental.load_source_expression("xue_GSE44183", map_to="native", download=False)
    assert set(nat_df["source_feature_id"]) == {"PRAME", "GAPDH", "UNMAPPED_SYNTH"}

    # Canonical multi-copy PEG rollup: sums member genes, reports member completeness, honors require_complete
    # PRR20A/B/C/D/E is a 5-gene human PEG; supplying 2 members must SUM (not max) and flag peg_complete=False
    peg_mat = pd.DataFrame(
        {"s1": [10.0, 25.0, 40.0], "s2": [5.0, 15.0, 0.0]},
        index=["PRR20A", "PRR20B", "PRAME"],
    )
    rolled = developmental.rollup_to_protein_groups(peg_mat, species="human", unit="TPM")
    prr = rolled[rolled["protein_group_label"].eq("PRR20A/B/C/D/E")].iloc[0]
    assert prr["s1"] == pytest.approx(35.0)
    assert prr["s2"] == pytest.approx(20.0)
    assert int(prr["n_members_mapped"]) == 2
    assert int(prr["n_members_expected"]) == 5
    assert bool(prr["peg_complete"]) is False

    prame_peg = rolled[rolled["protein_group_label"].eq("PRAME")].iloc[0]
    assert int(prame_peg["n_members_mapped"]) == 1
    assert int(prame_peg["n_members_expected"]) == 1
    assert bool(prame_peg["peg_complete"]) is True

    strict = developmental.rollup_to_protein_groups(
        peg_mat, species="human", unit="TPM", require_complete=True
    )
    assert set(strict["protein_group_label"]) == {"PRAME"}

    # Verify packaged developmental-evidence table carries explicit PEG member coverage columns
    for col in ("n_members_mapped", "n_members_expected", "peg_complete"):
        assert col in ev_gd.columns


def test_wave_a_folliculogenesis_epididymis_and_pediatric_thymus():
    ev_h = developmental.developmental_evidence(species="human")

    # GSE107746 adult folliculogenesis enforces OR-share gDNA QC + Cufflinks paralog/chrY guards:
    # real oocyte genes (ZP4, NLRP4, BMP15) are measured in native TPM while chrY (TGIF2LY)
    # and paralog-ambiguous FUT5 are excluded from RA promotion.
    foll = ev_h[ev_h["source_id"].eq("gse107746_human_folliculogenesis")]
    assert not foll.empty
    assert set(foll["unit"]) == {"TPM"}
    assert {"ZP4", "NLRP4", "BMP15"} <= set(foll["protein_group_label"])
    assert "TGIF2LY" not in set(foll["protein_group_label"])
    assert "FUT5" not in set(foll["protein_group_label"])

    # GSE148963 proximal epididymis stays in strict native UMI-CPM
    epi = ev_h[ev_h["source_id"].eq("gse148963_human_epididymis")]
    assert not epi.empty
    assert set(epi["unit"]) == {"UMI-CPM"}

    # GSE144870 postnatal pediatric thymus is a protected safety niche and NEVER promotes into RA
    assert "gse144870_human_postnatal_thymus" not in set(ev_h["source_id"])
    thym_meta = developmental.source_metadata("gse144870_human_postnatal_thymus")
    assert thym_meta["status"] == "managed_safety_niche"
    assert thym_meta["pmid"] == "32304633"


def test_human_exception_ctas_have_honest_decision_reason_and_supported_context():
    """All 5 non-standard human CTAs and developmental native-TPM promotions report exact provenance."""
    from oncoref import target_selection

    ts = target_selection.results().set_index("protein_group_label")

    # 3 protamine-diluted testis TF exception CTAs
    for sym in ("FOXR2", "PPP4R3C", "SPATA31A3"):
        row = ts.loc[sym]
        assert row["classification"] == "CTA"
        reason = str(row["decision_reason"])
        assert "protamine-diluted testis TF exception" in reason
        assert "both cancer and reproductive/developmental 10x native-TPM" not in reason

    # 2 fetal UMI-CPM developmental exception CTAs (AMELX must NOT say Testis as supported context!)
    amelx = ts.loc["AMELX"]
    assert amelx["classification"] == "CTA"
    assert "fetal_tooth" in str(amelx["reproductive_supported_context"])
    assert "alghadeer_GSE184749" in str(amelx["reproductive_supported_context"])
    assert str(amelx["reproductive_supported_context"]) != "Testis"
    assert "fetal UMI-CPM" in str(amelx["decision_reason"])
    assert "alghadeer_GSE184749" in str(amelx["decision_reason"])

    hoxb1 = ts.loc["HOXB1"]
    assert hoxb1["classification"] == "CTA"
    assert "xu_GSE157329" in str(hoxb1["reproductive_supported_context"])
    assert "fetal UMI-CPM" in str(hoxb1["decision_reason"])

    # Native-TPM developmental promotions must reflect their embryo/germline source context
    for sym, expected_src in (
        ("PRR23C", "xue_GSE44183"),
        ("RBMY1E", "yan_GSE36552"),
        ("FAM90A7", "yan_GSE36552"),
    ):
        row = ts.loc[sym]
        assert row["classification"] == "CTA"
        assert expected_src in str(row["reproductive_supported_context"])
        assert expected_src in str(row["decision_reason"])


def test_developmental_sources_verified_pmids_dois_and_downstream_sync():
    """All audited developmental source PMIDs/DOIs match primary literature and stay synced."""
    import json

    data_dir = Path(developmental.__file__).resolve().parent / "data"

    sources_df = developmental.developmental_sources(species="all").set_index("source_id")
    expected_bibliographic = {
        "xu_GSE157329": ("36928764", "10.1038/s41556-023-01108-w", "Xu et al. 2023"),
        "alghadeer_GSE184749": (
            "37582367",
            "10.1016/j.devcel.2023.07.013",
            "Alghadeer et al. 2023",
        ),
        "gse247382_human_placenta": (
            "38271627",
            "10.1093/biolre/ioae007",
            "Gonzalez et al. 2024 Biol Reprod",
        ),
        "gse200470_dog_oocyte": (
            "38532500",
            "10.1186/s13059-024-03214-w",
            "Hou et al. 2024 Genome Biol",
        ),
        "gse256514_dog_oocyte": (
            "38532500",
            "10.1186/s13059-024-03214-w",
            "Hou et al. 2024 Genome Biol",
        ),
        "gse200470_mouse_oocyte": (
            "38532500",
            "10.1186/s13059-024-03214-w",
            "Hou et al. 2024 Genome Biol",
        ),
        "gse106487_human_spermatogenesis": (
            "30174296",
            "10.1016/j.stem.2018.08.007",
            "Wang et al. 2018 Cell Stem Cell",
        ),
        "gse142585_human_testis_scrna": (
            "32504559",
            "10.1016/j.devcel.2020.05.010",
            "Shami et al. 2020 Dev Cell",
        ),
        "gse126031_dog_placenta": (
            "31145892",
            "10.1016/j.ygcen.2019.05.019",
            "Nowak et al. 2019 Gen Comp Endocrinol",
        ),
        "gse213796_human_inner_ear": (
            "37289589",
            "10.1016/j.celrep.2023.112623",
            "van der Valk et al. 2023 Cell Rep",
        ),
        "gse142653_human_fetal_pituitary": (
            "33077725",
            "10.1038/s41467-020-19012-4",
            "Zhang et al. 2020 Nat Commun",
        ),
        "gse107746_human_folliculogenesis": (
            "30472193",
            "10.1016/j.molcel.2018.10.029",
            "Zhang et al. 2018 Mol Cell",
        ),
    }
    for sid, (exp_pmid, exp_doi, exp_study_prefix) in expected_bibliographic.items():
        row = sources_df.loc[sid]
        assert str(row["pmid"]) == exp_pmid, f"{sid}: {row['pmid']} != {exp_pmid}"
        assert str(row["doi"]) == exp_doi, f"{sid}: {row['doi']} != {exp_doi}"
        assert str(row["study"]).startswith(exp_study_prefix), f"{sid}: {row['study']}"

    # Every row in developmental-evidence.csv.gz must stay synchronized with developmental-sources.json
    ev_all = developmental.developmental_evidence(species="all")
    source_pmids = {str(sid): str(p or "").strip() for sid, p in sources_df["pmid"].items()}
    for sid, grp in ev_all.groupby("source_id"):
        expected_pmid = source_pmids[str(sid)]
        observed = {str(v or "").strip() for v in grp["pmid"].fillna("")}
        assert observed == {expected_pmid}, (
            f"{sid} evidence PMID drift: {observed} vs {expected_pmid}"
        )

    # Downstream curated receipts and screening tables reflect the audited citations
    oocyte_panel = json.loads(
        (data_dir / "human-adult-oocyte-follicle-rna.json").read_text("utf-8")
    )
    assert "30472193" in str(oocyte_panel["citation"])
    assert "30420494" not in str(oocyte_panel["citation"])

    cautions = json.loads((data_dir / "sensory-niche-cautions.json").read_text("utf-8"))
    for entry in cautions["entries"]:
        if "GSE213796" in str(entry.get("source_citation", "")):
            assert "Cell Rep" in entry["source_citation"]
            assert "Nat Commun" not in entry["source_citation"]
            assert "37289589" in entry["source_citation"]

    dog_sources = pd.read_csv(data_dir / "species/dog/screening-sources.csv").set_index("source_id")
    assert "Nowak et al. 2019 Gen Comp Endocrinol" in str(
        dog_sources.loc["gse126031_dog_placenta", "strain"]
    )
    assert "Hou et al. 2024 Genome Biol" in str(dog_sources.loc["gse200470_dog_oocyte", "strain"])
    assert "Hou et al. 2024 Genome Biol" in str(dog_sources.loc["gse256514_dog_oocyte", "strain"])

    mouse_sources = pd.read_csv(data_dir / "species/mouse/screening-sources.csv").set_index(
        "source_id"
    )
    assert "Hou et al. 2024 Genome Biol" in str(
        mouse_sources.loc["gse200470_mouse_oocyte", "strain"]
    )
