"""End-to-end tests for the quantitative Ensembl 98 CanFam3.1 canine antigen catalog."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import oncoref
from oncoref import (
    antigen_sets,
    canine,
    cli,
    data_manifest,
    host_context,
    reference_data,
    species_target_selection,
    target_selection,
)
from oncoref.species_policies import ROLE_IDS


def test_dog_catalog_genome_wide_partition_and_eight_active_pillars():
    cov = canine.target_selection_coverage()
    assert cov["taxon_id"] == 9615
    assert cov["species"] == "dog"
    assert cov["selection_status"] == "evaluated"
    assert cov["comparison_unit"] == "TPM"
    assert cov["thresholds"]["negative_ihc_multipliers"] == {}
    assert set(cov["populated_inputs"]) == set(ROLE_IDS)
    assert cov["missing_inputs"] == []

    ds = canine.screening_datasets()
    assert set(ds.role) == set(ROLE_IDS)
    assert int(ds.status.eq("active_in_catalog").sum()) >= 8

    cat = canine.target_selection()
    assert len(cat) == 20082
    assert cat.entity_id.is_unique
    loci = cat.member_gene_ids.map(json.loads).explode()
    assert loci.is_unique
    assert len(loci) == 20199
    assert all(str(g).startswith("ENSCAFG") for g in loci)

    ca = cat.is_cancer_antigen.astype(bool)
    ra = cat.is_reproductive_antigen.astype(bool)
    cta = cat.is_cta.astype(bool)
    cand = cat.is_target_candidate.astype(bool)
    assert (ca & ra).equals(cta)
    assert (ca | ra).equals(cand)
    assert int(cta.sum()) == 102
    assert int((ca & ~ra).sum()) == 99
    assert int((ra & ~ca).sum()) == 371
    assert int(cat.category.eq("Unsafe").sum()) == 17226
    assert int(cat.rare_cell_status.eq("established").sum()) >= 8900
    assert {c: int(cat.category.eq(c).sum()) for c in target_selection.CATEGORIES} == cov["counts"]
    assert set(cat.loc[cta, "tumor_activation_mode"]) == {
        "ectopic",
        "ectopic_and_lineage_retained",
        "lineage_retained",
    }


def test_dog_sources_cohorts_and_all_fourteen_curated_nominations_resolve():
    sources = canine.screening_sources()
    assert len(sources) >= 30
    assert sources.source_id.is_unique
    assert sources.sha256.str.fullmatch(r"[0-9a-f]{64}").all()
    assert (sources["bytes"] > 0).all()

    cohorts = canine.tumor_cohorts()
    assert len(cohorts) == 24
    assert set(cohorts.cancer_code) == {
        "OSA_NCI",
        "CMT",
        "HSA",
        "LYM",
        "GLIOMA",
        "LYM_CHOP",
        "GLIOMA_G23",
        "URO",
        "STS",
        "COSCC",
        "HS",
        "THCA",
        "LEUK",
        "MNG",
        "PCPG",
        "PRAD",
        "PTCL",
        "BCL",
        "NRSTS",
        "CMT_2026",
        "CMT_CPMV",
        "OSA_PM",
        "OSA_GR",
        "OSA_BON",
    }
    assert (cohorts.model_kind == "spontaneous_patient_tumor").all()
    assert int(cohorts.n_samples.sum()) == 826
    assert int(cohorts.set_index("cancer_code").loc["GLIOMA_G23", "n_samples"]) == 11
    assert int(cohorts.set_index("cancer_code").loc["PCPG", "n_samples"]) == 19
    assert int(cohorts.set_index("cancer_code").loc["PRAD", "n_samples"]) == 11
    assert int(cohorts.set_index("cancer_code").loc["PTCL", "n_samples"]) == 6
    assert int(cohorts.set_index("cancer_code").loc["BCL", "n_samples"]) == 7
    assert int(cohorts.set_index("cancer_code").loc["NRSTS", "n_samples"]) == 9
    assert int(cohorts.set_index("cancer_code").loc["CMT_2026", "n_samples"]) == 19
    assert int(cohorts.set_index("cancer_code").loc["CMT_CPMV", "n_samples"]) == 11
    assert int(cohorts.set_index("cancer_code").loc["OSA_PM", "n_samples"]) == 7
    assert int(cohorts.set_index("cancer_code").loc["OSA_GR", "n_samples"]) == 29
    assert int(cohorts.set_index("cancer_code").loc["OSA_BON", "n_samples"]) == 3
    # Low-depth FFPE library 43917_FFPE_od.bam (<2M mapped counts) is excluded from GLIOMA_G23
    assert (
        canine.target_selection("ENSCAFG00000031694").iloc[0].classification == "Other:Expression"
    )
    # Paired primary+metastasis dogs (0620, 0621, 1022) in GSE238110 are collapsed per dog;
    # GSE308838 CMT_2026 adds +1 and GSE87649 OSA_GR adds +8 HORMAD1 witnesses (56 -> 57 -> 65)
    assert int(canine.target_selection("HORMAD1").iloc[0].independent_patients_at_tenfold) == 65

    # GSE95048 intracranial meningioma (MNG) lifts genuine canine CTAs
    for mng_cta in ("TDRD9", "WFDC10B", "TEX47"):
        row = canine.target_selection(mng_cta).iloc[0]
        assert row.classification == "CTA"
        assert row.tumor_top_cancer_code == "MNG"

    # GSE223526 pheochromocytoma/paraganglioma (PCPG) lifts HCRTR2 to CTA and adds PCPG witnesses
    hcrtr2 = canine.target_selection("HCRTR2").iloc[0]
    assert hcrtr2.classification == "CTA"
    assert hcrtr2.tumor_top_cancer_code == "PCPG"
    assert int(canine.target_selection("ANTXRL").iloc[0].independent_patients_at_tenfold) >= 5

    # GSE122916 prostate carcinoma (PRAD) lifts oncofetal CLDN6 to CTA-P
    cldn6 = canine.target_selection("CLDN6").iloc[0]
    assert cldn6.classification == "CTA"
    assert cldn6.tumor_top_cancer_code == "PRAD"
    assert cldn6.sex_restriction_code == "CTA-P"

    # GSE122347 CD4+ PTCL lifts tumor-ectopic DNAH8 to CTA-M while unstranded opposite-strand
    # overlap and matched healthy CD4+ control masks block antisense/leukocyte artifacts (#900)
    dnah8 = canine.target_selection("DNAH8").iloc[0]
    assert dnah8.classification == "CTA"
    assert dnah8.tumor_top_cancer_code == "PTCL"
    for blocked in ("FANCD2OS", "CCDC38", "C6H1orf146"):
        assert (
            canine.target_selection(blocked).iloc[0].classification == "Reproductive Antigen only"
        )
    assert (
        canine.target_selection("ENSCAFG00000016002").iloc[0].classification == "Other:Expression"
    )
    assert canine.target_selection("ENSCAFG00000000653").iloc[0].tumor_top_cancer_code != "PRAD"

    cell_lines = canine.cell_lines()
    assert len(cell_lines) == 19
    assert {
        "CLBL-1",
        "HS_BD",
        "MGT_122",
        "CMT-U27",
        "CF41.Mg",
        "OSCA.78",
        "OSCA.8",
        "CMM2",
        "CMM12",
        "CMM10",
    } <= set(cell_lines.model_id)
    # GSE208269 CMM12 provides a pure canine melanoma cell-line model for oncofetal CLDN6
    assert canine.target_selection("CLDN6").iloc[0].cell_line_top_model == "CMM12"
    # GSE87649 Golden Retriever OSA lifts FSHR (CTA-MF) and C9H17orf53 (CTA-M)
    assert canine.target_selection("FSHR").iloc[0].classification == "CTA"
    assert canine.target_selection("C9H17orf53").iloc[0].classification == "CTA"
    # Milk caseins stay lineage_retained under CMT_2026 mammary origin mapping
    for casein in ("CSN2", "CSN3"):
        assert canine.target_selection(casein).iloc[0].tumor_activation_mode == "lineage_retained"

    # Frozen legacy cta_selection() surface remains unchanged while target_selection(cand) resolves all 14
    legacy = canine.cta_selection()
    assert len(legacy) == 14
    assert legacy.assessment_status.eq("unassessed").all()

    for cand in canine.cta_candidates():
        resolved = canine.target_selection(cand["id"])
        assert not resolved.empty, f"Failed to resolve canine nomination {cand['id']!r}"
        assert resolved["published_nomination"].any()

    assert canine.target_selection("PRAME").iloc[0].classification == "CTA"
    assert canine.target_selection("SSX6").iloc[0].classification == "CTA"
    assert canine.target_selection("MAGEB10").iloc[0].classification == "Reproductive Antigen only"
    assert canine.target_selection("GCSAML").iloc[0].classification == "Other:Review"
    assert canine.target_selection("LEKR1").iloc[0].classification == "Unsafe"
    for unsafe_nom in ("AKR1E2", "IGF2BP3", "NT5C1B", "PAGE3-like", "SPECC1", "TPX2"):
        assert canine.target_selection(unsafe_nom).iloc[0].classification == "Unsafe"
    for retro_or_unsafe in (
        "ROMO1",
        "RPL10L",
        "ENSCAFG00000017286",
        "ENSCAFG00000007385",
        "ENSCAFG00000014111",
    ):
        assert canine.target_selection(retro_or_unsafe).iloc[0].classification != "CTA"
    assert canine.target_selection("CTCFL").iloc[0].classification == "Reproductive Antigen only"
    for review_nom in ("CAGE1", "DDX53"):
        assert canine.target_selection(review_nom).iloc[0].classification == "Other:Review"


def test_dog_comparative_anatomy_host_context_and_four_way_sex_subsets(capsys):
    anat = canine.screening_policy().anatomy
    assert "seminal vesicle" not in anat.male_accessory_compartments
    assert "uterine_horn" in anat.female_tract_compartments

    exp = canine.host_exposure()
    sample_eid = canine.target_selection("PRAME").iloc[0].entity_id
    assert exp[sample_eid]["fallopian tube"]["coverage"] == "proteome_only"
    assert exp[sample_eid]["uterine_horn"]["coverage"] == "measured"
    assert exp[sample_eid]["placenta"]["coverage"] == "measured"
    # Whole-cell canine scRNA-seq (excluding snRNA-seq GSE354644) holds HSPC marker GCSAML & excludes lung LEKR1
    assert canine.target_selection("GCSAML").iloc[0].classification == "Other:Review"
    assert canine.target_selection("LEKR1").iloc[0].classification == "Unsafe"

    # Direct HostContext protecting fallopian tube fails closed ("unresolved") on proteome_only
    ft_res = host_context.assess(
        canine.target_selection("PRAME"),
        host_context.HostContext(protect=("fallopian tube",), species="dog"),
        evidence=exp,
    )
    assert ft_res.iloc[0].host_status == "unresolved"

    # Four-way sex-restriction partition sums identically to total canine CTAs;
    # unmeasured male canine resting_mammary fails closed (CSN2/CSN3 -> CTA-MF; ovary/tract -> RA-F)
    cta_m = antigen_sets.proteins("CTA-M", species="dog")
    cta_p = antigen_sets.proteins("CTA-P", species="dog")
    cta_f = antigen_sets.proteins("CTA-F", species="dog")
    cta_mf = antigen_sets.proteins("CTA-MF", species="dog")
    ra_f = antigen_sets.proteins("RA-F", species="dog")
    total_cta = antigen_sets.proteins("CTA", species="dog")
    assert len(cta_m) + len(cta_p) + len(cta_f) + len(cta_mf) == len(total_cta)
    assert {"SSX6", "PLD6"} <= set(cta_m.protein_group_label)
    # DAZL, PRAME, PSMA8, and FKBP6 are expressed in both testis and isolated canine oocytes -> CTA-MF
    assert {"DAZL", "PRAME", "PSMA8", "FKBP6"} <= set(cta_mf.protein_group_label)
    # NAA11 is excluded by healthy canine buccal mucosa (GSE272909 > 8 TPM), while pure cell-line
    # expression never promotes non-in-vivo genes (ENSCAFG00000031216 -> Other:Expression) and
    # annotates genuine canine CTAs (DDX43 -> CLBL-1; HORMAD1 -> HS_PJ) on qualifying_cell_lines
    assert canine.target_selection("NAA11").iloc[0].classification == "Unsafe"
    cl_only = canine.target_selection("ENSCAFG00000031216").iloc[0]
    assert cl_only.classification == "Other:Expression"
    assert "HS_BD" in str(cl_only.qualifying_cell_lines)
    assert "CLBL-1" in str(canine.target_selection("DDX43").iloc[0].qualifying_cell_lines)
    assert {"CSN2", "CSN3"} <= set(cta_mf.protein_group_label)
    assert {"BMP15", "ZP3", "KPNA7"} <= set(ra_f.protein_group_label)
    assert {"IGF2BP1", "CHRNG"} <= set(cta_p.protein_group_label)
    # Activated canine TIL markers (PDCD1, TNFRSF4, IFNG) are excluded from CTA/CA, and
    # unscreened dental markers (ODAM, AMTN) are held in Other:Unscreened tissue
    for til_gene in ("PDCD1", "TNFRSF4", "IFNG"):
        assert canine.target_selection(til_gene).iloc[0].classification == "Unsafe"
    for unmeas_gene in ("ODAM", "AMTN"):
        assert (
            canine.target_selection(unmeas_gene).iloc[0].classification == "Other:Unscreened tissue"
        )
    assert set(cta_p.entity_id) == set(antigen_sets.proteins("CTA-E", species="dog").entity_id)

    # Spayed female dog HostContext retains male-restricted and pregnancy-only CTAs
    spayed_bitch = host_context.HostContext(
        absent=(
            "testis",
            "epididymis",
            "prostate",
            "ovary",
            "uterus",
            "uterine_horn",
            "endometrium",
            "lactating_mammary",
        ),
        protect=("cervix", "vagina", "resting_mammary"),
        species="dog",
    )
    assert host_context.assess(cta_m, spayed_bitch, evidence=exp)["pass_host"].all()

    # Packaged canine sequences and PeptideIndex subtraction
    cta_seqs = antigen_sets.sequences("CTA", species="dog")
    assert not cta_seqs.empty
    assert cta_seqs.attrs["missing_gene_ids"] == []
    assert cta_seqs.attrs["sequence_source"] == "packaged_proteome"

    from oncoref.peptide_subtraction import PeptideIndex

    unsafe_slice = canine.target_selection(category="Unsafe").head(25)
    seq_table = antigen_sets._sequences(unsafe_slice, "Unsafe", species="dog")
    idx = PeptideIndex(seq_table, lengths=[9])
    assert idx.subtract(str(seq_table.iloc[0].sequence), lengths=[9]).empty

    assert (
        cli.main(
            ["antigens", "list", "--set", "CTA-M", "--species", "dog", "--ids", "--format", "json"]
        )
        == 0
    )
    cli_ids = {r["gene_id"] for r in json.loads(capsys.readouterr().out)}
    assert cli_ids == antigen_sets.gene_ids("CTA-M", species="dog")


def test_dog_heavy_tables_are_externalized_and_pinned_in_reference_releases():
    audit = data_manifest.package_data_size_audit().set_index("dataset_stem")
    meta = species_target_selection.packaged_species_metadata("dog")
    assert meta is not None
    expected_shas = {
        "dog-target-selection": meta["data_sha256"],
        "dog-host-exposure": meta["host_exposure_sha256"],
        "dog-proteome-sequences": meta["sequences_sha256"],
    }
    data_dir = Path(oncoref.__file__).resolve().parent / "data"
    for stem, expected_sha in expected_shas.items():
        assert stem in data_manifest.EXTERNALIZED_ORIGINATED
        assert stem in reference_data.REFERENCE_SOURCES
        assert not bool(audit.loc[stem, "shipped_in_wheel"])
        prov = reference_data.provenance(stem)
        assert prov["sha256"] == expected_sha
        assert (
            (stem == "dog-target-selection" and "reference-dog-20261216-homogeneity" in prov["url"])
            or (stem == "dog-host-exposure" and "reference-dog-20261210" in prov["url"])
            or (stem == "dog-proteome-sequences" and "reference-dog-20261205-2" in prov["url"])
        )
        p = data_dir / f"{stem}.csv.gz"
        if p.exists():
            assert hashlib.sha256(p.read_bytes()).hexdigest() == expected_sha
