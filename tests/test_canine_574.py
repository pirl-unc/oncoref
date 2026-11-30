"""Tests for canine ReferenceCrosswalk, join_annotations, and metadata/provenance readers (#574)."""

from __future__ import annotations

import hashlib
import io
import zipfile

import numpy as np
import openpyxl
import pandas as pd
import pytest

import oncoref
from oncoref import species_assets as sa
from oncoref.expression_contract import (
    ExpressionContract,
    ExpressionMeasurement,
    ReferenceCrosswalk,
    validate_expression_join,
)
from oncoref.reference_identity import ReferenceIdentity
from oncoref.species_expression import ExpressionDataset, combine_expression


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def test_canine_registered_crosswalks_preserve_paralogs_and_symmetry():
    dog_refs = oncoref.dog.references
    rows = dog_refs.registered_crosswalks()
    assert {r["id"] for r in rows} == {
        "refseq106-to-ensembl98-protein",
        "ensembl98-to-refseq106-protein",
        "refseq106-to-ensembl98-gene",
        "ensembl98-to-refseq106-gene",
    }
    assert oncoref.human.references.registered_crosswalks() == ()
    assert oncoref.mouse.references.registered_crosswalks() == ()

    with pytest.raises(ValueError, match="references group"):
        oncoref.dog.expression.registered_crosswalks()
    with pytest.raises(ValueError, match="references group"):
        oncoref.dog.expression.crosswalk("refseq106", "ensembl98")
    with pytest.raises(KeyError, match="No registered"):
        dog_refs.crosswalk("refseq106", "ensembl98", feature_level="transcript")

    prot_fwd = dog_refs.crosswalk("refseq106", "ensembl98", feature_level="protein")
    prot_rev = dog_refs.crosswalk("ensembl98", "refseq106", feature_level="protein")
    gene_fwd = dog_refs.crosswalk("refseq106", "ensembl98", feature_level="gene")
    gene_rev = dog_refs.crosswalk("ensembl98", "refseq106", feature_level="gene")

    assert isinstance(prot_fwd, ReferenceCrosswalk)
    assert len(prot_fwd.pairs) == len(prot_rev.pairs) == 16445
    assert {(b, a) for a, b in prot_fwd.pairs} == set(prot_rev.pairs)
    assert len(gene_fwd.pairs) == len(gene_rev.pairs) == 9095
    assert {(b, a) for a, b in gene_fwd.pairs} == set(gene_rev.pairs)

    # Identical multi-locus proteins retain all loci rather than collapsing to 1:1.
    multi_target_genes = [
        src for src in {a for a, _ in gene_fwd.pairs} if len(gene_fwd.targets(src)) > 1
    ]
    assert multi_target_genes
    assert gene_fwd.targets("UNMAPPED_CANINE_LOCUS") == ()
    assert gene_fwd.targets("A1BG_4") == ()  # Exploratory GSE304066 suffix never admitted.


def test_join_annotations_retains_ambiguous_loci_and_blocks_abundance_combination():
    refs = {
        r["id"]: ReferenceIdentity.from_dict(r["identity"])
        for r in oncoref.dog.references.registered_references()
    }
    cw = oncoref.dog.references.crosswalk("refseq106", "ensembl98", feature_level="gene")

    # Pick one unique 1:1 source gene and one multi-locus 1:N paralog source gene.
    ambig_src = next(a for a, _ in cw.pairs if len(cw.targets(a)) >= 2)
    ambig_targets = cw.targets(ambig_src)
    unique_src = next(a for a, _ in cw.pairs if len(cw.targets(a)) == 1)
    unique_target = cw.targets(unique_src)[0]

    left_contract = ExpressionContract(
        9615,
        "dog-refseq-fixture",
        "v1",
        "normal",
        refs["refseq106"],
        "verified",
        "NCBI Gene",
        ExpressionMeasurement("gene", "TPM", "linear", False),
        {"matrix": "1" * 64},
        "Synthetic RefSeq 106 canine expression",
    )
    right_contract = ExpressionContract(
        9615,
        "dog-ensembl-fixture",
        "v1",
        "normal",
        refs["ensembl98"],
        "verified",
        "Ensembl gene",
        ExpressionMeasurement("gene", "TPM", "linear", False),
        {"matrix": "2" * 64},
        "Synthetic Ensembl 98 canine expression",
    )
    sample_meta = pd.DataFrame(
        [
            {
                "taxon_id": 9615,
                "library_id": "lib1",
                "run_ids": ["SRR_LEFT"],
                "donor_id": "dog1",
                "donor_scope": "fixture",
                "pooling": "single",
                "tissue": "testis",
            }
        ],
        index=pd.Index(["s_left"], name="sample_id"),
    )
    right_sample_meta = sample_meta.copy()
    right_sample_meta.index = pd.Index(["s_right"], name="sample_id")
    right_sample_meta["library_id"] = "lib2"
    right_sample_meta["run_ids"] = [["SRR_RIGHT"]]
    right_sample_meta["tissue"] = "heart"

    left_ids = pd.Index([unique_src, ambig_src, "999999999"], name="feature_id")
    left_vals = pd.DataFrame({"s_left": [12.5, 40.0, np.nan]}, index=left_ids)
    left_feats = pd.DataFrame(
        {"source_feature_id": left_ids, "biotype": ["protein_coding", "protein_coding", "unknown"]},
        index=left_ids,
    )
    left_feats["aliases"] = [[], ["original"], []]
    left_ds = ExpressionDataset(left_vals, left_feats, sample_meta, left_contract)

    # Include unique_target and the first paralog in right_ds; leave the second paralog absent
    # from right_ds to verify both loci are still retained with explicit presence flags.
    right_ids = pd.Index([unique_target, ambig_targets[0]], name="feature_id")
    right_vals = pd.DataFrame({"s_right": [0.0, 8.2]}, index=right_ids)
    right_feats = pd.DataFrame(
        {"source_feature_id": right_ids, "symbol": ["SYM_UNIQ", "SYM_PARALOG1"]},
        index=right_ids,
    )
    right_ds = ExpressionDataset(right_vals, right_feats, right_sample_meta, right_contract)

    # Direct join without crosswalk is rejected.
    with pytest.raises(ValueError, match="crosswalk required"):
        validate_expression_join(left_contract, right_contract)
    # Combining abundance across distinct references is rejected even when a crosswalk exists.
    with pytest.raises(ValueError, match="abundance allocation is unsupported"):
        validate_expression_join(left_contract, right_contract, crosswalk=cw, combine_values=True)
    with pytest.raises(ValueError, match="crosswalk required"):
        combine_expression([left_ds, right_ds])

    joined = left_ds.join_annotations(right_ds, crosswalk=cw)
    assert "s_left" not in joined.columns and "s_right" not in joined.columns
    assert joined.attrs["crosswalk_id"] == cw.as_dict()["crosswalk_id"]

    uniq_rows = joined[joined.source_feature_id == unique_src]
    assert len(uniq_rows) == 1
    assert uniq_rows.iloc[0]["target_feature_id"] == unique_target
    assert uniq_rows.iloc[0]["mapping_status"] == "unique"
    assert bool(uniq_rows.iloc[0]["in_target_dataset"]) is True
    assert uniq_rows.iloc[0]["target_symbol"] == "SYM_UNIQ"

    ambig_rows = joined[joined.source_feature_id == ambig_src]
    assert list(ambig_rows["target_feature_id"]) == list(ambig_targets)
    assert set(ambig_rows["mapping_status"]) == {"ambiguous"}
    assert bool(ambig_rows.iloc[0]["in_target_dataset"]) is True
    assert bool(ambig_rows.iloc[1]["in_target_dataset"]) is False
    assert pd.isna(ambig_rows.iloc[1]["target_symbol"])
    ambig_rows.iloc[0]["source_aliases"].append("first match only")
    assert ambig_rows.iloc[1]["source_aliases"] == ["original"]

    unmapped_rows = joined[joined.source_feature_id == "999999999"]
    assert len(unmapped_rows) == 1
    assert pd.isna(unmapped_rows.iloc[0]["target_feature_id"])
    assert unmapped_rows.iloc[0]["mapping_status"] == "unmapped"


def test_doga_supplement_readers_preserve_gene_vs_promoter_scope_and_verify_digest(
    tmp_path, monkeypatch
):
    wb = openpyxl.Workbook()
    ws1 = wb.active
    ws1.title = "Data 1. Metadata_qc"
    ws1.append(["geo_sra_id", "breed_en", "sex", "anatomical_region", "term", "rin"])
    ws1.append(["PRJNA907518", "Beagle", "Female", "gonad", "ovary", "9.1"])
    ws1.append(["PRJNA907518", "Beagle", "Male", "gonad", "right_testis", "NA"])

    ws4 = wb.create_sheet("Data 4.Tissue_enriched_genes")
    ws4.append(["Gene name", "Tissue", "Group"])
    ws4.append(["A1BG", "liver_left_lobe", "Tissue-Enriched"])

    ws5 = wb.create_sheet("Data 5. Tis_enriched_promoters")
    ws5.append(["Gene name", "Tissue", "Group"])
    ws5.append(["chr1:805019..805047,+", "right_testis", "Tissue-Enriched"])

    xlsx_buf = io.BytesIO()
    wb.save(xlsx_buf)

    zip_path = tmp_path / "doga-data.zip"
    with zipfile.ZipFile(zip_path, "w") as zf:
        zf.writestr("Supplementary Data 1, 4-6.xlsx", xlsx_buf.getvalue())
    digest = _sha256_bytes(zip_path.read_bytes())
    size = zip_path.stat().st_size

    fake_asset = sa.SpeciesAsset(
        "doga-metadata",
        9615,
        "expression",
        "doga-data.zip",
        "https://example.org/doga-data.zip",
        digest,
        size,
        "fixture-v1",
        "Synthetic DoGA supplement",
        "Synthetic",
    )
    real_source = oncoref.doga.source()
    fake_contract = ExpressionContract(
        9615,
        "doga",
        "fixture-v1",
        "normal",
        None,
        "unresolved",
        None,
        ExpressionMeasurement("unknown", None),
        {"metadata": digest},
        real_source.expression_contract.provenance_notes,
    )
    monkeypatch.setattr(oncoref.doga, "species_asset", lambda *a, **kw: fake_asset)
    monkeypatch.setattr(
        oncoref.doga,
        "source",
        lambda: type("Src", (), {"expression_contract": fake_contract})(),
    )

    overrides = {"9615:doga-metadata": zip_path}
    samples = oncoref.doga.metadata_samples(offline=True, local_overrides=overrides)
    assert len(samples) == 2
    assert pd.isna(samples.loc[1, "rin"])
    assert samples.attrs["asset_sha256"] == digest

    genes = oncoref.doga.tissue_enriched_genes(offline=True, local_overrides=overrides)
    promoters = oncoref.doga.tissue_enriched_promoters(offline=True, local_overrides=overrides)
    assert list(genes["feature_level"]) == ["gene"]
    assert list(promoters["feature_level"]) == ["promoter"]
    assert genes.attrs["unit"] is None and promoters.attrs["unit"] is None
    assert promoters.loc[0, "promoter_or_gene"] == "chr1:805019..805047,+"

    # Corrupt override is rejected before parsing.
    zip_path.write_bytes(b"corrupted")
    with pytest.raises(ValueError, match="doga-metadata"):
        oncoref.doga.metadata_samples(offline=True, local_overrides=overrides)


def test_pfizer_rna_series_metadata_and_gse304066_provenance_audit(tmp_path, monkeypatch):
    soft_text = (
        "^SERIES = GSE325523\n"
        "!Series_title = Quantitative transcriptome and proteome maps [b2]\n"
        "!Series_geo_accession = GSE325523\n"
        "!Series_pubmed_id = 42218200\n"
        "!Series_sample_id = GSM9606385\n"
        "!Series_sample_id = GSM9606386\n"
        "!Series_sample_taxid = 9541\n"
        "!Series_sample_taxid = 9615\n"
        "!Series_relation = SubSeries of: GSE325526\n"
        "!Series_supplementary_file = ftp://example.org/GSE325523_zoomap.csv.gz\n"
    )
    soft_path = tmp_path / "GSE325523.txt"
    soft_path.write_text(soft_text, encoding="utf-8")
    digest = _sha256_bytes(soft_path.read_bytes())
    fake_asset = sa.SpeciesAsset(
        "pfizer-dog-rna-metadata",
        9615,
        "expression",
        "GSE325523.txt",
        "https://example.org/GSE325523.txt",
        digest,
        soft_path.stat().st_size,
        "fixture-v1",
        "Synthetic Pfizer RNA metadata",
        "Synthetic",
    )
    fake_contract = ExpressionContract(
        9615,
        "pfizer-dog-rna",
        "fixture-v1",
        "normal",
        None,
        "unresolved",
        None,
        ExpressionMeasurement("unknown", None),
        {"metadata": digest},
        "Synthetic",
    )
    monkeypatch.setattr(oncoref.pfizer_canine_rna, "species_asset", lambda *a, **kw: fake_asset)
    monkeypatch.setattr(
        oncoref.pfizer_canine_rna,
        "source",
        lambda: type("Src", (), {"expression_contract": fake_contract})(),
    )
    meta = oncoref.pfizer_canine_rna.series_metadata(
        offline=True, local_overrides={"9615:pfizer-dog-rna-metadata": soft_path}
    )
    assert meta["geo_accession"] == "GSE325523"
    assert meta["sample_count"] == 2
    assert meta["sample_taxids"] == (9541, 9615)
    assert meta["superseries"] == ("GSE325526",)
    assert meta["asset_sha256"] == digest

    # GSE304066 packaged offline audit and 26-dog reconciliation.
    audit = oncoref.gse304066.provenance_audit()
    assert audit["accession"] == "GSE304066"
    assert audit["acquisition_status"] == "blocked_provenance"
    qa = audit["quantification_audit"]
    assert qa["sample_count"] == qa["independent_dogs"] == 26
    assert qa["feature_count"] == 35518
    assert qa["fractional_cell_count"] == 30186
    assert qa["inferred_native_quantity"] == "RSEM_v1.3.1_expected_count"
    assert qa["feature_suffix_distribution"]["_4"] == 32507

    dogs = oncoref.gse304066.reconciled_samples()
    assert len(dogs) == 26
    assert dogs["dog_id"].nunique() == 26
    assert dogs["gsm_accession"].nunique() == 26
    assert set(dogs["pooling"]) == {"single"}
    assert dogs.attrs["independent_dogs"] == 26

    # Quantitative matrix read remains blocked until exact GTF/effective_length is resolved.
    with pytest.raises(ValueError, match="blocked_provenance"):
        oncoref.gse304066.read(offline=True)
