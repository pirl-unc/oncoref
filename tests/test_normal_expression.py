# Licensed under the Apache License, Version 2.0.
"""Small gene subsets from the registered HPA and Bgee matrices, with native labels."""

import hashlib
import json
from pathlib import Path

import pandas as pd
import pytest

from oncoref import (
    cli,
    expression_registry,
    highly_expressed_genes,
    hpa,
    normal_expression,
    normal_expression_tissues,
    reference_data,
    species_expression,
    tissue_tiers,
)

DATA = Path(__file__).parent / "data/normal-expression"


@pytest.fixture(autouse=True)
def isolated_panel():
    for cache in (normal_expression._normal_rna, hpa._hpa_rna_consensus_for_version):
        cache.cache_clear()
    yield
    for cache in (normal_expression._normal_rna, hpa._hpa_rna_consensus_for_version):
        cache.cache_clear()


@pytest.fixture
def consensus(monkeypatch, tmp_path):
    monkeypatch.setenv("CANCERDATA_DATA_DIR", str(tmp_path))
    source = "hpa_rna_consensus"
    pins = {}
    for version in ("v23", "v25.1"):
        raw = (DATA / f"hpa-{version}.tsv").read_bytes()
        path = reference_data.local_path(source, version)
        path.parent.mkdir(exist_ok=True, parents=True)
        path.write_bytes(raw)
        pins[version] = {"bytes": len(raw), "sha256": hashlib.sha256(raw).hexdigest()}
    monkeypatch.setitem(reference_data.REFERENCE_SOURCES[source], "pins", pins)
    return pins


def test_vital_hpa_controls_and_provenance(consensus):
    result = highly_expressed_genes()
    assert result.gene_id.is_unique and result.gene_id.is_monotonic_increasing
    assert len(result.attrs["tissue_group_by_tissue"]) == 22
    assert result.attrs["tier_registry_id"] == tissue_tiers.policy_id()
    assert result.source_sha256.eq(consensus["v25.1"]["sha256"]).all()
    assert result.source_version.eq("v25.1").all()
    assert result.unit.eq("nTPM").all()
    # PRAME, MAGEA3, CTAG1B, TP53 and KRAS are below threshold. CELA3B
    # remains included despite its presence on legacy nomination lists.
    by_name = result.set_index("gene_name")
    assert by_name.max_expression.to_dict() == {
        "TTN": 861.9,
        "MYH6": 4840.4,
        "MBP": 89103.1,
        "ALB": 198523.8,
        "INS": 12197.1,
        "SFTPB": 3361.2,
        "PRDX5": 1322.0,
        "OSTC": 181.1,
        "NAXD": 87.7,
        "CELA3B": 46793.9,
    }
    assert by_name.loc["NAXD", "tissue_expression"] == (("liver", 87.7), ("adrenal gland", 61.2))
    assert by_name.loc["NAXD", "max_tissue"] == "liver"
    original = highly_expressed_genes(source_version="v23")
    assert original.source_sha256.eq(consensus["v23"]["sha256"]).all()
    assert original.set_index("gene_name").loc["TTN", "max_expression"] == 887.9
    result.loc[:, "max_expression"] = 0
    assert highly_expressed_genes().max_expression.max() == 198523.8


def test_explicit_tissues_and_groups_are_inclusive_and_source_scoped(consensus):
    assert len(normal_expression_tissues(tissue_groups="brain")) == 10
    assert normal_expression_tissues(
        tissue_groups=["Heart", "liver"], excluded_tissues=["LIVER"]
    ) == {"heart muscle": "heart"}
    assert "skin" in normal_expression_tissues(tiers=["vital", "protected"])
    extra = highly_expressed_genes(additional_tissues=["Blood Vessel", "testis"])
    assert {"ITGA8", "PRAME"} <= set(extra.gene_name)
    strict = highly_expressed_genes(tissue_groups=["liver"], threshold=87.7)
    assert strict.set_index("gene_name").loc["NAXD", "tissue_expression"] == (("liver", 87.7),)
    empty = highly_expressed_genes(threshold=1e9)
    assert empty.empty and "gene_id" in empty and empty.attrs["source_version"] == "v25.1"
    with pytest.raises(ValueError, match="Missing tissues"):
        highly_expressed_genes(additional_tissues=["blood vessel"], source_version="v23")


@pytest.mark.parametrize("threshold", [-1, True, float("nan"), float("inf"), "50"])
def test_invalid_thresholds_fail_before_loading(threshold):
    with pytest.raises(ValueError, match="threshold"):
        highly_expressed_genes(threshold=threshold)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"tiers": ["typo"]},
        {"tiers": []},
        {"excluded_tissues": ["livre"]},
        {"tissue_groups": ["kidney"]},
        {"species": "wolf"},
        {"species": "dog"},
        {"species": "mouse", "threshold": 10, "tissue_groups": ["brain"]},
        {"species": "mouse", "threshold": 10, "source_version": "v23"},
    ],
)
def test_invalid_queries_fail_before_loading(kwargs):
    with pytest.raises(ValueError):
        highly_expressed_genes(**kwargs)


@pytest.mark.parametrize(
    "species, source, symbol, tpm",
    [
        ("mouse", "bgee-gse41637", "Sftpb", 3500.721524),
        ("dog", "bgee-srp181218", "SFTPB", 2474.463816),
    ],
)
def test_native_tpm_uses_measured_libraries_and_species_ids(
    monkeypatch, species, source, symbol, tpm, capsys
):
    def read_subset(source_id, *, species):
        assert source_id == source
        contract = expression_registry.expression_source(
            source_id, species=species
        ).expression_contract
        root = expression_registry.expression_source_registry_path(species=species).parent
        rows = json.loads((root / f"{source_id}-samples.json").read_text())["samples"]
        values = pd.read_csv(DATA / f"{source_id}.tsv", sep="\t", index_col=0)
        samples = pd.DataFrame(rows).set_index("sample_id").loc[values.columns]
        features = pd.DataFrame({"source_feature_id": values.index}, index=values.index)
        return species_expression.ExpressionDataset(values, features, samples, contract)

    monkeypatch.setattr(species_expression, "read_species_expression", read_subset)
    assert (
        cli.main(["highly-expressed-genes", "--species", species, "--threshold", "50", "--json"])
        == 0
    )
    output = json.loads(capsys.readouterr().out)
    assert output["query"]["source_id"] == source
    assert output["query"]["unit"] == "TPM"
    rows = {r["gene_name"]: r for r in output["genes"]}
    assert rows[symbol]["max_expression"] == pytest.approx(tpm)
    assert rows[symbol]["max_tissue"] == "lung"
    if species == "mouse":
        assert "Prm1" not in rows
        assert rows["Alb"]["gene_id"] == "ENSMUSG00000029368"
    else:
        assert rows[None]["gene_id"] == "ENSCAFG00000003020"
        assert rows["TTN"]["max_tissue"] == "muscle tissue"


def test_cli_panel_and_provenance(consensus, capsys):
    assert (
        cli.main(["highly-expressed-genes", "--tissue-group", "liver", "--threshold", "100000"])
        == 0
    )
    rows = capsys.readouterr().out.splitlines()
    assert len(rows) == 2
    row = dict(zip(rows[0].split("\t"), rows[1].split("\t"), strict=True))
    assert row["gene_name"] == "ALB" and row["source_sha256"] == consensus["v25.1"]["sha256"]
