# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Regression tests for normalization, aggregation, gene naming, liftover, and PAR_Y fixes."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from oncoref import (
    antigens,
    bulk_qc,
    developmental,
    expression,
    expression_engine,
    expression_qc,
    gene_ids,
    gene_matching,
    library_qc,
    protein_equivalence,
    protein_groups,
    proteoforms,
    species_synonyms,
)
from oncoref import normalization as norm


def test_cancer_reference_expression_log1p_collapses_in_linear_space():
    lin = expression.cancer_reference_expression(
        "ACC",
        genes=["HBA1", "HBA2"],
        normalize="tpm_clean",
        collapse_cdna_identical=True,
        sample_qc="artifact",
    )
    log = expression.cancer_reference_expression(
        "ACC",
        genes=["HBA1", "HBA2"],
        normalize="tpm_clean_log1p",
        collapse_cdna_identical=True,
        sample_qc="artifact",
    )
    assert len(lin) == 1 and len(log) == 1
    assert float(log["expression"].iloc[0]) == pytest.approx(
        float(np.log1p(lin["expression"].iloc[0])), rel=1e-6
    )


def test_housekeeping_normalization_rejects_nonfinite_and_raises_on_invalid_denom():
    # +inf in sample column must raise rather than zeroing all finite genes.
    df_inf = pd.DataFrame(
        {
            "Ensembl_Gene_ID": ["ENSG00000075624", "ENSG00000111640", "ENSG00000141510"],
            "Symbol": ["ACTB", "GAPDH", "TP53"],
            "TPM": [np.inf, 100.0, 50.0],
        }
    )
    with pytest.raises(ValueError, match="non-finite"):
        norm.tpm_to_housekeeping_normalized(df_inf, method="legacy_geomean")

    # +inf in reference_profile must be excluded rather than producing ratio 0.0.
    df_ref = pd.DataFrame(
        {
            "Ensembl_Gene_ID": ["ENSG00000075624", "ENSG00000111640", "ENSG00000141510"],
            "Symbol": ["ACTB", "GAPDH", "TP53"],
            "TPM": [200.0, 100.0, 50.0],
        }
    )
    out_ref, rec_ref = norm.tpm_to_housekeeping_normalized(
        df_ref,
        value_cols=["TPM"],
        reference_profile={"ENSG00000075624": np.inf, "ENSG00000111640": 100.0},
    )
    assert rec_ref["columns"]["TPM"]["denominator"] == pytest.approx(1.0)
    assert out_ref["TPM"].tolist() == pytest.approx([200.0, 100.0, 50.0])

    # Negative value yielding invalid legacy_geomean denom must raise with errors="raise".
    df_neg = pd.DataFrame(
        {
            "Ensembl_Gene_ID": ["ENSG00000075624", "ENSG00000111640", "ENSG00000141510"],
            "Symbol": ["ACTB", "GAPDH", "TP53"],
            "TPM": [-5.0, 100.0, 50.0],
        }
    )
    with pytest.raises(ValueError):
        norm.normalize_to_housekeeping(
            df_neg, value_cols=["TPM"], method="legacy_geomean", errors="raise"
        )


def test_canonicalize_gene_rows_sums_numeric_strings_instead_of_concatenating():
    df = pd.DataFrame(
        {
            "Ensembl_Gene_ID": ["ENSG00000141510.1", "ENSG00000141510.2"],
            "Symbol": ["TP53", "TP53"],
            "s1": ["10", "20"],
        }
    )
    out = expression._canonicalize_gene_rows(df, sample_cols=["s1"])
    assert out["s1"].tolist() == pytest.approx([30.0])


def test_expression_qc_rejects_negatives_before_canonicalization_and_rejects_inf():
    df_neg = pd.DataFrame(
        {
            "Ensembl_Gene_ID": ["ENSG00000141510.1", "ENSG00000141510.2"],
            "Symbol": ["TP53", "TP53"],
            "s1": [50.0, -10.0],
        }
    )
    with pytest.raises(ValueError, match="negative or infinite"):
        expression_qc.sample_expression_qc_from_matrix(
            df_neg,
            source_metadata={"source_scale_class": "unknown", "linear_tpm_comparable": False},
        )

    hk_id = next(iter(expression_qc._clean_tpm_housekeeping_panel_ids()))
    df_inf = pd.DataFrame(
        {"Ensembl_Gene_ID": [hk_id], "Symbol": ["HK1"], "s1": [0.0], "s2": [np.inf]}
    )
    with pytest.raises(ValueError, match="negative or infinite"):
        expression_qc.housekeeping_cancer_expression_coverage_from_matrix(
            df_inf, source_metadata={"linear_tpm_comparable": True}, panel_ids=[hk_id]
        )


def test_aggregate_transcripts_to_genes_rejects_nonfinite_and_prefers_versioned_map():
    df_inf = pd.DataFrame({"transcript_id": ["ENST1", "ENST_UNK"], "tpm": [np.inf, 500.0]})
    with pytest.raises(ValueError, match="negative or non-finite"):
        expression_engine.aggregate_transcripts_to_genes(df_inf, {"ENST1": "G1"})

    df_ver = pd.DataFrame({"transcript_id": ["ENST1.1", "ENST1.2"], "tpm": [10.0, 20.0]})
    agg = expression_engine.aggregate_transcripts_to_genes(
        df_ver, {"ENST1.1": "GENE_A", "ENST1.2": "GENE_B"}
    )
    by_gene = dict(zip(agg["gene"], agg["TPM"]))
    assert by_gene == pytest.approx({"GENE_A": 10.0, "GENE_B": 20.0})


def test_cancer_reference_expression_wide_deduplicates_overlapping_aggregate_codes():
    out = expression.cancer_reference_expression(
        ["LUAD", "NSCLC"], genes=["TP53"], format="wide", sample_qc="artifact"
    )
    assert "LUAD_TPM_clean" in out.columns
    assert "LUSC_TPM_clean" in out.columns
    assert list(out.columns).count("LUAD_TPM_clean") == 1


def test_library_qc_cleanup_handles_int64_sample_columns():
    liver = library_qc.marker_panels().query("panel == 'liver'")
    df = pd.DataFrame(
        {
            "Ensembl_Gene_ID": [*liver["gene_id"].tolist(), "ENSG00000141510"],
            "Symbol": [*liver["symbol"].tolist(), "TP53"],
            "s1": [100] * len(liver) + [50],
        }
    )
    out = library_qc.apply_tumor_bulk_spec(df, cancer_code="LUAD", cleanup="index_hopping")
    assert pd.api.types.is_float_dtype(out["s1"].dtype)


def test_normalize_expression_zero_mode_handles_string_numeric_column():
    df = pd.DataFrame(
        {
            "Ensembl_Gene_ID": ["ENSG00000198804", "ENSG00000141510"],
            "Symbol": ["MT-CO1", "TP53"],
            "TPM": ["200.0", "800.0"],
        }
    )
    out, stats = norm.normalize_expression(df)
    assert stats["applied"] is True
    assert out["TPM"].tolist() == pytest.approx([0.0, 1000.0])


def test_pool_reference_expression_rows_handles_nan_dupes_inf_weights_and_n_samples():
    base = {
        "Ensembl_Gene_ID": ["ENSG1", "ENSG1"],
        "Symbol": ["G1", "G1"],
        "cancer_code": ["LUAD", "LUAD"],
        "normalization": ["tpm_clean", "tpm_clean"],
    }
    # NaN-first duplicate source_cohort must keep measured 50.0.
    pooled_dup = expression._pool_reference_expression_rows(
        pd.DataFrame(
            {
                **base,
                "source_cohort": ["TCGA", "TCGA"],
                "expression": [np.nan, 50.0],
                "n_reference_samples": [100, 100],
            }
        )
    )
    assert float(pooled_dup["expression"].iloc[0]) == pytest.approx(50.0)

    # +inf weight must raise ValueError rather than returning NaN.
    with pytest.raises(ValueError, match="non-finite"):
        expression._pool_reference_expression_rows(
            pd.DataFrame(
                {
                    **base,
                    "source_cohort": ["C1", "C2"],
                    "expression": [10.0, 20.0],
                    "n_reference_samples": [np.inf, 100.0],
                }
            )
        )

    # All-NaN n_reference_samples must fall back to n_samples.
    pooled_fb = expression._pool_reference_expression_rows(
        pd.DataFrame(
            {
                **base,
                "source_cohort": ["C1", "C2"],
                "expression": [10.0, 20.0],
                "n_reference_samples": [np.nan, np.nan],
                "n_samples": [50, 50],
            }
        )
    )
    assert float(pooled_fb["expression"].iloc[0]) == pytest.approx(15.0)


def test_merge_wide_parts_ignores_missing_symbols_and_empty_cohort_stats_safe():
    p1 = pd.DataFrame(
        {"Ensembl_Gene_ID": ["ENSG00000999999"], "Symbol": [None], "LUAD_TPM_clean": [10.0]}
    )
    p2 = pd.DataFrame(
        {"Ensembl_Gene_ID": ["ENSG00000999999"], "Symbol": ["MYGENE"], "SKCM_TPM_clean": [20.0]}
    )
    merged = expression._merge_cancer_reference_wide_parts([p1, p2])
    assert merged.loc[0, "Symbol"] == "MYGENE"

    empty_df = pd.DataFrame({"Ensembl_Gene_ID": pd.Series(dtype=str)})
    expression._write_cohort_stat_columns(empty_df, np.empty((0, 3)))
    assert len(empty_df) == 0
    assert {"mean", "std", "p50", "max"} <= set(empty_df.columns)


def test_expression_engine_preserves_official_hgnc_symbols_and_avoids_literal_nan():
    df = pd.DataFrame({"Symbol": ["MET", "SF3B1", "FLI1", "CBLB", "SLIT2"], "S1": [10.0] * 5})
    mat, audit = expression_engine.canonicalize_source_gene_matrix(df)
    assert len(mat) == 5
    assert (audit["mapping_status"] == "resolved").all()
    assert set(mat["Symbol"]) == {"MET", "SF3B1", "FLI1", "CBLB", "SLIT2"}

    # Symbol-less canonical gene must not get literal "nan" string.
    mat_nosym, _ = expression_engine.canonicalize_source_gene_matrix(
        pd.DataFrame({"Ensembl_Gene_ID": ["ENSG00000083622"], "S1": [5.0]})
    )
    assert mat_nosym["Symbol"].iloc[0] == ""

    # Opposing infinities must still flag high_expression_unresolved.
    aud = expression_engine.map_source_gene_rows(
        pd.DataFrame({"Ensembl_Gene_ID": ["ENSG_UNK"], "s1": [np.inf], "s2": [-np.inf]})
    )
    assert bool(aud["high_expression_unresolved"].iloc[0]) is True


def test_missing_nan_and_pd_na_never_resolve_to_real_genes():
    for missing in (None, float("nan"), np.nan, pd.NA):
        assert gene_ids.canonical_gene_id(missing) is None
        assert gene_ids.display_gene_name(missing) is None
        assert gene_ids.resolve_symbol(missing) == ""
        assert protein_groups.resolve(missing) == []
        assert protein_groups.resolve(missing, species="mouse") == []
        assert species_synonyms.load_species_synonyms("human").resolve_one(missing)[2] == "empty"
        assert species_synonyms.load_species_synonyms("mouse").resolve_one(missing)[2] == "empty"
        with pytest.raises(ValueError):
            antigens.explain(missing)
    dev_res = developmental.resolve_gene_queries([float("nan"), pd.NA])
    assert (~dev_res["matched"]).all()


def test_exact_case_human_ncbi_synonyms_route_to_exact_gene():
    expected = [
        ("C5a", "C5"),
        ("20-alpha-HSD", "HSD17B1"),
        ("Bub1A", "BUB1B"),
        ("Beta2", "TUBB4B"),
        ("CDw32", "FCGR2A"),
    ]
    hsyn = species_synonyms.load_species_synonyms("human")
    for alias, target in expected:
        assert gene_ids.canonical_gene_symbol(alias) == target
        pgs = protein_groups.resolve(alias, species="human")
        assert pgs and pgs[0].name == target
        assert antigens.explain(alias)["gene"] == target
        gid, _, _ = hsyn.resolve_one(alias)
        assert gid is not None and gene_ids.canonical_gene_symbol(gid) == target


def test_par_y_unversioned_and_gene_matching_do_not_collide_with_chrx():
    assert gene_ids.unversioned("ENSG00000169093.15") == "ENSG00000169093"
    assert gene_ids.unversioned("ENSG00000169093.15_PAR_Y") == "ENSG00000169093_PAR_Y"
    assert gene_ids.unversioned("ENSG00000169093_PAR_Y") == "ENSG00000169093_PAR_Y"
    assert gene_ids.is_ensembl_gene_id("ENSG00000169093.15_PAR_Y") is True
    assert gene_ids.is_ensembl_gene_id("ENSG00000169093_PAR_Y") is True
    assert gene_ids.is_ensembl_gene_id("ENSG00000182378.not_a_version") is False
    assert gene_ids.resolve_symbol(" CXorf61 ") == "CT83"

    par_df = pd.DataFrame(
        {
            "Ensembl_Gene_ID": ["ENSG00000169093.15", "ENSG00000169093.15_PAR_Y"],
            "Symbol": ["ASMTL", "ASMTL"],
            "S1": [25.0, 0.0],
        }
    )
    harm, _ = gene_matching.harmonize_reference_expression(
        par_df,
        sample_cols=["S1"],
        source="gdc",
        source_version="v36",
        duplicate_policy="quarantine",
    )
    assert len(harm) == 1
    assert harm.loc[0, "Ensembl_Gene_ID"] == "ENSG00000169093"
    assert float(harm.loc[0, "S1"]) == pytest.approx(25.0)


def test_protein_equivalence_empty_groups_and_object_numeric_strings():
    empty_groups = protein_equivalence.equivalence_groups([])
    assert "protein_equivalence_group_id" in empty_groups.columns

    groups = protein_equivalence.equivalence_groups(
        ["ENSG00000268651", "ENSG00000184033"], scope="cta"
    )
    obs = pd.DataFrame(
        {
            "gene_id": ["ENSG00000268651", "ENSG00000184033"],
            "ctx": ["s1", "s1"],
            "tpm": pd.Series(["1.5", "2.5"], dtype="object"),
        }
    )
    res = protein_equivalence.sum_context_observations(
        obs, groups, context_columns=["ctx"], value_columns=["tpm"], unit="TPM"
    )
    assert float(res["tpm"].iloc[0]) == pytest.approx(4.0)


def test_protein_groups_respects_species_quarantine_and_curated_aliases():
    assert protein_groups.resolve("ABETA", species="mouse") == []
    assert protein_groups.resolve("COX1", species="dog") == []
    h_idx = protein_groups.load_protein_group_index("human")
    assert "-CORT" not in h_idx.by_member_symbol_exact
    assert "NB-GUCA1A" not in h_idx.by_member_symbol_exact
    homtes = protein_groups.resolve("HOMTES14", species="human")
    assert homtes and homtes[0].name == "SYCP1"


def test_species_synonyms_human_ambiguity_and_lowercase_ensembl_id():
    hsyn = species_synonyms.load_species_synonyms("human")
    assert hsyn.resolve_one("DUSP13B") == (None, None, "ambiguous_quarantined")
    assert hsyn.resolve_one("dusp13b") == (None, None, "ambiguous_quarantined")
    gid, _, tier = hsyn.resolve_one("ensg00000141510")
    assert gid == "ENSG00000141510"
    assert tier == "canonical_gene_id"


def test_proteoforms_and_collapse_handle_alt_ids_case_whitespace_and_batch_symbols():
    assert proteoforms.canonical_proteoform_id("ENSG00000157950", scope="cta") == "SSX2/B"
    assert proteoforms.proteoform_for_gene("ensg00000184033.10") == "NY-ESO-1"
    assert proteoforms.proteoform_for_gene(" ctag1b ") == "NY-ESO-1"
    assert proteoforms.canonical_proteoform_ids(["CTAG1A"]) == {"CTAG1A": "NY-ESO-1"}

    out = proteoforms.collapse_to_proteoforms(
        pd.DataFrame(
            {
                "Ensembl_Gene_ID": [
                    "ENSG00000141510.18",
                    " ENSG00000268651.10 ",
                    "ensg00000184033",
                ],
                "Symbol": ["TP53", "CTAG1A", "CTAG1B"],
                "S1": [10.0, 5.0, 7.0],
            }
        ),
        scope="cta",
        sample_cols=["S1"],
    )
    assert out["proteoform_key"].tolist() == ["ENSG00000141510", "NY-ESO-1"]
    assert out["S1"].tolist() == pytest.approx([10.0, 12.0])


def test_gene_matching_handles_whitespace_and_lowercase_canonical_priority():
    df_ws = pd.DataFrame(
        {
            "gid": [" ENSG00000278311.1 ", " ENSG00000278311.2 "],
            "sym": ["GGNBP2", "GGNBP2"],
            "ctx": ["t1", "t1"],
            "val": [10.0, 10.0],
        }
    )
    crosswalk, dec_ws = gene_matching.resolve_long_measurement_ids(
        df_ws,
        id_column="gid",
        symbol_column="sym",
        context_columns=["ctx"],
        value_columns=["val"],
        source="t",
        source_version="v1",
    )
    assert len(crosswalk) == 1
    assert dec_ws["status"].iloc[0] == "canonical"

    df_lc = pd.DataFrame(
        {
            "gid": ["ensg00000278311", "ENSG00000005955"],
            "sym": ["GGNBP2", "GGNBP2"],
            "ctx": ["t1", "t1"],
            "val": [10.0, 99.0],
        }
    )
    _, dec_lc = gene_matching.resolve_long_measurement_ids(
        df_lc,
        id_column="gid",
        symbol_column="sym",
        context_columns=["ctx"],
        value_columns=["val"],
        source="t",
        source_version="v1",
    )
    assert dec_lc["status"].iloc[0] == "canonical"
    assert int(dec_lc["row_position"].iloc[0]) == 0


def test_apply_gene_id_style_isolates_cohorts_and_syncs_collapsed_bridge_columns():
    long_df = pd.DataFrame(
        {
            "Ensembl_Gene_ID": ["ENSG00000293560", "ENSG00000293560"],
            "Symbol": ["MYH16", "MYH16"],
            "cancer_code": ["CLL", "LUAD"],
            "representative_id": ["CLL_rep01", "LUAD_rep01"],
            "expression": [10.0, 20.0],
        }
    )
    styled = expression._apply_gene_id_style(
        long_df,
        product="representative_cohort_samples",
        cancer_codes=["CLL", "LUAD"],
        gene_id_style="pirlygenes",
        alias_expand_remaps=True,
    )
    assert (
        styled.loc[styled["cancer_code"] == "LUAD", "Ensembl_Gene_ID"].iloc[0] == "ENSG00000293560"
    )

    ref = pd.DataFrame(
        {
            "Ensembl_Gene_ID": ["ENSG00000293560"],
            "Symbol": ["MYH16"],
            "p25": [1.0],
            "p50": [2.0],
            "p75": [3.0],
        }
    )
    collapsed = expression._collapse_reference_identical_loci(
        ref, kind="cdna", group_keys=[], identity_style="pirlygenes"
    )
    collapsed = expression._apply_gene_id_style(
        collapsed,
        product="cohort_gene_percentiles",
        cancer_codes=["CLL"],
        gene_id_style="pirlygenes",
        alias_expand_remaps=True,
    )
    row0 = collapsed.iloc[0]
    assert row0["Ensembl_Gene_ID"] == row0["Proteoform_ID"] == row0["Member_Ensembl_Gene_IDs"]


def test_bulk_qc_species_compartment_clean_scale_rejects_nonfinite():
    vals = pd.DataFrame({"s1": [10.0, np.inf]}, index=["Rpl13", "Tp53"])
    with pytest.raises(ValueError, match="negative or non-finite"):
        bulk_qc.species_compartment_clean_scale(vals)
