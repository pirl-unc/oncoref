"""Cross-species curation homogeneity and library-prep QC tests (#900)."""

from __future__ import annotations

import numpy as np
import pandas as pd

from oncoref import bulk_qc, canine, human, mouse
from oncoref import species_target_selection as sts


def test_screening_sources_uniform_schema_across_all_three_species():
    expected = list(sts.SCREENING_SOURCE_COLUMNS)
    for sp, mod in (("human", human), ("dog", canine), ("mouse", mouse)):
        df = mod.screening_sources()
        assert list(df.columns) == expected, f"{sp} screening_sources columns drifted: {df.columns}"
        assert len(df) >= 30, f"{sp} screening_sources unexpectedly small: {len(df)}"
        assert df["source_id"].is_unique
        assert df["sha256"].astype(str).str.fullmatch(r"[0-9a-f]{64}").all()
        assert (df["bytes"].astype(int) > 0).all()
        assert df["strain"].notna().all()


def test_tumor_cohorts_and_cell_lines_expose_structured_assay_metadata():
    base_cohort_cols = [
        "cancer_code",
        "label",
        "model_kind",
        "strain",
        "mhc_haplotype",
        "source_accession",
        "n_samples",
        "native_feature_space",
        "quantification",
        *sts.TUMOR_COHORT_METADATA_COLUMNS,
    ]
    base_cl_cols = [
        "model_id",
        "cancer_code",
        "label",
        "strain",
        "mhc_haplotype",
        "source_accession",
        "n_samples",
        "native_feature_space",
        "quantification",
        *sts.TUMOR_COHORT_METADATA_COLUMNS,
    ]

    for sp, mod in (("human", human), ("dog", canine), ("mouse", mouse)):
        tc = mod.tumor_cohorts()
        assert list(tc.columns) == base_cohort_cols, f"{sp} tumor_cohorts columns: {tc.columns}"
        assert set(tc["library_selection"]) <= sts.VALID_LIBRARY_SELECTIONS
        assert set(tc["strandedness"]) <= sts.VALID_STRANDEDNESS
        assert set(tc["preservation"]) <= sts.VALID_PRESERVATIONS
        assert set(tc["quantifier"]) <= sts.VALID_QUANTIFIERS
        assert (tc["label"].astype(str).str.strip() != "").all()

        cl = mod.cell_lines()
        assert list(cl.columns[: len(base_cl_cols)]) == base_cl_cols, (
            f"{sp} cell_lines leading columns: {cl.columns}"
        )
        assert set(cl["library_selection"]) <= sts.VALID_LIBRARY_SELECTIONS
        assert set(cl["strandedness"]) <= sts.VALID_STRANDEDNESS
        assert set(cl["preservation"]) == {"fresh_cell_line"}
        assert set(cl["quantifier"]) <= sts.VALID_QUANTIFIERS

    # Human tumor_cohorts uses real disease names from cancer-type-registry.csv (not raw codes)
    h_tc = human.tumor_cohorts().set_index("cancer_code")
    assert h_tc.loc["LUAD", "label"] != "LUAD"
    assert "Lung" in str(h_tc.loc["LUAD", "label"])
    assert h_tc.loc["BRCA", "library_selection"] == "polyA"

    # Canine QuantSeq 3'-end tag and unstranded cohorts are explicitly typed
    d_tc = canine.tumor_cohorts().set_index("cancer_code")
    assert d_tc.loc["CMT_CPMV", "library_selection"] == "3prime_tag"
    assert d_tc.loc["CMT_CPMV", "strandedness"] == "stranded"
    for unstr in ("PRAD", "PTCL", "BCL", "URO", "LYM_CHOP", "HSA", "LYM", "OSA_GR"):
        assert d_tc.loc[unstr, "strandedness"] == "unstranded"


def test_estimate_count_length_slope_and_counts_to_3prime_cpm():
    rng = np.random.default_rng(42)
    lengths = pd.Series(
        np.exp(rng.uniform(np.log(400), np.log(12000), 400)), index=[f"G{i}" for i in range(400)]
    )
    base_abund = np.exp(rng.uniform(np.log(20), np.log(500), 400))

    # Full-length library: counts scale ~ linearly with length
    full_counts = pd.DataFrame(
        {
            "s1": base_abund * (lengths.to_numpy() / 1000.0),
            "s2": base_abund * (lengths.to_numpy() / 1000.0),
        },
        index=lengths.index,
    )
    assert bulk_qc.estimate_count_length_slope(full_counts, lengths) > 0.5

    # 3'-end tag library: counts independent of transcript length
    tag_counts = pd.DataFrame({"s1": base_abund, "s2": base_abund * 2.0}, index=lengths.index)
    assert abs(bulk_qc.estimate_count_length_slope(tag_counts, lengths)) < 0.15

    cpm = bulk_qc.counts_to_3prime_cpm(tag_counts)
    assert np.allclose(cpm.sum(axis=0).to_numpy(), 1_000_000.0)
    assert np.allclose(cpm["s1"].to_numpy(), cpm["s2"].to_numpy())


def test_canine_unstranded_uro_and_lym_chop_antisense_bleed_masked():
    # Embedded antisense loci inside Unsafe somatic genes DTL/CEP192 (URO) and OOEP (LYM_CHOP)
    # are masked on unstranded canine count cohorts (#900), while genuine germline CTA CAPZA3
    # (whose 21 bp opposite-strand partner PLCZ1 is somatic-silent RA-only) is preserved.
    for antisense_gid in ("ENSCAFG00000012296", "ENSCAFG00000031370"):
        row = canine.target_selection(antisense_gid).iloc[0]
        assert row.classification != "Cancer Antigen only", (
            f"Unstranded antisense locus {antisense_gid} leaked into Cancer Antigen only"
        )
    assert canine.target_selection("KHDC3L").iloc[0].classification == "Reproductive Antigen only"
    assert canine.target_selection("CAPZA3").iloc[0].classification == "CTA"
    assert canine.target_selection("ENSCAFG00000016729").iloc[0].tumor_top_cancer_code != "LYM_CHOP"
