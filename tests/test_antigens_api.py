# Licensed under the Apache License, Version 2.0.
"""Tests for the unified oncoref.antigens API, CLI upgrades, pre-baked catalog, and explorer."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

import oncoref
from oncoref import antigens, cli, target_selection

ROOT = Path(__file__).resolve().parents[1]


def test_antigens_top_level_export_and_summary():
    assert hasattr(oncoref, "antigens")
    summ = antigens.summary()
    assert list(summ["species"]) == ["human", "dog", "mouse"]
    by_sp = summ.set_index("species")

    assert by_sp.loc["human", "CTA"] == 335
    assert by_sp.loc["human", "CTA_ectopic"] == 323
    assert by_sp.loc["human", "tumor_cohorts"] == 135
    assert by_sp.loc["human", "cell_lines"] == 1037
    assert (
        by_sp.loc["human", "CTA_M"]
        + by_sp.loc["human", "CTA_P"]
        + by_sp.loc["human", "CTA_F"]
        + by_sp.loc["human", "CTA_MF"]
        == 335
    )
    assert by_sp.loc["dog", "CTA"] == 102
    assert by_sp.loc["dog", "tumor_cohorts"] == 24
    assert by_sp.loc["dog", "cell_lines"] == 19
    assert by_sp.loc["mouse", "CTA"] == 194
    assert by_sp.loc["mouse", "tumor_cohorts"] == 32
    assert by_sp.loc["mouse", "cell_lines"] == 7


def test_antigens_sex_protection_differs_from_empty_legacy_profile():
    # sex="female" protects all non-pregnant, non-lactating adult female reproductive
    # and resting mammary organs AND requires >=10x effective tumor fold over protected
    # female exposure -> 258 of the 270 (CTA-M + CTA-P) CTAs pass both organ ceiling and >=10x margin
    fem = antigens.table("CTA", sex="female")
    assert len(fem) == 271
    assert set(fem["sex_restriction_code"]) == {"CTA-M", "CTA-P"}
    assert (fem["effective_tumor_fold"] >= 10.0).all()
    assert "MAGEA4" in set(fem["protein_group_label"])
    assert "DUX4" in set(fem["protein_group_label"])
    assert "LALBA" not in set(fem["protein_group_label"])
    assert "CSN2" not in set(fem["protein_group_label"])

    # sex="male" protects all adult male reproductive & resting mammary organs + >=10x margin -> 63 CTAs
    male = antigens.table("CTA", sex="male")
    assert len(male) == 62
    assert set(male["sex_restriction_code"]) == {"CTA-F", "CTA-P", "CTA-M"}
    assert set(male.loc[male["sex_restriction_code"].eq("CTA-M"), "protein_group_label"]) == {
        "FOXR2"
    }
    assert (male["effective_tumor_fold"] >= 10.0).all()
    assert "LALBA" in set(male["protein_group_label"])
    assert "CSN2" in set(male["protein_group_label"])
    assert "MAGEA4" not in set(male["protein_group_label"])

    # Surgical absence / accepted loss unlocks homologous organ targets while preserving XY resting_breast
    male_post_prostatectomy = antigens.table(
        "CTA", sex="male", absent=("prostate", "seminal vesicle", "epididymis", "testis")
    )
    male_post_labels = set(male_post_prostatectomy["protein_group_label"])
    assert {"SEMG2", "CSN2", "LALBA"} <= male_post_labels

    # Conflicting compartment choices & male pregnancy/lactation fail closed
    with pytest.raises(ValueError, match="conflict"):
        antigens.table("CTA", protect=("ovary",), accept_loss=("ovary",))
    with pytest.raises(ValueError, match="incompatible"):
        antigens.table("CTA", sex="male", pregnant=True)
    # pregnant=True respects explicit surgical absent / accept_loss without crashing
    preg_no_lact = antigens._build_host_context(
        species="human", sex="female", pregnant=True, absent=("lactating_breast",)
    )
    assert preg_no_lact is not None and "lactating_breast" in preg_no_lact.absent


def test_antigens_ectopic_and_replicated_filters_across_species():
    ect_human = antigens.table("CTA", ectopic_only=True)
    assert len(ect_human) == 323
    assert "SEMG2" not in set(ect_human["protein_group_label"])
    assert "CSN2" in set(ect_human["protein_group_label"])

    rep_human = antigens.table("CTA", replicated_only=True)
    assert (rep_human["tumor_support"] == "replicated").all()
    assert 0 < len(rep_human) < 331

    dog_rep = antigens.table("CTA", species="dog", ectopic_only=True, replicated_only=True)
    assert not dog_rep.empty
    assert (dog_rep["tumor_support"] == "replicated").all()
    assert set(dog_rep["tumor_activation_mode"]) <= {"ectopic", "ectopic_and_lineage_retained"}

    mouse_ect = antigens.table("CTA", species="mouse", ectopic_only=True)
    assert len(mouse_ect) == 174
    assert "Svs5" not in set(mouse_ect["protein_group_label"])
    assert "Plac1" in set(mouse_ect["protein_group_label"])
    assert "Tex19.1" in set(mouse_ect["protein_group_label"])

    gids = antigens.gene_ids("CTA-P")
    assert len(gids) >= 48

    with pytest.raises(ValueError, match="Candidate filters"):
        antigens.table("Unsafe", sex="female")


def test_antigens_explain_and_funnel():
    prame = antigens.explain("PRAME", sex="female")
    # Strict JSON compliance (no NaN values anywhere in output dict)
    assert json.dumps(prame, allow_nan=False)
    assert prame["category"] == "CTA"
    assert prame["sex_subset"] == "CTA-MF"
    assert prame["host"]["pass_host"] is False
    assert prame["clinical_tcr_benchmarks"]

    # Cross-recognized normal off-target protein (TTN) surfaces its TCR benchmark
    ttn = antigens.explain("TTN")
    assert json.dumps(ttn, allow_nan=False)
    assert ttn["clinical_tcr_benchmarks"]

    # DKKL1 passes organ ceiling (<8 TPM) on sex="female" but fails >=10x effective_tumor_fold,
    # matching its exclusion from antigens.table("CTA", sex="female")
    dkkl1 = antigens.explain("DKKL1", sex="female")
    assert dkkl1["host"]["organ_ceiling_pass"] is True
    assert dkkl1["host"]["keep"] is False
    assert dkkl1["host"]["pass_host"] is False

    magea4 = antigens.explain("MAGEA4", sex="female")
    assert magea4["sex_subset"] == "CTA-M"
    assert magea4["host"]["pass_host"] is True
    assert magea4["host"]["keep"] is True

    tex19 = antigens.explain("Tex19.1", species="mouse")
    assert tex19["category"] == "CTA"
    assert tex19["cell_line_peak_tpm"] is not None and tex19["cell_line_peak_tpm"] > 10.0

    hmga2 = antigens.explain("Hmga2", species="mouse")
    assert hmga2["category"] == "Unsafe"

    fun = antigens.funnel("human", sex="female", ectopic_only=True, replicated_only=True)
    rem = list(fun["remaining"])
    assert rem == sorted(rem, reverse=True)
    assert rem[0] == 19893


def test_antigens_subtract_symbol_long_label_and_invalid_queries(monkeypatch):
    antigens._cached_peptide_index.cache_clear()
    bg = pd.DataFrame({"gene_id": ["bg1"], "sequence": ["LLLLLLLLL"]})
    monkeypatch.setattr(oncoref.antigen_sets, "sequences", lambda *a, **kw: bg)
    monkeypatch.setattr(
        oncoref.antigen_sets,
        "_sequences",
        lambda rows, *a, **kw: pd.DataFrame(
            {
                "transcript_id": ["ENST_A", "ENST_B"],
                "sequence": ["MAGEAFIRSTSEQ", "MAGEASECNDSEQ"],
            }
        ),
    )
    try:
        # >=30-char catalog label resolves cleanly and preserves both isoforms
        sub_ct47 = antigens.subtract("CT47A1/10/11/12/2/3/4/5/6/7/8/9", lengths=[9])
        assert set(sub_ct47["query_id"]) == {"ENST_A", "ENST_B"}

        # Hyphenated / immunology CTA aliases resolve cleanly via centralized ProteinGroup resolver
        sub_mage = antigens.subtract("MAGE-A4", lengths=[9])
        assert set(sub_mage["query_id"]) == {"ENST_A", "ENST_B"}

        # Unresolved symbols or non-AA identifiers still fail closed with ValueError
        for bad_q in ("CTAG1A/B", "PRAM", "METASTASIS_1"):
            with pytest.raises(ValueError, match="neither a known gene"):
                antigens.subtract(bad_q, lengths=[9])
    finally:
        antigens._cached_peptide_index.cache_clear()


def test_antigens_cli_summary_sex_ectopic_and_replicated(capsys):
    assert cli.main(["antigens", "summary", "--format", "json"]) == 0
    out_summ = json.loads(capsys.readouterr().out)
    assert len(out_summ) == 3

    assert (
        cli.main(
            [
                "antigens",
                "list",
                "--sex",
                "female",
                "--ectopic-only",
                "--replicated",
                "--format",
                "json",
            ]
        )
        == 0
    )
    cap = capsys.readouterr()
    rows = json.loads(cap.out)
    meta = json.loads(cap.err)
    assert rows
    assert all(r["sex_restriction_code"] in {"CTA-M", "CTA-P"} for r in rows)
    assert all(r["tumor_support"] == "replicated" for r in rows)
    assert "ovary" in meta["host_context"]["protected"]

    # Contradictory --sex and --profile fails closed
    assert cli.main(["antigens", "list", "--sex", "female", "--profile", "male-patient"]) == 1
    assert "not both" in capsys.readouterr().err

    # CLI funnel supports --ectopic-only and --replicated
    assert (
        cli.main(
            [
                "antigens",
                "funnel",
                "--sex",
                "female",
                "--ectopic-only",
                "--replicated",
                "--format",
                "json",
            ]
        )
        == 0
    )
    assert json.loads(capsys.readouterr().out)

    # Table output has clean stderr (no noisy JSON metadata dump)
    assert cli.main(["antigens", "list", "--set", "CTA-F", "--format", "table"]) == 0
    cap_tbl = capsys.readouterr()
    assert "LALBA" in cap_tbl.out
    assert cap_tbl.err == ""


def test_packaged_human_catalog_has_prebaked_columns_without_sidecars():
    with (ROOT / "oncoref/data/target-selection.csv.gz").open("rb") as fh:
        raw = pd.read_csv(fh, compression="gzip", nrows=5)
    for col in (
        "sex_restriction_code",
        "tumor_activation_mode",
        "tumor_support",
        "clinical_clearance_scope",
        "closed_homolog_family_id",
        "exact_unique_9mers",
        "safe_2mm_9mers",
        "unsafe_near_self_1mm_pct",
    ):
        assert col in raw.columns, f"Expected {col} pre-baked in target-selection.csv.gz"

    ts = target_selection.results()
    assert set(ts.loc[ts["is_cancer_antigen"], "tumor_support"]) == {"replicated", "single_sample"}
    assert (ts.loc[~ts["is_cancer_antigen"], "tumor_support"] == "").all()


def test_interactive_antigen_explorer_html_is_live_and_current():
    explorer = ROOT / "docs/antigen-explorer.html"
    assert explorer.is_file()
    text = explorer.read_text(encoding="utf-8")
    assert 'id="explorerData"' in text and 'id=" explorerData"' not in text
    assert target_selection.POLICY_ID in text
    assert '"human":' in text and '"dog":' in text and '"mouse":' in text
    for gene in ("MAGEA4", "PRAME", "LALBA", "CSN2", "DUX4", "NT5C1B", "Hmga2", "Trap1a"):
        assert gene in text


def test_assessment_status_parity_across_all_three_species():
    for species in ("human", "dog", "mouse"):
        df = antigens.table("all", species=species)
        assert "assessment_status" in df.columns, f"{species} missing assessment_status"
        is_review = df["classification"].eq("Other:Review")
        assert df.loc[is_review, "assessment_status"].eq("review_required").all()
        assert df.loc[~is_review, "assessment_status"].eq("screened").all()
        assert df.loc[df["category"].eq("CTA"), "assessment_status"].eq("screened").all()

    # Regression for stale human assessment_status on promoted CTAs / Other:Review adjudications
    for frame in (target_selection.results(), antigens.table("all", species="human")):
        by_label = frame.set_index("protein_group_label")
        for cta_gene in ("CTAG2", "DUX4", "PRAME", "MAGEA4", "NY-ESO-1"):
            assert by_label.loc[cta_gene, "classification"] == "CTA"
            assert by_label.loc[cta_gene, "assessment_status"] == "screened"
        for review_gene in ("SRMS", "GFRA4", "OCM2", "CIB3", "OTOP1", "MRGPRG", "METTL21EP"):
            assert by_label.loc[review_gene, "classification"] == "Other:Review"
            assert by_label.loc[review_gene, "assessment_status"] == "review_required"


def test_target_selection_classify_sets_assessment_status():
    facts = pd.DataFrame(
        [
            {
                "entity_id": "E1",
                "unsafe": False,
                "normal_screen_pass": True,
                "required_coverage_complete": True,
                "identity_translation_pass": True,
                "evidence_resolved": True,
                "expression_bounds_pass": True,
                "sequence_pass": True,
                "cancer_evidence": "qualifies",
                "reproductive_evidence": "qualifies",
            },
            {
                "entity_id": "E2",
                "unsafe": False,
                "normal_screen_pass": True,
                "required_coverage_complete": False,
                "identity_translation_pass": True,
                "evidence_resolved": True,
                "expression_bounds_pass": True,
                "sequence_pass": True,
                "cancer_evidence": "does_not_qualify",
                "reproductive_evidence": "does_not_qualify",
            },
            {
                "entity_id": "E3",
                "unsafe": True,
                "normal_screen_pass": False,
                "required_coverage_complete": False,
                "identity_translation_pass": True,
                "evidence_resolved": True,
                "expression_bounds_pass": True,
                "sequence_pass": True,
                "cancer_evidence": "unassessed",
                "reproductive_evidence": "unassessed",
            },
            {
                "entity_id": "E4",
                "unsafe": False,
                "normal_screen_pass": True,
                "required_coverage_complete": True,
                "identity_translation_pass": True,
                "evidence_resolved": True,
                "expression_bounds_pass": True,
                "sequence_pass": False,
                "cancer_evidence": "does_not_qualify",
                "reproductive_evidence": "does_not_qualify",
            },
        ]
    )
    classified = target_selection.classify(facts)
    assert classified["classification"].tolist() == [
        "CTA",
        "Other:Review",
        "Unsafe",
        "Other:Sequence",
    ]
    assert classified["assessment_status"].tolist() == [
        "screened",
        "review_required",
        "screened",
        "screened",
    ]


@pytest.mark.parametrize(
    "query,expected_name,expected_taxon",
    [
        ("homo_sapiens", "human", 9606),
        ("homo-sapiens", "human", 9606),
        ("Homo sapiens", "human", 9606),
        ("canis_familiaris", "dog", 9615),
        ("Canis_familiaris", "dog", 9615),
        ("canis-familiaris", "dog", 9615),
        ("canis familiaris", "dog", 9615),
        ("canis_lupus_familiaris", "dog", 9615),
        ("canis-lupus-familiaris", "dog", 9615),
        ("mus_musculus", "mouse", 10090),
        ("mus-musculus", "mouse", 10090),
        ("murine", "mouse", 10090),
    ],
)
def test_resolve_species_accepts_pyensembl_and_separator_variants(
    query, expected_name, expected_taxon
):
    """Regression for #917: pyensembl-normalized names and separator variants resolve cleanly."""
    assert "resolve_species" in antigens.__all__
    resolved = antigens.resolve_species(query)
    assert resolved.name == expected_name
    assert resolved.taxon_id == expected_taxon


def test_antigens_table_and_gene_ids_accept_canis_familiaris():
    """Regression for #917: pyensembl dog name works end-to-end in antigens table/gene_ids."""
    try:
        import pyensembl
    except ImportError:
        pyensembl = None
    if pyensembl is not None:
        for raw, expected in (("human", "human"), ("dog", "dog"), ("mouse", "mouse")):
            normalized = pyensembl.normalize_species_name(raw)
            assert antigens.resolve_species(normalized).name == expected

    dog_ids = antigens.gene_ids("CTA", species="dog")
    assert antigens.gene_ids("CTA", species="canis_familiaris") == dog_ids
    dog_tbl = antigens.table("CTA", species="dog")
    cf_tbl = antigens.table("CTA", species="canis_familiaris")
    assert len(cf_tbl) == len(dog_tbl) > 0
    assert cf_tbl["entity_id"].tolist() == dog_tbl["entity_id"].tolist()


@pytest.mark.parametrize(
    "bad_origin",
    ["invalid", "sex-organ", "", "   ", "CTA-E", "CTA-P", "CTA-M", "CTA-G+G", 123],
)
def test_issue_921_invalid_origin_and_exclude_origin_raise_value_error(bad_origin):
    """Regression for #921: invalid origin/exclude_origin fail loudly instead of silently."""
    from oncoref import antigen_annotations

    with pytest.raises(ValueError, match="origin filter"):
        antigens.gene_ids("CTA", origin=bad_origin)
    with pytest.raises(ValueError, match="origin filter"):
        antigens.table("CTA", exclude_origin=bad_origin)
    sample_df = pd.DataFrame(
        {
            "cta_origin_code": ["CTA-G", "CTA-O"],
            "reproductive_origin_classes": ["germline", "sex_organ"],
            "reproductive_origin_class": ["germline", "sex_organ"],
        }
    )
    with pytest.raises(ValueError, match="origin filter"):
        antigen_annotations.match_origin_mask(sample_df, bad_origin)


def test_issue_921_valid_origin_codes_and_reordered_composites():
    """Valid origin codes/component tokens keep working and canonicalize composite order."""
    from oncoref import antigen_annotations

    assert antigen_annotations.parse_origin_query("CTA-Pl+Dev") == ("code", "CTA-Dev+Pl")
    assert antigen_annotations.parse_origin_query("sex_organ") == ("component", "sex_organ")
    assert antigen_annotations.parse_origin_query("O") == ("component", "sex_organ")

    dev_pl = antigens.gene_ids("CTA", origin="CTA-Dev+Pl")
    pl_dev = antigens.gene_ids("CTA", origin="CTA-Pl+Dev")
    assert dev_pl and dev_pl == pl_dev
    assert antigens.gene_ids("CTA-Pl+Dev") == dev_pl


@pytest.mark.parametrize("bad_mode", ["invalid", "", "STRICT", 42])
def test_issue_921_invalid_mode_raises_value_error_listing_valid_modes(bad_mode):
    """Regression for #921: invalid filter modes raise ValueError listing valid FILTER_MODES."""
    from oncoref import antigen_sets, target_filters

    for call in (
        lambda: antigens.gene_ids("CTA", mode=bad_mode),
        lambda: antigens.table("CTA", mode=bad_mode),
        lambda: antigens.funnel("human", mode=bad_mode),
        lambda: antigen_sets.select("CTA", mode=bad_mode),
        lambda: antigen_sets.proteins("CTA", mode=bad_mode),
        lambda: target_filters.resolve_filter_mode(bad_mode),
        lambda: target_filters.select(bad_mode),
        lambda: target_filters.funnel(bad_mode),
        lambda: target_filters.describe(bad_mode),
        lambda: target_filters.context(bad_mode),
        lambda: target_filters.apply(bad_mode),
    ):
        with pytest.raises(ValueError) as exc_info:
            call()
        msg = str(exc_info.value)
        for valid_name in ("'all'", "'loose'", "'standard'", "'strict'"):
            assert valid_name in msg


@pytest.mark.parametrize("param", ["protect", "accept_loss", "absent"])
@pytest.mark.parametrize("bad_value", ["placenta", b"placenta", 123])
def test_issue_921_bare_string_and_bytes_compartment_args_rejected(param, bad_value):
    """Regression for #921: bare str/bytes compartment args fail loudly instead of iterating chars."""
    from oncoref import host_context

    kwargs = {param: bad_value}
    for call in (
        lambda: antigens.gene_ids("CTA", **kwargs),
        lambda: antigens.table("CTA", **kwargs),
        lambda: antigens.explain("PRAME", **kwargs),
        lambda: antigens.funnel("human", **kwargs),
        lambda: antigens.sequences("CTA", **kwargs),
        lambda: antigens.subtract("PRAME", **kwargs),
        lambda: host_context.for_host(**kwargs),
    ):
        with pytest.raises(ValueError, match=f"{param} must be an iterable of compartment names"):
            call()

    with pytest.raises(ValueError, match=r"tuple of compartment names|tuples of names"):
        host_context.HostContext(**kwargs)


def test_issue_921_legacy_tissue_kwargs_and_valid_iterables():
    """Legacy tissue kwargs reject bare strings; valid tuple/list iterables work cleanly."""
    from oncoref import host_context

    for legacy_param in ("allow_tissues", "protect_tissues", "absent_tissues"):
        with pytest.raises(
            ValueError, match=f"{legacy_param} must be an iterable of compartment names"
        ):
            host_context.for_host(**{legacy_param: "placenta"})

    valid_tuple = antigens.gene_ids("CTA", protect=("placenta",))
    valid_list = antigens.gene_ids("CTA", protect=["placenta"])
    assert valid_tuple and valid_tuple == valid_list
