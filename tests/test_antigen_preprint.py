"""Tests for the OncoRef antigen preprint and surface/ectodomain modality audit."""

from __future__ import annotations

import hashlib
import json
from io import StringIO
from pathlib import Path

import pandas as pd

from oncoref import target_selection

ROOT = Path(__file__).resolve().parents[1]
PREPRINT_DIR = ROOT / "docs/preprint"


def test_preprint_artifacts_exist_and_match_policy():
    meta = json.loads((PREPRINT_DIR / "data/uniprot-candidate-topology.json").read_text())
    gz_bytes = (PREPRINT_DIR / "data/uniprot-candidate-topology.json.gz").read_bytes()
    assert hashlib.sha256(gz_bytes).hexdigest() == meta["sha256"]
    assert meta["policy_id"] == target_selection.POLICY_ID

    md_path = PREPRINT_DIR / "index.md"
    tex_path = PREPRINT_DIR / "oncoref-antigen-preprint.tex"
    pdf_path = PREPRINT_DIR / "oncoref-antigen-preprint.pdf"
    assert md_path.is_file() and md_path.stat().st_size > 20_000
    assert tex_path.is_file() and tex_path.stat().st_size > 15_000
    assert pdf_path.is_file() and pdf_path.read_bytes().startswith(b"%PDF-")
    assert pdf_path.stat().st_size > 100_000

    for stem in (
        "fig-main-1-framework-and-partition",
        "fig-main-2-literature-and-sex-asymmetry",
        "fig-main-3-clinical-tcr-benchmark",
        "fig-main-4-population-reach",
        "fig-main-6-modality-routing",
        "fig-main-7-mammalian-orthology",
        "graphical-abstract",
        "fig1-pipeline-architecture",
        "fig2-human-proteome-partition",
        "fig3-multispecies-candidate-counts",
        "fig4-mouse-invivo-vs-cell-lines",
        "fig5-mammalian-cta-orthology",
        "fig6-published-cta-nominations",
        "fig7-sex-restriction-asymmetry",
        "fig8-ca-only-functional-review",
        "fig9-clinical-tcr-proxy-ratios",
        "fig10-clinical-tcr-concordance",
        "fig11-cancer-antigen-localization",
        "fig12-surface-ectodomain-map",
        "fig13-cta-addressable-us-mortality",
        "fig14-cta-addressable-us-incidence",
        "fig15-cta-stacked-coverage-top20",
        "fig16-tmb-vs-ici-recapitulation",
        "fig17-cta-coverage-vs-tmb",
        "fig18-matched-checkpoint-response",
        "figS1-threshold-sensitivity",
        "figS2-almost-cta-prss21",
        "figS3-almost-cta-birc5",
        "figS4-almost-cta-ly6k",
        "figS5-almost-cta-xage2-vs-xage1",
        "figS6-almost-cta-ropn1-vs-ropn1b",
        "figS7-almost-cta-hormad1-vs-ctss",
        "figS8-cta-addressable-us-mortality-p95",
        "figS9-cta-addressable-us-incidence-p95",
        "figS10-cta-stacked-coverage-p95-top20",
        "figS11-cta-coverage-vs-tmb-p95",
    ):
        assert (PREPRINT_DIR / "figures" / f"{stem}.png").is_file()
        assert (PREPRINT_DIR / "figures" / f"{stem}.pdf").is_file()

    ls_path = PREPRINT_DIR / "data/cta-landscape-summary.json"
    assert ls_path.is_file()
    ls_doc = json.loads(ls_path.read_text(encoding="utf-8"))
    assert ls_doc["schema"] == "oncoref.preprint.cta-landscape-summary.v1"
    assert ls_doc["n_landscape_figures"] >= 100


def test_surface_topology_audit_covers_all_human_candidates_and_benchmarks():
    topo = pd.read_csv(PREPRINT_DIR / "tables/candidate-surface-topology.csv")
    ts = target_selection.results()
    cand_ids = set(ts.loc[ts["is_target_candidate"].astype(bool), "entity_id"])
    assert cand_ids <= set(topo["entity_id"])

    ca_topo = topo[topo["category"].isin(["CTA", "Cancer Antigen only"])]
    assert len(ca_topo) == 375
    surf_ca = ca_topo[ca_topo["cell_surface_exposed"].astype(bool)]
    assert len(surf_ca) == 24

    by_lbl = topo.set_index("protein_group_label")
    # Intracellular TCR-T anchors have 0 surface ECD exposure
    for intracell in ("PRAME", "NY-ESO-1", "MAGEA4", "CTAG2", "DUX4", "AKAP4"):
        assert not bool(by_lbl.loc[intracell, "cell_surface_exposed"])

    # Actionable >=50 aa surface ectodomain CTAs & CA-only targets
    for surf_50 in (
        "BTN1A1",
        "ERVV-1",
        "ERVV-2",
        "ADAM2",
        "ADAM18",
        "FMR1NB",
        "CT83",
        "ZP4",
        "IZUMO1R",
        "LYPD4",
        "CIROP",
        "CRIPTO3",
        "PKDREJ",
    ):
        assert bool(by_lbl.loc[surf_50, "cell_surface_exposed"])
        assert int(by_lbl.loc[surf_50, "ecd_max_continuous_aa"]) >= 50

    # All 24 clinical ADC/CAR-T/RLT surface benchmarks are Unsafe under TCR-grade screening
    bench = topo[topo["clinical_alias"].fillna("").ne("")]
    assert len(bench) == 24
    assert bench["category"].eq("Unsafe").all()


def test_preprint_narrative_numbers_match_catalog_and_tcr_gold_standard():
    import re

    md_text = (PREPRINT_DIR / "index.md").read_text(encoding="utf-8")
    tex_text = (PREPRINT_DIR / "oncoref-antigen-preprint.tex").read_text(encoding="utf-8")
    ts = target_selection.results()
    cta_f = sorted(
        ts.loc[ts["sex_restriction_code"].eq("CTA-F"), "protein_group_label"].astype(str).tolist()
    )
    assert len(cta_f) == 12
    expected_cta_f_md = ", ".join(f"*{s}*" for s in cta_f)
    assert expected_cta_f_md in md_text

    # BioRxiv style & hygiene checks (clean prose, zero backtick soup, IMRaD structure)
    assert len(md_text.split()) < 11_500
    assert len(re.findall(r"`[^`]+`", md_text)) <= 20
    assert "## Appendix A." not in md_text
    assert "Most Important Released CTAs" not in md_text
    assert "antigen-technical-report.md" in md_text
    for heading in (
        "## Abstract",
        "## 1. Introduction",
        "## 2. Results",
        "## 3. Discussion",
        "## 4. Methods",
        "## 5. Data and Code Availability",
        "## References",
    ):
        assert heading in md_text, f"Missing bioRxiv section heading: {heading}"

    # Every reference is cited inline and zero broken citation indices exist
    n_refs = len(re.findall(r"^\d+\. ", md_text, re.M))
    assert n_refs >= 40
    cited: set[int] = set()
    for grp in re.findall(r"\[([0-9,\s–-]+)\]", md_text):
        for part in re.split(r"[,;\s]+", grp):
            if not part:
                continue
            if part.isdigit():
                cited.add(int(part))
            elif re.match(r"^\d+[–-]\d+$", part):
                a, b = re.split(r"[–-]", part)
                cited.update(range(int(a), int(b) + 1))
    assert cited == set(range(1, n_refs + 1))

    # Flagship CTA spotlight table & 12-gene near-CTA safety audit table
    for sym in ("PRAME", "NY-ESO-1", "MAGEA4", "CTAG2", "XAGE1A/B", "TBXT", "DUX4", "BTN1A1"):
        assert f"| {sym} |" in md_text
    for near_nom in ("IGF2BP1", "ROPN1", "PRSS21", "DDX43", "MAGEA3", "LY6K", "HORMAD1", "BIRC5"):
        assert f"| {near_nom} |" in md_text
    for near_unnom in ("CLDN6", "WT1", "XAGE2", "AFP"):
        assert f"| {near_unnom}† |" in md_text
    assert "Twelve widely studied candidates that exceeded healthy-tissue limits" in md_text
    assert "Twelve nominated candidates" not in md_text
    assert "Stacked bars show the counts of human CTAs (335) and RA-only groups (174)" in md_text

    # Restructured Results order: coverage/lineage (2.3) precedes clinical benchmarking (2.5)
    pos_22 = md_text.index("### 2.2 Which nominated proteins meet the definition?")
    pos_23 = md_text.index("### 2.3 How much tumor expression reflects tissue lineage?")
    pos_24 = md_text.index(
        "### 2.4 Protein location and peptide similarity narrow the candidate list"
    )
    pos_25 = md_text.index("### 2.5 Clinical outcomes and evidence from malignant cell lines")
    pos_26 = md_text.index("### 2.6 Which mouse models express a candidate antigen?")
    assert pos_22 < pos_23 < pos_24 < pos_25 < pos_26

    # Verified bibliographic entries (Refs 14, 44, and added primary route/FDA/clinical sources)
    assert "e007935 (2023)" in md_text and "Cancer Immunol. Res.* 11, 1484" not in md_text
    assert "PLOS Genet.* 21, e1011734 (2025)" in md_text
    assert "U.S. Food and Drug Administration." in md_text
    for token in ("e003581 (2022)", "311–325 (2018)", "113–121 (2026)", "e008668 (2024)"):
        assert token in md_text

    # Regression checks for preprint accuracy and figure/table provenance
    assert "more than 2.5% of measured olfactory receptor genes were expressed at 5 TPM" in md_text
    assert "olfactory receptor reads exceeded 2.5% of the total" not in md_text
    assert "curated nominations [12–14, 30, 43, 44]" in md_text
    assert "placenta [26]" in md_text and "embryonic datasets [23–25, 54, 55]" in md_text
    assert "Among human CTAs, the catalog flags 1 developmental concern" in md_text
    assert "mapping onto 33 mouse CTAs across paralogous families" in md_text
    assert "10 (including *Tex13b* and *Luzp4*) reached it in all 4/4" in md_text
    assert "CRIPTO3 clears the <95% exact overlap limit at 71.1% with TDGF1" in md_text
    assert "(Table S10 appears in Supplementary Analysis 2)" in md_text

    # Main and supplementary figures must be available in both formats.
    assert r"\label{tab:spotlight}" in tex_text
    assert r"\label{tab:nearcta}" in tex_text
    assert r"\label{tab:tcr}" in tex_text
    assert r"\label{tab:surface}" in tex_text
    assert r"\label{tab:species}" in tex_text
    for stem in (
        "fig1-pipeline-architecture",
        "fig2-human-proteome-partition",
        "fig6-published-cta-nominations",
        "fig7-sex-restriction-asymmetry",
        "fig9-clinical-tcr-proxy-ratios",
        "fig10-clinical-tcr-concordance",
        "fig19-malignant-cell-line-purity",
        "fig-definition-gains",
        "fig-mouse-models",
        "fig13-cta-addressable-us-mortality",
        "fig14-cta-addressable-us-incidence",
        "fig15-cta-stacked-coverage-top20",
        "fig16-tmb-vs-ici-recapitulation",
        "fig17-cta-coverage-vs-tmb",
        "fig18-matched-checkpoint-response",
        "fig11-cancer-antigen-localization",
        "fig12-surface-ectodomain-map",
        "fig20-peptide-subtraction-landscape",
        "fig-main-7-mammalian-orthology",
    ):
        assert f"figures/{stem}.pdf" in tex_text
        assert f"figures/{stem}.png" in md_text
        for extension in ("pdf", "png"):
            assert (PREPRINT_DIR / "figures" / f"{stem}.{extension}").is_file()


def test_checkpoint_reconciles_sources_and_uses_comparable_cohorts():
    from compose_preprint_biorxiv import (
        checkpoint_estimates,
        checkpoint_inputs,
        checkpoint_tables,
        tmb_limits,
    )

    rows = checkpoint_inputs(PREPRINT_DIR / "data")
    sources = rows.set_index("cancer_code")
    assert sources.loc["CRC", "tmb"] == 4.5
    assert sources.loc["CRC", "reference"] == "PMID:30151257"
    assert not sources.loc[["HL", "CTCL", "NPC", "SARC_CHOR"], "panel_a"].any()
    assert not sources.loc[["RB", "UCEC_CNH", "UCEC_CNL", "LUAD_EGFR", "NPC"], "panel_b"].any()
    assert sources.loc["SARC_CHOR", "response_status"] == "source_section"
    assert sources.loc["SARC_CHOR", "panel_b"]
    assert sources.loc["ACC", "panel_c"]
    assert pd.isna(sources.loc["ACC", "strict_apd1_orr"])
    assert rows.panel_c.equals(rows.panel_a & rows.panel_b)
    assert rows.loc[rows.panel_a, "n_patients"].min() >= 20
    for cohort in (rows[rows.panel_a], rows[rows.panel_b]):
        assert cohort.tmb_statistic.eq("median").all()
        assert cohort.source_review_status.eq("source_checked").all()
        left, right = tmb_limits(cohort)
        assert cohort.tmb.between(left, right, inclusive="neither").all()

    results = checkpoint_estimates(rows)
    md = (PREPRINT_DIR / "index.md").read_text()
    tex = (PREPRINT_DIR / "oncoref-antigen-preprint.tex").read_text()
    for key, n, rho in (
        (("primary", "tmb", "ici_orr"), 41, 0.653),
        (("include_pending_orr", "tmb", "ici_orr"), 42, 0.633),
        (("primary", "tmb", "cta_coverage_p90"), 67, 0.081),
        (("matched", "cta_coverage_p90", "strict_apd1_orr"), 29, 0.237),
        (("matched", "cta_coverage_p90", "ici_orr"), 30, 0.241),
    ):
        estimate = results[key]
        assert (estimate.n, round(estimate.rho, 3)) == (n, rho)
        assert estimate.low < estimate.rho < estimate.high
        assert str(estimate) in md
        assert f"{rho:.3f}" in tex
    assert round(results["all_pairs", "tmb", "ici_orr"].rho, 3) == 0.689
    assert round(results["all_statistics_and_pending_orr", "tmb", "ici_orr"].rho, 3) == 0.642
    assert round(results["all_pairs", "tmb", "cta_coverage_p90"].rho, 3) == 0.129
    tables = checkpoint_tables(PREPRINT_DIR / "data")
    archive = ROOT / "preprints/2026-12-20-antigen-definition/tables"
    for name in tables:
        assert (PREPRINT_DIR / "tables" / name).read_bytes() == (archive / name).read_bytes()
    assert tables["checkpoint-estimates.csv"] == (archive / "checkpoint-estimates.csv").read_text()

    # Reconcile the live ledger with the frozen submission. Only the eight
    # metadata cells reviewed in #961 and #964 changed after 20 December.
    expected = pd.read_csv(
        archive / "checkpoint-sources.csv", dtype=str, keep_default_na=False
    ).set_index("cancer_code")
    expected.loc["NET_PANCREAS", "n_samples"] = "20.0"
    expected.loc["NET_PANCREAS", "source_locator"] = (
        "Figures 1b and 2, Results by primary localization and site counts preceding Figure 4"
    )
    for code, histology in (
        ("SARC_CHON", "chondrosarcoma"),
        ("SARC_EWS", "Ewing sarcoma"),
        ("SARC_OS", "osteosarcoma"),
    ):
        expected.loc[code, "response_locator"] = f"Table 3, Bone Sarcomas, {histology}"
        expected.loc[code, "response_population"] = (
            f"advanced {histology}, SARC028 evaluable bone sarcoma subgroup"
        )
    current = pd.read_csv(
        StringIO(tables["checkpoint-sources.csv"]), dtype=str, keep_default_na=False
    ).set_index("cancer_code")
    pd.testing.assert_frame_equal(current, expected)


def test_preprint_consistent_species_counts_and_clinical_endpoints():
    from oncoref import canine

    cohorts = canine.tumor_cohorts()
    n_lines = len(canine.cell_lines())
    n_cta = int(canine.target_selection()["is_cta"].sum())
    for name in ("index.md", "oncoref-antigen-preprint.tex"):
        text = (PREPRINT_DIR / name).read_text().replace(r"\%", "%")
        assert (
            f"{len(cohorts)} cohorts ({cohorts.n_samples.sum()} specimens) + {n_lines} lines"
            in text
        )
        assert f"Dog ({n_cta})" in text
        assert f"{len(cohorts)} canine and" in text
        assert f"{n_lines} canine and" in text
        assert "22/38 combined, 57.9%" in text
        assert "11/38 confirmed" in text
        assert "6/20 (30.0%) cannot be attributed to CTAG2 alone" in text
        assert "Patient-level overlap was not measured" in text


def test_preprint_preserves_literal_stars_and_markdown_emphasis():
    from compose_preprint_biorxiv import _md_to_tex_inline

    text = "HLA-A*02:01, A*01:01, *PRAME* and *SSX2* (ENSCAFG*, Gm*, *Rik)"
    assert _md_to_tex_inline(text) == (
        r"HLA-A*02:01, A*01:01, \emph{PRAME} and \emph{SSX2} (ENSCAFG*, Gm*, *Rik)"
    )


def test_preprint_cell_line_examples_and_replication_use_distinct_evidence():
    import pytest
    from compose_preprint_biorxiv import cell_line_support

    ctas = (
        target_selection.results()
        .query("category == 'CTA'")
        .set_index("protein_group_label", drop=False)
    )
    new = ctas.loc[~ctas.published_nomination.astype(bool)]
    qualifying = new.loc[cell_line_support(new)]
    assert (len(qualifying), len(new)) == (17, 82)
    assert not {"KHDC3L", "ERVV-2"}.intersection(qualifying.index)
    assert {"MBD3L2", "MBD3L3", "TSPY8"} <= set(qualifying.index)
    patients = ctas.independent_patients_at_tenfold.ge(2)
    replicated = ctas.patient_or_sample_witnesses_at_tenfold.ge(2)
    for file in ("index.md", "oncoref-antigen-preprint.tex"):
        text = (PREPRINT_DIR / file).read_text()
        assert f"{replicated.sum()} CTAs with at least two qualifying tumor observations" in text
        assert (
            f"{patients.sum()} CTAs we could confirm expression in at least two distinct patients"
            in text
        )
        assert f"{len(qualifying)}/{len(new)} candidates" in text
        examples = text.split("the three with the most tumor observations were ")[1].split("\n")[0]
        for symbol, row in qualifying.nlargest(
            3, "patient_or_sample_witnesses_at_tenfold"
        ).iterrows():
            assert (
                f"{symbol} ({row.cell_line_top_model}, {row.cell_line_max_tpm:,.1f} nTPM)"
                in examples
            )
        assert "KHDC3L" not in examples and "ERVV-2" not in examples
        assert "Neither reached its threshold in any cell line" in text

    inconsistent = new.loc[["KHDC3L"]].copy()
    inconsistent["qualifying_cell_lines"] = inconsistent["cell_line_top_model"]
    with pytest.raises(ValueError, match="KHDC3L"):
        cell_line_support(inconsistent)


def test_surface_table_reports_samples_observations_and_identified_patients():
    from compose_preprint_biorxiv import tumor_counts

    catalog = target_selection.results().set_index("protein_group_label", drop=False)
    assert tumor_counts(catalog.loc["ADAM2"]) == (55, 54, 54)
    assert tumor_counts(catalog.loc["TRIM43B"]) == (30, 29, 26)
    assert tumor_counts(catalog.loc["MSGN1"]) == (24, 23, 21)
    assert tumor_counts(catalog.loc["IZUMO1R"]) == (18, 18, 0)
    md = (PREPRINT_DIR / "index.md").read_text().split("**Table 4 |")[1].split("\n\n")[1]
    rows = md.splitlines()[2:]
    assert len(rows) == 17
    for line in rows:
        cells = [part.strip() for part in line.strip("|").split("|")]
        row = catalog.loc[cells[0]]
        counts = tuple(map(int, cells[5:8]))
        assert counts == tumor_counts(row)
        assert counts[1] >= 2
        assert counts[1] == counts[2] + row.anonymous_samples_at_tenfold


def test_preprint_distinguishes_references_and_ihc_reliability():
    from oncoref.species_policies import species_policy

    hla = pd.read_csv(PREPRINT_DIR / "data/preprint-cta-hla-binders.csv")
    prame = hla.set_index("protein_group_label").loc["PRAME"]
    assert prame.safe_2mm_9mers_catalog > prame.safe_2mm_9mers_with_ncorf
    changed = hla.safe_2mm_9mers_catalog.ne(hla.safe_2mm_9mers_with_ncorf).sum()
    multipliers = species_policy("human").thresholds.negative_ihc_multipliers
    assert multipliers
    for name in ("index.md", "oncoref-antigen-preprint.tex"):
        text = (PREPRINT_DIR / name).read_text().replace(r"$\times$", "×")
        assert f"reduced the counts for {changed} CTAs" in text
        assert f"from {prame.safe_2mm_9mers_catalog} to {prame.safe_2mm_9mers_with_ncorf}" in text
        for grade, factor in multipliers.items():
            assert f"{factor:g}× for {grade}" in text
        assert "MAGEA3 caused fatal CNS toxicity" not in text
        assert "explained CD19 CAR-T neurotoxicity" not in text


def test_checkpoint_rejects_drift_in_saved_response_and_tmb_pairs(tmp_path):
    import pytest
    from compose_preprint_biorxiv import checkpoint_inputs

    response = "preprint-fig5a-tmb-ici.csv"
    coverage = "preprint-fig5b-cta-tmb.csv"
    (tmp_path / coverage).write_bytes((PREPRINT_DIR / "data" / coverage).read_bytes())
    small = pd.read_csv(PREPRINT_DIR / "data" / response).iloc[:2].copy()
    for field, value, message in (
        ("n_patients", None, "patient denominator"),
        ("n_patients", 20, "ORR source mismatch"),
        ("ici_orr", 3, "ORR source mismatch"),
        ("strict_apd1_orr", 6, "ORR source mismatch"),
        ("tmb", 1, "TMB source mismatch"),
    ):
        changed = small.copy()
        changed.loc[1, field] = value
        changed.to_csv(tmp_path / response, index=False)
        with pytest.raises(ValueError, match=message):
            checkpoint_inputs(tmp_path)


def test_paired_coverage_uses_identical_samples_and_counts_overlapping_hits_once():
    import pytest
    from cta_landscape.definition_coverage import paired_coverage

    from oncoref import human

    names = ["PRAME", "RLN1", "TGM4", "SEMG2", "TBXT"]
    catalog = human.target_selection()
    catalog = (
        catalog.loc[catalog.protein_group_label.isin(names)]
        .set_index("protein_group_label", drop=False)
        .loc[names]
    )
    # Use known groups and constructed abundances to distinguish added from redundant hits.
    matrix = pd.DataFrame(
        [
            [100, 1, 1, 1],
            [100, 30, 1, 1],
            [1, 40, 1, 1],
            [1, 1, float("nan"), 1],
            [1, 1, 1, 45],
        ],
        index=[json.loads(s)[0] for s in catalog.member_gene_ids],
        columns=["p1", "p2", "p3", "p4"],
    )
    cohorts = {
        "PRAD": ["p1", "p2"],
        "BRCA": ["p3"],
        "BRCA_LumA": ["p3"],
        "SARC_CHOR": ["p4"],
    }
    cuts = pd.DataFrame(
        {"p90": [30, 30, 30, 30], "p95": [50, 50, 50, 50]},
        index=["p4", "p3", "p2", "p1"],
    )
    counts, gains = paired_coverage(catalog, matrix, cohorts, cuts)
    pooled = counts[counts.cancer_code.eq("ALL")].set_index("cutoff")
    assert tuple(
        pooled.loc["p90", ["specimens", "nominated_ctas", "additional", "all_ctas", "gained"]]
    ) == (4, 1, 3, 3, 2)
    assert pooled.loc["p95", "gained"] == 0
    assert pooled.loc["p90", "all_ctas_measured_min"] == 4
    added = gains.loc[gains.cancer_code.eq("ALL") & gains.gained_specimens.gt(0)]
    assert set(added.protein) == {"RLN1", "TGM4", "TBXT"}
    assert pooled.loc["p90", "gained_lineage_only"] == 1
    assert pooled.loc["p90", "gained_ectopic_only"] == 1
    assert pooled.loc["p90", "gained_tbxt_chordoma_ectopic"] == 0
    assert pooled.loc["p90", "tbxt_chordoma_ectopic"] == 1
    assert pooled.loc["p90", "gained_without_prostate_groups"] == 1
    # In breast cancer the same TGM4 observation lies outside the prostate lineage.
    matrix.iloc[2, 2] = 40
    counts, gains = paired_coverage(catalog, matrix, cohorts, cuts)
    row = counts.loc[(counts.cancer_code == "ALL") & (counts.cutoff == "p90")].iloc[0]
    assert (row.gained_lineage_only, row.gained_ectopic_only, row.gained) == (1, 2, 3)
    assert row.gained_tbxt_chordoma_ectopic == 1
    assert row.gained_without_prostate_groups == 1
    assert row.both == 1
    with pytest.raises(ValueError, match="Inconsistent lineage"):
        paired_coverage(catalog, matrix, {**cohorts, "BRCA": ["p1", "p3"]}, cuts)


def test_definition_comparison_and_supplement_report_reconciled_counts():
    tables = PREPRINT_DIR / "tables"
    coverage = pd.read_csv(tables / "definition-coverage.csv").set_index(["cancer_code", "cutoff"])
    gains = pd.read_csv(tables / "additional-coverage.csv")
    primary = coverage.loc[("ALL", "p90")]
    prostate = coverage.loc[("PRAD", "p90")]
    assert tuple(primary[["specimens", "nominated_ctas", "all_ctas", "gained"]]) == (
        10796,
        4171,
        4467,
        296,
    )
    assert (primary.lineage_only, primary.ectopic_only, primary.both) == (390, 4016, 61)
    assert primary.gained_lineage_only == 245 and primary.gained_ectopic_only == 51
    assert primary.gained_tbxt_chordoma_ectopic == 36
    assert primary.tbxt_chordoma_ectopic == 4062
    assert coverage.loc[("ALL", "p95"), "gained_tbxt_chordoma_ectopic"] == 20
    assert coverage.loc[("ALL", "p95"), "tbxt_chordoma_ectopic"] == 2961
    assert coverage.loc[("SARC_CHOR", "p90"), "gained_tbxt_chordoma_ectopic"] == 1
    assert coverage.loc[("SARC_CHOR", "p95"), "gained_tbxt_chordoma_ectopic"] == 0
    assert primary.gained_without_prostate_groups == 49
    assert prostate.gained_lineage_only == 240 and prostate.gained_ectopic_only == 0
    assert primary.all_ctas - primary.testis_supported == 424
    assert primary.all_ctas - primary.two_patients == 5
    assert prostate.gained == 240 and coverage.loc[("ALL", "p95"), "gained"] == 236
    assert sum(coverage.xs("p90", level="cutoff").drop("ALL").specimens) > primary.specimens
    chordoma = gains.loc[(gains.cancer_code == "SARC_CHOR") & (gains.cutoff == "p90")].set_index(
        "protein"
    )
    assert (
        chordoma.at["TBXT", "gained_specimens"]
        == coverage.loc[("SARC_CHOR", "p90"), "gained"]
        == 16
    )
    assert chordoma.at["BTN1A1", "gained_specimens"] == 1
    text = (PREPRINT_DIR / "index.md").read_text()
    main, supplement = text.split("## Supplementary analyses")
    assert "4,171" in main and "4,467" in main
    assert "from 51 to 36" in main and "from 37 to 20" in main
    assert "Figure S1a" in supplement and "0.653" not in main
    assert "Figure S2b" in supplement
    assert "Patient-level overlap was not measured" in supplement


def test_animal_cohort_tables_reconcile_support_and_preserve_non_detections():
    import pytest
    from cta_landscape.definition_coverage import check_support

    from oncoref import canine, mouse

    for species, module in [("mouse", mouse), ("dog", canine)]:
        matrix = pd.read_csv(PREPRINT_DIR / "tables" / f"{species}-tumor-support.csv")
        cohorts = module.tumor_cohorts()
        catalog = module.target_selection()
        check_support(matrix, catalog, cohorts)
        labelled = matrix.set_index("protein_group_label")
        if species == "mouse":
            assert labelled.at["Luzp4", "B16F10"] == 3 and labelled.B16F10.sum() == 3
            assert labelled.at["Tex13b", "MC38"] == 4 and labelled.RM1.sum() == 0
            assert "Trap1a" not in labelled.index
        else:
            assert labelled.at["CAPZA3", "URO"] == 1
            assert labelled.at["HORMAD1", "OSA_NCI"] == 49
        matrix.loc[0, cohorts.cancer_code.iloc[0]] += 1
        with pytest.raises(ValueError, match="support disagrees"):
            check_support(matrix, catalog, cohorts)


def test_nomination_sources_include_curated_updates_and_exclude_other_paper_roles():
    import pytest
    from cta_landscape.definition_coverage import nomination_sources

    from oncoref import human

    rows = human.target_selection()
    sources = nomination_sources(rows)
    assert len(sources) == 11
    assert sources.set_index("source_id").at["10.1186/s40425-019-0678-x", "ctas"] == 1
    assert "10.1136/jitc-2020-001649" not in set(sources.source_id)
    assert sources.equals(pd.read_csv(PREPRINT_DIR / "tables/nomination-sources.csv"))
    tgm4 = rows.loc[rows.protein_group_label.eq("TGM4")].copy()
    assert "10.1136/jitc-2020-001649" in json.loads(tgm4.paper_source_ids.item())
    assert tgm4.is_cta.item() and not tgm4.published_nomination.item()
    tgm4["published_nomination"] = True
    with pytest.raises(ValueError, match="Nomination flag"):
        nomination_sources(tgm4)


def test_shared_membership_and_species_specific_evidence_in_supplements():
    from oncoref import canine, human, mouse

    for module, table in [
        (human, "human-candidates"),
        (mouse, "mouse-tumor-support"),
        (canine, "dog-tumor-support"),
    ]:
        records = module.target_selection()
        eligible = records[records.is_cancer_antigen & records.is_reproductive_antigen].set_index(
            "entity_id"
        )
        data = pd.read_csv(PREPRINT_DIR / f"tables/{table}.csv").set_index("entity_id")
        assert data.index.is_unique and set(data.index) == set(eligible.index)
        for column in [
            "reproductive_qualifying_source",
            "reproductive_qualifying_route",
            "reproductive_qualifying_compartments",
            "tumor_activation_mode",
        ]:
            assert data[column].fillna("").equals(eligible.loc[data.index, column].fillna(""))
        assert set(data.tumor_activation_mode) == {
            "ectopic",
            "ectopic_and_lineage_retained",
            "lineage_retained",
        }
    inputs = pd.read_csv(PREPRINT_DIR / "tables/species-inputs.csv").set_index(["species", "role"])
    assert inputs.index.is_unique
    for key, reference in [
        ("human", "gtex_v11"),
        ("mouse", "bgee_v15_2_mouse"),
        ("dog", "bgee_v15_2_dog"),
    ]:
        assert reference in inputs.at[(key, "healthy_baseline_rna"), "source_id"]
        assert inputs.at[(key, "tumor_rna"), "enrichment_fold"] == 10
    for key, table in [
        ("human", "human-candidates"),
        ("mouse", "mouse-tumor-support"),
        ("dog", "dog-tumor-support"),
    ]:
        data = pd.read_csv(PREPRINT_DIR / f"tables/{table}.csv")
        row = inputs.loc[(key, "reproductive_and_developmental_rna")]
        repro_text = " ".join(str(v) for v in row.tolist())
        for source in sorted(data["reproductive_qualifying_source"].dropna().unique()):
            assert source in repro_text, f"{key} source {source} missing from Table S12"
        for route in sorted(data["reproductive_qualifying_route"].dropna().unique()):
            assert route in repro_text, f"{key} route {route} missing from Table S12"
    text = (PREPRINT_DIR / "index.md").read_text()
    assert "CTA = CA ∩ RA" in text
    assert "149 studies" not in text
    assert "330 met both tenfold thresholds" in text
    assert "181 met both tenfold thresholds" in text
    assert "13 qualified through single-cell UMI-CPM" in text
    assert "all 102 meeting both tenfold thresholds" in text


def test_clinical_benchmark_table_preserves_endpoints_and_full_hla_alleles():
    md = (PREPRINT_DIR / "index.md").read_text()
    tex = (PREPRINT_DIR / "oncoref-antigen-preprint.tex").read_text()
    tcr_section = md.split("**Table 5 |")[1].split("\n\n")[1]
    assert "HLA-A\\*02:01, A\\*02:02, A\\*02:03, A\\*02:06" in tcr_section
    assert "HLA-A\\*02:01, A\\*02:05, A\\*02:06" in tcr_section
    assert "HLA-A\\*02:01, A\\*02:06" in tcr_section
    assert "n=9 (7 measurable), 3 >30% regression§" in tcr_section
    assert "n=52, 36.5% ORR, pooled SPEARHEAD-1" in tcr_section
    for raw_text in (md, tex):
        text = raw_text.replace(r"\%", "%")
        assert "TBI-1301, 33%" not in text
        assert "43.2% ORR" in text
        assert "44 synovial sarcoma patients" in text
