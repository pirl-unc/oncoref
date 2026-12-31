"""Cross-check the published study and rank tables through the catalog API."""

from pathlib import Path

import pandas as pd

from oncoref import antigen_data, target_selection

DOCS = Path(__file__).resolve().parents[1] / "docs"
ASSETS = DOCS / "antigen-whitepaper"


def test_tables_agree_with_unfiltered_membership_and_preserve_unmeasured_peaks():
    catalog = target_selection.results().set_index("entity_id")
    ranks = pd.read_csv(ASSETS / "tumor-ranks.csv").set_index("entity_id")
    assert ranks.index.is_unique and set(ranks.index) == set(
        catalog.index[catalog.is_target_candidate]
    )
    for name, member in [
        ("ca", "is_cancer_antigen"),
        ("ra", "is_reproductive_antigen"),
        ("cta", "is_cta"),
    ]:
        expected = (
            catalog[catalog[member] & catalog.tumor_max_tpm.notna()]
            .reset_index()
            .sort_values(
                ["tumor_max_tpm", "protein_group_label", "entity_id"], ascending=[False, True, True]
            )
        )
        actual = ranks[f"rank_{name}"].dropna().sort_values()
        assert actual.index.tolist() == expected.entity_id.tolist()
        assert actual.tolist() == list(range(1, len(actual) + 1))
    studied = pd.read_csv(ASSETS / "studied-proteins.csv")
    mage = studied.set_index("protein_group_label").loc["MAGEA3"]
    assert mage.classification == "Unsafe" and pd.isna(mage.tumor_max_tpm)
    assert "colon" in mage.matched_normal_assay and "nTPM" in mage.matched_normal_assay
    sources = pd.read_csv(ASSETS / "sources.csv", keep_default_na=False)
    pd.testing.assert_frame_equal(sources[antigen_data.sources().columns], antigen_data.sources())


def test_whitepaper_separates_measured_peaks_by_category_and_explains_skipped_comparisons():
    paper = (DOCS / "antigen-technical-report.md").read_text()
    catalog = target_selection.results()
    for title, category in [
        ("CTA", "CTA"),
        ("CA only", "Cancer Antigen only"),
        ("RA only", "Reproductive Antigen only"),
        ("Other", "Other"),
    ]:
        section = paper.split(f"### {title}\n", 1)[1].split("\n### ", 1)[0]
        rows = [
            line.split(" | ")
            for line in section.splitlines()
            if line.startswith("| ") and line[2].isdigit()
        ]
        measured = catalog[catalog.category.eq(category)].dropna(subset=["tumor_max_tpm"])
        expected = measured.sort_values(
            ["tumor_max_tpm", "protein_group_label", "entity_id"], ascending=[False, True, True]
        ).head(10)
        assert [row[1].strip("*") for row in rows] == expected.protein_group_label.tolist()
    assert "| *MAGEA3* | 8 | Unsafe | NR | NR | NR |" in paper
    assert "human antigen" not in paper.lower()
    for figure in [
        "summary/decision-tree.png",
        "summary/normal-evidence-layers.png",
        "summary/funnel-all.png",
        "summary/funnel-published.png",
        "summary/cancer-enrichment.png",
        "summary/reproductive-enrichment.png",
        "summary/host-profiles-matrix.png",
        "summary/host-profiles-outcomes.png",
        "summary/literature-sources-retention.png",
        "normal-rna/tpm-coverage-somatic.png",
        "normal-rna/tpm-coverage-neural-repro.png",
    ]:
        path = f"audits/target-selection-20261110/rebuild/{figure}"
        assert f"]({path})" in paper and (DOCS / path).is_file()
    for wp_asset in [
        "antigen-whitepaper/classification-overview.png",
        "antigen-whitepaper/antigen-screening-steps.png",
        "antigen-whitepaper/species-screening-outcomes.png",
        "antigen-whitepaper/literature-cta-overlap.png",
        "antigen-whitepaper/three-paper-cta-overlap.png",
        "antigen-whitepaper/three-paper-gene-properties.png",
        "antigen-whitepaper/three-paper-overlap-calls.png",
        "antigen-whitepaper/three-paper-cta-membership.csv",
        "antigen-whitepaper/literature-cta-overlap.csv",
        "antigen-whitepaper/tumor-sample-support.png",
        "antigen-whitepaper/reproductive-fold-distribution.png",
        "antigen-whitepaper/joint-enrichment.png",
        "antigen-whitepaper/tumor-lineage-activation.png",
        "antigen-whitepaper/mouse-tumors-and-cell-lines.png",
        "antigen-whitepaper/chemosensory-receptor-calls.png",
        "antigen-whitepaper/dog-tumor-cohorts.png",
        "antigen-whitepaper/mouse-tumor-cohorts.png",
        "antigen-whitepaper/species-cta-organ-profiles.png",
        "antigen-whitepaper/clinical-response-vs-normal-expression.png",
        "antigen-whitepaper/clinical-assay-attribution.png",
        "antigen-whitepaper/clinical-tcr-gold-standard.csv",
        "antigen-whitepaper/reproductive-lineage-classifications.png",
        "antigen-whitepaper/adult-organ-exposure.png",
        "antigen-whitepaper/milk-genes-breast-tissue.png",
        "antigen-whitepaper/milk-genes-male-reproductive-tissues.png",
        "antigen-whitepaper/breast-gynecologic-tumor-peaks.png",
        "antigen-whitepaper/female-lineage-audit.csv",
        "antigen-whitepaper/sex-restricted-antigens.csv",
    ]:
        assert f"]({wp_asset})" in paper and (DOCS / wp_asset).is_file()
    lit_csv = DOCS / "audits/target-selection-20261110/rebuild/summary/literature-sources.csv"
    assert lit_csv.is_file()
    lit = pd.read_csv(lit_csv)
    assert {
        "CTA / cancer-germline",
        "Oncofetal / DUX4 / embryo",
        "Placental / reproductive",
    } <= set(lit["antigen_class"])
    excluded_section = paper.split("### Studied proteins in Other or Unsafe\n", 1)[1].split(
        "\n## ", 1
    )[0]
    excluded_rows = [
        line
        for line in excluded_section.splitlines()
        if line.startswith("| ")
        and not line.startswith("| ---")
        and not line.startswith("| Studied protein")
    ]
    assert len(excluded_rows) == 9
    assert all(not row.endswith("| — |") for row in excluded_rows)


def test_figure_three_and_caption_count_the_current_catalog():
    import json

    from PIL import Image

    catalog = target_selection.results()
    cta = int(catalog.is_cta.sum())
    union = int(catalog.is_target_candidate.sum())
    with Image.open(ASSETS / "classification-overview.png") as figure:
        assert json.loads(figure.info["Description"]) == {"cta": cta, "union": union}
    paper = (DOCS / "antigen-technical-report.md").read_text()
    caption = paper.split("*Figure 3.*", 1)[1].splitlines()[0]
    assert f"**{cta:,}** CTAs" in caption
    assert f"**{union:,}** distinct candidate groups" in caption


def test_graphical_abstract_and_ctag2_appendix_reconcile_with_release():
    paper = (DOCS / "antigen-technical-report.md").read_text()
    main, appendices = paper.split("\n## Appendices\n")
    assert "](antigen-whitepaper/graphical-abstract.png)" in main
    assert (ASSETS / "graphical-abstract.png").is_file()
    assert "### Which inputs change the call?" in appendices
    assert "#### Case study: why both" in appendices
    assert "### Which inputs change the call?" not in main
    released = target_selection.results("CTAG2").iloc[0]
    replay = pd.read_csv(ASSETS / "ctag2-decision-replay.csv")
    assert set(replay.entity_id) == {released.entity_id}
    assert set(replay.policy_id) == {target_selection.POLICY_ID}
    assert replay.set_index(
        ["ctag2_lete_cel_entry", "ctag2_xq28_attribution"]
    ).classification.to_dict() == {
        (True, True): released.classification,
        (False, True): "Other:Review",
        (True, False): "Other:Review",
        (False, False): "Other:Review",
    }
    assert len(replay) == 4 and replay.other_groups_changed.eq(0).all()
    assert (
        f"**{int(released.independent_patients_at_tenfold)} known independent patients**"
        in appendices
    )


def test_abstract_order_and_source_directory():
    import json
    import re

    paper = (DOCS / "antigen-technical-report.md").read_text()
    assert re.findall(r"^## (.+)$", paper, re.MULTILINE)[:2] == ["Abstract", "Graphical abstract"]
    directory = paper.split("### Human tumor RNA sources\n", 1)[1].split(
        "### Versioned source files"
    )[0]
    rows = [
        line.split(" | ")
        for line in directory.splitlines()
        if "](https://" in line and line.startswith("| ")
    ]
    assert all(len(row) == 3 for row in rows)
    codes = [code for row in rows for code in row[-1].removesuffix(" |").split(", ")]
    inventory = antigen_data.sources()
    upgraded = json.loads(
        (DOCS.parent / "oncoref/data/human-737-tumor-observations.json").read_text()
    )
    expected = set(
        inventory.loc[inventory.role.eq("tumor expression"), "dataset"].str.removeprefix(
            "per-sample:"
        )
    )
    assert sorted(codes) == sorted(expected | {r["cancer_code"] for r in upgraded["cohorts"]})
    files = paper.split("### Versioned source files\n", 1)[1].split("\n## ", 1)[0]
    assert all(f"[{r.dataset}]({r.url})" in files for r in inventory.itertuples())


def test_literature_venn_counts_each_group_once_and_preserves_released_ctas():
    import json

    groups = target_selection.results().set_index("entity_id")
    sources = pd.read_csv(
        DOCS / "audits/target-selection-20261110/rebuild/summary/literature-sources.csv"
    )
    cta_sources = set(sources.loc[sources.antigen_class.eq("CTA / cancer-germline"), "source_id"])
    nominated = groups.nomination_source_ids.map(
        lambda v: bool(cta_sources.intersection(json.loads(v)))
    )
    expected = groups.loc[groups.is_cancer_antigen | groups.is_reproductive_antigen | nominated]
    overlap = pd.read_csv(ASSETS / "literature-cta-overlap.csv").set_index("entity_id")
    assert overlap.index.is_unique and set(overlap.index) == set(expected.index)
    assert overlap.literature_cta_nomination.equals(
        nominated.loc[overlap.index].rename("literature_cta_nomination")
    )
    assert (overlap.is_cancer_antigen & overlap.is_reproductive_antigen).equals(
        expected.loc[overlap.index, "classification"].eq("CTA")
    )


def test_three_paper_venn_matches_source_nominations_before_oncoref_screening():
    import json

    catalog = target_selection.results().set_index("entity_id")
    dois = catalog.nomination_source_ids.map(json.loads)
    overlap = pd.read_csv(ASSETS / "three-paper-cta-membership.csv").set_index("entity_id")
    assert overlap.index.is_unique
    assert overlap[["Wang2016_CT", "daSilva2017_CT", "Bruggeman2018_GC"]].any(axis=1).all()
    for name, doi in (
        ("Wang2016_CT", "10.1038/ncomms10499"),
        ("daSilva2017_CT", "10.18632/oncotarget.21715"),
        ("Bruggeman2018_GC", "10.1038/s41388-018-0357-2"),
    ):
        assert set(overlap.index[overlap[name]]) == set(
            catalog.index[dois.map(lambda ids, doi=doi: doi in ids)]
        )
    assert overlap.protein_group_label.equals(catalog.loc[overlap.index, "protein_group_label"])
    assert overlap.category.equals(catalog.loc[overlap.index, "category"])
    regions = overlap.groupby(["Wang2016_CT", "daSilva2017_CT", "Bruggeman2018_GC"])
    assert len(regions) == 7
    assert regions.get_group((True, True, True)).category.value_counts().to_dict() == {
        "Unsafe": 33,
        "CTA": 10,
        "Other": 1,
        "Reproductive Antigen only": 1,
    }
    for column, reason in (
        ("bulk_rna_flag", "Normal bulk"),
        ("cell_rna_flag", "HPA tissue clusters"),
        ("ihc_flag", "HPA normal protein"),
    ):
        assert overlap[column].equals(
            catalog.loc[overlap.index, "Unsafe_reasons"]
            .fillna("")
            .str.contains(reason, regex=False)
        )


def test_species_whitepaper_and_exported_ledgers_reconcile_with_policies():
    from oncoref import canine, mouse, species_policies

    tech_report = (DOCS / "antigen-technical-report.md").read_text()
    wp_redirect = (DOCS / "antigen-whitepaper.md").read_text()
    sp_redirect = (DOCS / "species-antigen-whitepaper.md").read_text()
    assert "antigen-technical-report.md" in wp_redirect
    assert "antigen-technical-report.md" in sp_redirect
    assert "## Comparative multi-species framework: human, dog, and mouse" in tech_report
    for heading in (
        "## Appendix G.",
        "## Appendix H.",
        "## Appendix I.",
        "## Appendix J.",
    ):
        assert heading in tech_report
    near_csv = pd.read_csv(ASSETS / "near-cta-literature-audit.csv")
    assert len(near_csv) >= 12
    assert {"IGF2BP1", "CLDN6", "ROPN1", "MAGEA3", "XAGE2", "LY6K", "HORMAD1", "WT1"} <= set(
        near_csv["symbol"]
    )
    ds = pd.read_csv(ASSETS / "species-datasets.csv")
    assert set(ds.taxon_id) == {9606, 9615, 10090}
    assert set(ds.role) == set(species_policies.ROLE_IDS)
    noms = pd.read_csv(ASSETS / "species-nominations.csv")
    assert len(noms[noms.taxon_id.eq(9615)]) == len(canine.cta_candidates()) == 14
    assert len(noms[noms.taxon_id.eq(10090)]) == len(mouse.cta_candidates()) == 1
    assert len(canine.target_selection()) > 20000
    assert len(mouse.target_selection()) > 20000
    orth = pd.read_csv(ASSETS / "cross-species-orthologs.csv")
    assert len(orth) > 100
    assert {
        "human_symbol",
        "human_classification",
        "dog_classification",
        "mouse_classification",
    } <= set(orth.columns)


def test_standalone_figures_and_linked_gene_records():
    import json
    import re

    paper = (DOCS / "antigen-technical-report.md").read_text()
    main, appendix = paper.split("## Appendices", 1)
    figures = re.findall(r"^\*Figure (\d+)\.\*", main, re.M)
    assert list(map(int, figures)) == list(range(0, 32))
    assert re.findall(r"^\*Appendix figure E(\d+)\.\*", appendix, re.M) == ["1", "2", "3"]
    assert "decision-features.png" not in paper
    assert "](#prostate-adenocarcinoma-prad)" in paper
    page = (DOCS / "antigen-explorer.html").read_text()
    payload = re.search(r'<script[^>]*id="explorerData"[^>]*>(.*?)</script>', page, re.S)
    records = json.loads(payload[1])["human"]["rows"]
    symbols = [row["gene"].split(" (")[0] for row in records]
    assert all(row["cohort"] != "nan" and row["cl_models"] != "nan" for row in records)
    linked = set(re.findall(r"antigen-explorer\.html\?gene=([\w-]+)", paper))
    assert {"TTN", "INS", "ERBB2", "SEMG2", "CTAG2", "TRIM49"} <= linked
    assert all(symbols.count(symbol) == 1 for symbol in linked)
