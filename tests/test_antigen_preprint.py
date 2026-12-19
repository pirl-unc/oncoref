"""Tests for the OncoRef antigen preprint and surface/ectodomain modality audit."""

from __future__ import annotations

import hashlib
import json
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
        "fig-main-5-tmb-and-ici-orthogonality",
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
        "fig18-ici-causal-factor-contributions",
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
    assert len(md_text.split()) < 10_000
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
    for near in ("IGF2BP1", "CLDN6", "ROPN1", "DDX43", "XAGE2", "LY6K", "HORMAD1", "WT1"):
        assert f"| {near} |" in md_text

    # Synchronized LaTeX tables and 7 composite bioRxiv main figures
    assert r"\label{tab:spotlight}" in tex_text
    assert r"\label{tab:nearcta}" in tex_text
    assert r"\label{tab:tcr}" in tex_text
    assert r"\label{tab:surface}" in tex_text
    assert r"\label{tab:species}" in tex_text
    for stem in (
        "fig-main-1-framework-and-partition",
        "fig-main-2-literature-and-sex-asymmetry",
        "fig-main-3-clinical-tcr-benchmark",
        "fig-main-4-population-reach",
        "fig-main-5-tmb-and-ici-orthogonality",
        "fig-main-6-modality-routing",
        "fig-main-7-mammalian-orthology",
    ):
        assert f"figures/{stem}.pdf" in tex_text
        assert f"figures/{stem}.png" in md_text


def test_figure5_uses_response_denominators_and_includes_extreme_tmb_values():
    from compose_preprint_biorxiv import ici_cohorts, tmb_association, tmb_limits

    from oncoref import ici_response

    primary, sensitivity = ici_cohorts(PREPRINT_DIR / "data")
    for row in sensitivity.itertuples():
        record = ici_response.best_available_ici_response_record(row.cancer_code)
        assert row.n_patients == record["response_denominator"]
        assert row.ici_orr == record["orr_pct"]
    assert (len(primary), len(sensitivity)) == (45, 61)
    assert set(primary.cancer_code) == set(sensitivity.query("n_patients >= 20").cancer_code)
    coverage = pd.read_csv(PREPRINT_DIR / "data/preprint-fig5b-cta-tmb.csv")
    md = (PREPRINT_DIR / "index.md").read_text()
    tex = (PREPRINT_DIR / "oncoref-antigen-preprint.tex").read_text()
    for rows, outcome, expected in (
        (primary, "ici_orr", 0.642),
        (sensitivity, "ici_orr", 0.689),
        (coverage, "cta_coverage_p90", 0.129),
    ):
        estimate = tmb_association(rows, outcome)
        assert round(estimate.rho, 3) == expected
        assert estimate.low < estimate.rho < estimate.high
        assert str(estimate) in md
        assert f"{expected:.3f}" in tex
        left, right = tmb_limits(rows)
        assert rows.tmb.between(left, right, inclusive="neither").all()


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


def test_figure5_includes_twenty_and_rejects_missing_denominators(tmp_path):
    import pytest
    from compose_preprint_biorxiv import ici_cohorts

    file = "preprint-fig5a-tmb-ici.csv"
    small = pd.read_csv(PREPRINT_DIR / "data" / file).iloc[:2].copy()
    small["n_patients"] = [19, 20]
    small.to_csv(tmp_path / file, index=False)
    primary, all_rows = ici_cohorts(tmp_path)
    assert primary.cancer_code.tolist() == [small.cancer_code.iloc[1]]
    assert len(all_rows) == 2

    small.loc[0, "n_patients"] = None
    small.to_csv(tmp_path / file, index=False)
    with pytest.raises(ValueError, match="patient denominator"):
        ici_cohorts(tmp_path)
