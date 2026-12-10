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
