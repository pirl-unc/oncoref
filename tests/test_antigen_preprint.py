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
    md_text = (PREPRINT_DIR / "index.md").read_text(encoding="utf-8")
    tex_text = (PREPRINT_DIR / "oncoref-antigen-preprint.tex").read_text(encoding="utf-8")
    ts = target_selection.results()
    cta_f = sorted(
        ts.loc[ts["sex_restriction_code"].eq("CTA-F"), "protein_group_label"].astype(str).tolist()
    )
    assert len(cta_f) == 12
    expected_cta_f_md = ", ".join(f"`{s}`" for s in cta_f)
    assert expected_cta_f_md in md_text

    # Preprint stays concise and breezy (heavy appendices live in the Technical Report)
    assert len(md_text.split()) < 8_000
    assert "## Appendix A." not in md_text
    assert "Most Important Released CTAs" not in md_text
    assert "antigen-technical-report.md" in md_text

    # Flagship CTA spotlight table & 12-gene near-CTA safety audit table
    assert "### 3.2 Twenty Most Important Human CTAs" in md_text
    assert "### 3.3 Why Popular Literature Near-CTAs Fail Safety" in md_text
    for sym in ("PRAME", "NY-ESO-1", "MAGEA4", "CTAG2", "XAGE1A/B", "TBXT", "DUX4", "BTN1A1"):
        assert f"| {sym} |" in md_text
    for near in ("IGF2BP1", "CLDN6", "ROPN1", "DDX43", "XAGE2", "LY6K", "HORMAD1", "WT1"):
        assert f"| {near} |" in md_text

    # Core scientific narratives: clinical TCR-T ORR/toxicities, TMB vs ICI control, CTA vs TMB/ICI, Dog & Mouse
    assert "## 4. Clinical Safety Ground Truths and TCR-T Objective Response Rates" in md_text
    assert "## 5. Population-Scale Coverage, TMB, and Immune Checkpoint Blockade" in md_text
    assert "### 5.1 TMB vs. ICI Response (Positive Control)" in md_text
    assert "## 7. Extending OncoRef to Dogs and Mice (and Mammalian Orthologs)" in md_text
    assert "599" in md_text and "32" in md_text
    assert "Massivelyonenumber" not in md_text

    # Synchronized LaTeX tables and graphical abstract
    assert "## Graphical Abstract" in md_text
    assert r"\label{tab:spotlight}" in tex_text
    assert r"\label{tab:nearcta}" in tex_text
    assert r"\label{tab:tcr}" in tex_text
    assert r"\label{tab:surface}" in tex_text
    assert r"\label{tab:species}" in tex_text
    assert r"\includegraphics[width=0.98\textwidth]{figures/graphical-abstract.pdf}" in tex_text
