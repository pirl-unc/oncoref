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
    assert (
        f"female-restricted, passes the adult male host-organ screen: {expected_cta_f_md})"
        in md_text
    )
    for sym in cta_f:
        assert f"\\texttt{{{sym}}}" in tex_text

    # Mouse in vivo tumor sample count matches mouse.tumor_cohorts() (599 across 32 cohorts)
    assert "(`599` tumors across syngeneic grafts" in md_text
    assert "`201` tumors" not in md_text

    # Section 5 & Section 6 verified metrics and typo regression checks
    assert "### 6.1 Why `84.0%` of Human Cancer Antigens" in md_text
    assert "`683` and `691` safe `≥2-mm` 9-mers" in md_text
    assert "562.9×" in md_text and "13,473.4×" in md_text
    assert "EVDPIGHLY → TTN ESDPIVAQY" in md_text
    assert "Massivelyonenumber" not in md_text

    # Graphical Abstract, Table 1 = 3-species overview, p90 default, and Appendices A/B/C
    assert "## Graphical Abstract" in md_text
    assert "## Appendix A. Symmetric Enrichment Threshold Sensitivity" in md_text
    assert '## Appendix B. Safety Evidence for "Almost-CTAs"' in md_text
    assert "## Appendix C. Strict Within-Sample `≥p95`" in md_text
    assert tex_text.index(r"\label{tab:species}") < tex_text.index(r"\label{tab:sens}")
    assert r"\includegraphics[width=0.78\textwidth]{figures/graphical-abstract.pdf}" in tex_text
