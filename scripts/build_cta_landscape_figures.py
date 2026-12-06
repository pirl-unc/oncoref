#!/usr/bin/env python3
# Licensed under the Apache License, Version 2.0.
"""Build the complete pirlygenes-parity CTA landscape, TMB, and ICI figure suite + outline.

Generates an organized figure suite under ``--output-dir`` (default:
``tmp/cta-landscape/run_latest``), with every figure saved as both high-resolution PNG
and vector PDF, plus:
- ``figure-manifest.json`` (structured metadata & quantitative summary metrics)
- ``figure-outline.md`` (complete topic-organized figure catalog & preprint selection map)
- ``cta-landscape-figures.pdf`` (optional merged PDF book when ``pypdf`` is installed)

Usage::

    python scripts/build_cta_landscape_figures.py --output-dir tmp/cta-landscape/run_latest
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.cta_landscape import (  # noqa: E402
    apd1_response_plots,
    cta_addressable_burden,
    cta_expression_heatmaps,
    cta_patient_counts,
    ici_landscape,
)
from scripts.cta_landscape._shared import DEFAULT_CACHE, DEFAULT_OUT  # noqa: E402

import oncoref  # noqa: E402
from oncoref import source_matrices, target_selection  # noqa: E402

# Curated topic outline mirroring pirlygenes/analyses/curate_figures.py
OUTLINE_SECTIONS: list[tuple[str, str, list[tuple[str, str, bool]]]] = [
    (
        "Topic 1 — Population Prevalence & Addressable Burden (US & Worldwide)",
        "Burden-weighted fraction of annual cancer incidence and mortality addressable by individual CTAs and by the whole CTA panel ('All CTAs' gold bar), deduplicated on physical samples per burden category.",
        [
            (
                "cta_addressable/cta_addressable_us_incidence_p95.png",
                "US annual cancer incidence addressable by CTA (>=p95 within-sample percentile)",
                True,
            ),
            (
                "cta_addressable/cta_addressable_us_mortality_p95.png",
                "US annual cancer mortality addressable by CTA (>=p95 within-sample percentile)",
                True,
            ),
            (
                "cta_addressable/cta_addressable_us_incidence_p90.png",
                "US annual cancer incidence addressable by CTA (>=p90)",
                False,
            ),
            (
                "cta_addressable/cta_addressable_us_mortality_p90.png",
                "US annual cancer mortality addressable by CTA (>=p90)",
                False,
            ),
            (
                "cta_addressable/cta_addressable_us_incidence_t50.png",
                "US annual cancer incidence addressable by CTA (>50 clean TPM)",
                False,
            ),
            (
                "cta_addressable/cta_addressable_us_mortality_t50.png",
                "US annual cancer mortality addressable by CTA (>50 clean TPM)",
                False,
            ),
            (
                "cta_addressable/cta_addressable_us_incidence_p95_noMAGE.png",
                "US incidence addressable excluding MAGE-A/B/C (>=p95)",
                False,
            ),
            (
                "cta_addressable/cta_addressable_us_mortality_p95_noMAGE.png",
                "US mortality addressable excluding MAGE-A/B/C (>=p95)",
                False,
            ),
            (
                "cta_addressable/cta_addressable_world_incidence_p95.png",
                "Worldwide annual incidence addressable by CTA (>=p95)",
                False,
            ),
            (
                "cta_addressable/cta_addressable_world_mortality_p95.png",
                "Worldwide annual mortality addressable by CTA (>=p95)",
                False,
            ),
            (
                "cta_addressable/cta_burden_categories.png",
                "Cancer burden categories (US incidence & mortality) and constituent cohorts",
                False,
            ),
        ],
    ),
    (
        "Topic 2 — Per-Cancer CTA Coverage, Greedy Panels & Expression Heatmaps",
        "Co-occurrence-aware greedy CTA composition showing each antigen's marginal new-patient share, plus clinically anchored TPM heatmaps and compact covering sets.",
        [
            (
                "cta_stacked_coverage/p95_top20.png",
                "Greedy CTA new-patient coverage: top 20 cancer types (>=p95)",
                True,
            ),
            (
                "cta_stacked_coverage/p95.png",
                "Greedy CTA new-patient coverage: all measured cancer types (>=p95)",
                False,
            ),
            (
                "cta_stacked_coverage/p95_bottom20.png",
                "Greedy CTA new-patient coverage: bottom 20 cancer types (>=p95, expanded axis)",
                False,
            ),
            (
                "cta_stacked_coverage/p90_top20.png",
                "Greedy CTA new-patient coverage: top 20 cancer types (>=p90)",
                False,
            ),
            (
                "cta_stacked_coverage/p90.png",
                "Greedy CTA new-patient coverage: all measured cancer types (>=p90)",
                False,
            ),
            (
                "cta_stacked_coverage/t50.png",
                "Greedy CTA new-patient coverage: all measured cancer types (>50 TPM)",
                False,
            ),
            (
                "cta_expression_heatmaps/cta_breadth_median_coarse.png",
                "CTA median expression across top 30 broadest cohorts (clinically anchored coarse scale)",
                False,
            ),
            (
                "cta_expression_heatmaps/cta_breadth_q3.png",
                "CTA upper-quartile (Q3) expression across top 30 broadest cohorts (log scale)",
                False,
            ),
            (
                "cta_expression_heatmaps/cta_size_median.png",
                "CTA median expression in top 30 largest cohorts (log scale)",
                False,
            ),
            (
                "cta_covering_set/cta_covering_set_median.png",
                "Compact CTA panel covering set (>30 TPM at median, US incidence weighted)",
                False,
            ),
            (
                "cta_covering_set/cta_covering_set_q3.png",
                "Compact CTA panel covering set (>30 TPM at Q3, US incidence weighted)",
                False,
            ),
            (
                "cta_patient_count_heatmap/t50.png",
                "Patient count heatmap: top 40 CTAs x cohorts (>50 TPM)",
                False,
            ),
            (
                "cta_patient_pct_heatmap/t50.png",
                "Patient prevalence (%) heatmap: top 40 CTAs x cohorts (>50 TPM)",
                False,
            ),
            (
                "cta_coverage_curves/t50.png",
                "Multi-cohort greedy CTA cumulative coverage curves (>50 TPM)",
                False,
            ),
        ],
    ),
    (
        "Topic 3 — TMB & Immune-Checkpoint (aPD-1 / ICI) Response Recapitulation",
        "Recapitulates the established pan-cancer correlation between curated median TMB and clinical checkpoint response across lineages, encoding trial denominator n via opacity and fallback regimen classes via marker geometry.",
        [
            (
                "apd1_response/apd1_vs_tmb_ici/xlog_ylin_minn20.png",
                "Curated TMB vs broad ICI ORR (log x, linear y, min-n>=20 filter)",
                True,
            ),
            (
                "apd1_response/apd1_vs_tmb_ici/xlog_ylog_minn20.png",
                "Curated TMB vs broad ICI ORR (log x, symlog y preserving 0% cohorts)",
                False,
            ),
            (
                "apd1_response/apd1_vs_tmb_ici/xlog_ylin_alln.png",
                "Curated TMB vs broad ICI ORR (unfiltered all-n companion)",
                False,
            ),
            (
                "apd1_response/apd1_vs_tmb_strict_pd1/xlog_ylin.png",
                "Curated TMB vs strict anti-PD-1 monotherapy ORR (log x, linear y)",
                False,
            ),
            (
                "apd1_response/apd1_vs_tmb_strict_pd1/xlog_ylog.png",
                "Curated TMB vs strict anti-PD-1 monotherapy ORR (log x, symlog y)",
                False,
            ),
            (
                "apd1_response/apd1_orr_bars_ici/all.png",
                "Ranked broad ICI objective response rates across curated cancer types",
                False,
            ),
            (
                "apd1_response/apd1_orr_bars_strict_pd1/all.png",
                "Ranked strict anti-PD-1 monotherapy response rates across curated cancer types",
                False,
            ),
            (
                "ici_vs_tmb/xlog_ylin.png",
                "Context scatter: ICI response vs TMB (lineage colors, opacity by n)",
                False,
            ),
        ],
    ),
    (
        "Topic 4 — CTA Coverage & Peptide Burden vs TMB, ICI, aPD-1, US Incidence & Mortality",
        "Identifies the orthogonal 'antigen-rich / mutation-poor' therapeutic quadrant (sarcomas, germ-cell tumors, endometrial CNL/CNH, low-TMB carcinomas) where CTA coverage is high despite low TMB and weak checkpoint response.",
        [
            (
                "cta_coverage_vs_tmb/p95.png",
                "CTA patient coverage (>=p95) vs curated TMB with antigen-rich / mutation-poor quadrant",
                True,
            ),
            ("cta_coverage_vs_tmb/p90.png", "CTA patient coverage (>=p90) vs curated TMB", False),
            ("cta_coverage_vs_ici/p95.png", "CTA patient coverage (>=p95) vs broad ICI ORR", True),
            (
                "cta_coverage_vs_apd1/p95.png",
                "CTA patient coverage (>=p95) vs strict anti-PD-1 monotherapy ORR",
                False,
            ),
            (
                "cta_coverage_vs_incidence_usa/p95.png",
                "CTA patient coverage (>=p95) vs US annual incidence share",
                False,
            ),
            (
                "cta_coverage_vs_mortality_usa/p95.png",
                "CTA patient coverage (>=p95) vs US annual mortality share",
                False,
            ),
            (
                "cta_9mer_load_vs_tmb/p95.png",
                "Mean background-subtracted CTA 9-mer payload per patient (>=p95) vs TMB",
                False,
            ),
            (
                "cta_9mer_load_vs_ici/p95.png",
                "Mean background-subtracted CTA 9-mer payload per patient (>=p95) vs broad ICI ORR",
                False,
            ),
            (
                "cta_mean_count_vs_tmb/p95.png",
                "Mean expressed CTA RNA features per patient (>=p95) vs TMB",
                False,
            ),
            (
                "cta_mean_count_vs_ici/p95.png",
                "Mean expressed CTA RNA features per patient (>=p95) vs broad ICI ORR",
                False,
            ),
            (
                "cta_total_tpm_vs_tmb/p95.png",
                "Mean total CTA TPM per patient (>=p95) vs TMB",
                False,
            ),
        ],
    ),
    (
        "Topic 5 — Causal Drivers, Immune Exclusion & ICI Landscape Synthesis",
        "Places TMB, CTA metrics, viral etiology, and TGF-beta/Wnt immune exclusion side-by-side against strict anti-PD-1 and broad ICI response, and maps each cancer type's antigen-vs-suppression immune handle.",
        [
            (
                "apd1_ici_contributions/apd1_ici_factor_contributions.png",
                "Spearman rho of antigen drivers (TMB, 6 CTA metrics, viral) & suppressors vs strict aPD-1 & broad ICI ORR",
                True,
            ),
            (
                "ici_landscape/ici_causal_heatmap.png",
                "Z-scored ICI causal factor matrix sorted by ORR with per-column Spearman rho",
                False,
            ),
            (
                "ici_landscape/ici_cta_metrics_heatmap.png",
                "CTA coverage across all 4 thresholds (>25, >50 TPM | >=p90, >=p95) sorted by >=p95",
                False,
            ),
            (
                "ici_landscape/ici_antigen_load.png",
                "Composite tumor antigen load index (CTA + TMB + viral)",
                False,
            ),
            (
                "ici_landscape/ici_favorability.png",
                "Net ICI-favorability composite (antigen load minus secreted exclusion)",
                False,
            ),
            (
                "antigen_or_suppression/antigen_or_suppression_score.png",
                "2D immune-handle map: antigen (>=1 source) vs TGF-beta/Wnt suppression colored by ORR",
                False,
            ),
            (
                "apd1_causal_model/apd1_causal_factors/standardized_drivers.png",
                "Standardized OLS causal drivers of aPD-1 ORR (IFN/infiltrate markers excluded)",
                False,
            ),
            (
                "apd1_causal_model/apd1_causal_factors/predicted_vs_actual.png",
                "Predicted vs actual aPD-1 ORR (highlighting low-TMB RCC indel/ERV residuals)",
                False,
            ),
            (
                "apd1_causal_model/apd1_causal_factors/antigen_x_exclusion_map.png",
                "2-axis antigen availability vs immune exclusion map colored by aPD-1 ORR",
                False,
            ),
        ],
    ),
]


def _write_outline(run_dir: Path, manifest: dict[str, object]) -> None:
    all_pngs = sorted(p.relative_to(run_dir).as_posix() for p in run_dir.rglob("*.png"))
    lines = [
        "# OncoRef CTA Landscape, Population Prevalence, TMB & ICI Figure Outline",
        "",
        f"- **OncoRef version:** `{oncoref.__version__}`",
        f"- **Source matrix release:** `source-v{source_matrices.SOURCE_MATRIX_VERSION}`",
        f"- **Target selection policy:** `{target_selection.metadata().get('policy_id', '')}`",
        f"- **Total figures generated:** `{len(all_pngs)}` (each with matching high-DPI `.png` and vector `.pdf`)",
        "",
        "Figures marked **[Preprint Pick]** are selected for direct integration into the OncoRef antigen preprint (`docs/preprint/`).",
        "",
    ]
    for sec_title, sec_desc, entries in OUTLINE_SECTIONS:
        lines.extend(
            [
                f"## {sec_title}",
                "",
                sec_desc,
                "",
                "| Figure | Description | Preprint Pick |",
                "| --- | --- | :---: |",
            ]
        )
        for rel, desc, pick in entries:
            exists = (run_dir / rel).is_file()
            status = "**YES**" if pick else "—"
            name = f"`{rel}`" if exists else f"`{rel}` *(missing)*"
            lines.append(f"| {name} | {desc} | {status} |")
        lines.append("")
    (run_dir / "figure-outline.md").write_text("\n".join(lines), encoding="utf-8")


def _compile_pdf_book(run_dir: Path) -> Path | None:
    try:
        from pypdf import PdfWriter
    except ImportError:
        return None
    writer = PdfWriter()
    added = 0
    for _sec_title, _sec_desc, entries in OUTLINE_SECTIONS:
        for rel, _desc, _pick in entries:
            pdf_path = (run_dir / rel).with_suffix(".pdf")
            if pdf_path.is_file():
                writer.append(str(pdf_path))
                added += 1
    if not added:
        return None
    book_path = run_dir / "cta-landscape-figures.pdf"
    with book_path.open("wb") as fh:
        writer.write(fh)
    return book_path


def run(
    output_dir: Path,
    *,
    cache_dir: Path = DEFAULT_CACHE,
    full_sweep: bool = False,
    compile_book: bool = True,
) -> dict[str, object]:
    output_dir.mkdir(parents=True, exist_ok=True)
    cache_dir.mkdir(parents=True, exist_ok=True)
    print(f"=== Building pirlygenes-parity CTA landscape figures -> {output_dir} ===", flush=True)

    counts_meta = cta_patient_counts.run(output_dir, cache_dir=cache_dir, full_sweep=full_sweep)
    addr_meta = cta_addressable_burden.run(output_dir)
    apd1_meta = apd1_response_plots.run(output_dir / "apd1_response")
    ici_meta = ici_landscape.run(output_dir, cache_dir=cache_dir)
    hm_meta = cta_expression_heatmaps.run(output_dir, cache_dir=cache_dir)

    all_pngs = sorted(p.relative_to(output_dir).as_posix() for p in output_dir.rglob("*.png"))
    manifest: dict[str, object] = {
        "oncoref_version": oncoref.__version__,
        "source_matrix_version": source_matrices.SOURCE_MATRIX_VERSION,
        "policy_id": target_selection.metadata().get("policy_id", ""),
        "n_figures": len(all_pngs),
        "counts": counts_meta,
        "addressable": addr_meta,
        "apd1_response": apd1_meta,
        "ici_landscape": ici_meta,
        "heatmaps": hm_meta,
        "figures": all_pngs,
    }
    (output_dir / "figure-manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    _write_outline(output_dir, manifest)
    if compile_book:
        book = _compile_pdf_book(output_dir)
        if book is not None:
            print(f"  compiled PDF book -> {book}", flush=True)
    print(f"=== Done: {len(all_pngs)} figures written to {output_dir} ===", flush=True)
    return manifest


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--output-dir", type=Path, default=DEFAULT_OUT / "run_latest")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE)
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--no-book", action="store_true")
    args = ap.parse_args()
    run(
        args.output_dir,
        cache_dir=args.cache_dir,
        full_sweep=args.full,
        compile_book=not args.no_book,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
