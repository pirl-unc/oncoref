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
from scripts.cta_landscape._shared import (  # noqa: E402
    DEFAULT_CACHE,
    DEFAULT_OUT,
    DEFAULT_SAMPLE_QC,
    EXCLUDED_EXPRESSION_COHORTS,
    HISTORICAL_PREPRINT_EXCLUDED_COHORTS,
    HISTORICAL_PREPRINT_SAMPLE_QC,
)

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


def _render_stamp_pdf_page(
    width_pt: float,
    height_pt: float,
    *,
    header_left: str = "",
    header_right: str = "",
    footer_left: str = "",
    footer_right: str = "",
    body_fn=None,
):
    """Render a lightweight single-page vector PDF into memory using matplotlib."""
    import io

    import matplotlib.pyplot as plt
    from pypdf import PdfReader

    fig = plt.figure(figsize=(width_pt / 72.0, height_pt / 72.0))
    fig.patch.set_facecolor("white")
    if header_left:
        fig.text(
            0.04,
            0.968,
            header_left,
            ha="left",
            va="top",
            fontsize=8.5,
            color="#334155",
            fontweight="bold",
        )
    if header_right:
        fig.text(0.96, 0.968, header_right, ha="right", va="top", fontsize=8.0, color="#64748b")
    if footer_left:
        fig.text(
            0.04,
            0.022,
            footer_left,
            ha="left",
            va="bottom",
            fontsize=7.5,
            color="#64748b",
            family="monospace",
        )
    if footer_right:
        fig.text(0.96, 0.022, footer_right, ha="right", va="bottom", fontsize=8.0, color="#475569")
    if body_fn is not None:
        body_fn(fig)
    buf = io.BytesIO()
    fig.savefig(buf, format="pdf", facecolor="none" if body_fn is None else "white")
    plt.close(fig)
    buf.seek(0)
    return PdfReader(buf).pages[0]


def _book_sections(
    run_dir: Path, *, include_all: bool
) -> list[tuple[str, str, list[tuple[str, str]]]]:
    """Build ordered (section_title, section_desc, [(rel_png, caption), ...]) for PDF books."""
    sections: list[tuple[str, str, list[tuple[str, str]]]] = []
    seen: set[str] = set()
    for sec_title, sec_desc, entries in OUTLINE_SECTIONS:
        items: list[tuple[str, str]] = []
        for rel, desc, _pick in entries:
            if (run_dir / rel).with_suffix(".pdf").is_file():
                items.append((rel, desc))
                seen.add(rel)
        if items:
            sections.append((sec_title, sec_desc, items))
    if include_all:
        extras_by_dir: dict[str, list[tuple[str, str]]] = {}
        for pdf_path in sorted(run_dir.rglob("*.pdf")):
            if pdf_path.parent == run_dir:
                continue
            rel_png = pdf_path.relative_to(run_dir).with_suffix(".png").as_posix()
            if rel_png in seen:
                continue
            group = pdf_path.relative_to(run_dir).parts[0]
            extras_by_dir.setdefault(group, []).append(
                (rel_png, f"Extended scale / threshold variant ({group})")
            )
        for group, items in sorted(extras_by_dir.items()):
            sections.append(
                (
                    f"Appendix · {group.replace('_', ' ')}",
                    f"Additional threshold, log/linear, and cohort-subset variants under {group}/.",
                    items,
                )
            )
    return sections


def _compile_pdf_book(
    run_dir: Path,
    manifest: dict[str, object] | None = None,
    *,
    include_all: bool = False,
    filename: str = "cta-landscape-figures.pdf",
) -> Path | None:
    try:
        from pypdf import PageObject, PdfReader, PdfWriter, Transformation
    except ImportError:
        return None

    sections = _book_sections(run_dir, include_all=include_all)
    if not sections:
        return None

    # Uniform US Letter Landscape (11 x 8.5 in = 792 x 612 pt) for cover/dividers/wide figures,
    # and US Letter Portrait (8.5 x 11 in = 612 x 792 pt) for tall portrait figures (h > w).
    land_w, land_h = 792.0, 612.0
    port_w, port_h = 612.0, 792.0

    # Pre-compute page map for TOC (page 1 = cover/TOC, then each section divider + figures).
    toc_rows: list[tuple[str, int, int]] = []
    page_cursor = 2
    for sec_title, _sec_desc, items in sections:
        toc_rows.append((sec_title, len(items), page_cursor))
        page_cursor += 1 + len(items)
    total_pages = page_cursor - 1
    total_figs = sum(len(items) for _, _, items in sections)

    version_str = str((manifest or {}).get("oncoref_version", oncoref.__version__))
    src_str = str(
        (manifest or {}).get("source_matrix_version", source_matrices.SOURCE_MATRIX_VERSION)
    )
    policy_str = str((manifest or {}).get("policy_id", ""))
    edition = "Complete Extended Figure Supplement" if include_all else "Headline Figure Supplement"

    def _draw_cover(fig) -> None:
        fig.text(
            0.06,
            0.89,
            f"ONCOREF v{version_str} · {edition.upper()}",
            fontsize=10,
            color="#0f766e",
            fontweight="bold",
        )
        fig.text(
            0.06,
            0.835,
            "Pan-Cancer CTA Landscape, TMB & ICI Figure Book",
            fontsize=21,
            color="#0f172a",
            fontweight="bold",
        )
        fig.text(
            0.06,
            0.785,
            f"{total_figs} single-panel vector figures · source matrices {src_str} · policy {policy_str}",
            fontsize=10.5,
            color="#475569",
        )
        fig.text(0.06, 0.72, "Contents", fontsize=12.5, color="#0f172a", fontweight="bold")
        y = 0.675
        max_rows = 24
        step = min(0.038, 0.58 / max(1, min(len(toc_rows), max_rows)))
        for idx, (sec_title, n_fig, start_pg) in enumerate(toc_rows):
            if idx >= max_rows:
                fig.text(
                    0.06,
                    y,
                    f"… plus {len(toc_rows) - max_rows} additional appendix variant groups",
                    fontsize=9,
                    color="#64748b",
                    style="italic",
                )
                break
            fig.text(0.06, y, sec_title, fontsize=9.2, color="#1e293b", fontweight="bold")
            fig.text(
                0.84,
                y,
                f"{n_fig:2d} figs",
                fontsize=8.8,
                color="#475569",
                ha="right",
            )
            fig.text(
                0.94,
                y,
                f"p. {start_pg}",
                fontsize=9.0,
                color="#0f766e",
                ha="right",
                fontweight="bold",
            )
            y -= step

    writer = PdfWriter()
    writer.add_page(
        _render_stamp_pdf_page(
            land_w,
            land_h,
            footer_left=f"oncoref v{version_str} · scripts/build_cta_landscape_figures.py",
            footer_right=f"Page 1 / {total_pages}",
            body_fn=_draw_cover,
        )
    )

    current_page = 1
    for sec_title, sec_desc, items in sections:
        current_page += 1

        def _draw_divider(fig, _t=sec_title, _d=sec_desc, _items=items) -> None:
            fig.text(0.07, 0.78, "SECTION", fontsize=10, color="#0f766e", fontweight="bold")
            fig.text(0.07, 0.71, _t, fontsize=20, color="#0f172a", fontweight="bold")
            fig.text(0.07, 0.63, _d, fontsize=11, color="#334155", wrap=True)
            fig.text(
                0.07,
                0.55,
                f"{len(_items)} single-panel figure(s) in this section:",
                fontsize=10,
                color="#475569",
                fontweight="bold",
            )
            yy = 0.50
            for rel_png, desc in _items[:14]:
                short_desc = desc if len(desc) <= 95 else desc[:92] + "..."
                fig.text(
                    0.08,
                    yy,
                    f"•  {rel_png}  —  {short_desc}",
                    fontsize=8.3,
                    color="#1e293b",
                )
                yy -= 0.030
            if len(_items) > 14:
                fig.text(
                    0.08,
                    yy,
                    f"… and {len(_items) - 14} additional figures in this section.",
                    fontsize=8.3,
                    color="#64748b",
                    style="italic",
                )

        writer.add_page(
            _render_stamp_pdf_page(
                land_w,
                land_h,
                header_left=f"OncoRef v{version_str} · {edition}",
                footer_right=f"Page {current_page} / {total_pages}",
                body_fn=_draw_divider,
            )
        )

        for rel_png, _desc in items:
            pdf_path = (run_dir / rel_png).with_suffix(".pdf")
            src_page = PdfReader(str(pdf_path)).pages[0]
            sw = float(src_page.mediabox.width)
            sh = float(src_page.mediabox.height)
            is_portrait = sh > sw * 1.05
            pw, ph = (port_w, port_h) if is_portrait else (land_w, land_h)
            margin_x = 30.0
            margin_top = 40.0
            margin_bot = 34.0
            avail_w = pw - 2.0 * margin_x
            avail_h = ph - margin_top - margin_bot
            scale = min(avail_w / max(sw, 1.0), avail_h / max(sh, 1.0))
            tx = (pw - sw * scale) / 2.0
            ty = margin_bot + (avail_h - sh * scale) / 2.0

            canvas = PageObject.create_blank_page(width=pw, height=ph)
            canvas.merge_transformed_page(
                src_page,
                Transformation().scale(scale, scale).translate(tx, ty),
            )
            current_page += 1
            stamp = _render_stamp_pdf_page(
                pw,
                ph,
                header_left=sec_title,
                header_right=f"OncoRef v{version_str}",
                footer_left=rel_png,
                footer_right=f"Page {current_page} / {total_pages}",
            )
            canvas.merge_page(stamp)
            writer.add_page(canvas)

    book_path = run_dir / filename
    with book_path.open("wb") as fh:
        writer.write(fh)
    return book_path


def run(
    output_dir: Path,
    *,
    cache_dir: Path = DEFAULT_CACHE,
    full_sweep: bool = False,
    compile_book: bool = True,
    book_all: bool = True,
    excluded_codes: tuple[str, ...] = tuple(EXCLUDED_EXPRESSION_COHORTS),
    sample_qc: str = DEFAULT_SAMPLE_QC,
) -> dict[str, object]:
    output_dir.mkdir(parents=True, exist_ok=True)
    cache_dir.mkdir(parents=True, exist_ok=True)
    print(f"=== Building pirlygenes-parity CTA landscape figures -> {output_dir} ===", flush=True)

    counts_meta = cta_patient_counts.run(
        output_dir,
        cache_dir=cache_dir,
        full_sweep=full_sweep,
        excluded_codes=excluded_codes,
        sample_qc=sample_qc,
    )
    addr_meta = cta_addressable_burden.run(output_dir)
    apd1_meta = apd1_response_plots.run(output_dir / "apd1_response")
    ici_meta = ici_landscape.run(output_dir, cache_dir=cache_dir, excluded_codes=excluded_codes)
    hm_meta = cta_expression_heatmaps.run(
        output_dir, cache_dir=cache_dir, excluded_codes=excluded_codes
    )

    all_pngs = sorted(p.relative_to(output_dir).as_posix() for p in output_dir.rglob("*.png"))
    manifest: dict[str, object] = {
        "oncoref_version": oncoref.__version__,
        "source_matrix_version": source_matrices.SOURCE_MATRIX_VERSION,
        "policy_id": target_selection.metadata().get("policy_id", ""),
        "sample_qc": sample_qc,
        "excluded_codes": list(excluded_codes),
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
        book = _compile_pdf_book(
            output_dir, manifest, include_all=False, filename="cta-landscape-figures.pdf"
        )
        if book is not None:
            print(f"  compiled headline PDF book -> {book}", flush=True)
        if book_all:
            full_book = _compile_pdf_book(
                output_dir, manifest, include_all=True, filename="cta-landscape-all-figures.pdf"
            )
            if full_book is not None:
                print(f"  compiled complete PDF book -> {full_book}", flush=True)
    print(f"=== Done: {len(all_pngs)} figures written to {output_dir} ===", flush=True)
    return manifest


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--output-dir", type=Path, default=DEFAULT_OUT / "run_latest")
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE)
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--no-book", action="store_true")
    ap.add_argument("--headline-book-only", action="store_true")
    ap.add_argument(
        "--sample-qc",
        choices=("pass", "pass_or_warn", "all"),
        default=DEFAULT_SAMPLE_QC,
    )
    ap.add_argument(
        "--historical-preprint",
        action="store_true",
        help="Reproduce the dated 10,796-specimen preprint cohort set (NUTM excluded, sample_qc='all').",
    )
    args = ap.parse_args()
    excluded = (
        tuple(HISTORICAL_PREPRINT_EXCLUDED_COHORTS)
        if args.historical_preprint
        else tuple(EXCLUDED_EXPRESSION_COHORTS)
    )
    sample_qc = HISTORICAL_PREPRINT_SAMPLE_QC if args.historical_preprint else args.sample_qc
    run(
        args.output_dir,
        cache_dir=args.cache_dir,
        full_sweep=args.full,
        compile_book=not args.no_book,
        book_all=not args.headline_book_only,
        excluded_codes=excluded,
        sample_qc=sample_qc,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
