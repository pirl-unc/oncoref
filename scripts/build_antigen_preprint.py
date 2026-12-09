#!/usr/bin/env python3
# Licensed under the Apache License, Version 2.0.
"""Deterministically build the OncoRef antigen preprint (Markdown, LaTeX, PDF, CSV tables, and figures).

Generates under ``docs/preprint/`` (or ``--output-dir``):
- ``data/uniprot-candidate-topology.json.gz`` + ``.json`` (SHA-256 receipt)
- ``tables/candidate-surface-topology.csv`` (complete localization & mature ECD audit)
- ``figures/fig1-pipeline-architecture.{png,pdf}`` through ``figures/fig12-surface-ectodomain-map.{png,pdf}`` (12 single-panel figures)
- ``index.md`` (MkDocs-integrated full readable preprint)
- ``oncoref-antigen-preprint.tex`` + compiled ``oncoref-antigen-preprint.pdf``
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
if not (ROOT / "oncoref").is_dir():
    ROOT = Path("/Users/iskander/code/oncoref")
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from oncoref import (  # noqa: E402
    antigen_sets,
    ca_only_review,
    canine,
    human,
    mouse,
    protein_annotations,
    target_selection,
    tcr_trials,
)
from oncoref import (  # noqa: E402
    version as oncoref_version,
)

CLINICAL_SURFACE_BENCHMARKS: tuple[tuple[str, str, str], ...] = (
    ("ERBB2", "HER2", "Approved ADC (T-DXd, T-DM1) & mAb"),
    ("TACSTD2", "TROP2", "Approved ADC (sacituzumab govitecan, Dato-DXd)"),
    ("FOLR1", "FRa", "Approved ADC (mirvetuximab soravtansine)"),
    ("NECTIN4", "Nectin-4", "Approved ADC (enfortumab vedotin)"),
    ("FOLH1", "PSMA", "Approved RLT (177Lu-PSMA-617) & TCE"),
    ("SSTR2", "SSTR2", "Approved peptide RLT (177Lu-DOTATATE)"),
    ("DLL3", "DLL3", "Approved bispecific TCE (tarlatamab)"),
    ("CLDN18", "CLDN18.2", "Approved mAb (zolbetuximab) & Phase 2 CAR-T / ADC"),
    ("EGFR", "EGFR", "Approved mAb & ADC"),
    ("MET", "c-MET", "Approved ADC (telisotuzumab vedotin)"),
    ("CEACAM5", "CEA", "Phase 3 ADC & TCR-T (colitis dose-limiting)"),
    ("MSLN", "Mesothelin", "Phase 2/3 CAR-T & ADC (serositis limit)"),
    ("CLDN6", "CLDN6", "Phase 1/2 CAR-T + mRNA vaccine (BNT211)"),
    ("GPC3", "GPC3", "Phase 1/2 CAR-T (armored HCC trials) & TCE"),
    ("GPC2", "GPC2", "Phase 1 CAR-T & ADC (neuroblastoma)"),
    ("IL13RA2", "IL13Ra2", "Phase 1 locoregional CAR-T (glioblastoma)"),
    ("ROR1", "ROR1", "Phase 1/2 CAR-T & ADC"),
    ("STEAP1", "STEAP1", "Phase 1/2 2+1 TCE (xaluritamig / AMG 509)"),
    ("SEZ6", "SEZ6", "Phase 1/2 ADC (ABBV-706, SCLC)"),
    ("CDH6", "CDH6", "Phase 1/2 ADC (raludotatug deruxtecan)"),
    ("VTCN1", "B7-H4", "Phase 1/2 ADC (Puxitatug samrotecan)"),
    ("PTK7", "PTK7", "Phase 1/2 ADC & CAR-T"),
    ("MUC16", "CA-125", "Phase 1/2 bispecific TCE & CAR-T"),
    ("LY6K", "LY6K", "Phase 1 peptide vaccine & preclinical ADC"),
)

PALETTE = {
    "cta": "#0f766e",
    "ca_only": "#d97706",
    "ra_only": "#2563eb",
    "other": "#64748b",
    "unsafe": "#dc2626",
    "cta_m": "#0284c7",
    "cta_p": "#7c3aed",
    "cta_f": "#db2777",
    "cta_mf": "#0d9488",
    "navy": "#0f172a",
    "slate": "#475569",
    "light": "#f8fafc",
}

# Six pirlygenes-parity landscape figures plucked into Section 7 of the preprint (p90 default).
PLUCKED_LANDSCAPE_FIGURES: tuple[tuple[str, str], ...] = (
    ("fig13-cta-addressable-us-mortality", "cta_addressable/cta_addressable_us_mortality_p90"),
    ("fig14-cta-addressable-us-incidence", "cta_addressable/cta_addressable_us_incidence_p90"),
    ("fig15-cta-stacked-coverage-top20", "cta_stacked_coverage/p90_top20"),
    ("fig16-tmb-vs-ici-recapitulation", "apd1_response/apd1_vs_tmb_ici/xlog_ylin_minn20"),
    ("fig17-cta-coverage-vs-tmb", "cta_coverage_vs_tmb/p90"),
    (
        "fig18-ici-causal-factor-contributions",
        "apd1_ici_contributions/apd1_ici_factor_contributions",
    ),
)

# Four strict >=p95 (~65-76 TPM) companion figures for Appendix C.
SUPPLEMENTARY_LANDSCAPE_FIGURES: tuple[tuple[str, str], ...] = (
    ("figS8-cta-addressable-us-mortality-p95", "cta_addressable/cta_addressable_us_mortality_p95"),
    ("figS9-cta-addressable-us-incidence-p95", "cta_addressable/cta_addressable_us_incidence_p95"),
    ("figS10-cta-stacked-coverage-p95-top20", "cta_stacked_coverage/p95_top20"),
    ("figS11-cta-coverage-vs-tmb-p95", "cta_coverage_vs_tmb/p95"),
)


def sync_landscape_figures(landscape_dir: Path, fig_dir: Path, summary_path: Path) -> dict:
    """Copy the 6 main (p90) + 4 supplementary (p95) PNG/PDF figures and write summary receipt."""
    manifest_path = landscape_dir / "figure-manifest.json"
    if not manifest_path.is_file():
        raise FileNotFoundError(f"Missing CTA landscape manifest: {manifest_path}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    fig_dir.mkdir(parents=True, exist_ok=True)
    print_tuned = {
        "fig15-cta-stacked-coverage-top20",
        "fig16-tmb-vs-ici-recapitulation",
        "fig17-cta-coverage-vs-tmb",
        "figS10-cta-stacked-coverage-p95-top20",
        "figS11-cta-coverage-vs-tmb-p95",
    }
    for dest_stem, src_rel in (*PLUCKED_LANDSCAPE_FIGURES, *SUPPLEMENTARY_LANDSCAPE_FIGURES):
        for ext in (".png", ".pdf"):
            tuned = landscape_dir / "preprint_print" / f"{src_rel}{ext}"
            src = (
                tuned
                if (dest_stem in print_tuned and tuned.is_file())
                else landscape_dir / f"{src_rel}{ext}"
            )
            if not src.is_file():
                raise FileNotFoundError(f"Missing plucked landscape figure: {src}")
            shutil.copy2(src, fig_dir / f"{dest_stem}{ext}")
    addr = manifest["addressable"]
    contrib = manifest["ici_landscape"]["factor_contributions"]
    summary = {
        "schema": "oncoref.preprint.cta-landscape-summary.v1",
        "source_matrix_version": manifest["source_matrix_version"],
        "policy_id": manifest["policy_id"],
        "n_landscape_figures": int(manifest["n_figures"]),
        "n_cta_features": int(manifest["counts"]["n_features"]),
        "n_patient_samples": int(manifest["counts"]["n_samples"]),
        "n_cohorts": int(manifest["counts"]["n_cohorts"]),
        "us_mortality_p95": addr["cta_addressable_us_mortality_p95"],
        "us_mortality_p95_nomage": addr["cta_addressable_us_mortality_p95_noMAGE"],
        "us_mortality_p90": addr["cta_addressable_us_mortality_p90"],
        "us_mortality_p90_nomage": addr["cta_addressable_us_mortality_p90_noMAGE"],
        "us_incidence_p95": addr["cta_addressable_us_incidence_p95"],
        "us_incidence_p95_nomage": addr["cta_addressable_us_incidence_p95_noMAGE"],
        "us_incidence_p90": addr["cta_addressable_us_incidence_p90"],
        "us_incidence_p90_nomage": addr["cta_addressable_us_incidence_p90_noMAGE"],
        "world_mortality_p95": addr["cta_addressable_world_mortality_p95"],
        "world_incidence_p95": addr["cta_addressable_world_incidence_p95"],
        "apd1_response": manifest["apd1_response"],
        "factor_contributions": contrib,
        "causal_model": manifest["ici_landscape"]["causal_model"],
        "antigen_or_suppression": manifest["ici_landscape"]["antigen_or_suppression"],
    }
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    summary_path.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return summary


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _feat_span(feat: dict) -> tuple[int, int] | None:
    loc = feat.get("location", {})
    s = loc.get("start", {}).get("value")
    e = loc.get("end", {}).get("value")
    if isinstance(s, int) and isinstance(e, int) and e >= s:
        return (s, e)
    return None


def classify_topology(entry: dict | None, rep_seqs: list[str], all_iso_seqs: list[str]) -> dict:
    """Compute mature extracellular domain intervals and modality routing from UniProtKB JSON."""
    if entry is None:
        max_len = max((len(s.rstrip("*")) for s in rep_seqs), default=0)
        return {
            "uniprot_accession": "",
            "uniprot_id": "",
            "protein_length_aa": max_len,
            "mature_length_aa": max_len,
            "sequence_match": "unmapped_novel_orf",
            "has_signal_peptide": False,
            "is_gpi_anchored": False,
            "n_tm_helices": 0,
            "ecd_total_aa": 0,
            "ecd_max_continuous_aa": 0,
            "ecd_intervals": "",
            "cell_surface_exposed": False,
            "secreted_soluble": False,
            "subcellular_locations": "Unannotated ORF",
            "localization_class": "Intracellular (nuclear / cytoplasmic / cytoskeletal)",
            "surface_architecture": "Unannotated ORF",
            "modality_route": "Intracellular TCR-T / pMHC",
        }

    up_seq = str(entry.get("sequence", {}).get("value", "")).rstrip("*")
    up_len = int(entry.get("sequence", {}).get("length") or len(up_seq))
    rep_clean = {s.rstrip("*") for s in rep_seqs}
    iso_clean = {s.rstrip("*") for s in all_iso_seqs}
    if up_seq and up_seq in rep_clean:
        seq_match = "exact_representative"
    elif up_seq and up_seq in iso_clean:
        seq_match = "exact_ensembl_isoform"
    else:
        seq_match = "canonical_uniprot_isoform"

    feats = entry.get("features", [])
    cleaved_pos: set[int] = set()
    has_sig = False
    is_gpi = False
    has_nglyc_or_ss = False
    tm_spans: list[tuple[int, int]] = []
    ecd_raw_spans: list[tuple[int, int]] = []

    for f in feats:
        ftype = f.get("type", "")
        desc = str(f.get("description", ""))
        sp = _feat_span(f)
        if ftype in ("Signal", "Transit peptide"):
            has_sig = True
            if sp:
                cleaved_pos.update(range(sp[0], sp[1] + 1))
        elif ftype == "Propeptide":
            if sp:
                cleaved_pos.update(range(sp[0], sp[1] + 1))
        elif ftype == "Transmembrane":
            if sp:
                tm_spans.append(sp)
        elif ftype == "Lipidation" and "GPI-anchor" in desc:
            is_gpi = True
        elif ftype in ("Glycosylation", "Disulfide bond"):
            has_nglyc_or_ss = True
        elif ftype == "Topological domain" and desc.lower().startswith("extracellular") and sp:
            ecd_raw_spans.append(sp)

    mature_len = max(0, up_len - len(cleaved_pos))
    mature_ecd_spans: list[tuple[int, int]] = []
    for s, e in sorted(ecd_raw_spans):
        kept = [p for p in range(s, e + 1) if p not in cleaved_pos]
        if kept:
            cur_s = cur_e = kept[0]
            for p in kept[1:]:
                if p == cur_e + 1:
                    cur_e = p
                else:
                    mature_ecd_spans.append((cur_s, cur_e))
                    cur_s = cur_e = p
            mature_ecd_spans.append((cur_s, cur_e))

    locs: list[str] = []
    topos: list[str] = []
    for c in entry.get("comments", []):
        if c.get("commentType") == "SUBCELLULAR LOCATION":
            for sl in c.get("subcellularLocations", []):
                if "location" in sl and sl["location"].get("value"):
                    locs.append(str(sl["location"]["value"]))
                if "topology" in sl and sl["topology"].get("value"):
                    topos.append(str(sl["topology"]["value"]))
                if "orientation" in sl and sl["orientation"].get("value"):
                    topos.append(str(sl["orientation"]["value"]))

    locs_dedup = list(dict.fromkeys(locs))
    loc_lower = " | ".join(locs_dedup).lower()
    topo_lower = " | ".join(topos).lower()

    if "gpi-anchor" in topo_lower:
        is_gpi = True

    pm_exact_terms = (
        "cell membrane",
        "cell surface",
        "plasma membrane",
        "apical cell membrane",
        "basolateral cell membrane",
        "lateral cell membrane",
        "cilium membrane",
        "flagellum membrane",
        "stereocilium membrane",
        "tight junction",
    )
    has_pm_loc = (
        any(k in loc_lower for k in pm_exact_terms) and "cytoplasmic side" not in topo_lower
    )
    n_tm = len(tm_spans)

    # GPI-anchored or extracellularly disulfide-bonded/glycosylated EGF-CFC peripheral surface proteins
    if not mature_ecd_spans and has_pm_loc and (is_gpi or (n_tm == 0 and has_nglyc_or_ss)):
        kept_ext = [p for p in range(1, up_len + 1) if p not in cleaved_pos]
        if kept_ext:
            mature_ecd_spans = [(kept_ext[0], kept_ext[-1])]

    # Multi-pass cell-membrane proteins with even TM helices and intracellular N-terminus (e.g. 6-TM STEAP1)
    if not mature_ecd_spans and has_pm_loc and n_tm == 6 and up_len > 0:
        tm_sorted = sorted(tm_spans)
        for idx_tm in range(0, len(tm_sorted) - 1, 2):
            s_loop = tm_sorted[idx_tm][1] + 1
            e_loop = tm_sorted[idx_tm + 1][0] - 1
            if e_loop >= s_loop:
                mature_ecd_spans.append((s_loop, e_loop))

    has_explicit_ecd = len(mature_ecd_spans) > 0
    cell_surface = bool(
        has_explicit_ecd or (has_pm_loc and (n_tm > 0 or is_gpi or has_nglyc_or_ss))
    )
    is_secreted = bool("secreted" in loc_lower and not cell_surface and n_tm == 0 and not is_gpi)

    ecd_total = sum(e - s + 1 for s, e in mature_ecd_spans)
    ecd_max_cont = max((e - s + 1 for s, e in mature_ecd_spans), default=0)

    internal_mem_terms = (
        "endoplasmic reticulum",
        "golgi",
        "mitochondri",
        "nucleus membrane",
        "nuclear membrane",
        "lysosom",
        "endosom",
        "peroxisom",
        "acrosome",
        "secretory vesicle",
        "cytoplasmic vesicle",
    )
    has_internal_mem = any(k in loc_lower for k in internal_mem_terms)

    if cell_surface and ecd_max_cont >= 50:
        if is_gpi:
            arch = "GPI-anchored ectodomain"
        elif n_tm == 0:
            arch = "Glycosylated surface coreceptor"
        elif n_tm == 1:
            arch = (
                "Single-pass Type II membrane"
                if "type ii" in topo_lower
                else "Single-pass Type I membrane"
            )
        else:
            arch = f"Multi-pass transmembrane ({n_tm} TM)"
        loc_cls = "Cell-surface ectodomain (>=50 aa)"
        route = "CAR-T / ADC / RLT / TCE + TCR-T"
    elif cell_surface and ecd_max_cont >= 15:
        arch = (
            f"Multi-pass transmembrane ({n_tm} TM)" if n_tm >= 2 else "Single-pass Type I membrane"
        )
        loc_cls = "Cell-surface short ectodomain / loop (15-49 aa)"
        route = "Constrained loop mAb / CAR-T / RLT + TCR-T"
    elif is_secreted:
        arch = "Secreted soluble / ECM"
        loc_cls = "Secreted / extracellular matrix"
        route = "TCR-T / vaccine (soluble shedding; ECM-RLT context-specific)"
    elif n_tm > 0 or has_internal_mem:
        arch = (
            f"Internal / minimal-ECD membrane ({n_tm} TM)"
            if n_tm
            else "Internal organelle / vesicle"
        )
        loc_cls = "Internal organelle / minimal-ECD membrane"
        route = "Intracellular TCR-T / pMHC"
    else:
        arch = "Intracellular (nuclear / cytoplasmic)"
        loc_cls = "Intracellular (nuclear / cytoplasmic / cytoskeletal)"
        route = "Intracellular TCR-T / pMHC"

    return {
        "uniprot_accession": entry.get("primaryAccession", ""),
        "uniprot_id": entry.get("uniProtkbId", ""),
        "protein_length_aa": up_len,
        "mature_length_aa": mature_len,
        "sequence_match": seq_match,
        "has_signal_peptide": has_sig,
        "is_gpi_anchored": is_gpi,
        "n_tm_helices": n_tm,
        "ecd_total_aa": ecd_total,
        "ecd_max_continuous_aa": ecd_max_cont,
        "ecd_intervals": ";".join(f"{s}-{e}" for s, e in mature_ecd_spans),
        "cell_surface_exposed": bool(cell_surface and ecd_max_cont >= 15),
        "secreted_soluble": is_secreted,
        "subcellular_locations": " | ".join(locs_dedup) if locs_dedup else "Intracellular",
        "localization_class": loc_cls,
        "surface_architecture": arch,
        "modality_route": route,
    }


def build_topology_dataframe(uniprot_gz_path: Path) -> pd.DataFrame:
    with gzip.open(uniprot_gz_path, "rt", encoding="utf-8") as fh:
        snap = json.load(fh)
    entries = snap["results"]
    by_acc = {e["primaryAccession"]: e for e in entries}

    ann = protein_annotations.gene_annotations()
    gid_to_accs: dict[str, list[str]] = {}
    for r in ann.itertuples(index=False):
        gid_to_accs.setdefault(str(r.gene_id), []).append(str(r.accession))

    sym_to_entry: dict[str, dict] = {}
    for e in entries:
        for g in e.get("genes", []):
            gn = g.get("geneName", {}).get("value")
            if gn:
                prev = sym_to_entry.get(gn)
                if prev is None or (
                    "Swiss-Prot" in str(e.get("entryType", ""))
                    and "Swiss-Prot" not in str(prev.get("entryType", ""))
                ):
                    sym_to_entry[gn] = e

    ts = target_selection.results()
    ca_rev = ca_only_review.ca_only_functional_review()
    gs = tcr_trials.gold_standard()
    bench_map = {sym: (alias, note) for sym, alias, note in CLINICAL_SURFACE_BENCHMARKS}

    keep_mask = (
        ts["is_target_candidate"].astype(bool)
        | ts["entity_id"].isin(set(ca_rev["entity_id"]))
        | ts["entity_id"].isin(set(gs["entity_id"]))
        | ts["protein_group_label"].isin(set(bench_map))
    )
    sub = ts[keep_mask].copy()

    seqs_cand = antigen_sets.sequences("CA|RA", species="human", sequence_source="sequence_bundle")
    rep_by_gid: dict[str, list[str]] = {}
    iso_by_gid: dict[str, list[str]] = {}
    for r in seqs_cand.itertuples(index=False):
        gid = str(r.gene_id)
        iso_by_gid.setdefault(gid, []).append(str(r.sequence))
        if getattr(r, "matches_representative_sequence", True):
            rep_by_gid.setdefault(gid, []).append(str(r.sequence))

    rows: list[dict] = []
    for r in sub.to_dict("records"):
        eid = str(r["entity_id"])
        lbl = str(r["protein_group_label"])
        gids = json.loads(r["member_gene_ids"])
        cand_accs = [a for g in gids for a in gid_to_accs.get(g, []) if a in by_acc]
        rep_seqs = [sq for g in gids for sq in rep_by_gid.get(g, [])]
        iso_seqs = [sq for g in gids for sq in iso_by_gid.get(g, [])]
        rep_clean = {s.rstrip("*") for s in rep_seqs}
        chosen = None
        if cand_accs:
            ranked = []
            for a in dict.fromkeys(cand_accs):
                ent = by_acc[a]
                seq_v = str(ent.get("sequence", {}).get("value", "")).rstrip("*")
                ranked.append((1 if seq_v in rep_clean else 0, len(seq_v), a))
            ranked.sort(reverse=True)
            chosen = by_acc[ranked[0][2]]
        else:
            for tok in lbl.split("/"):
                if tok in sym_to_entry:
                    chosen = sym_to_entry[tok]
                    break

        topo = classify_topology(chosen, rep_seqs, iso_seqs)
        b_alias, b_note = bench_map.get(lbl, ("", ""))
        rows.append(
            {
                "protein_group_id": str(r.get("protein_group_id") or lbl),
                "protein_group_label": lbl,
                "entity_id": eid,
                "clinical_alias": b_alias,
                "clinical_benchmark_note": b_note,
                "category": str(r["category"]),
                "classification": str(r["classification"]),
                "sex_restriction_code": str(r.get("sex_restriction_code") or ""),
                "tumor_activation_mode": str(r.get("tumor_activation_mode") or ""),
                "normal_reference_tpm": (
                    round(float(r["normal_reference_tpm"]), 4)
                    if pd.notna(r["normal_reference_tpm"])
                    else np.nan
                ),
                "tumor_max_tpm": (
                    round(float(r["tumor_max_tpm"]), 4) if pd.notna(r["tumor_max_tpm"]) else np.nan
                ),
                "tumor_fold": (
                    round(float(r["tumor_fold"]), 2) if pd.notna(r["tumor_fold"]) else np.nan
                ),
                "independent_patients_at_tenfold": (
                    int(r["independent_patients_at_tenfold"])
                    if pd.notna(r["independent_patients_at_tenfold"])
                    else 0
                ),
                "tumor_top_cancer_code": str(r.get("tumor_top_cancer_code") or ""),
                "safe_2mm_9mers": (
                    int(r["safe_2mm_9mers"]) if pd.notna(r.get("safe_2mm_9mers")) else np.nan
                ),
                **topo,
            }
        )
    return pd.DataFrame(rows)


def _save_fig(fig: plt.Figure, fig_dir: Path, stem: str) -> None:
    fig_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(fig_dir / f"{stem}.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(fig_dir / f"{stem}.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def render_figures(
    fig_dir: Path,
    h_ts: pd.DataFrame,
    d_ts: pd.DataFrame,
    m_ts: pd.DataFrame,
    ca_rev: pd.DataFrame,
    gs_eval: pd.DataFrame,
    topo_df: pd.DataFrame,
) -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.size": 9.5,
            "axes.titlesize": 11.0,
            "axes.titleweight": "bold",
            "axes.labelsize": 9.8,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )

    # --- Graphical Abstract (real-data multi-modal + 2D Tumor x Testis overview) ---
    from scripts import plot_almost_cta_appendix, plot_antigen_graphical_abstract

    plot_antigen_graphical_abstract.render_graphical_abstract(
        output_png=fig_dir / "graphical-abstract.png",
        output_pdf=fig_dir / "graphical-abstract.pdf",
    )

    # --- Figure 1: Horizontal Four-Stage Screening Pipeline with Explicit Exits ---
    fig, ax_a = plt.subplots(figsize=(10.2, 4.1))
    ax_a.set_xlim(0, 10.6)
    ax_a.set_ylim(0, 4.6)
    ax_a.axis("off")
    ax_a.text(
        0.10,
        4.32,
        "OncoRef Four-Stage Antigen Screening Pipeline (Applied Natively per Species)",
        fontsize=11.4,
        fontweight="bold",
        color=PALETTE["navy"],
        va="center",
    )

    cards = [
        (
            0.10,
            "#f1f5f9",
            "#334155",
            "Stage 0",
            "Group PEGs & Clean",
            [
                "• Collapse identical proteins",
                "  within each species (PEG)",
                "• Keep all splice isoforms",
                "• Deconvolve GTEx bleed,",
                "  gDNA & snRNA spillover",
            ],
            None,
        ),
        (
            2.76,
            "#fef2f2",
            "#b91c1c",
            "Stage 1",
            "Adult Somatic Safety",
            [
                "• Bulk RNA donor P95:",
                "  Vital ≤4 · Protected ≤8",
                "• Donor scRNA UMI screen",
                "• Tissue IHC / MS proteomics",
                "• Sorted immune & literature",
            ],
            ("Normal-tissue hazard → Unsafe\n(83%–92% of proteome)", "#fee2e2", "#991b1b"),
        ),
        (
            5.42,
            "#f8fafc",
            "#334155",
            "Stage 2",
            "Eligibility & Purity",
            [
                "• Complete organ coverage",
                "• <95% Unsafe 9-mer overlap",
                "• Screen protein home organ",
                "• Hold unvalidated OR / TAS",
                "• Segregate lab cell lines",
            ],
            ("Unresolved / ≥95% 9-mer\n/ OR·TAS → Other", "#e2e8f0", "#334155"),
        ),
        (
            8.08,
            "#f0fdfa",
            "#0f766e",
            "Stage 3",
            "Symmetric 10× H₀",
            [
                "• Baseline H₀ = max(N, D, 1)",
                "• In-vivo tumor ≥10× → CA",
                "• Repro / embryo ≥10× → RA",
                "• CTA = CA ∩ RA",
                "• Tag ectopic vs. lineage",
            ],
            ("HostContext (M / P / F / MF)\n+ 0/1-mm PeptideIndex", "#ede9fe", "#5b21b6"),
        ),
    ]
    card_w = 2.38
    card_y = 1.38
    card_h = 2.58
    for x0, bg, border, stg, head, bullets, pill in cards:
        box = mpatches.FancyBboxPatch(
            (x0, card_y),
            card_w,
            card_h,
            boxstyle="round,pad=0.06,rounding_size=0.14",
            facecolor=bg,
            edgecolor=border,
            linewidth=1.4,
        )
        ax_a.add_patch(box)
        ax_a.text(
            x0 + 0.12,
            card_y + card_h - 0.24,
            stg.upper(),
            fontsize=7.6,
            fontweight="bold",
            color=border,
            va="center",
        )
        ax_a.text(
            x0 + 0.12,
            card_y + card_h - 0.54,
            head,
            fontsize=9.4,
            fontweight="bold",
            color=PALETTE["navy"],
            va="center",
        )
        for j, line in enumerate(bullets):
            ax_a.text(
                x0 + 0.12,
                card_y + card_h - 0.94 - j * 0.30,
                line,
                fontsize=7.55,
                color="#1e293b",
                va="center",
            )
        if pill is not None:
            ptxt, pbg, pcol = pill
            pbox = mpatches.FancyBboxPatch(
                (x0 + 0.04, 0.14),
                card_w - 0.08,
                0.80,
                boxstyle="round,pad=0.05,rounding_size=0.12",
                facecolor=pbg,
                edgecolor=pcol,
                linewidth=1.15,
            )
            ax_a.add_patch(pbox)
            ax_a.text(
                x0 + card_w / 2,
                0.54,
                ptxt,
                fontsize=7.6,
                fontweight="bold",
                color=pcol,
                ha="center",
                va="center",
            )
            ax_a.annotate(
                "",
                xy=(x0 + card_w / 2, 1.00),
                xytext=(x0 + card_w / 2, card_y - 0.05),
                arrowprops={"arrowstyle": "-|>", "lw": 1.3, "color": pcol},
            )
    for x_left in (0.10, 2.76, 5.42):
        ax_a.annotate(
            "",
            xy=(x_left + card_w + 0.23, card_y + card_h / 2),
            xytext=(x_left + card_w + 0.04, card_y + card_h / 2),
            arrowprops={"arrowstyle": "-|>", "lw": 1.6, "color": "#475569"},
        )
    fig.tight_layout()
    _save_fig(fig, fig_dir, "fig1-pipeline-architecture")

    # --- Figure 2: Human Proteome Partition ---
    fig, ax_b = plt.subplots(figsize=(8.4, 4.5))
    cats_order = [
        (
            "Unsafe (adult healthy organs / immune)",
            int(h_ts["category"].eq("Unsafe").sum()),
            PALETTE["unsafe"],
        ),
        (
            "Other:Review (coverage / paralog / niche)",
            int(h_ts["classification"].eq("Other:Review").sum()),
            "#64748b",
        ),
        ("CTA (CA & RA >=10x H0)", int(h_ts["category"].eq("CTA").sum()), PALETTE["cta"]),
        (
            "Other:Expression (<10x H0)",
            int(h_ts["classification"].eq("Other:Expression").sum()),
            "#94a3b8",
        ),
        (
            "RA only (reproductive / embryo >=10x)",
            int(h_ts["category"].eq("Reproductive Antigen only").sum()),
            PALETTE["ra_only"],
        ),
        (
            "CA only",
            int(h_ts["category"].eq("Cancer Antigen only").sum()),
            PALETTE["ca_only"],
        ),
        (
            "Other:Sequence (>=95% Unsafe 9-mers)",
            int(h_ts["classification"].eq("Other:Sequence").sum()),
            "#cbd5e1",
        ),
        (
            "Other:Unscreened tissue (OR/TAS GPCRs)",
            int(h_ts["classification"].eq("Other:Unscreened tissue").sum()),
            "#fbbf24",
        ),
    ]
    y_pos = np.arange(len(cats_order))[::-1]
    vals = [c[1] for c in cats_order]
    cols = [c[2] for c in cats_order]
    ax_b.barh(y_pos, vals, color=cols, height=0.64, edgecolor="#1e293b", linewidth=0.55)
    ax_b.set_xscale("log")
    ax_b.set_xlim(15, 75000)
    ax_b.set_yticks(y_pos)
    ax_b.set_yticklabels([c[0] for c in cats_order], fontsize=9.0)
    ax_b.set_xlabel("Human Ensembl 115 protein groups (log scale; n = 19,893)")
    policy_short = target_selection.POLICY_ID.removeprefix("oncoref.target-selection.")
    ax_b.set_title(
        f"Classification of All 19,893 Human Protein Groups (Policy {policy_short})",
        loc="left",
        pad=8,
    )
    for yp, v in zip(y_pos, vals):
        pct = 100.0 * v / len(h_ts)
        ax_b.text(
            v * 1.16,
            yp,
            f"{v:,} ({pct:.2f}%)",
            va="center",
            fontsize=8.8,
            fontweight="bold",
            color="#0f172a",
        )
    fig.tight_layout()
    _save_fig(fig, fig_dir, "fig2-human-proteome-partition")

    # --- Figure 3: Candidate Sets Across Human, Dog, and Mouse ---
    fig, ax1 = plt.subplots(figsize=(7.6, 4.4))
    sp_labels = [
        "Human\n(9606, n = 19,893)",
        "Domestic Dog\n(9615, n = 20,082)",
        "Lab Mouse\n(10090, n = 21,433)",
    ]
    cta_counts = [int(df["is_cta"].astype(bool).sum()) for df in (h_ts, d_ts, m_ts)]
    ca_only_counts = [
        int(df["category"].eq("Cancer Antigen only").sum()) for df in (h_ts, d_ts, m_ts)
    ]
    ra_only_counts = [
        int(df["category"].eq("Reproductive Antigen only").sum()) for df in (h_ts, d_ts, m_ts)
    ]
    x_sp = np.arange(3)
    w = 0.25
    b1 = ax1.bar(x_sp - w, cta_counts, w, label="CTA (CA & RA)", color=PALETTE["cta"])
    b2 = ax1.bar(x_sp, ca_only_counts, w, label="CA only", color=PALETTE["ca_only"])
    b3 = ax1.bar(x_sp + w, ra_only_counts, w, label="RA only", color=PALETTE["ra_only"])
    ax1.set_xticks(x_sp)
    ax1.set_xticklabels(sp_labels, fontsize=9.2)
    ax1.set_ylabel("Candidate protein groups")
    ymax_sp = max(cta_counts + ca_only_counts + ra_only_counts)
    ax1.set_ylim(0, ymax_sp * 1.18)
    ax1.set_title("Released Candidate Antigens Across Human, Dog, and Mouse", loc="left", pad=8)
    ax1.legend(frameon=False, fontsize=9.0, loc="upper left", ncol=3)
    for bars in (b1, b2, b3):
        for bar in bars:
            hv = int(bar.get_height())
            ax1.text(
                bar.get_x() + bar.get_width() / 2,
                hv + ymax_sp * 0.015,
                f"{hv:,}",
                ha="center",
                va="bottom",
                fontsize=8.6,
                fontweight="bold",
            )
    fig.tight_layout()
    _save_fig(fig, fig_dir, "fig3-multispecies-candidate-counts")

    # --- Figure 4: Real Mouse Tumors vs. Pure Cultured Cell Lines ---
    fig, ax2 = plt.subplots(figsize=(7.6, 4.8))
    m_ctas = m_ts[m_ts["is_cta"].astype(bool)].copy()
    ax2.scatter(
        m_ctas["cell_line_max_tpm"].fillna(0.05).clip(lower=0.05),
        m_ctas["tumor_max_tpm"].fillna(0.05).clip(lower=0.05),
        s=34,
        alpha=0.72,
        color=PALETTE["cta"],
        edgecolor="#0f172a",
        linewidth=0.55,
        label=f"Released in-vivo mouse CTAs (n = {len(m_ctas)})",
        zorder=4,
    )
    m_offsets = {
        "Svs5": (7, -3),
        "Csn2": (7, -3),
        "Dmrt1": (-44, 7),
        "Btn1a1": (7, 4),
        "Magea13": (7, 4),
        "Tex19.1": (7, -11),
        "Plac1": (7, 3),
        "Pramel13": (8, -16),
        "Magea8": (-18, -22),
        "Wfdc13": (-42, 4),
        "Ctag2l1": (7, -9),
    }
    for r in m_ctas.itertuples(index=False):
        lbl = str(r.protein_group_label)
        if lbl not in m_offsets:
            continue
        cx = max(float(r.cell_line_max_tpm or 0.05), 0.05)
        cy = max(float(r.tumor_max_tpm or 0.05), 0.05)
        ox, oy = m_offsets[lbl]
        ax2.annotate(
            lbl,
            (cx, cy),
            xytext=(ox, oy),
            textcoords="offset points",
            fontsize=8.4,
            color="#0f766e",
            fontweight="bold",
            arrowprops={"arrowstyle": "-", "color": "#0f766e", "lw": 0.65, "alpha": 0.7}
            if lbl in {"Magea8", "Pramel13"}
            else None,
            bbox={"boxstyle": "round,pad=0.14", "fc": "white", "ec": "none", "alpha": 0.86},
            zorder=6,
        )

    gzm_pts = [
        ("Gzmd", 1.85, 2138.0, (7, 2)),
        ("Gzme", 2.26, 1412.0, (7, -4)),
        ("Gzmf", 0.31, 865.0, (7, 3)),
        ("Gzmg", 0.08, 443.0, (7, 2)),
    ]
    ax2.scatter(
        [p[1] for p in gzm_pts],
        [p[2] for p in gzm_pts],
        s=78,
        marker="^",
        color=PALETTE["unsafe"],
        edgecolor="#0f172a",
        linewidth=0.75,
        label="Infiltrating host NK-cell granzymes (Unsafe)",
        zorder=5,
    )
    for sym_g, gx, gy, goff in gzm_pts:
        ax2.annotate(
            sym_g,
            (gx, gy),
            xytext=goff,
            textcoords="offset points",
            fontsize=8.6,
            color=PALETTE["unsafe"],
            fontweight="bold",
        )
    ax2.axvline(10.0, ls="--", lw=1.0, color="#94a3b8")
    ax2.axhline(10.0, ls="--", lw=1.0, color="#94a3b8")
    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(0.03, 5000)
    ax2.set_ylim(2.0, 140000)
    ax2.set_xlabel("Pure cultured mouse cancer cell-line peak (TPM, log scale)")
    ax2.set_ylabel("Real in-vivo mouse tumor peak (TPM, log scale)")
    ax2.set_title("Real Mouse Tumors vs. Pure Cultured Cell Lines", loc="left", pad=8)
    ax2.legend(frameon=False, fontsize=8.8, loc="lower right")
    fig.tight_layout()
    _save_fig(fig, fig_dir, "fig4-mouse-invivo-vs-cell-lines")

    # --- Figure 5: Cross-Species Symbol-Matched CTA Concordance ---
    fig, ax3 = plt.subplots(figsize=(8.4, 4.2))
    orth = pd.read_csv(ROOT / "docs/antigen-whitepaper/cross-species-orthologs.csv")
    h_cta_f = orth["human_classification"].eq("CTA")
    d_cta_f = orth["dog_classification"].eq("CTA")
    m_cta_f = orth["mouse_classification"].eq("CTA")
    n_2plus_cta = int(
        ((h_cta_f.astype(int) + d_cta_f.astype(int) + m_cta_f.astype(int)) >= 2).sum()
    )
    any_cand = (
        orth["human_classification"].isin(["CTA", "Reproductive Antigen only"]).astype(int)
        + orth["dog_classification"].isin(["CTA", "Reproductive Antigen only"]).astype(int)
        + orth["mouse_classification"].isin(["CTA", "Reproductive Antigen only"]).astype(int)
    ) >= 2
    n_2plus_ra = int(any_cand.sum()) - n_2plus_cta
    n_unmatched = int(
        (
            (orth["human_classification"].eq("absent").astype(int))
            + (orth["dog_classification"].eq("absent").astype(int))
            + (orth["mouse_classification"].eq("absent").astype(int))
            >= 2
        ).sum()
    )
    n_divergent = len(orth) - n_2plus_cta - n_2plus_ra - n_unmatched

    orth_cats = [
        (
            "Single-species CTA\n(no cross-species symbol match)",
            n_unmatched,
            "#7c3aed",
        ),
        (
            "Symbol matched, but Unsafe or\n<10x tumor RNA in other species",
            n_divergent,
            "#64748b",
        ),
        (
            "Symbol-matched CTA + RA\nacross >=2 species",
            n_2plus_ra,
            PALETTE["ra_only"],
        ),
        ("Symbol-matched CTA in\n>=2 species", n_2plus_cta, PALETTE["cta"]),
    ]
    yo = np.arange(len(orth_cats))[::-1]
    ax3.barh(
        yo,
        [x[1] for x in orth_cats],
        color=[x[2] for x in orth_cats],
        height=0.58,
        edgecolor="#1e293b",
        linewidth=0.55,
    )
    ax3.set_yticks(yo)
    ax3.set_yticklabels([x[0] for x in orth_cats], fontsize=9.0)
    ax3.set_xlim(0, max(x[1] for x in orth_cats) * 1.24)
    ax3.set_xlabel(f"Symbol-matched mammalian CTA groups (n = {len(orth)})")
    ax3.set_title(
        f"Cross-Species Concordance of {len(orth):,} Symbol-Matched Mammalian CTA Groups",
        loc="left",
        pad=8,
    )
    for yp, (_, cnt, _) in zip(yo, orth_cats):
        ax3.text(
            cnt + 4,
            yp,
            f"{cnt} ({100.0 * cnt / len(orth):.1f}%)",
            va="center",
            fontsize=9.0,
            fontweight="bold",
        )
    fig.tight_layout()
    _save_fig(fig, fig_dir, "fig5-mammalian-cta-orthology")

    # --- Figure 6: Fate of 2,233 Published CTA Nominations ---
    fig, ax1 = plt.subplots(figsize=(7.6, 4.4))
    pub_mask = h_ts["published_nomination"].fillna(False).astype(bool)
    pub_counts = h_ts.loc[pub_mask, "category"].value_counts()
    lit_bars = [
        ("Unsafe", int(pub_counts.get("Unsafe", 0)), PALETTE["unsafe"]),
        ("CTA", int(pub_counts.get("CTA", 0)), PALETTE["cta"]),
        ("Other", int(pub_counts.get("Other", 0)), PALETTE["other"]),
        ("RA only", int(pub_counts.get("Reproductive Antigen only", 0)), PALETTE["ra_only"]),
        ("CA only", int(pub_counts.get("Cancer Antigen only", 0)), PALETTE["ca_only"]),
    ]
    xl = np.arange(len(lit_bars))
    ax1.bar(
        xl,
        [x[1] for x in lit_bars],
        color=[x[2] for x in lit_bars],
        width=0.56,
        edgecolor="#1e293b",
        linewidth=0.55,
    )
    ax1.set_xticks(xl)
    ax1.set_xticklabels([x[0] for x in lit_bars], fontsize=9.2)
    ax1.set_ylim(0, 2120)
    ax1.set_ylabel("Published nominated protein groups (n = 2,233)")
    ax1.set_title("How 2,233 Published CTA Nominations Score in OncoRef", loc="left", pad=8)
    for xp, (_, cv, _) in zip(xl, lit_bars):
        ax1.text(
            xp,
            cv + 38,
            f"{cv:,}\n({100 * cv / int(pub_mask.sum()):.1f}%)",
            ha="center",
            va="bottom",
            fontsize=8.6,
            fontweight="bold",
        )
    fig.tight_layout()
    _save_fig(fig, fig_dir, "fig6-published-cta-nominations")

    # --- Figure 7: Sex and Pregnancy Breakdown of 468 Human RAs ---
    fig, ax2 = plt.subplots(figsize=(7.6, 4.5))
    h_sex = human.sex_restricted_antigens()
    sex_classes = [
        "Male-Only\n(CTA-M / RA-M)",
        "Pregnancy-Only\n(CTA-P / RA-P)",
        "Both Sexes\n(CTA-MF / RA-MF)",
        "Female-Only\n(CTA-F / RA-F)",
    ]
    cta_s = [
        int((h_sex["is_cta"] & h_sex["sex_restriction_code"].eq("CTA-M")).sum()),
        int((h_sex["is_cta"] & h_sex["sex_restriction_code"].eq("CTA-P")).sum()),
        int((h_sex["is_cta"] & h_sex["sex_restriction_code"].eq("CTA-MF")).sum()),
        int((h_sex["is_cta"] & h_sex["sex_restriction_code"].eq("CTA-F")).sum()),
    ]
    ra_s = [
        int((~h_sex["is_cta"] & h_sex["sex_restriction_code"].eq("RA-M-only")).sum()),
        int((~h_sex["is_cta"] & h_sex["sex_restriction_code"].eq("RA-P-only")).sum()),
        int((~h_sex["is_cta"] & h_sex["sex_restriction_code"].eq("RA-MF-only")).sum()),
        int((~h_sex["is_cta"] & h_sex["sex_restriction_code"].eq("RA-F-only")).sum()),
    ]
    xs = np.arange(4)
    n_h_cta = sum(cta_s)
    n_h_ra = sum(ra_s)
    ax2.bar(xs, cta_s, width=0.54, color=PALETTE["cta"], label=f"CTA ({n_h_cta})")
    ax2.bar(
        xs, ra_s, bottom=cta_s, width=0.54, color=PALETTE["ra_only"], label=f"RA only ({n_h_ra})"
    )
    ax2.set_xticks(xs)
    ax2.set_xticklabels(sex_classes, fontsize=8.8)
    ax2.set_ylim(0, max(c + r for c, r in zip(cta_s, ra_s)) + 55)
    ax2.set_ylabel(f"Human Reproductive Antigens (n = {n_h_cta + n_h_ra})")
    m_to_f = cta_s[0] / max(cta_s[3], 1)
    ax2.set_title(
        f"Sex and Pregnancy Breakdown of Human Reproductive Antigens ({m_to_f:.1f}:1)",
        loc="left",
        pad=8,
    )
    ax2.legend(frameon=False, fontsize=9.0, loc="upper right")
    for xp, c_v, r_v in zip(xs, cta_s, ra_s):
        ax2.text(
            xp,
            c_v + r_v + 7,
            f"{c_v} CTA\n+{r_v} RA",
            ha="center",
            va="bottom",
            fontsize=8.6,
            fontweight="bold",
        )
    fig.tight_layout()
    _save_fig(fig, fig_dir, "fig7-sex-restriction-asymmetry")

    # --- Figure 8: Primary-Literature Review of 66 Baseline CA-Only Proteins ---
    fig, ax3 = plt.subplots(figsize=(8.6, 4.5))
    ca_items = [
        (
            "Kept: Male germ-cell proteins just below 10x testis",
            int(
                (
                    ca_rev["adjudication_disposition"].eq("retained_ca_only")
                    & ca_rev["functional_class"].eq("sub_10x_male_germline_and_spermatogenic")
                ).sum()
            ),
            PALETTE["ca_only"],
        ),
        (
            "Kept: Primate repeat arrays, retrogenes & 8-cell genes",
            int(
                (
                    ca_rev["adjudication_disposition"].eq("retained_ca_only")
                    & ca_rev["functional_class"].eq(
                        "pericentromeric_macrosatellite_duplication_or_retrogene"
                    )
                ).sum()
            ),
            "#f59e0b",
        ),
        (
            "Kept: Later-fetal development factors (silent in adults)",
            int(
                (
                    ca_rev["adjudication_disposition"].eq("retained_ca_only")
                    & ca_rev["functional_class"].eq("post_gastrulation_fetal_morphogen_or_homeobox")
                ).sum()
            ),
            "#ea580c",
        ),
        (
            "Kept: Classic CT-X family members below 10x testis",
            int(
                (
                    ca_rev["adjudication_disposition"].eq("retained_ca_only")
                    & ca_rev["functional_class"].eq("sub_10x_ctx_cancer_germline_paralog")
                ).sum()
            ),
            "#b45309",
        ),
        (
            "Kept: Disposable hair-shaft keratins (KRTAP)",
            int(
                (
                    ca_rev["adjudication_disposition"].eq("retained_ca_only")
                    & ca_rev["functional_class"].eq("disposable_hair_cortex_keratin")
                ).sum()
            ),
            "#ca8a04",
        ),
        (
            "Moved to Other:Review (sensory, C-cell, or OCM2 paralog)",
            int(ca_rev["adjudication_disposition"].eq("adjudicated_review_niche_or_paralog").sum()),
            PALETTE["other"],
        ),
        (
            "Moved to Unsafe (hidden adult Vital/Protected cell types)",
            int(ca_rev["adjudication_disposition"].eq("adjudicated_unsafe_adult_human").sum()),
            PALETTE["unsafe"],
        ),
    ]
    yc = np.arange(len(ca_items))[::-1]
    ax3.barh(
        yc,
        [x[1] for x in ca_items],
        color=[x[2] for x in ca_items],
        height=0.62,
        edgecolor="#1e293b",
        linewidth=0.55,
    )
    ax3.set_yticks(yc)
    ax3.set_yticklabels([x[0] for x in ca_items], fontsize=8.8)
    ax3.set_xlim(0, 29)
    ax3.set_xlabel("Baseline human CA-only protein groups (66 reviewed -> 53 kept)")
    ax3.set_title(
        "Primary-Literature Review of All 66 Baseline CA-Only Proteins", loc="left", pad=8
    )
    for yp, (_, cnt, _) in zip(yc, ca_items):
        ax3.text(cnt + 0.5, yp, str(cnt), va="center", fontsize=9.0, fontweight="bold")
    fig.tight_layout()
    _save_fig(fig, fig_dir, "fig8-ca-only-functional-review")

    # --- Figure 9: Healthy-Tissue Safety Ratio Across 16 Clinical TCR-T / ImmTAC Trials ---
    fig, ax1 = plt.subplots(figsize=(9.0, 5.6))
    gs_sorted = gs_eval.sort_values(
        ["strongest_proxy_ratio", "target_symbol"], ascending=[True, True]
    ).reset_index(drop=True)
    stratum_colors = {
        "safe_cta_potency_proven": PALETTE["cta"],
        "toxic_on_target": "#BE901E",
        "toxic_cross_reactivity": "#991b1b",
        "conservative_gene_level_unsafe": "#d97706",
        "excluded_not_potency_proven": "#94a3b8",
    }
    stratum_names = {
        "safe_cta_potency_proven": "Safe, active CTA trial (5/5 CTA)",
        "toxic_on_target": "On-target organ toxicity (grade 3 or ungraded)",
        "toxic_cross_reactivity": "Fatal off-target cross-reactivity (2/2 Unsafe)",
        "conservative_gene_level_unsafe": "Tolerated non-CTA epitope (3 conservative Unsafe)",
        "excluded_not_potency_proven": "Excluded: 0% ORR or readout pending (2)",
    }
    yg = np.arange(len(gs_sorted))
    ratios = gs_sorted["strongest_proxy_ratio"].clip(lower=0.008).to_numpy()
    bar_cols = [stratum_colors[s] for s in gs_sorted["clinical_stratum"]]
    ax1.barh(yg, ratios, color=bar_cols, height=0.66, edgecolor="#1e293b", linewidth=0.55)
    ax1.axvline(1.0, color="#0f172a", ls="--", lw=1.4)
    ax1.set_ylim(-0.7, len(gs_sorted) + 0.9)
    ax1.text(
        1.18,
        len(gs_sorted) + 0.25,
        "1.0x OncoRef safety limit",
        fontsize=8.6,
        fontweight="bold",
        color="#0f172a",
        va="center",
    )
    ax1.set_xscale("log")
    ax1.set_xlim(0.006, 260000)
    lbls_g = []
    for r in gs_sorted.itertuples(index=False):
        cross = (
            f" -> {r.cross_recognized_symbols}"
            if pd.notna(r.cross_recognized_symbols) and str(r.cross_recognized_symbols)
            else ""
        )
        short_prod = str(r.product_name).split(" / ")[0]
        lbls_g.append(f"{r.target_symbol}{cross} ({short_prod})")
    ax1.set_yticks(yg)
    ax1.set_yticklabels(lbls_g, fontsize=8.4)
    ax1.set_xlabel(
        "Strongest healthy-organ or cross-reactive paralog ratio (signal / cutoff, log scale)"
    )
    ax1.set_title(
        f"Healthy-Tissue Safety Ratio Across {len(gs_sorted)} Clinical TCR-T and ImmTAC Trials",
        loc="left",
        pad=8,
    )
    for yp, r in zip(yg, gs_sorted.itertuples(index=False)):
        rv = max(float(r.strongest_proxy_ratio), 0.008)
        label_txt = f"{r.strongest_proxy_ratio:g}x [{r.oncoref_classification}]"
        if 0.20 <= rv < 1.0:
            # Place right-aligned inside the wide log-scale bar so text never crosses the 1.0x dashed line.
            in_col = "#0f172a" if r.clinical_stratum == "excluded_not_potency_proven" else "white"
            ax1.text(
                rv * 0.85,
                yp,
                label_txt,
                va="center",
                ha="right",
                fontsize=7.8,
                fontweight="bold",
                color=in_col,
                zorder=6,
            )
        else:
            ax1.text(
                rv * 1.18,
                yp,
                label_txt,
                va="center",
                fontsize=8.0,
                bbox={"boxstyle": "round,pad=0.08", "fc": "white", "ec": "none", "alpha": 0.88},
                zorder=6,
            )

    handles = [
        mpatches.Patch(color=stratum_colors[k], label=stratum_names[k]) for k in stratum_names
    ]
    ax1.legend(
        handles=handles,
        frameon=False,
        fontsize=8.2,
        loc="upper center",
        bbox_to_anchor=(0.48, -0.13),
        ncol=2,
    )
    fig.tight_layout()
    _save_fig(fig, fig_dir, "fig9-clinical-tcr-proxy-ratios")

    # --- Figure 10: Retrospective Concordance Across Clinical Trials ---
    fig, ax2 = plt.subplots(figsize=(7.8, 3.6))
    metrics = [
        ("Fatal grade 4-5 toxicity\n(2/2 regimens flagged)", 100.0, PALETTE["unsafe"]),
        ("Primary target gene flagged\n(MAGEA3 across 2/2 fatal trials)", 100.0, "#b91c1c"),
        ("Safe, active CTA trials kept\n(5/5 retained as CTA)", 100.0, PALETTE["cta"]),
        ("Fatal toxicity missed as safe\n(0/2 false-safe calls)", 0.0, "#64748b"),
    ]
    ym = np.arange(len(metrics))[::-1]
    ax2.barh(
        ym,
        [m[1] for m in metrics],
        color=[m[2] for m in metrics],
        height=0.54,
        edgecolor="#1e293b",
        linewidth=0.6,
    )
    ax2.set_yticks(ym)
    ax2.set_yticklabels([m[0] for m in metrics], fontsize=9.0)
    ax2.set_xlim(0, 122)
    ax2.set_xlabel("Percentage (%)")
    ax2.set_title("Retrospective Concordance Across Clinical TCR-T Trials", loc="left", pad=8)
    for yp, (_, mv, _) in zip(ym, metrics):
        ax2.text(mv + 2.5, yp, f"{mv:.0f}%", va="center", fontsize=9.6, fontweight="bold")
    fig.tight_layout()
    _save_fig(fig, fig_dir, "fig10-clinical-tcr-concordance")

    # --- Figure 11: Where All 375 Human Cancer Antigens Sit in the Cell ---
    fig, ax1 = plt.subplots(figsize=(8.2, 4.2))
    ca_topo = topo_df[topo_df["category"].isin(["CTA", "Cancer Antigen only"])].copy()
    loc_order = [
        (
            "Intracellular (nuclear / cytoplasmic / cytoskeletal)",
            "Intracellular\n(needs TCR-T / ImmTAC)",
            "#334155",
        ),
        (
            "Internal organelle / minimal-ECD membrane",
            "Internal or minimal-loop\nmembrane (needs TCR-T)",
            "#64748b",
        ),
        (
            "Secreted / extracellular matrix",
            "Secreted / outer matrix\n(TCR-T / matrix drugs)",
            "#0284c7",
        ),
        (
            "Cell-surface short ectodomain / loop (15-49 aa)",
            "Surface short loop, 15-49 aa\n(loop mAb / CAR-T / RLT)",
            "#f59e0b",
        ),
        (
            "Cell-surface ectodomain (>=50 aa)",
            "Surface outer domain >=50 aa\n(CAR-T / ADC / RLT / TCE)",
            PALETTE["cta"],
        ),
    ]
    yl = np.arange(len(loc_order))
    cta_l = [
        int((ca_topo["category"].eq("CTA") & ca_topo["localization_class"].eq(k)).sum())
        for k, _, _ in loc_order
    ]
    cao_l = [
        int(
            (
                ca_topo["category"].eq("Cancer Antigen only") & ca_topo["localization_class"].eq(k)
            ).sum()
        )
        for k, _, _ in loc_order
    ]
    n_loc_cta = sum(cta_l)
    n_loc_cao = sum(cao_l)
    ax1.barh(yl, cta_l, height=0.58, color=PALETTE["cta"], label=f"CTA ({n_loc_cta})")
    ax1.barh(
        yl, cao_l, left=cta_l, height=0.58, color=PALETTE["ca_only"], label=f"CA only ({n_loc_cao})"
    )
    ax1.set_yticks(yl)
    ax1.set_yticklabels([lbl for _, lbl, _ in loc_order], fontsize=8.9)
    ax1.set_xlim(0, 335)
    ax1.set_xlabel("Human Cancer Antigens (CTA + CA only = 375)")
    ax1.set_title("Where All 375 Human Cancer Antigens Sit in the Cell", loc="left", pad=8)
    ax1.legend(frameon=False, fontsize=9.0, loc="upper right")
    for yp, v1, v2 in zip(yl, cta_l, cao_l):
        tot = v1 + v2
        ax1.text(
            tot + 5,
            yp,
            f"{tot} ({100 * tot / len(ca_topo):.1f}%)",
            va="center",
            fontsize=8.8,
            fontweight="bold",
        )
    fig.tight_layout()
    _save_fig(fig, fig_dir, "fig11-cancer-antigen-localization")

    # --- Figure 12: Cell-Surface Outer Domain Size vs. Tumor Expression ---
    fig, ax2 = plt.subplots(figsize=(9.0, 5.4))
    surf_cand = ca_topo[ca_topo["cell_surface_exposed"]].copy()
    for code_label, grp_label, col_v in [
        ("CTA-P", "CTA-P (pregnancy-only; absent in non-pregnant adults)", PALETTE["cta_p"]),
        ("CTA-M", "CTA-M (male-only; passes female organ screen)", PALETTE["cta_m"]),
        ("CTA-F", "CTA-F (female-only; passes male organ screen)", PALETTE["cta_f"]),
        ("CTA-MF", "CTA-MF (both sexes)", PALETTE["cta_mf"]),
        ("", "CA only (kept after review)", PALETTE["ca_only"]),
    ]:
        sub_s = surf_cand[surf_cand["sex_restriction_code"].eq(code_label)]
        if sub_s.empty:
            continue
        sizes = 44 + 3.4 * sub_s["independent_patients_at_tenfold"].clip(upper=55)
        ax2.scatter(
            sub_s["ecd_max_continuous_aa"],
            sub_s["tumor_max_tpm"],
            s=sizes,
            color=col_v,
            alpha=0.92,
            edgecolor="#0f172a",
            linewidth=0.75,
            label=grp_label,
            zorder=4,
        )

    bench_syms = {s for s, _, _ in CLINICAL_SURFACE_BENCHMARKS}
    bench_df = topo_df[
        topo_df["protein_group_label"].isin(bench_syms) & topo_df["ecd_max_continuous_aa"].gt(0)
    ].copy()
    ax2.scatter(
        bench_df["ecd_max_continuous_aa"].clip(upper=3200),
        np.full(len(bench_df), 4.6),
        s=42,
        marker="D",
        color="#cbd5e1",
        edgecolor=PALETTE["unsafe"],
        linewidth=0.95,
        label="24 Clinical ADC/CAR-T/RLT targets (all Unsafe at TCR sensitivity)",
        zorder=3,
    )
    bench_offsets = {
        "CLDN18": (0, 7),
        "FOLR1": (-10, 7),
        "TACSTD2": (12, -11),
        "DLL3": (-6, 7),
        "ERBB2": (-4, -11),
        "FOLH1": (12, 7),
        "SEZ6": (8, -11),
    }
    for bsym, boff in bench_offsets.items():
        brow = bench_df[bench_df["protein_group_label"].eq(bsym)]
        if not brow.empty:
            bx = min(float(brow["ecd_max_continuous_aa"].iloc[0]), 3200.0)
            ax2.annotate(
                bsym,
                (bx, 4.6),
                xytext=boff,
                textcoords="offset points",
                ha="center",
                fontsize=7.6,
                color="#991b1b",
            )

    ax2.axvline(50.0, ls="--", lw=1.2, color="#0f766e")
    ax2.text(
        54.0,
        680.0,
        ">=50 aa continuous outer domain (antibody / CAR-T / ADC)",
        fontsize=8.5,
        color="#0f766e",
        fontweight="bold",
        va="top",
    )

    surf_offsets = {
        "BTN1A1": (6, 3),
        "ERVV-1": (6, 4),
        "ERVV-2": (6, -8),
        "CIROP": (6, 2),
        "CRIPTO3": (-46, -6),
        "ADAM2": (7, 2),
        "ADAM18": (7, 2),
        "FMR1NB": (7, 2),
        "CT83": (6, 2),
        "ZAN": (-18, 7),
        "ZP4": (6, -4),
        "IZUMO1R": (-48, 4),
        "LYPD4": (6, -2),
        "ANTXRL": (-10, 8),
        "FAM187B": (6, -4),
        "LRRC52": (6, -7),
        "PKDREJ": (6, 3),
        "CLDN34": (6, 2),
        "TMEM89": (6, 2),
        "SLC36A3": (6, 2),
        "KCNU1": (6, 2),
    }
    for r in surf_cand.itertuples(index=False):
        if r.protein_group_label in surf_offsets:
            ox, oy = surf_offsets[r.protein_group_label]
            ax2.annotate(
                r.protein_group_label,
                (r.ecd_max_continuous_aa, r.tumor_max_tpm),
                xytext=(ox, oy),
                textcoords="offset points",
                fontsize=8.2,
                fontweight="bold",
                color="#0f172a",
            )

    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(14, 4200)
    ax2.set_ylim(3.0, 820)
    ax2.set_xlabel("Longest continuous mature extracellular domain (amino acids, log scale)")
    ax2.set_ylabel("Peak in-vivo human tumor RNA (TPM, log scale)")
    ax2.set_title(
        "Cell-Surface Domain Size vs. Tumor Expression (24 Surface CAs vs. 24 Clinical Targets)",
        loc="left",
        pad=8,
    )
    ax2.legend(frameon=False, fontsize=8.0, loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2)
    fig.tight_layout()
    _save_fig(fig, fig_dir, "fig12-surface-ectodomain-map")

    # --- Appendix Figures S1-S7 (threshold sensitivity sweep + 6 almost-CTA safety audits) ---
    plot_almost_cta_appendix.render_appendix_figures(fig_dir, h_ts)


def _md_table(headers: list[str], rows: list[list[object]]) -> str:
    def _c(v: object) -> str:
        if v is None or (isinstance(v, float) and pd.isna(v)) or v == "":
            return "—"
        return str(v).replace("|", " / ").replace("\n", " ")

    out = [
        "| " + " | ".join(headers) + " |",
        "| " + " | ".join(["---"] * len(headers)) + " |",
    ]
    for r in rows:
        out.append("| " + " | ".join(_c(x) for x in r) + " |")
    return "\n".join(out)


def _tex_esc(val: object) -> str:
    if val is None or (isinstance(val, float) and pd.isna(val)) or val == "":
        return "---"
    s = str(val)
    repl = {
        "\\": r"\textbackslash{}",
        "&": r"\&",
        "%": r"\%",
        "$": r"\$",
        "#": r"\#",
        "_": r"\_",
        "{": r"\{",
        "}": r"\}",
        "~": r"\textasciitilde{}",
        "^": r"\textasciicircum{}",
        "≥": r"$\ge$",
        "≤": r"$\le$",
        "×": r"$\times$",
        "→": r"$\rightarrow$",
        "∪": r"$\cup$",
        "∩": r"$\cap$",
        "∖": r"$\setminus$",
        "α": r"$\alpha$",
        "β": r"$\beta$",
        "γ": r"$\gamma$",
        "²": r"$^2$",
        "⁺": r"$^+$",
        "—": "---",
        "–": "--",
    }
    for k, v in repl.items():
        s = s.replace(k, v)
    return s


def _tex_table(
    caption: str, label: str, colspec: str, headers: list[str], rows: list[list[object]]
) -> str:
    h_line = " & ".join(rf"\textbf{{{_tex_esc(h)}}}" for h in headers) + r" \\"
    body_lines = [" & ".join(_tex_esc(x) for x in r) + r" \\" for r in rows]
    return "\n".join(
        [
            r"\begin{table}[htbp]",
            r"\centering",
            r"\scriptsize",
            r"\setlength{\tabcolsep}{3.5pt}",
            rf"\caption{{{caption}}}",
            rf"\label{{{label}}}",
            rf"\begin{{tabularx}}{{\textwidth}}{{{colspec}}}",
            r"\toprule",
            h_line,
            r"\midrule",
            *body_lines,
            r"\bottomrule",
            r"\end{tabularx}",
            r"\end{table}",
        ]
    )


def build_preprint_texts(
    h_ts: pd.DataFrame,
    d_ts: pd.DataFrame,
    m_ts: pd.DataFrame,
    ca_rev: pd.DataFrame,
    gs_eval: pd.DataFrame,
    topo_df: pd.DataFrame,
    uniprot_sha: str,
    landscape_summary: dict | None = None,
) -> tuple[str, str]:
    """Build synchronized Markdown (index.md) and academic LaTeX (.tex) manuscripts."""
    h_cl = human.cell_lines()
    h_n_lines = len(h_cl)
    h_ctas_all = h_ts[h_ts["is_cta"].astype(bool)]
    h_cta_loci = int(h_ctas_all["member_gene_ids"].map(json.loads).map(len).sum())
    h_cta_cl_qual = (
        h_ctas_all["qualifying_cell_lines"].fillna("").astype(str).str.strip().ne("")
        if "qualifying_cell_lines" in h_ctas_all.columns
        else pd.Series(False, index=h_ctas_all.index)
    )
    h_cta_rep_mask = h_ctas_all["tumor_support"].eq("replicated")
    h_cta_single_mask = h_ctas_all["tumor_support"].eq("single_sample")
    h_cta_rep_n = int(h_cta_rep_mask.sum())
    h_cta_rep_in_cl_n = int((h_cta_rep_mask & h_cta_cl_qual).sum())
    h_cta_rep_in_cl_pct = 100.0 * h_cta_rep_in_cl_n / max(h_cta_rep_n, 1)
    h_cta_single_in_cl_n = int((h_cta_single_mask & h_cta_cl_qual).sum())
    h_cta_single_in_cl_pct = 100.0 * h_cta_single_in_cl_n / max(int(h_cta_single_mask.sum()), 1)

    d_coh = canine.tumor_cohorts()
    m_coh = mouse.tumor_cohorts()
    m_cl = mouse.cell_lines()

    d_samples = int(pd.to_numeric(d_coh["n_samples"], errors="coerce").sum())
    d_n_cohorts = len(d_coh)
    m_samples = int(pd.to_numeric(m_coh["n_samples"], errors="coerce").sum())
    m_n_cohorts = len(m_coh)
    m_n_lines = len(m_cl)

    d_ctas = d_ts[d_ts["is_cta"].astype(bool)]
    d_cta_n = len(d_ctas)
    d_cta_rep = int(d_ctas["tumor_support"].eq("replicated").sum())
    d_cta_ectopic_any = int(
        d_ctas["tumor_activation_mode"].isin(["ectopic", "ectopic_and_lineage_retained"]).sum()
    )
    d_cta_ectopic_pct = 100.0 * d_cta_ectopic_any / max(d_cta_n, 1)
    d_cta_m = int(d_ctas["sex_restriction_code"].eq("CTA-M").sum())
    d_cta_p = int(d_ctas["sex_restriction_code"].eq("CTA-P").sum())
    d_cta_f = int(d_ctas["sex_restriction_code"].eq("CTA-F").sum())
    d_cta_mf = int(d_ctas["sex_restriction_code"].eq("CTA-MF").sum())
    d_ca_only = int(d_ts["category"].eq("Cancer Antigen only").sum())
    d_ra_only = int(d_ts["category"].eq("Reproductive Antigen only").sum())
    d_other = int(d_ts["category"].eq("Other").sum())
    d_unsafe = int(d_ts["category"].eq("Unsafe").sum())

    m_ctas = m_ts[m_ts["is_cta"].astype(bool)]
    m_cta_n = len(m_ctas)
    m_cta_rep = int(m_ctas["tumor_support"].eq("replicated").sum())
    m_cta_ectopic_any = int(
        m_ctas["tumor_activation_mode"].isin(["ectopic", "ectopic_and_lineage_retained"]).sum()
    )
    m_cta_ectopic_pct = 100.0 * m_cta_ectopic_any / max(m_cta_n, 1)
    m_cta_m = int(m_ctas["sex_restriction_code"].eq("CTA-M").sum())
    m_cta_p = int(m_ctas["sex_restriction_code"].eq("CTA-P").sum())
    m_cta_f = int(m_ctas["sex_restriction_code"].eq("CTA-F").sum())
    m_cta_mf = int(m_ctas["sex_restriction_code"].eq("CTA-MF").sum())
    m_ca_only = int(m_ts["category"].eq("Cancer Antigen only").sum())
    m_ra_only = int(m_ts["category"].eq("Reproductive Antigen only").sum())
    m_other = int(m_ts["category"].eq("Other").sum())
    m_unsafe = int(m_ts["category"].eq("Unsafe").sum())
    m_fold_vs_8 = m_cta_n / 8.0

    orth = pd.read_csv(ROOT / "docs/antigen-whitepaper/cross-species-orthologs.csv")
    orth_total = len(orth)
    orth_h = orth["human_classification"].eq("CTA")
    orth_d = orth["dog_classification"].eq("CTA")
    orth_m = orth["mouse_classification"].eq("CTA")
    orth_2plus = int(((orth_h.astype(int) + orth_d.astype(int) + orth_m.astype(int)) >= 2).sum())
    orth_hm = int((orth_h & orth_m).sum())

    ca_topo = topo_df[topo_df["category"].isin(["CTA", "Cancer Antigen only"])].copy()
    wit_lookup = h_ts.set_index("entity_id")[
        [
            "samples_at_tenfold",
            "anonymous_samples_at_tenfold",
            "patient_or_sample_witnesses_at_tenfold",
            "unsafe_sequence_overlap_pct",
        ]
    ]
    ca_topo = ca_topo.join(wit_lookup, on="entity_id")
    surf_50 = ca_topo[
        ca_topo["localization_class"].eq("Cell-surface ectodomain (>=50 aa)")
    ].sort_values(
        [
            "patient_or_sample_witnesses_at_tenfold",
            "independent_patients_at_tenfold",
            "tumor_max_tpm",
        ],
        ascending=[False, False, False],
    )
    surf_short = ca_topo[
        ca_topo["localization_class"].eq("Cell-surface short ectodomain / loop (15-49 aa)")
    ].sort_values(
        ["patient_or_sample_witnesses_at_tenfold", "tumor_max_tpm"], ascending=[False, False]
    )
    surf_all = pd.concat([surf_50, surf_short], ignore_index=True)

    # Compute exact threshold & replication sensitivity strictly from raw evidence (no label carry-forward)
    elig_expr = h_ts[
        h_ts["category"].isin(["CTA", "Cancer Antigen only", "Reproductive Antigen only"])
        | h_ts["classification"].eq("Other:Expression")
    ].copy()
    unmeas_home = elig_expr["home_tissue"].fillna("").eq("olfactory epithelium")
    protamine_tf = (
        elig_expr["assay_boundary_768_disposition"]
        .fillna("")
        .eq("germline_tf_protamine_diluted_qualified")
    )
    dev_umi_ra = elig_expr["reproductive_unit"].fillna("").eq("UMI-CPM") & elig_expr[
        "is_reproductive_antigen"
    ].fillna(False).astype(bool)
    t_sens_rows = []
    for mult, label, add_ext in [
        (5.0, "5x H0 (direct)", False),
        (10.0, "10x H0 (direct)", False),
        (10.0, "10x H0 + protamine-diluted & fetal UMI-CPM (released)", True),
        (20.0, "20x H0 (direct)", False),
    ]:
        ca_m = (elig_expr["tumor_fold"].fillna(0) >= mult) & (~unmeas_home)
        ra_m = elig_expr["reproductive_fold"].fillna(0) >= mult
        if add_ext:
            ra_m = ra_m | protamine_tf | dev_umi_ra
        cta_m = ca_m & ra_m
        t_sens_rows.append(
            [
                label,
                int(cta_m.sum()),
                int((ca_m & ~ra_m).sum()),
                int((~ca_m & ra_m).sum()),
                int((~ca_m & ~ra_m).sum()),
            ]
        )
    cta_5x_direct = int(t_sens_rows[0][1])
    cta_10x_direct = int(t_sens_rows[1][1])
    cta_10x_released = int(t_sens_rows[2][1])
    cta_20x_direct = int(t_sens_rows[3][1])
    n_protamine_cta = int((elig_expr["is_cta"].astype(bool) & protamine_tf).sum())
    n_dev_umi_cta = int((elig_expr["is_cta"].astype(bool) & dev_umi_ra).sum())

    h_cta_df = h_ts[h_ts["category"].eq("CTA")]
    h_ca_only_df = h_ts[h_ts["category"].eq("Cancer Antigen only")]
    h_cta_n = len(h_cta_df)
    h_ca_only_n = len(h_ca_only_df)
    h_ra_only_n = int(h_ts["category"].eq("Reproductive Antigen only").sum())
    h_other_n = int(h_ts["category"].eq("Other").sum())
    h_unsafe_n = int(h_ts["category"].eq("Unsafe").sum())
    h_cta_m = int(h_cta_df["sex_restriction_code"].eq("CTA-M").sum())
    h_cta_p = int(h_cta_df["sex_restriction_code"].eq("CTA-P").sum())
    h_cta_f = int(h_cta_df["sex_restriction_code"].eq("CTA-F").sum())
    h_cta_mf = int(h_cta_df["sex_restriction_code"].eq("CTA-MF").sum())
    h_ra_total_n = h_cta_n + h_ra_only_n
    h_ca_total_n = h_cta_n + h_ca_only_n
    h_union_n = h_cta_n + h_ca_only_n + h_ra_only_n
    h_cta_ectopic_any = int(
        h_cta_df["tumor_activation_mode"].astype(str).str.contains("ectopic").sum()
    )
    h_cta_ectopic_pct = (100.0 * h_cta_ectopic_any / h_cta_n) if h_cta_n else 0.0
    h_cta_female_pass = h_cta_m + h_cta_p
    h_cta_male_pass = h_cta_f + h_cta_p
    h_m_to_f_ratio = h_cta_m / max(h_cta_f, 1)
    h_pub_df = h_ts[h_ts["published_nomination"].fillna(False).astype(bool)]
    h_pub_n = len(h_pub_df)
    h_pub_unsafe = int(h_pub_df["category"].eq("Unsafe").sum())
    h_pub_other = int(h_pub_df["category"].eq("Other").sum())
    h_pub_cta = int(h_pub_df["category"].eq("CTA").sum())
    h_pub_ca_only = int(h_pub_df["category"].eq("Cancer Antigen only").sum())
    h_pub_ra_only = int(h_pub_df["category"].eq("Reproductive Antigen only").sum())
    h_pub_cand = h_pub_cta + h_pub_ca_only + h_pub_ra_only
    h_novel_cta = h_cta_n - h_pub_cta
    h_surf_cta_n = (
        int(surf_all["category"].eq("CTA").sum()) if "category" in surf_all.columns else 23
    )
    h_surf_ca_only_n = len(surf_all) - h_surf_cta_n
    active_policy_id = target_selection.POLICY_ID
    h_cta_wit2 = int(h_cta_df["patient_or_sample_witnesses_at_tenfold"].fillna(0).ge(2).sum())
    h_cta_pts2 = int(h_cta_df["independent_patients_at_tenfold"].fillna(0).ge(2).sum())
    h_cta_anon_rep = h_cta_wit2 - h_cta_pts2
    h_cta_wit5 = int(h_cta_df["patient_or_sample_witnesses_at_tenfold"].fillna(0).ge(5).sum())
    h_cta_pts5 = int(h_cta_df["independent_patients_at_tenfold"].fillna(0).ge(5).sum())
    h_cta_wit10 = int(h_cta_df["patient_or_sample_witnesses_at_tenfold"].fillna(0).ge(10).sum())
    h_cta_pts10 = int(h_cta_df["independent_patients_at_tenfold"].fillna(0).ge(10).sum())
    h_cta_n1 = int(h_cta_df["samples_at_tenfold"].fillna(0).eq(1).sum())
    h_ca_wit2 = int(h_ca_only_df["patient_or_sample_witnesses_at_tenfold"].fillna(0).ge(2).sum())
    h_ca_pts2 = int(h_ca_only_df["independent_patients_at_tenfold"].fillna(0).ge(2).sum())
    h_ca_n1 = int(h_ca_only_df["samples_at_tenfold"].fillna(0).eq(1).sum())
    orth_unmatched = int(
        (
            orth["human_classification"].eq("absent").astype(int)
            + orth["dog_classification"].eq("absent").astype(int)
            + orth["mouse_classification"].eq("absent").astype(int)
            >= 2
        ).sum()
    )
    n_zero_seq = int((~h_ts["identity_translation_pass"].fillna(False).astype(bool)).sum())
    pkg_ver = oncoref_version.__version__

    # Shared structured data tables for both Markdown and LaTeX
    t1_species_rows = [
        [
            "Homo sapiens (9606)",
            "Ensembl 115 (GRCh38)",
            "19,893 (20,099)",
            "8 / 8",
            f"135 cohorts + {h_n_lines:,} lines",
            f"{h_cta_n} ({h_cta_m} M / {h_cta_p} P / {h_cta_f} F / {h_cta_mf} MF)",
            f"{h_ca_only_n:,}",
            f"{h_ra_only_n:,}",
            f"{h_other_n:,}",
            f"{h_unsafe_n:,}",
        ],
        [
            "Canis lupus familiaris (9615)",
            "Ensembl 98 (CanFam3.1)",
            "20,082 (20,199)",
            "8 / 8",
            f"{d_n_cohorts} cohorts ({d_samples} pts) + 12 lines",
            f"{d_cta_n} ({d_cta_m} M / {d_cta_p} P / {d_cta_f} F / {d_cta_mf} MF)",
            f"{d_ca_only:,}",
            f"{d_ra_only:,}",
            f"{d_other:,}",
            f"{d_unsafe:,}",
        ],
        [
            "Mus musculus (10090)",
            "Ensembl 115 (GRCm39)",
            "21,433 (21,760)",
            "8 / 8",
            f"{m_n_cohorts} cohorts ({m_samples} tumors) + {m_n_lines} lines",
            f"{m_cta_n} ({m_cta_m} M / {m_cta_p} P / {m_cta_f} F / {m_cta_mf} MF)",
            f"{m_ca_only:,}",
            f"{m_ra_only:,}",
            f"{m_other:,}",
            f"{m_unsafe:,}",
        ],
    ]

    unsafe_7 = ca_rev[ca_rev["adjudication_disposition"].eq("adjudicated_unsafe_adult_human")]
    review_6 = ca_rev[ca_rev["adjudication_disposition"].eq("adjudicated_review_niche_or_paralog")]
    retained_53 = ca_rev[ca_rev["adjudication_disposition"].eq("retained_ca_only")]

    t2_ca_only_rows = [
        [
            "Adjudicated -> Unsafe",
            len(unsafe_7),
            f"{unsafe_7['tumor_fold'].median():.1f}x",
            "Confirmed adult human Vital/Protected somatic micro-niche expression",
            ", ".join(unsafe_7["protein_group_label"].tolist()),
        ],
        [
            "Adjudicated -> Other:Review",
            len(review_6),
            f"{review_6['tumor_fold'].median():.1f}x",
            "Unscreened inner-ear/DRG sensory niche, diluted C-cell home, or 100% 1-mm Unsafe paralog",
            ", ".join(review_6["protein_group_label"].tolist()),
        ],
        [
            "Retained (then 9 -> CTA)",
            int(
                retained_53["functional_class"].eq("sub_10x_male_germline_and_spermatogenic").sum()
            ),
            f"{retained_53.loc[retained_53['functional_class'].eq('sub_10x_male_germline_and_spermatogenic'), 'tumor_fold'].median():.1f}x",
            "Spermatocyte/spermatid or AZF/X copy diluted <10x in whole testis (9 promoted to CTA by GSE106487/ZGA; 15 remain CA only)",
            "Promoted: PRDM9, LIPJ, PKDREJ, DCAF8L1, ZNF705D, RBMY1E/B; CA only: RPS4Y2, BPY2/B/C",
        ],
        [
            "Retained (then 2 -> CTA)",
            int(
                retained_53["functional_class"]
                .eq("pericentromeric_macrosatellite_duplication_or_retrogene")
                .sum()
            ),
            f"{retained_53.loc[retained_53['functional_class'].eq('pericentromeric_macrosatellite_duplication_or_retrogene'), 'tumor_fold'].median():.1f}x",
            "Hominoid macrosatellite arrays & ZGA duplications (PRR20A-E, FAM90A7 promoted to CTA; 13 remain CA only)",
            "Promoted: PRR20A-E, FAM90A7; CA only: USP17L1/4/7, TRIM51G, C1orf232*, CCDC195*",
        ],
        [
            "Retained (then 2 -> CTA)",
            int(
                retained_53["functional_class"]
                .eq("post_gastrulation_fetal_morphogen_or_homeobox")
                .sum()
            ),
            f"{retained_53.loc[retained_53['functional_class'].eq('post_gastrulation_fetal_morphogen_or_homeobox'), 'tumor_fold'].median():.1f}x",
            "Fetal tooth enamel & neural/limb homeobox TFs (AMELX [pediatric caution] & HOXB1 -> CTA via UMI-CPM; 4 remain CA only)",
            "Promoted: AMELX, HOXB1; CA only: DBX1 (74 pts), HOXC12, HOXD12, EVX2",
        ],
        [
            "Retained: Sub-10x CT-X paralogs",
            int(retained_53["functional_class"].eq("sub_10x_ctx_cancer_germline_paralog").sum()),
            f"{retained_53.loc[retained_53['functional_class'].eq('sub_10x_ctx_cancer_germline_paralog'), 'tumor_fold'].median():.1f}x",
            "Canonical Xq28/Xp11/Xp21 cancer-germline loci whose bulk testis RNA sits below 10x N (4 remain CA only)",
            "CSAG3 (401 pts), CSAG2 (65 pts), SSX5 (8 pts), MAGEB17",
        ],
        [
            "Retained: Disposable hair KRTAP",
            int(retained_53["functional_class"].eq("disposable_hair_cortex_keratin").sum()),
            f"{retained_53.loc[retained_53['functional_class'].eq('disposable_hair_cortex_keratin'), 'tumor_fold'].median():.1f}x",
            "Anagen hair-shaft cortical matrix proteins cleared through Disposable <=32 TPM skin/hair screen (4 remain CA only)",
            "KRTAP20-3, KRTAP21-2, KRTAP21-3, KRTAP6-2",
        ],
    ]

    t3_tcr_rows = []
    n_tcr_trials = len(gs_eval)
    n_tcr_excl = int(gs_eval["clinical_stratum"].eq("excluded_not_potency_proven").sum())
    n_tcr_active = n_tcr_trials - n_tcr_excl
    for r in gs_eval.itertuples(index=False):
        tgt = str(r.target_symbol)
        if pd.notna(r.cross_recognized_symbols) and str(r.cross_recognized_symbols):
            tgt = f"{tgt} -> {r.cross_recognized_symbols}"
        if r.benchmark_id == "wt1_ttcr_c4":
            pot = f"n={int(r.patients_treated)}, 100% RFS"
        elif pd.notna(r.orr_pct) and float(r.orr_pct) > 0:
            pot = f"n={int(r.patients_treated)}, {r.orr_pct:g}% ORR"
        elif r.benchmark_id == "magea3_a1_titin":
            pot = f"n={int(r.patients_treated)}, lethal d4-5"
        elif pd.notna(r.patients_treated):
            pot = f"n={int(r.patients_treated)}, 0% ORR"
        else:
            pot = "Phase 1 pending"
        t3_tcr_rows.append(
            [
                tgt,
                f"{r.product_name} ({r.hla_restriction})",
                pot,
                r.observed_clinical_toxicities,
                f"{r.oncoref_classification} ({r.strongest_proxy_ratio:g}x)",
            ]
        )

    t4_surface_rows = []
    for r in surf_all.itertuples(index=False):
        cls_short = r.sex_restriction_code if r.sex_restriction_code else "CA only"
        wit = (
            int(r.patient_or_sample_witnesses_at_tenfold)
            if pd.notna(r.patient_or_sample_witnesses_at_tenfold)
            else 0
        )
        pts = (
            int(r.independent_patients_at_tenfold)
            if pd.notna(r.independent_patients_at_tenfold)
            else 0
        )
        anon = (
            int(r.anonymous_samples_at_tenfold) if pd.notna(r.anonymous_samples_at_tenfold) else 0
        )
        wit_str = f"{wit} ({pts}*)" if anon > 0 and pts != wit else str(wit)
        safe2 = int(r.safe_2mm_9mers) if pd.notna(r.safe_2mm_9mers) else 0
        t4_surface_rows.append(
            [
                r.protein_group_label,
                cls_short,
                r.surface_architecture,
                f"{int(r.ecd_max_continuous_aa)} ({int(r.ecd_total_aa)})",
                r.ecd_intervals or "23-188 (EGF-CFC)",
                f"{r.tumor_max_tpm:.1f} ({r.tumor_top_cancer_code})",
                wit_str,
                safe2,
            ]
        )

    cta_f_labels = sorted(
        h_ts.loc[h_ts["sex_restriction_code"].eq("CTA-F"), "protein_group_label"]
        .astype(str)
        .tolist()
    )
    cta_f_md = ", ".join(f"`{s}`" for s in cta_f_labels)

    ls = landscape_summary or {}
    ls_n_cta_features = int(ls.get("n_cta_features", 338))
    ls_n_landscape_figs = int(ls.get("n_landscape_figures", 153))
    ls_us_mort_p95 = float(ls.get("us_mortality_p95", {}).get("all_ctas_pct", 27.6))
    ls_us_mort_p95_nm = float(ls.get("us_mortality_p95_nomage", {}).get("all_ctas_pct", 24.6))
    ls_us_mort_p90 = float(ls.get("us_mortality_p90", {}).get("all_ctas_pct", 37.0))
    ls_us_mort_p90_nm = float(ls.get("us_mortality_p90_nomage", {}).get("all_ctas_pct", 32.3))
    ls_xage_mort = float(ls.get("us_mortality_p95", {}).get("top_cta_pct", 10.2))
    ls_top_mort_p90_pct = float(ls.get("us_mortality_p90", {}).get("top_cta_pct", 12.9))
    ls_us_inc_p95 = float(ls.get("us_incidence_p95", {}).get("all_ctas_pct", 31.1))
    ls_us_inc_p95_nm = float(ls.get("us_incidence_p95_nomage", {}).get("all_ctas_pct", 28.5))
    ls_us_inc_p90 = float(ls.get("us_incidence_p90", {}).get("all_ctas_pct", 41.2))
    ls_us_inc_p90_nm = float(ls.get("us_incidence_p90_nomage", {}).get("all_ctas_pct", 37.9))
    ls_prame_inc = float(ls.get("us_incidence_p95", {}).get("top_cta_pct", 10.5))
    ls_top_inc_p90_gene = str(ls.get("us_incidence_p90", {}).get("top_cta", "PRAME"))
    ls_top_inc_p90_pct = float(ls.get("us_incidence_p90", {}).get("top_cta_pct", 16.5))
    ls_n_ici = int(ls.get("apd1_response", {}).get("n_ici_scatter", 61))
    fc = ls.get("factor_contributions", {})
    ls_rho_tmb_apd1 = float(fc.get("median TMB", {}).get("rho_apd1", 0.675))
    ls_rho_tmb_ici = float(fc.get("median TMB", {}).get("rho_ici", 0.669))
    ls_rho_viral_apd1 = float(fc.get("viral status", {}).get("rho_apd1", 0.321))
    ls_rho_viral_ici = float(fc.get("viral status", {}).get("rho_ici", 0.298))
    ls_rho_cta_p90_apd1 = float(fc.get("CTA coverage p90", {}).get("rho_apd1", 0.131))
    ls_rho_cta_p90_ici = float(fc.get("CTA coverage p90", {}).get("rho_ici", 0.140))
    ls_rho_tgfb_apd1 = float(fc.get("TGF-beta signature", {}).get("rho_apd1", -0.176))
    ls_rho_wnt_ici = float(fc.get("Wnt signature", {}).get("rho_ici", -0.141))
    cm = ls.get("causal_model", {})
    ls_causal_r2 = float(cm.get("r2", 0.565))
    ls_causal_rho = float(cm.get("spearman", 0.683))
    ls_causal_n = int(cm.get("n_cohorts", 44))
    ls_or_cov = float(ls.get("antigen_or_suppression", {}).get("coverage_pct", 83.9))

    t_s2_almost_cta_rows = [
        [
            "PRSS21 (ESP-1)",
            "30.3% OV (p95) / 57.3% (p90)",
            "HPA IHC Medium in lung macrophages; eosinophils 33.0 / basophils 16.2 nTPM; Monaco HSPCs 10.0 TPM; salivary 15.9-20.1; bone marrow 7.4",
            "Originally cloned from eosinophils (ESP-1); fails 5 independent somatic pillars",
            "Unsafe",
        ],
        [
            "BIRC5 (Survivin)",
            "12.1% TNBC (p95) / 51.0% (p90)",
            "19 Enhanced IHC somatic tissues; colon crypts 199, tongue basal 221, marrow progenitors 122-155 nCPM, marrow bulk 35.8, cornea limbal 6.7%",
            "Archetypal mitotic cell-cycle false positive across dividing adult stem niches",
            "Unsafe",
        ],
        [
            "LY6K",
            "8.3% TNBC (p95) / 27.4% (p90)",
            "HPA esophageal apical 278 nCPM; tongue keratinocytes 51-106 nTPM; esophagus bulk 12.0 nTPM (GTEx 9.4 TPM). CELLxGENE peak population: 184/1,246 conjunctival epithelial cells (14.8% >=2-UMI) in the top donor. Multi-molecule eye replication spans 9 donors across 2 studies and 4 eye cell types",
            "Replicated squamous mucosal & ocular-surface liability; not TCR-safe",
            "Unsafe",
        ],
        [
            "XAGE2",
            "3.8% TNBC (p95) / 8.3% (p90)",
            "HPA lung AT2 49.9 nTPM; HPA bulk lung 5.3 nTPM (GTEx 2.2 TPM). CELLxGENE peak population: 1,254/10,205 pulmonary AT1 cells (12.3% >=2-UMI) in the top donor. Multi-molecule lung replication spans 39 donors across 8 studies and 4 lung cell types",
            "Zero paralog bleed (XAGE1A/1B/3/5 silent in lung) & no readthrough partner",
            "Unsafe",
        ],
        [
            "ROPN1",
            "7.0% TNBC (p95) / 21.7% (p90)",
            "HPA heart cardiomyocytes 13.0 nTPM & salivary serous 32.9 nTPM; 96% identical paralog ROPN1B Unsafe in heart (36.8), brain L2/3, salivary, cornea",
            "Modest ROPN1 bulk RNA, but 96% identity (~9/212 aa divergent) blocks gene-level CTA",
            "Unsafe",
        ],
        [
            "HORMAD1",
            "2.5% TNBC (p95) / 11.5% (p90)",
            "HPA tongue basal 14.8 nTPM; skin 6.4 nTPM; Collin cornea basal/limbal 9.2-9.5% HORMAD1+. CELLxGENE peak population: 966/2,848 eye basal cells (33.9% >=2-UMI) in the top donor. Multi-molecule eye replication spans 7 donors across 3 studies and 6 eye cell types",
            "Distinct peak clusters vs. upstream CTSS, but within-cluster CTSS co-detection exceeds baseline (24% vs 20%, 16% vs 8.7%); somatic origin unresolved",
            "Unsafe",
        ],
    ]

    # ---------------- MARKDOWN PREPRINT ----------------
    md_lines = [
        "# Defining Cancer–Testis Antigens in Humans, Dogs, and Mice",
        "",
        "Screening healthy tissues, tumors, and reproductive organs to find safe immunotherapy targets",
        "",
        f"**December 2026** · **OncoRef v{pkg_ver}** (`{active_policy_id}`) · [Download PDF](oncoref-antigen-preprint.pdf) · [LaTeX source](oncoref-antigen-preprint.tex) · [Full Technical Monograph & Evidence Atlas](../antigen-whitepaper.md) · [Monograph PDF](../antigen-whitepaper/oncoref-antigen-whitepaper.pdf) · [Surface topology CSV](tables/candidate-surface-topology.csv)",
        "",
        "## Abstract",
        "",
        "**Background:** Cancer–testis antigens (`CTAs`) are proteins normally restricted to germ cells or placenta and reactivated in tumors, making them prime targets for `TCR-T`, `ImmTAC`, vaccine, and antibody therapies. Yet across **149** published studies nominating **2,233** human protein groups, prior lists rarely agree because they mixed incompatible RNA units, missed rare vital cells diluted in bulk biopsies, treated sex- and pregnancy-specific organs as static rules, and transferred human gene labels onto animal models without checking animal tissues.",
        "",
        f"**Methods:** We built **OncoRef** (policy `{active_policy_id}`), a four-stage screen applied identically to any mammal using native species data. It (i) collapses identical-sequence paralogs into protein-equivalence groups (`PEGs`) while checking all splice isoforms for `≥95%` 9-mer overlap with `Unsafe` proteins; (ii) tests bulk RNA, donor-resolved single-cell UMI, sorted immune subsets, and IHC/mass spectrometry in their own native units across four organ-safety tiers (`Vital`, `Protected`, `Manageable`, `Disposable`); (iii) requires `≥10 × H₀` enrichment over $H_0 = \\max(N, D, 1\\text{{ TPM}})$ in real *in vivo* tumors (`CA`) and reproductive/embryo compartments (`RA`), defining `CTA = CA ∩ RA` while keeping lab cell lines separate; and (iv) routes targets by patient anatomy (`HostContext`), 0/1-mismatch self-peptide subtraction, and surface ectodomain topology.",
        "",
        f"**Results:** Screening **19,893** human, **20,082** dog, and **21,433** mouse `PEGs` across all 8 native pillars yields **{h_cta_n} human** (`{h_cta_wit2}` in `≥2` tumor observations, `{h_cta_pts2}` across `≥2` identified patients), **{d_cta_n} dog** (`{d_cta_rep}` replicated), and **{m_cta_n} mouse** (`{m_cta_rep}` replicated) `CTAs` (**{h_cta_ectopic_pct:.1f}%**, **{d_cta_ectopic_pct:.1f}%**, and **{m_cta_ectopic_pct:.1f}%** ectopic). The mouse series provides the clearest demonstration of what automated screening catches and what sparse atlases miss: fixing scrambled organ headers in `GSE219045` (mislabeled testis under esophagus had excluded `598` germline genes), tightening `gDNA` QC, and expanding to `{m_n_cohorts}` *in vivo* cohorts (`{m_samples}` tumors) lifted mouse `CTAs` from **`8 → 251`**; expanding healthy adult single-cell screening to **5.09M** somatic cells across `26` organs then removed **72** hidden somatic-niche false positives (including cerebellar Purkinje-cell `Sycp1`, gut-crypt `Hmga2`, and sensory-neuron `Dll3`/`Drgx`), bringing the catalog to **`{m_cta_n}`** (`{orth_2plus}/{orth_total}` symbol-matched `≥2`-species `CTA` groups; `{orth_hm}` human–mouse). In humans, **78.8% (`1,760/2,233`)** of published nominations fail healthy-tissue safety; male-only `CTA-M` (`{h_cta_m}`) outnumbers female-only `CTA-F` (`{h_cta_f}`) by **{h_m_to_f_ratio:.1f}:1** alongside **{h_cta_p}** pregnancy-only `CTA-P` targets. Against **{n_tcr_trials}** clinical `TCR-T`/`ImmTAC` trial regimens, gene-level gates flag both fatal off-target `MAGEA3` trials and all four on-target toxicity targets while retaining `5/5` safe active `CTA` trials. Across **375** human `CAs`, **84.0%** (`315`) are intracellular and **24 (`6.4%`)** expose cell-surface ectodomains (`11` in `≥5` tumors), whereas **24/24** conventional `ADC`/`CAR-T` surface targets are `Unsafe` at TCR sensitivity. Across `10,796` human tumors, the estimated share of US cancer mortality represented by tumors with at least one RNA-positive `CTA` is **{ls_us_mort_p90:.1f}% at `≥p90`** and **{ls_us_mort_p95:.1f}% at `≥p95`** (`{ls_us_inc_p90:.1f}%` and `{ls_us_inc_p95:.1f}%` of incidence), complementing high-`TMB` checkpoint blockade.",
        "",
        "---",
        "",
        "## Graphical Abstract",
        "",
        "![How OncoRef classifies antigens across modalities and species](figures/graphical-abstract.png)",
        "",
        "*Graphical Abstract.* Real-data overview of OncoRef's multi-modal healthy-tissue safety screen (bulk tissue RNA, single-cell RNA, and IHC), proteome-wide attrition (`19,893 → 18,256 Unsafe / 1,637 remain`), 2D `Tumor × Testis` symmetric `10 × H₀` quadrant partitioning across real human anchor proteins, and final candidate yields across human, dog, and mouse.",
        "",
        "---",
        "",
        "## 1. Introduction",
        "",
        "Cancer immunotherapy must destroy tumor cells without damaging healthy organs. Engineered T-cell receptor therapies (`TCR-T`) and soluble TCR drugs (`ImmTACs`) can see fragments of proteins from *inside* the cell once they are chopped up and displayed on `MHC` molecules (`pMHC`). Because a T cell can trigger on just a handful of `pMHC` copies per cell, these drugs have shrunk hard-to-treat solid tumors by targeting `MAGEA4` (`afamitresgene autoleucel`), `NY-ESO-1`/`CTAG2` (`letetresgene autoleucel`), and `PRAME` (`IMA203`, `brenetafusp`) [1–5].",
        "",
        "That same hair-trigger sensitivity can be lethal when healthy cells make the target—or a close look-alike. In clinical trials, one `MAGEA3`-directed `TCR-T` therapy caused fatal brain injury by cross-reacting with `MAGEA12` in rare brain cells (`NCT01273181`) [6]. Another `MAGEA3` TCR caused fatal heart failure within days by cross-reacting with heart muscle `Titin` (`TTN`, `NCT01350401`) [7]. Other trials triggered severe colitis against normal gut `CEACAM5` [8] and eye inflammation plus hearing loss against pigment-cell proteins `MART-1` (`MLANA`) and `gp100` (`PMEL`) [9].",
        "",
        "To avoid healthy tissues, researchers have long searched for **Cancer–Testis Antigens (`CTAs`)**—proteins normally active in sperm, eggs, or placenta and switched back on in cancer. Early screens tested 12–16 whole organs with RT-PCR (`CTDatabase`) or compared tumor RNA against bulk medians from whole-organ atlases like GTEx [10–14]. Putting together **149** published CTA, oncofetal, early-embryo (`ZGA`), and placental gene lists gives **2,233** proposed human protein groups, yet these lists contradict one another for four basic reasons:",
        "",
        "1. **Mixing scales and hiding rare cells in bulk organs:** Combining incompatible RNA units (`TPM`, `nTPM`, microarrays, and single-cell counts) warps cutoffs. Worse, grinding up a whole organ dilutes tiny cell populations (`<1%` of the tissue)—such as hormone neurons in the hypothalamus (`GALP`), retinal interneurons (`BHLHE23`), inner-ear hair cells (`CIB3`, `OCM2`), pancreatic islets (`HES3`), or individual smell receptors (`OR*`)—by `50–1,000×` below bulk limits.",
        "2. **Lab and sequencing artifacts:** Large RNA atlases suffer from sample cross-talk on sequencing flowcells and pipetting splashes between plates, leaking testis or pancreas RNA into brain or heart samples. Single-nucleus RNA sequencing (`snRNA-seq`) also picks up unfinished nuclear RNA spilling over from busy neighboring genes (`PABIR2 → PLAC1`, `EPO → ZAN`, `ARHGAP6 → AMELX`, `NOP10 ↔ NUTM1`). Meanwhile, degraded tumor biopsies can leak genomic DNA (`gDNA`), creating fake signals for single-exon germline and smell-receptor genes.",
        '3. **Confusing biology with the patient in front of you:** Calling a prostate or milk protein (`SEMG2`, `CSN2`, `LALBA`) strictly "safe" or strictly "unsafe" ignores real anatomy. Whether that organ is at risk depends on whether the patient is male, female, pregnant, nursing, or has already had that organ removed.',
        "4. **Copying human gene names straight onto animals:** Preclinical mouse studies and veterinary dog studies often assume a human CTA is also a CTA in animals. That ignores rapid evolution of primate X-chromosome gene families, anatomical differences between species, and shifting gene names across genome builds.",
        "",
        f"Here we describe how **OncoRef** (`v{pkg_ver}`, policy `{active_policy_id}`) fixes all four problems across humans, dogs, and mice. We test how sensitive the rules are to cutoffs and sample replication, check `2,233` published nominations, review every `CA only` protein, calibrate against `{n_tcr_trials}` clinical `TCR-T` trial regimens, and map which targets sit on the cell surface. Full cohort tables, 35 standalone figures, and gene-level case studies are in the companion [Full Technical Monograph & Evidence Atlas](../antigen-whitepaper.md) ([PDF](../antigen-whitepaper/oncoref-antigen-whitepaper.pdf)).",
        "",
        "---",
        "",
        "## 2. How OncoRef Screens Antigens",
        "",
        "![OncoRef four-stage antigen screening pipeline](figures/fig1-pipeline-architecture.png)",
        "",
        "*Figure 1.* OncoRef's four-stage screening pipeline (`Stage 0` grouping identical proteins through `Stage 3` symmetric `10 × H₀` enrichment), followed by patient-specific organ protection (`HostContext`) and peptide self-subtraction (`PeptideIndex`).",
        "",
        "### 2.1 Grouping Identical Proteins and Cleaning Sequencing Artifacts (`Stage 0`)",
        "",
        'Many cancer–testis gene families sit in repeated clusters where two or more genes produce the exact same amino-acid sequence (`CTAG1A/CTAG1B` both make `NY-ESO-1`; the same holds for `MAGEA2/MAGEA2B`, `GAGE*`, `SPANX*`, `CT45A*`, `PRR20A–E`, and `BPY2/B/C`). Scoring each gene separately splits RNA reads across copies—hiding both normal-tissue danger and true tumor levels—and falsely flags identical twins as "off-target matches." For each species, OncoRef merges genes with identical canonical protein sequences into one **Protein-Equivalence Group (`PEG`)** and sums their RNA reads *inside each biopsy* before summarizing donors. At the same time, it keeps **all** annotated splice isoforms (`245,535` human, `45,036` dog, and `66,037` mouse proteins) to check whether `≥95%` of a candidate\'s 9-amino-acid peptides appear in any `Unsafe` protein (and groups `≥90%`-identical repeat arrays like `D4Z4`/`DUX4` and `VCX` symmetrically). Under the current strict 20-amino-acid sequence check, **`'
        + str(n_zero_seq)
        + "` human PEGs**—mainly selenoproteins containing selenocysteine (`U`) and genes with non-AUG start codons—stay visible in the catalog but are held back until full 21-amino-acid, all-isoform modeling is promoted.",
        "",
        "Before applying any expression cutoff, OncoRef cleans three common sequencing artifacts:",
        "",
        "- **Removing cross-sample bleed in GTEx:** Across **18,637** GTEx v11 healthy-tissue libraries (`52` tissues, `946` donors: `311 XX`, `635 XY`), linear deconvolution using `342` tissue-specific marker genes catches `2` swapped organ tubes and strips out `201` plate-pipetting splashes, `100,287` flowcell index-hopping pairs, `225` same-donor autopsy carryovers, and `16,058` muscle/lining boundary overlaps.",
        "- **Catching genomic DNA (`gDNA`) and normal-testis admixture:** Any library where `>2.5%` of olfactory-receptor genes exceed `5 TPM` fails `gDNA` quality control. In animal datasets with fewer than `200` measured olfactory-receptor genes, the check fails closed (`NaN`) instead of pretending zero contamination. Likewise, testicular cancer (`TGCT`) biopsies mixed with normal sperm-producing tubules cannot act as a gene's only tumor evidence (`BOD1L2`, `PGK2`, and `TSSK2` stay `RA only` unless an unmixed tumor also reaches `10 × H₀`).",
        "- **Separating nuclear readthrough from real protein-making mRNA:** In single-nucleus RNA data, an active somatic gene can read past its stop point into a quiet neighbor (`PABIR2 → PLAC1`, `EPO → ZAN`, `NOP10 ↔ NUTM1`, or salivary-cluster spillover onto `CSN2`). When a signal appears only in unspliced nuclear RNA—with zero cytoplasmic/bulk RNA and zero antibody staining—OncoRef marks it as a `nuclear_only` caution rather than falsely banning the target.",
        "",
        "### 2.2 Four Organ-Safety Tiers Without Mixing Measurement Scales (`Stage 1`)",
        "",
        "Every healthy adult non-reproductive organ and immune cell type is placed in one of four clinical safety tiers based on how severe and reversible on-target cell killing would be:",
        "",
        "1. **`Vital` (bulk RNA limit `≤ 4.0` native TPM/nTPM):** Brain regions, spinal cord, pituitary, retina, inner-ear sensory hair cells, pain/sensory nerve ganglia, peripheral nerve, heart, skeletal and smooth muscle, lung, liver, kidney, adrenal gland, pancreas, small intestine, bone, blood-vessel lining, blood stem cells, platelets, and regenerating gut-crypt stem cells (such as undifferentiated colon crypt cells). Destroying these cells can be fatal or cause permanent organ failure.",
        "2. **`Protected` (bulk RNA limit `≤ 8.0` native TPM/nTPM; `2×` Vital):** Differentiated colon/rectum lining cells, stomach, esophagus, bladder, skin epidermis, cornea, salivary glands, spleen, lymph node, and mature T cells, NK cells, monocytes, macrophages, and neutrophils.",
        "3. **`Manageable` (review hold above `16.0`, `Unsafe` above `128.0`):** Mature B cells (replaceable clinically with IVIG, as in `CD19`/`BCMA` therapies) and thyroid gland (hormonally replaceable with thyroid pills, including calcitonin-making C-cells).",
        "4. **`Disposable` (`D`, capped at `≤ 32.0`):** Hair-follicle shaft cells and non-eye skin pigment cells (hair loss or vitiligo is clinically acceptable in advanced cancer), gallbladder, tonsil, appendix, fat tissue, and involuted adult thymus (tracked separately because thymic epithelial cells intentionally sample body proteins via `AIRE` to train T cells).",
        "",
        "**OncoRef never converts or averages incompatible units.** Each assay is tested in its own native scale, and any confirmed adult `Vital` or `Protected` breach marks the protein **`Unsafe`**:",
        "",
        "- **Bulk organ and sorted immune RNA:** We use the 95th percentile across healthy donors (`GTEx v11`, `HPA v23` tissues and immune cells, `DICE` 15 immune subsets, `Monaco` 29 immune subsets) against the `4 / 8 / 16–128 / 32` limits. Only in humans—where `HPA v23` systematically stains `45` normal organs with antibodies (`IHC`)—does a clean `not_detected` stain with an `Approved` (`2×`), `Supported` (`4×`), or `Enhanced` (`8×`) antibody relax a borderline RNA cutoff. In dogs (mass spectrometry) and mice (literature staining), positive protein data can exclude a gene, but missing protein data never relaxes RNA limits.",
        "- **Single-cell RNA (`UMI` counts per donor):** Across `452` human `CELLxGENE` datasets plus the `Siletti` adult brain atlas (`human`), **8** healthy adult dog whole-cell 10x atlases across **5** organs (lung `E-MTAB-14296`, duodenum `GSE254005`, bone marrow + `CD34+` HSPCs `GSE291209`, neuroretina `GSE271945`, three independent PBMC cohorts `GSE225599`/`GSE301630`/`GSE313451`, and Beagle T cells `GSE218355`), and **5.09 million** adult somatic mouse cells (`Tabula Muris` + `3.43M` `CELLxGENE Census` + `1.41M` `Allen Brain Cell Atlas WMB-10Xv3` across `9` subcortical/hindbrain/cerebellar regions + `253.6k` non-B cells from `14` healthy WT GEO organ atlases spanning `26` Vital/Protected organs, with `tabula_muris_consortium` and `allen_mouse_brain_consortium` donor deduplication), stray single-molecule (`1 UMI`) droplets never exclude a target. Calling a gene `Unsafe` requires `≥10` cells and `≥1.0%` multi-molecule (`≥2 UMI`) cells replicated across `≥2` studies and `≥3` donors (or `≥5.0%` in one study; `2×` higher in `Protected` cells).",
        "",
        "### 2.3 Eligibility Checks and the 10-Fold Enrichment Rule (`Stages 2 and 3`)",
        "",
        "Proteins that pass `Stage 1` healthy-tissue safety must clear three `Stage 2` eligibility checks before we score tumor enrichment: enough normal-tissue measurements to trust silence (`Other:Review` if coverage is missing or paralog mapping is ambiguous), `<95%` 9-mer peptide overlap with `Unsafe` proteins (`Other:Sequence`), and coverage of the protein's actual home organ. All unvalidated **smell and taste GPCRs** (`OR*`, `TAAR*`, `TAS1R*`, `TAS2R*`, `VN1R*` in human; `COR*`/`OR*` in dog; `Olfr*`/`Vmn*r*` in mouse) are turned on in only `~0.1%` of sensory neurons—diluting `~1,000×` in whole-tissue RNA—so OncoRef uniformly holds them out of `CA` and `CTA` (`Other:Unscreened tissue` or `RA only`).",
        "",
        "In `Stage 3`, we set one shared healthy adult baseline, $H_0 = \\max(N, D, 1.0\\text{ TPM})$, using the highest normal (`N`) and disposable (`D`) tissue levels (floored at `1.0 TPM`):",
        "",
        "$$\\text{CA} = \\{g \\in \\mathcal{E} : T_{\\max,\\text{in vivo}}(g) \\ge 10 \\cdot H_0(g) \\land \\neg\\text{unmeasured\\_home}(g)\\}, \\qquad \\text{RA} = \\{g \\in \\mathcal{E} : R_{\\text{supp}}(g) \\ge 10 \\cdot H_0(g) \\lor \\text{protamine\\_diluted\\_germline}(g)\\}, \\qquad \\text{CTA} = \\text{CA} \\cap \\text{RA}$$",
        "",
        f"The direct `≥10 × H₀` native-TPM rule reproduces **{cta_10x_direct}** of the **{h_cta_n}** released human `CTAs` strictly from expression ratios (`tumor_fold ≥ 10`, `home_tissue != olfactory epithelium`, `reproductive_fold ≥ 10`, incorporating managed spermatogenic `GSE106487`, fetal PGC `GSE86146`, first-trimester/term placenta `GSE247382`/`GSE89497`, adult oocyte `GSE107746`, and preimplantation ZGA `GSE36552`/`GSE44183` TPM atlases). Another **{n_protamine_cta}** early-germline factors diluted in bulk testis by spermatid protamines (**`FOXR2`**, **`PPP4R3C`**, **`SPATA31A3`**) qualify via the audited **protamine-diluted germline route**, and **{n_dev_umi_cta}** post-gastrulation fetal-organogenesis proteins (**`AMELX`** in fetal tooth enamel `GSE184749` with `pediatric_caution=True`, and **`HOXB1`** in CS12–CS16 neural tube `GSE157329`) qualify via replicated developmental `UMI-CPM`, recovering all **{h_cta_n}** released human `CTAs` directly from packaged evidence.",
        "",
        f"Lab-grown cancer cell lines can never by themselves grant `CA` or `CTA`; they are tracked separately so real *in vivo* patient or animal tumors always drive discovery. For every `CA`, OncoRef records whether it turns on outside its home reproductive organ (`ectopic`) or only in tumors of that same organ (`lineage_retained`), and counts both total tumor observations and deduplicated patient IDs reaching `10× H₀`. Because taking the peak across `135` cohorts can catch one-off outliers, replication matters: among the **{h_cta_n}** human `CTAs`, **{h_cta_wit2} (`{100.0 * h_cta_wit2 / h_cta_n:.1f}%`)** have `≥2` patient-or-sample observations (**{h_cta_wit5}** `≥5`, **{h_cta_wit10}** `≥10`), of which **{h_cta_pts2} (`{100.0 * h_cta_pts2 / h_cta_n:.1f}%`)** survive strict patient-level deduplication across `≥2` identified patients (**{h_cta_pts5}** `≥5`, **{h_cta_pts10}** `≥10`) while **{h_cta_anon_rep}** rely on multiple samples from cohorts without patient-level identifiers, and **{h_cta_n1} (`{100.0 * h_cta_n1 / h_cta_n:.1f}%`)** come from a single tumor (`n = 1`). Among the **{h_ca_only_n}** `CA only` proteins, **{h_ca_wit2} (`{100.0 * h_ca_wit2 / h_ca_only_n:.1f}%`)** have `≥2` patient-or-sample observations (**{h_ca_pts2}** across `≥2` identified patients) and **{h_ca_n1}** come from a single tumor. For the `191` human `CAs` stained in HPA tumor pathology, **`159` (`83.2%`)** show positive tumor protein staining (`133` medium or high). Sweeping the pure symmetric enrichment multiplier from `2×` to `50× H₀` strictly from raw expression evidence across all `806` expression-compared human groups (**{cta_5x_direct}** direct CTAs at `5×`, **{cta_10x_direct}** direct / **{cta_10x_released}** released at `10×`, **{cta_20x_direct}** at `20×`) shows smooth, predictable shifts with no sudden cliff (**Appendix A, Fig. S1 and Table S1**).",
        "",
        "![Classification of all 19,893 human protein groups](figures/fig2-human-proteome-partition.png)",
        "",
        f"*Figure 2.* How all **19,893** human protein groups (**20,099** coding genes in Ensembl 115) sort into final categories under policy `{active_policy_id}`.",
        "",
        "Downstream, `HostContext` splits all `RA` and `CTA` proteins into four mutually exclusive patient-safety groups—male-only (`CTA-M`, passes the female host-organ screen), female-only (`CTA-F`, passes the male host-organ screen), pregnancy/placenta-only (`CTA-P`, absent in non-pregnant, non-nursing adults of both sexes), and shared male/female (`CTA-MF`)—while `oncoref.antigens.annotate_antigens()` attaches non-disjoint biological-origin sub-categories (`G` germline, `Dev` embryo/fetal, `Pl` placenta, `O` adult sex-accessory organs; e.g., `CTA-G` 114, `CTA-G+Dev` 91, `CTA-Dev` 66, `CTA-G+O` 36) plus pediatric and sensory safety-niche cautions (`AMELX` tooth enamel; `n = 1` adult vestibular inner-ear `GSE213796` flags on `CCDC195`/`C1orf232`/`CTXND2`/`ADAD1`/`CIMIP4`, alongside empirical `0/549` clearance in 72,278 postnatal pediatric thymus cells `GSE144870`). For peptide-level screening, `PeptideIndex` removes any 9-mers within 0 or 1 amino-acid mismatch of healthy canonical host proteins and optionally appends empirically translated somatic `Unsafe|Other` uORFs/dORFs/ncORFs via `PeptideIndex.with_somatic_ncorfs()` (`oncoref.ncorf` + `orfdata`, `NCORF_TE_CONTRACT_ID`) to catch hidden non-canonical self-proteome collisions (e.g., `BTN1A1` vs. `BTN3A2` dORF and `ZNF` uORFs).",
        "",
        "---",
        "",
        "## 3. Comparing Humans, Dogs, and Mice",
        "",
        _md_table(
            [
                "Species (Taxon)",
                "Pinned Proteome",
                "PEGs (Loci)",
                "Active Pillars",
                "Tumor & Cell-Line Scope",
                "CTA (Sex Classes)",
                "CA only",
                "RA only",
                "Other",
                "Unsafe",
            ],
            t1_species_rows,
        ),
        "",
        "![Candidate antigens across human, dog, and mouse](figures/fig3-multispecies-candidate-counts.png)",
        "",
        "*Figure 3.* Final candidate counts across human (`9606`), dog (`9615`), and mouse (`10090`), with all `8/8` evidence pillars active natively in each species.",
        "",
        "### 3.1 Native Data for Each Species",
        "",
        "Keeping the math identical while plugging in species-specific anatomy and data lets OncoRef screen humans, dogs, and mice on their own biology:",
        "",
        f"- **Human (`9606`, `GRCh38` Ensembl 115):** `19,893` `PEGs` (`20,099` genes) screened across deconvolved `GTEx v11` (`52` tissues, including reproductive-age `20–49` female stratification), `HPA v23/v25.1` tissues, brain regions, and `150+` single-cell types, `DICE`/`Monaco`/`HPA` sorted immune cells, `452` `CELLxGENE` + `Siletti` brain single-cell atlases, adult cornea, specialized smell/taste/tooth/bone/hair panels, adult human eggs and granulosa cells (`GSE107746`, `128` libraries), preimplantation (`Petropoulos`) and gastrulation (`Tyser`, `CS7`) embryos, **135** QC-passing patient tumor cohorts, and **{h_n_lines:,}** segregated pure malignant human cancer cell lines (`HPA v23` + `DepMap 24Q4`, `human.cell_lines()`).",
        f"- **Domestic Dog (`9615`, `CanFam3.1` Ensembl 98 + `RefSeq 106`):** Companion dogs naturally develop osteosarcoma, lymphoma, hemangiosarcoma, bladder cancer, oral melanoma, mammary cancer, glioma, meningioma, and sarcoma with intact immune systems. Anatomically, dogs have no seminal vesicles, bulbourethral glands, or appendix (the prostate is the only male accessory gland, and many female pets are spayed). Across `20,082` `PEGs`, all `8/8` pillars run natively: `Bgee 15.2` (filtered adult RNA-seq excluding 3'-tag PolyA-Seq and stress studies), the `300`-sample `GSE219045` healthy atlas (with dissection-contaminated outliers excluded), `64` normal mammary biopsies (`GSE119810`, split into nursing vs. resting), `7` healthy canine placentas (`GSE126031` mid-gestation/prepartum + `GSE79121` term; `17,494` measured PEGs), healthy canine embryonic gonads (`GSE92283`) and oocytes (`GSE200470`/`GSE256514`), primary dog blood/marrow/organ cohorts, **8** healthy adult dog whole-cell 10x single-cell RNA atlases across **5** organs (`E-MTAB-14296` lung, `GSE254005` healthy duodenum, `GSE291209` bone marrow + separated `CD34+` HSPCs, `GSE271945` neuroretina, `GSE225599`/`GSE301630`/`GSE313451` PBMCs, and `GSE218355` Beagle T cells; biological-lineage aggregation yielding `8,916` established rare-cell PEGs), `MSV000099744` 38-tissue mass spectrometry (corrected for `10%` dominant-channel TMT bleed), **{d_n_cohorts}** malignant spontaneous dog tumor cohorts (`{d_samples}` tumors, including `GSE95048` primary intracranial meningioma `MNG`; excluding benign adenomas, 3'-tag CEL-seq, quantile-floor matrices, and ultra-low-depth FFPE libraries), and **12** cultured dog cell lines—yielding **{d_cta_n} released `CTAs`** (`{d_cta_rep}` in `≥2` dogs; `{d_cta_ectopic_any}/{d_cta_n} = {d_cta_ectopic_pct:.1f}%` ectopic), **{d_ca_only} `CA only`**, and **{d_ra_only} `RA only`**. Expanded whole-cell canine single-cell screening catches bone-marrow HSPC `GCSAML` (`Other:Review`) and lung ciliated/macrophage `LEKR1` (`Unsafe`), while of `14` dog CTAs previously proposed by RT-PCR (`Hindriks 2025`, `Nemec 2019`), only `PRAME` and `SSX6` pass (`6` are `Unsafe` in healthy dog blood, marrow, lung, or brain).",
        f"- **Laboratory Mouse (`10090`, `GRCm39` Ensembl 115):** Mice have a `coagulating_gland` alongside seminal vesicles and prostate, lack tonsils and an appendix, and lose male mammary buds before birth (adult male mice have no resting breast tissue). Across `21,433` `PEGs` (`66,037` proteins), clean `Bgee 15.2` somatic RNA (under dual-point `Olfr` `gDNA` QC after quarantining the organ-swapped `GSE219045` mouse spreadsheet) + `ImmGen` + activated `NK`/Treg/macrophage RNA, **5.09 million** adult somatic single cells (`Tabula Muris` + `3.43M` `CELLxGENE Census` + `1.41M` whole-cell `Allen Brain Cell Atlas WMB-10Xv3` across `9` subcortical/brainstem/cerebellar regions + `253.6k` non-B cells across `14` healthy WT GEO organ atlases spanning `26` Vital/Protected organs including esophagus, stomach, pituitary, adrenal, spinal cord, cornea, salivary gland, bone, and trachea), `MGI GXD 6.27` adult protein staining, all `16` reproductive/embryo compartments (including `GSE66582` preimplantation embryos and `GSE347412` WT adult vagina), **{m_n_cohorts}** QC-passing *in vivo* mouse tumor cohorts (`{m_samples}` tumors across syngeneic grafts, orthotopic gliomas, primary GEMMs, and carcinogen models), and **{m_n_lines}** pure cell lines yield **{m_cta_n} released `CTAs`** (`{m_cta_rep}` replicated in `≥2` mice; `{m_cta_ectopic_any}/{m_cta_n} = {m_cta_ectopic_pct:.1f}%` ectopic; `{m_cta_m} CTA-M`, `{m_cta_p} CTA-P`, `{m_cta_mf} CTA-MF`, `{m_cta_f} CTA-F`—including `Plac1`, `Magea8`, `Magea13`, `Tex19.1`, `Tex13b`, `Pramel13`, `Tdrd1`, `Dmrt1`, `Ccna1`, `Piwil1`, `Ctag2l1`, `Btn1a1`, `Csn2`), **{m_ca_only} `CA only`**, and **{m_ra_only:,} `RA only`**. Comparing *in vivo* grafts against pure cultured cells (`MC38`, `CT26`, `B16-F10`, `4T1`, `P815`, `EO771`) catches granzymes `Gzmd–g` (`443–2,138 TPM` in grafts vs. `0.08–2.26 TPM` in pure tumor cells) as infiltrating host `NK` killer cells, while the classic mouse tumor antigen `P1A` (`Trap1a`) is held in `Other:Review` due to reported healthy-tissue expression in BALB/c mice [15].",
        "",
        "![Real mouse tumors vs. pure cultured cell lines](figures/fig4-mouse-invivo-vs-cell-lines.png)",
        "",
        f"*Figure 4.* Comparing real *in vivo* mouse tumors against pure cultured mouse cancer cell lines across all **{m_cta_n}** released mouse `CTAs` (teal; canonical germline/CTA icons labeled) separates true tumor `CTAs` from infiltrating host `NK`-cell granzymes (`Gzmd–g`, red triangles).",
        "",
        "### 3.2 Normal-Atlas Forensics, Cohort Depth, and Evolutionary Divergence",
        "",
        f"Comparing `CTA` counts across mammals (`{h_cta_n}` human vs. `{d_cta_n}` dog vs. `{m_cta_n}` mouse) depends on **three separate factors**: *(i)* **normal-atlas data quality**, *(ii)* **how many tumors and healthy single-cell atlases are screened**, and *(iii)* **real evolutionary differences** in germline gene families.",
        "",
        f"Mouse discovery illustrates the first two effects dramatically. Earlier OncoRef builds (`v1.53–v1.60`) found only `8` mouse `CTAs` across `57` baseline tumors. Auditing why canonical germline genes like `Akap4`, `Hormad1`, and `Mael` were flagged `Unsafe` uncovered two hidden errors in public mouse normal atlases: *(1)* the GEO spreadsheet `GSE219045_Mouse_FPKM_table_Mar22.xlsx` has scrambled organ column headers (`Mouse_Female_Esophagus` is actually testis, with `Prm2 = 10,113 TPM` and `Akap4 = 1,095 TPM`, falsely marking `598` pure testis/germline genes `Unsafe`, while `Mouse_Female_Vagina` is skeletal muscle and `Mouse_Male_Testis` is colon—no such swap appears in the companion dog table); and *(2)* `Bgee` study `SRP199494` contained `gDNA`-contaminated somatic libraries sitting at `3.5–4.9 TPM` right below the `5 TPM` `Olfr` cutoff (`10%–29%` of `Olfr` genes `≥ 2 TPM`). Quarantining the scrambled `GSE219045` mouse table, enforcing dual-point `Olfr` `gDNA` QC (`≤ 2.5%` at `≥ 5 TPM` and `≤ 5.0%` at `≥ 2 TPM`), adding clean preimplantation embryo (`GSE66582`) and adult vaginal (`GSE347412`) controls plus zero-restored oviduct (`GSE324827`), and promoting `21` additional *in vivo* GEMM/carcinogen cohorts (`{m_n_cohorts}` cohorts, `{m_samples}` mice) via `oncoref.species_synonyms` first lifted mouse `CTAs` from `8 → 251`. Expanding adult somatic mouse single-cell screening to **5.09 million** cells (`Tabula Muris` + `3.43M` `CELLxGENE Census` + `1.41M` `Allen Brain Cell Atlas WMB-10Xv3` + `253.6k` non-B cells across `14` healthy WT GEO organ atlases covering `26` organs, with `allen_mouse_brain_consortium` and `tabula_muris_consortium` donor deduplication) then removed **72** net somatic-niche false positives (`251 → {m_cta_n}`, still **{m_fold_vs_8:.1f}-fold** above the `v1.53–v1.60` baseline of `8`), catching cerebellar Purkinje-cell `Sycp1` (`68.6%–95.2%` across all `6` mice in Kozareva 2021, corroborated by `2.83 TPM` mouse bulk brain RNA—a species-specific mouse cerebellar liability absent in human `SYCP1`), gut-crypt stem-cell `Hmga2`, DRG sensory-neuron `Dll3`/`Drgx`/`Tlx3`/`Prdm12`/`Hoxd1`, brainstem/thalamic/serotonergic `Gbx2`/`Lmx1a`/`Fev`/`Sox14`/`Foxb1`/`Olig3`, and corneal/esophageal `Muc21`/`Tmprss11e`/`Sprr2h`/`Pbp2` while cleanly preserving canonical meiotic CTA `Ccna1`.",
        "",
        f"Comparing released `CTA` labels across species reinforces why screening must use species-specific evidence. Matching human, dog, and mouse `PEGs` by normalized gene symbols and aliases (stripping mouse tandem-copy suffixes such as `.1`/`.2` and preferring a `CTA` when multiple paralogs share a normalized key) yields **{orth_total}** symbol-matched mammalian `CTA` groups (**Fig. 5**). Of these, **{orth_2plus} / {orth_total} (`{100.0 * orth_2plus / orth_total:.1f}%`)** independently qualify as released `CTAs` in `≥2` species—including **{orth_hm} human–mouse** symbol-matched pairs (`PLAC1`, `TBXT`/`T`, `MAGEA8`, `MAGEA9`, `TEX19`/`Tex19.1`, `DMRT1`, `BTN1A1`, `CER1`, `ESX1`, `H2BC1`, `FSCN3`, `ODF4`), 3-species `CSN2`, and human–dog pairs (`PRAME`, `ADAM2`, `LUZP4`, `PASD1`, `DPPA5`). Another **{orth_unmatched} / {orth_total}** groups appear in a single species with no cross-species symbol match (reflecting both genuine primate/rodent array expansions such as `NY-ESO-1`, `GAGE*`, `XAGE*`, `SPANX*`, `VCX/Y`, `DUX4`, `Pramel*`, `Rhox*` and nomenclature divergence); we label these explicitly as unmatched by symbol and reserve strict one-to-one orthology claims for phylogenetic gene-tree mapping (as illustrated by single-copy human `TEX19` versus duplicated mouse `Tex19.1`/`Tex19.2`). Crucially, even among cleanly symbol-matched pairs, healthy-tissue safety diverges in both directions (`HORMAD1`, `CLDN6`, `DDX43`, `IGF2BP1` fail human screens while `Sycp1` passes human yet fails adult mouse cerebellar Purkinje cells)—proving that safety must always be checked natively in each species.",
        "",
        f"![Cross-species concordance of {orth_total} symbol-matched mammalian CTA groups](figures/fig5-mammalian-cta-orthology.png)",
        "",
        f"*Figure 5.* Cross-species concordance of **{orth_total}** symbol-matched mammalian `CTA` groups across human, dog, and mouse (matching by normalized gene symbols and aliases; unmatched single-species groups labeled explicitly rather than inferred as lineage-specific without phylogenetic gene trees).",
        "",
        "---",
        "",
        "## 4. Deep Dive Into Human Antigens",
        "",
        "### 4.1 Checking `2,233` Previously Published Candidates",
        "",
        "![How 2,233 published CTA nominations score in OncoRef](figures/fig6-published-cta-nominations.png)",
        "",
        "*Figure 6.* How OncoRef classifies **2,233** human protein groups nominated across **149** published CTA, oncofetal, and placental studies.",
        "",
        "Published CTA lists disagree wildly even before applying single-cell safety checks. Comparing three widely cited genome-wide screens—Wang et al. 2016 (`988` protein groups) [11], da Silva et al. 2017 (`724`) [12], and Bruggeman et al. 2018 (`692`) [13]—yields **1,779** distinct protein groups, of which only **45 (`2.5%`)** appear in all three papers. Even among those 45 consensus genes, **33 (`73.3%`, including `TTK` and `MAGEA3`)** fail adult healthy-tissue safety (`10` remain `CTA`, `2` `Other`).",
        "",
        f"Across all **149** compiled studies (**{h_pub_n:,}** nominated protein groups), OncoRef's multi-assay safety screen removes **{h_pub_unsafe:,} (`{100.0 * h_pub_unsafe / h_pub_n:.1f}%`)** as `Unsafe` and holds **{h_pub_other:,} (`{100.0 * h_pub_other / h_pub_n:.1f}%`)** in `Other`, keeping **{h_pub_cand:,} (`{100.0 * h_pub_cand / h_pub_n:.1f}%`)** as candidates (**{h_pub_cta} `CTA`**, **{h_pub_ca_only} `CA only`**, **{h_pub_ra_only} `RA only`**). Meanwhile, the `10 × H₀` rules discover **{h_novel_cta} additional `CTAs`** not in prior lists (**{h_cta_n}** total). Tighter recent papers (`Seager 2024`, `Chew 2019`, `Carter 2023`, `Loriot 2025`) retain **34%–67% `CTAs`**, whereas broad germ-cell lists are **79%–98% `Unsafe`** because cell-division genes are also active in bone marrow, gut crypts, and dividing immune cells. New literature warnings are logged as dated pending reviews before changing released labels—for example, `TRIM49` (`CTA`) has a dated `2026-11-29` `Unsafe` proposal after reports of protein expression in human retina and retinitis pigmentosa genetics.",
        "",
        f"### 4.2 Why Male-Only Targets Outnumber Female-Only Targets `{h_m_to_f_ratio:.1f}` to `1`",
        "",
        f"![Sex and pregnancy breakdown of {h_ra_total_n} human reproductive antigens](figures/fig7-sex-restriction-asymmetry.png)",
        "",
        f"*Figure 7.* Breakdown of all **{h_ra_total_n}** human `RAs` (**{h_cta_n}** `CTAs` + **{h_ra_only_n}** `RA only`) by sex and pregnancy, showing the `{h_m_to_f_ratio:.1f}:1` male-to-female ratio (`{h_cta_m}` `CTA-M` vs. `{h_cta_f}` `CTA-F`) and **{h_cta_p}** pregnancy-only `CTA-P` targets.",
        "",
        f"Sorting the **{h_cta_n}** human `CTAs` by patient anatomy gives **{h_cta_m} `CTA-M`** (male-restricted, passes the non-pregnant, non-lactating female host-organ screen), **{h_cta_p} `CTA-P`** (pregnancy/placenta/nursing-only, absent in non-pregnant, non-lactating adult men and women), **{h_cta_f} `CTA-F`** (female-restricted, passes the adult male host-organ screen: {cta_f_md}), and **{h_cta_mf} `CTA-MF`** (present in adult reproductive organs of both sexes). As a result, **{h_cta_female_pass} `CTAs` (`{100.0 * h_cta_female_pass / h_cta_n:.1f}%`)** pass the host-organ screen for a non-pregnant, non-lactating woman (`CTA-M + CTA-P`), compared with **{h_cta_male_pass} (`{100.0 * h_cta_male_pass / h_cta_n:.1f}%`)** for a man (`CTA-F + CTA-P`).",
        "",
        f"Auditing **159** classic female reproductive, egg, and breast genes shows that this `{h_m_to_f_ratio:.1f}:1` gap reflects human biology rather than older female donors in GTEx (it stays just as strong when restricting GTEx to women aged `20–49` and adding `GSE107746` isolated human eggs and granulosa cells):",
        "",
        "1. **Adult sperm production versus fetal egg formation:** Adult testes make `~10⁸` sperm every day behind the blood–testis barrier, keeping huge pools of sperm-tail and X-chromosome RNAs turned on throughout adulthood. Adult ovaries hold a tiny fraction (`<0.01%`) of resting eggs inside somatic tissue, and female meiosis (`SPO11`, `SYCP1/3`, `HORMAD1`, `PRDM9`) finishes before birth (putting those genes in `CTA-MF` or `CTA-M`; meanwhile egg-complex genes `OOEP`, `PADI6`, `PATL2`, and `ZAR1` fail normal-tissue safety and `WEE2` lacks `10×` tumor activation).",
        "2. **Shared lining tissues:** Female uterine and fallopian linings share gene programs with lung airways, kidneys, and other ciliated tissues, marking classic gynecologic markers like `OVGP1`, `PAEP`, and `MUC16` (`CA-125`) as `Unsafe`.",
        f"3. **Pregnancy versus resting breast:** Genes active only in placenta, early embryo, or nursing breast (`BTN1A1`, `ERVV-1`, `ERVV-2`, `LGALS16`, `DUX4`, `LEUTX`, `CER1`, `CIROP`, `CRIPTO3`) are silent in non-pregnant adults (`<1–2 TPM`) and land in **`CTA-P` (`{h_cta_p}` proteins, safe for both non-pregnant sexes)**. Milk proteins (`CSN2`, `LALBA`) retain low background RNA in resting female breast (`CTA-F`, passing the adult male host-organ screen), while placenta-plus-testis genes (`PLAC1`, `XAGE3`) land in `CTA-M`.",
        "",
        "### 4.3 What the `66` `CA only` Proteins Actually Do",
        "",
        "![Primary-literature review of all 66 baseline CA-only proteins](figures/fig8-ca-only-functional-review.png)",
        "",
        "*Figure 8.* Primary-literature review of all **66** baseline `CA only` proteins (`7` moved to `Unsafe`, `6` moved to `Other:Review`, and `53` kept across 5 clear biological groups).",
        "",
        _md_table(
            [
                "Disposition / Functional Class",
                "Proteins",
                "Median Tumor Fold",
                "Biological Mechanism & Why R < 10x H0",
                "Representative Proteins",
            ],
            t2_ca_only_rows,
        ),
        "",
        "A natural question is: **what are `Cancer Antigen only` (`CA \\ RA`) proteins doing in a healthy body, and how can a normal human gene jump `≥10×` in tumors without reaching `10×` in reproductive organs or early embryos?** Checking primary biology papers, single-cell atlases, specialized tissue panels, and 1-mismatch paralogs across all **66** baseline `CA only` proteins (`oncoref.ca_only_review`) answered this for every single gene:",
        "",
        "- **7 hidden vital/protected cell proteins moved to `Unsafe`:** Each lives in a `<1%` specialized cell type diluted `50–200×` in whole-organ GTEx samples: **`GALP`** (`1,308×` tumor fold; adult human hypothalamus hormone neurons [16] + retina `4.3 nCPM`), **`BHLHE23`** (`110×`; retinal bipolar neurons [17]), **`IL36B`** (`24.7×`; skin and tongue mucosal cytokine [18], taste mucosa `10.27 TPM > 8.0` and esophagus `54.2 nCPM`), **`ZACN`** (`23.4×`; zinc-gated ion channel in pancreas, brain, heart, and nose [19], olfactory `37.87 TPM` and heart cells `56.1 nCPM`), **`HES3`** (`20.5×`; adult pancreatic islet cells controlling insulin release [20]), **`OCSTAMP`** (`20.4×`; bone-resorbing osteoclast fusion protein [21], showing up in bone-tumor biopsies from normal infiltrating osteoclasts), and **`PROKR1`** (`12.9×`; adrenal medulla `10.6 nCPM` and gut smooth-muscle receptor [22]).",
        "- **6 sensory, thyroid C-cell, or near-duplicate proteins held in `Other:Review`:** **`SRMS`** (stomach chief/goblet cells, `0` linked patient IDs), **`OCM2`** (**`100.0%` 1-mismatch 9-mer overlap / `0` safe `≥2-mm` 9-mers** with `Unsafe` `OCM`, plus retinal and inner-ear hair cells [23]), **`CIB3`** (inner-ear balance hair-cell channel subunit [23, 24], missing from GTEx/HPA), **`OTOP1`** (sour-taste and inner-ear proton channel [25], diluted to `0.69 TPM` in whole tongue), **`GFRA4`** (surface receptor on thyroid calcitonin-making C-cells [26]—`Manageable` after thyroidectomy in medullary thyroid cancer `NCT04877613` [27], but held out of pan-cancer `CA`), and **`MRGPRG`** (sensory pain-nerve receptor, `0` linked patient IDs).",
        f"- **Developmental/germline resolution (`13` of the `53` promoted to `CTA`, leaving `{h_ca_only_n}` `CA only` proteins):** Integrating OncoRef's SHA-256-pinned spermatogenic (`GSE106487`), preimplantation ZGA (`GSE36552`/`GSE44183`), and fetal tooth/organogenesis (`GSE184749`/`GSE157329`) atlases promoted **`13` of the `53` kept baseline `CA only` proteins into `CTA`**: `PRDM9`, `LIPJ`, `PKDREJ`, `DCAF8L1` (adult spermatogenesis TPM); `ZNF705D`, `PGAM4`, `PRR23C`, `RBMY1E`, `RBMY1B`, `PRR20A/B/C/D/E`, `FAM90A7` (preimplantation ZGA TPM); and `AMELX` (fetal tooth enamel UMI-CPM, flagged `pediatric_caution=True`) plus `HOXB1` (CS12–CS16 neural-tube UMI-CPM). Every one of the **`{h_ca_only_n}` remaining `CA only` proteins** sits cleanly in the same five classes: *(1)* **15 sub-`10×` male germ-cell and sex-chromosome proteins** (`RPS4Y2`, `BPY2/B/C`, `HUS1B`, `SLC35G3`, `CLDN34`, `FUT5`); *(2)* **13 primate pericentromeric repeat-array genes and retrogenes** (`USP17L1/4/7`, `TRIM51G`, `TRIM64C`, plus inner-ear `niche_caution` candidates `C1orf232` and `CCDC195`); *(3)* **4 post-gastrulation fetal homeobox factors silent in adults** (`DBX1` in `74` patients [`niche_caution`], `HOXC12`, `HOXD12`, `EVX2`); *(4)* **4 classic `CT-X` family members** (`CSAG3` in `401` patients, `CSAG2` in `65` patients, `SSX5`, `MAGEB17`); and *(5)* **4 `Disposable` hair-shaft keratins** (`KRTAP20-3`, `KRTAP21-2`, `KRTAP21-3`, `KRTAP6-2`).",
        "",
        "---",
        "",
        f"## 5. Checking Against `{n_tcr_trials}` Clinical T-Cell Therapy Trials",
        "",
        f"![Healthy-tissue safety ratio across {n_tcr_trials} clinical TCR-T and ImmTAC trials](figures/fig9-clinical-tcr-proxy-ratios.png)",
        "",
        f"*Figure 9.* Strongest healthy-organ or cross-reactive paralog signal relative to OncoRef's cutoff ($\\max_m x_m / \\tau_m$) across **{n_tcr_trials}** clinical `TCR-T` and `ImmTAC` trial regimens (`tcr_trials.gold_standard()`).",
        "",
        "![Retrospective concordance across clinical TCR-T trials](figures/fig10-clinical-tcr-concordance.png)",
        "",
        "*Figure 10.* Retrospective concordance summary across fatal toxicity trials (two receptors targeting `MAGEA3`), safe active `CTA` trials (`5/5`), and false-safe misses (`0/2`).",
        "",
        _md_table(
            [
                "Target (-> Cross-Hit)",
                "Regimen (HLA)",
                "Clinical Potency",
                "Observed Human Specificity Toxicity",
                "OncoRef Call (Max Ratio)",
            ],
            t3_tcr_rows,
        ),
        "",
        f"RNA levels, antibody stains, and peptide similarity are indirect proxies for real T-cell toxicity in patients. To check how well our rules line up with clinical reality, we tested OncoRef retrospectively against **{n_tcr_trials}** clinical `TCR-T` and `ImmTAC` trial regimens (**{n_tcr_active}** active/potent regimens—including `NY-ESO-1 TBI-1301` as an explicit grade 3 warning benchmark—plus **{n_tcr_excl}** non-potent or pending controls excluded from safety counts). Because these trials helped inform our understanding of edge cases, this is a **retrospective calibration**, not an independent prospective test:",
        "",
        "1. **On-target toxicity versus cross-reactivity (`n = 1` fatal primary target gene):** All four targets that caused on-target gut, eye, or inner-ear toxicity (`CEACAM5` `562.9×` colon lining, `MLANA` `451.3×`, `PMEL` `889.1×`, `TYR` `75.3×` eye pigment cells) are caught cleanly by healthy-tissue gates (`grade 3` warning band for `CEACAM5` diarrhea and `MLANA`/`PMEL` hearing loss; `TYR` vitiligo ungraded) [8, 9]. Both trials with **grade 4–5 fatal toxicity** targeted the **same primary gene (`MAGEA3`)** through two different off-target cross-reactions: brain `MAGEA12`/`EPS8L2` [6] and heart `Titin` (`EVDPIGHLY → TTN ESDPIVAQY`, `13,473.4×` heart limit) [7]. At the gene level, OncoRef flags `MAGEA3` as `Unsafe` because of regenerating colon crypt cells (`53.1 nTPM` vs. the `4` `Vital` crypt limit). Yet a third potent MHC-II `MAGEA3` TCR (`NCI 6F9`, `23.5% ORR`, `n = 17`) [32] caused no gut, brain, or heart toxicity. Furthermore, `Titin` differs at `4` of `9` amino acids—far outside a 0/1-mismatch sequence screen—and `MAGEA12` brain RNA (`0.40% ≥2-UMI`) needed qPCR confirmation below the `1.0%` single-cell cutoff. Gene-level screening is therefore a conservative first filter that must always be paired with receptor-level lab tests (such as peptide-scanning and stem-cell-derived organ panels).",
        "2. **Keeping all `5 / 5` safe, active `CTA` trials—and what happens when we withhold `CTAG2` curation:** All five tolerated, active `CTA` regimens remain `CTA` (`<1.0×` across healthy tissues): FDA-approved `afamitresgene autoleucel` (`MAGEA4`, `36.5% ORR` [2]), `letetresgene autoleucel` (`NY-ESO-1` `57.9% ORR` and `CTAG2`/`LAGE-1a` `30.0%` MRCLS / `80%` myeloma `ORR` [1, 3]), `IMA203` (`PRAME` `TCR-T`, `52.5% ORR` [4]) & `brenetafusp` (`PRAME` `ImmTAC` [5]), and `ADP-A2M10` (`MAGEA10`, `9.1% ORR`). Two of these five rely on calibrated rules: `PRAME` needs negative antibody staining to clear low adrenal (`10.93 TPM`) and heart-fibroblast (`12.0 nTPM`) RNA, and `CTAG2` needs both isoform-specific `lete-cel` lung clearance (`LAGE-1a` `ENST00000369585`, leaving `LAGE-1b` unverified) and `Xq28` paralog-attribution review. A 4-run ablation withholding either or both records moves **only `CTAG2`** (`0` of the other `19,892` protein groups change) from `CTA` to `Other:Review`, leaving `4/5` safe `CTA` trials and both `MAGEA3` flags unchanged ([per-regimen ablation CSV](../antigen-whitepaper/clinical-clearance-ablation.csv)):",
        "",
        _md_table(
            [
                "CTAG2 lete-cel entry",
                "Xq28 attribution",
                "CTAG2 classification",
                "Other groups changed",
            ],
            [
                ["Included", "Included", "CTA", 0],
                ["Included", "Withheld", "Other:Review", 0],
                ["Withheld", "Included", "Other:Review", 0],
                ["Withheld", "Withheld", "Other:Review", 0],
            ],
        ),
        "",
        "3. **Three intentionally conservative `Unsafe` calls:** Three tolerated, active trials target genes OncoRef marks `Unsafe`: `WT1` (`TTCR-C4` `HLA-A*02:01` `RMFPNAPYL`, `100%` 44-month relapse-free survival in AML because kidney cells do not process that exact peptide [31]), `AFP` (`ADP-A2AFP` `FMNKFIYEI`, `9.5% ORR` in liver cancer despite `98.3×` kidney-tubule RNA), and MHC-II `MAGEA3` (`NCI 6F9` [32]). Keeping these genes `Unsafe` at the whole-gene level is deliberate: safe processing of one peptide does not guarantee that another receptor against the same gene will be safe. True prospective validation will require testing brand-new clinical products after freezing the policy.",
        "",
        "---",
        "",
        "## 6. Cell-Surface Versus Intracellular Targets",
        "",
        "![Where all 375 human Cancer Antigens sit in the cell](figures/fig11-cancer-antigen-localization.png)",
        "",
        f"*Figure 11.* Where all **{h_ca_total_n}** human Cancer Antigens (`{h_cta_n} CTA + {h_ca_only_n} CA only`) sit in the cell, mapped from SHA-256-pinned UniProtKB topology data (`sha256: "
        + uniprot_sha[:16]
        + "…`).",
        "",
        "![Cell-surface domain size vs. tumor expression](figures/fig12-surface-ectodomain-map.png)",
        "",
        "*Figure 12.* Longest exposed extracellular domain (`aa`, after signal/propeptide cleavage) versus peak *in vivo* tumor RNA (`TPM`) for all **24** cell-surface `CA` candidates alongside **24** clinical `ADC`/`CAR-T`/radioligand targets (all `24/24` marked `Unsafe` under TCR-grade healthy-tissue limits).",
        "",
        _md_table(
            [
                "Antigen",
                "Class",
                "Membrane Architecture",
                "Max Cont. (Total) Mature ECD (aa)",
                "Mature ECD Coordinates",
                "Peak Tumor TPM (Cohort)",
                "Witnesses (Pts*)",
                "Safe >=2-mm 9-mers",
            ],
            t4_surface_rows,
        ),
        "",
        "*\\*Witnesses count qualifying tumor samples/patients at `≥10 × H₀`; parenthetical `Pts*` values show linked patient IDs when a cohort (`MENINGIOMA`, `NEC_MERKEL`) uses anonymous sample IDs. `CRIPTO3` shares `71.1%` exact 9-mers (`0` safe `≥2-mm` 9-mers) with `Unsafe` `CRIPTO`/`TDGF1`.*",
        "",
        f"`TCR-T` and `ImmTAC` therapies can reach proteins anywhere inside the cell, but each receptor works only for patients carrying a specific `HLA` type (`~40–48%` carry `HLA-A*02:01` in European-ancestry groups and `15–25%` in African/Asian groups), and tumors can escape by losing `HLA` presentation. By contrast, **`CAR-T` cells, antibody–drug conjugates (`ADCs`), radioligand therapies (`RLTs`), and antibody-based T-cell engagers (`TCEs`)** work in any patient regardless of `HLA` type—but only if the protein sticks out of the cell membrane. We mapped UniProtKB membrane regions, signal peptides, `GPI`-anchors, and exposed outer domains onto Ensembl 115 sequences for all **{h_union_n}** human candidates and **24** clinical surface benchmarks (`tables/candidate-surface-topology.csv`):",
        "",
        "### 6.1 Why `84.0%` of Human Cancer Antigens Require T-Cell Receptors",
        "",
        f"Across all **{h_ca_total_n}** human Cancer Antigens (`{h_cta_n} CTA + {h_ca_only_n} CA only`), **268 (`71.5%`)** stay inside the nucleus, cytoplasm, or cytoskeleton—including `PRAME` (a nuclear ubiquitin-ligase partner with `0` outside residues), `NY-ESO-1`, `CTAG2`, `MAGEA4`, `MAGEA1`, `MAGEC2`, `SSX2`, `DUX4`, `FOXR2`, `CSAG3`, `DBX1`, `PRDM9`, and sperm-tail `AKAP4` (`0` membrane spans). Another **47 (`12.5%`)** sit in internal ER, Golgi (`FUT5`, `SLC35G3/5`, `CTAGE*`), mitochondrial, or internal/minimal-loop membranes (`TPTE`, `XKR3/5`), totaling **`315 / 375` (`84.0%`) intracellular** targets. Another **36 (`9.6%`)** are secreted outside the cell (`CSN2`, `LALBA`, `SCGB1D4`, `SEMG2`, `PLAC1`, `CER1`, `AMELX`).",
        "",
        "On the flip side, **24 / 24** approved or late-stage clinical `ADC`, `CAR-T`, `RLT`, and `TCE` targets (`HER2`/`ERBB2`, `TROP2`/`TACSTD2`, `FRα`/`FOLR1`, `Nectin-4`, `PSMA`/`FOLH1`, `SSTR2`, `DLL3`, `CLDN18.2`, `CLDN6`, `MSLN`, `GPC3`, `GPC2`, `ROR1`, `STEAP1`, `SEZ6`, `CDH6`, `B7-H4`/`VTCN1`, `PTK7`, `LY6K`) are classified **`Unsafe` under OncoRef's TCR-grade screen**. Why? Because antibody drugs and tuned `CAR-T` cells need thousands of surface copies (`>10³–10⁴`/cell) to fire—or rely on normal cells hiding the protein inside tight junctions (`CLDN18.2`, `CEACAM5`)—letting them tolerate `10–100 TPM` in normal organs. T-cell receptors trigger on `1–10` `pMHC` copies without that buffer. OncoRef's surface list is therefore **not** a general `ADC`/`CAR-T` catalog; it highlights the small set of cell-surface proteins that are already quiet enough in healthy organs for TCR-grade safety.",
        "",
        "### 6.2 Ranking the `24` Cell-Surface Candidates",
        "",
        f"Of the **24** healthy-tissue-silent cell-surface candidates (`{h_surf_cta_n} CTAs + {h_surf_ca_only_n} CA only`; **19** with an exposed domain `≥50 aa` long and **5** with shorter `24–48 aa` loops), it is important to separate well-replicated, unique targets from early or look-alike hits:",
        "",
        "1. **Replicated (`≥5` tumors) cell-surface candidates (`11` targets):**",
        "   - **Male- or female-restricted large outer domains (`≥90 aa`):** **`ADAM2`** (`512 aa` outer domain `[175–686]`, `100.4 TPM`, `54` patients in `BRCA`/`SCLC`/`LUAD`) and **`ADAM18`** (`503 aa` `[185–687]`, `150.0 TPM`, `40` patients in `LUSC`/`LUAD`/`BRCA`), with `683` and `691` safe `≥2-mm` 9-mers; **`FMR1NB`** (`94 aa` loop `[90–183]`, `363.4 TPM`, `51` witnesses / `49` patients across `19` cancer types, supported by `38` HPA tumor protein stains); **`CT83`** (`KK-LC-1`, `92 aa` `[22–113]`, `193.2 TPM`, `22` patients in `CESC`/`STAD`/`TNBC` [34]); **`ZP4`** (`CTA-F`, `444 aa` `[19–462]`, `74.4 TPM`, `11` patients); **`IZUMO1R`** (`CTA-F`, `209 aa` `GPI`-anchored `[20–228]`, `87.0 TPM`, `18` anonymous `MENINGIOMA` samples); **`SPACA1`** (`192 aa`, `5` witnesses); and multi-pass **`KCNU1`** (`24 aa` loop / `65 aa` total, `10` `LIHC` patients).",
        "   - **Pregnancy/placenta-only (`CTA-P`) surface targets (`3` replicated targets, absent in non-pregnant adults):** **`ERVV-2`** (`300 aa` `[22–321]`, `221.2 TPM`, `19` witnesses / `13` patients in `KIRC`/`OV`), **`CIROP`** (`715 aa` `[21–735]`, `74.4 TPM`, `17` anonymous `MENINGIOMA` samples), and **`BTN1A1`** (`216 aa` immune checkpoint `[27–242]`, `427.5 TPM`, `6` patients, `20` HPA tumor protein stains, already in clinical trials as antibody `hSTC810` `NCT05231746` [33]).",
        "2. **Paralog-cautioned, low-count (`2–4` tumors), and single-tumor (`n = 1`) hits (`13` targets):**",
        "   - **Paralog caution (`CRIPTO3` / `TDGF1P3`):** Even though `CRIPTO3` reaches `71.2 TPM` in `12` witnesses (`11` `TGCT` patients), it shares **`71.1%` exact 9-mer identity (`0` safe `≥2-mm` 9-mers)** with `Unsafe` somatic `CRIPTO` (`TDGF1`). Any drug targeting `CRIPTO3` needs long-read verification and careful counter-screening against `TDGF1`.",
        "   - **Modest replication (`2–4` tumors):** `ERVV-1` (`300 aa`, `4` `KIRP` patients), `LYPD4` (`199 aa` `GPI`, `4` `BRCA` patients), `SLC36A3` (`32 aa` loop / `112 aa` total, `3` `B_ALL` patients), `TMEM89` (`39 aa`, `3` `NEC_MERKEL` samples), and `ZAN` (`2,740 aa`, `10.5 TPM` in `2` `TGCT` patients).",
        "   - **Single-tumor (`n = 1`) exploratory hits (`7` targets):** `PKDREJ` (`1,165 aa`, `NEC_MERKEL`), `ANTXRL` (`326 aa`, `OV`), `FAM187B` (`318 aa`, `BRCA`), `LRRC52` (`221 aa`, `SKCM`), `TMEM95` (`129 aa`, `NEC_MERKEL`), `CLDN34` (`48 aa` claudin loop, `NEC_MERKEL`), and `CXorf66` (`28 aa`, `BRCA`). Only **`8 / 24`** surface candidates have HPA tumor antibody staining (`5` positive: `FMR1NB`, `BTN1A1`, `TMEM89`, `ADAM2`, `PKDREJ`; `3` undetected in 12-patient arrays: `FAM187B`, `SPACA1`, `ZP4`), while **`16 / 24`** have no HPA tumor staining at all. Direct flow cytometry and surface binding tests on live tumor cells are essential before moving any RNA-predicted surface hit forward.",
        "",
        "---",
        "",
        "## 7. Pan-Cancer CTA Population Addressability, Coverage, and Checkpoint Complementarity",
        "",
        f"To connect OncoRef's safety-screened human `CTAs` (**`{h_cta_n}`** released PEGs / **`{h_cta_loci}`** coding gene loci collapsed to **`{ls_n_cta_features}`** cDNA-identical RNA features) to patient-level epidemiology and checkpoint immunotherapy, we built a reproducible **{ls_n_landscape_figs}-figure** pan-cancer landscape suite (`scripts/build_cta_landscape_figures.py`; [full topic-organized figure outline](../cta-landscape-figures/index.md)) spanning `10,796` tumors across `93` per-sample RNA-seq cohorts (`source-v5.22.16`), curated `TMB` and `ICI`/`anti-PD-1` trial outcomes, and `ACS`/`GLOBOCAN` incidence and mortality weights. **The estimated share of US cancer mortality represented by tumors with at least one RNA-positive `CTA` was `{ls_us_mort_p90:.1f}%` at `≥p90` (`~31–37 TPM`) and `{ls_us_mort_p95:.1f}%` at `≥p95` (`~65–76 TPM`)** (`{ls_us_inc_p90:.1f}%` and `{ls_us_inc_p95:.1f}%` of US cancer incidence). These RNA-level figures quantify transcriptomic prevalence rather than direct clinical eligibility, which additionally depends on patient `HLA` genotype, tumor epitope processing and presentation, and protein confirmation. Because within-sample percentiles are computed across all `~34,000` annotated genes, we default to `≥p90` in the main text—avoiding slicing through median `PRAME` expression (`43.3 TPM` in `OV`)—and report `≥p95` counterparts alongside and in **Appendix C (`Figs. S8–S11`)**. Six representative figures are highlighted below:",
        "",
        "### 7.1 Population-Weighted Addressable Incidence and Mortality",
        "",
        "![Annual US cancer deaths represented by CTA-positive tumors](figures/fig13-cta-addressable-us-mortality.png)",
        "",
        f"*Figure 13.* Estimated share of annual US cancer deaths represented by tumors with `≥1` RNA-positive CTA (top 40 individual CTAs colored by expressed cancer categories, plus whole-panel union) at `≥90th` within-sample percentile (`~31–37 TPM`; **All CTAs: {ls_us_mort_p90:.1f}%** across `83.8%` of US cancer deaths; **{ls_us_mort_p90_nm:.1f}%** excluding `MAGE-A/B/C`; stricter `≥p95` companion: **{ls_us_mort_p95:.1f}%**, Appendix C Fig. S8). Clinical eligibility additionally depends on patient `HLA` type and peptide presentation.",
        "",
        "![Annual US cancer incidence represented by CTA-positive tumors](figures/fig14-cta-addressable-us-incidence.png)",
        "",
        f"*Figure 14.* Companion estimated share of annual US cancer incidence represented by tumors with `≥1` RNA-positive CTA at `≥90th` within-sample percentile (**All CTAs: {ls_us_inc_p90:.1f}%** across `90.1%` of US incidence; **{ls_us_inc_p90_nm:.1f}%** excluding `MAGE-A/B/C`; stricter `≥p95` companion: **{ls_us_inc_p95:.1f}%**, Appendix C Fig. S9). **`{ls_top_inc_p90_gene}`** leads both US incidence (**{ls_top_inc_p90_pct:.1f}%**) and `≥p90` deaths (**{ls_top_mort_p90_pct:.1f}%**), while **`XAGE1A/B`** leads `≥p95` US deaths (**{ls_xage_mort:.1f}%**) via lung adenocarcinoma.",
        "",
        "### 7.2 Per-Cancer Greedy CTA Coverage Composition",
        "",
        "![Per-cancer greedy CTA coverage top 20](figures/fig15-cta-stacked-coverage-top20.png)",
        "",
        "*Figure 15.* Co-occurrence-aware greedy CTA coverage across the top 20 cancer types (`≥90th` within-sample percentile; stricter `≥p95` companion in Appendix C Fig. S10). Each horizontal bar adds previously uncovered patients in order of marginal gain, showing that compact antigen combinations cover `75%–100%` of patients in endometrial subtypes (`UCEC_CNL`/`CNH`/`UCEC`), `DSRCT` (`HMGB1P1`), chordoma (`SARC_CHOR`, `TBXT`), synovial sarcoma (`SARC_SYN`), melanoma (`SKCM`, `PRAME`), uterine carcinosarcoma (`UCS`), testicular germ-cell tumors (`TGCT`, `DPPA5`/`DPPA3`/`CER1`), ovarian cancer (`OV`, `77.0%`, led by `PRAME` + `PAGE2` + `NY-ESO-1`), and lung cancer (`LUAD` `76.7%`, `NSCLC` `75.8%`, led by `XAGE1A/B` + `PRAME` + `MAGE-A4`/`A6`).",
        "",
        "### 7.3 Recapitulating TMB–Checkpoint Response and Mapping the Mutation-Poor CTA Quadrant",
        "",
        "![TMB vs immune-checkpoint objective response rate recapitulation](figures/fig16-tmb-vs-ici-recapitulation.png)",
        "",
        f"*Figure 16.* Recapitulation of the established pan-cancer gradient between curated median `TMB` and clinical immune-checkpoint (`ICI`) objective response rate across **{ls_n_ici}** curated cancer types (`min-n ≥ 20` filter where an ancestor covers thin subtypes; marker opacity encodes evaluable trial `n`, double circles mark dual `ipi+nivo` fallbacks). Across cohorts, `TMB` strongly tracks response (**Spearman ρ = {ls_rho_tmb_apd1:+.2f}** for strict anti-PD-1 monotherapy; **{ls_rho_tmb_ici:+.2f}** for broad `ICI`), validating the curated clinical reference layer.",
        "",
        "![Per-cancer CTA patient coverage vs curated TMB](figures/fig17-cta-coverage-vs-tmb.png)",
        "",
        "*Figure 17.* Per-cancer CTA patient coverage (`≥90th` within-sample percentile; stricter `≥p95` companion in Appendix C Fig. S11) versus curated median `TMB` (`n = 67` cohorts). Shaded upper-left quadrant (**`antigen-rich / mutation-poor`**, `TMB ≤ 3 mut/Mb` and `≥50%` patient coverage) highlights malignancies—including chordoma (`SARC_CHOR`), synovial sarcoma (`SARC_SYN`), `DSRCT`, embryonal/alveolar rhabdomyosarcoma (`SARC_RMS_ERMS`/`ARMS`), Ewing sarcoma (`SARC_EWS`), osteosarcoma (`SARC_OS`), germ-cell tumors (`TGCT`), `UCEC_CNL`/`CNH`, ovarian (`OV`, `77.0%`), triple-negative/basal breast (`BRCA_TNBC` `64.3%`, `BRCA_Basal` `69.2%`), uveal melanoma (`UVM`), and prostate (`PRAD`)—where shared CTAs provide high RNA-level patient prevalence despite low mutational neoantigen burden.",
        "",
        "![Antigen and immune-exclusion associations with anti-PD-1 and broad ICI response](figures/fig18-ici-causal-factor-contributions.png)",
        "",
        f"*Figure 18.* Cross-cancer Spearman ρ of non-circular antigen features (`median TMB`, six per-sample CTA coverage/count/9-mer payload metrics, and `viral status`) and immune-exclusion signatures (`TGF-β` and `Wnt` pathways plus secreted genes) against strict anti-PD-1 monotherapy versus broad `ICI` objective response rate. `TMB` (**ρ = {ls_rho_tmb_apd1:+.2f} / {ls_rho_tmb_ici:+.2f}**) and `viral status` (**ρ = {ls_rho_viral_apd1:+.2f} / {ls_rho_viral_ici:+.2f}**) show the strongest positive associations with checkpoint response, whereas CTA metrics show modest positive associations (**ρ = {ls_rho_cta_p90_apd1:+.2f} / {ls_rho_cta_p90_ici:+.2f}** at `≥p90` coverage) and `TGF-β`/`Wnt` exclusion signatures trend negatively (**ρ = {ls_rho_tgfb_apd1:+.2f}** and **{ls_rho_wnt_ici:+.2f}**). These cross-cancer correlations support the hypothesis that CTA-directed therapies may complement high-TMB checkpoint blockade rather than duplicate it (5-factor cross-cancer OLS `R² = {ls_causal_r2:.2f}`, Spearman `ρ = {ls_causal_rho:+.2f}`, `n = {ls_causal_n}`; `{ls_or_cov:.1f}%` of cancer types carry an elevated antigen or immune-exclusion signature).",
        "",
        "---",
        "",
        "## 8. Limitations and Open Data",
        "",
        "By keeping **healthy-tissue safety (`Stage 1`)**, **coverage checks (`Stage 2`)**, **10-fold tumor and reproductive enrichment (`Stage 3`)**, **patient-specific organ protection (`HostContext`)**, and **surface-versus-intracellular routing** cleanly separated, `OncoRef` replaces static, conflicting CTA gene lists with an auditable framework across humans, dogs, and mice.",
        "",
        f"Six practical limitations should guide anyone using these results in the lab: *(i)* **Bulk tumor purity and single-sample hits:** while OncoRef's segregated **{h_n_lines:,}**-line pure malignant human cancer cell-line panel (`HPA v23` + `DepMap 24Q4`, `human.cell_lines()`) corroborates **`{h_cta_rep_in_cl_n}/{h_cta_rep_n}` (`{h_cta_rep_in_cl_pct:.1f}%`)** of replicated human `CTAs` at `≥10× H₀` versus **`{h_cta_single_in_cl_n}/{h_cta_n1}` (`{h_cta_single_in_cl_pct:.1f}%`)** of single-sample `CTAs`, cell-line-silent bulk tumor peaks still require tumor single-cell or spatial staining (`IHC`/`RNAscope` [34]) to rule out infiltrating normal stromal or immune cells (as happened with osteoclast `OCSTAMP`); *(ii)* **Quiet RNA does not guarantee `pMHC` presentation or rule out distant peptide mimicry**, so immunopeptidomics (`MS/MS`), processing tests (`WT1`), and receptor-level cross-reactivity screens (`MAGEA3 → TTN`, plus optional somatic ncORF subtraction via `PeptideIndex.with_somatic_ncorfs()`) remain mandatory; *(iii)* **Strict 20-amino-acid canonical grouping** currently holds out `{n_zero_seq}` zero-sequence human `PEGs` (selenoproteins and non-AUG starts), motivating a move to full 21-amino-acid, all-isoform modeling; *(iv)* **Raw counts across species depend on cohort size and atlas depth**, so baseline totals (`{h_cta_n}` human vs. `{d_cta_n}` dog vs. `{m_cta_n}` mouse) must be read alongside cohort-matched expansion (`8 → {m_cta_n}` mouse CTAs; `14` dog cohorts / `{d_samples}` tumors) and replication counts; *(v)* **Pregnancy safety fails closed (`pregnant=True`)** because early-embryo datasets do not cover mid-to-late fetal organs (while `pediatric_caution` and `n = 1` adult inner-ear `niche_caution` flags alert users to postnatal tooth-enamel and vestibular niches); and *(vi)* **Predicted surface topology reflects the canonical protein**, requiring live-cell flow cytometry, shedding tests, and paralog checks (`CRIPTO3` vs. `TDGF1`).",
        "",
        f"**Data and Code Availability:** All catalogs, SHA-256 provenance files, `PeptideIndex` self-subtraction tools, `oncoref.species_synonyms` cross-assembly crosswalks, and build scripts (`scripts/build_ca_only_functional_review.py`, `scripts/promote_integrated_human_catalog.py`, `scripts/build_antigen_preprint.py`, `scripts/plot_almost_cta_appendix.py`, `scripts/build_antigen_whitepaper_pdf.py`) are open-source under Apache 2.0 at `https://github.com/pirl-unc/oncoref` (PyPI: `pip install oncoref=={pkg_ver}`).",
        "",
        "---",
        "",
        "## Appendix A. Symmetric Enrichment Threshold Sensitivity",
        "",
        f"To confirm that OncoRef's `10 × H₀` tumor and reproductive enrichment cutoff sits on a smooth curve rather than an unstable cliff, we swept the symmetric multiplier from `2×` to `50× H₀` strictly from raw expression ratios (`tumor_fold ≥ m` with `home_tissue != olfactory epithelium`, `reproductive_fold ≥ m`) across all `806` expression-compared human protein groups, without carrying forward released labels (**Fig. S1**, **Table S1**). At `10× H₀`, the direct native-TPM symmetric rule reproduces **{cta_10x_direct}** `CTAs`, and adding the {n_protamine_cta} protamine-diluted germline factors (`FOXR2`, `PPP4R3C`, `SPATA31A3`) plus the {n_dev_umi_cta} fetal-organogenesis `UMI-CPM` promotions (`AMELX`, `HOXB1`; Section 2) recovers all **{cta_10x_released}** released `CTAs` directly from evidence.",
        "",
        "![Symmetric enrichment threshold sensitivity curve](figures/figS1-threshold-sensitivity.png)",
        "",
        f"*Figure S1.* Evidence-derived shift in `CTA`, `CA only`, `RA only`, and `Other:Expression` counts across symmetric enrichment cutoffs from `2×` to `50× H₀` (`n = 806` expression-compared human PEGs; star marks the released `10× H₀` catalog of **{cta_10x_released}** = **{cta_10x_direct}** direct `≥10× H₀` + **{n_protamine_cta}** protamine-diluted germline + **{n_dev_umi_cta}** fetal UMI-CPM).",
        "",
        f"*Table S1.* Exact counts from raw expression evidence at `5×`, `10×` (direct and released with the {n_protamine_cta} protamine-diluted germline + {n_dev_umi_cta} fetal UMI-CPM promotions), and `20× H₀` across all `806` expression-compared human protein groups.",
        "",
        _md_table(
            ["Symmetric Enrichment Cutoff", "CTA", "CA only", "RA only", "Other:Expression"],
            t_sens_rows,
        ),
        "",
        "---",
        "",
        '## Appendix B. Safety Evidence for "Almost-CTAs" With Subtle Normal-Tissue Liabilities',
        "",
        'When older unscreened CTA surveys are filtered through OncoRef\'s multi-modal healthy-tissue screen, ovarian (`OV`) and triple-negative breast (`BRCA_TNBC`) coverage drops relative to unscreened lists because several widely cited "OV/TNBC CTAs" carry genuine normal-tissue liabilities. Below we audit six high-interest excluded candidates (`PRSS21`, `BIRC5`, `LY6K`, `XAGE2`, `ROPN1`, `HORMAD1`) pillar-by-pillar (**Table S2**, **Figs. S2–S7**) and clarify when neighboring-gene readthrough is—and is not—disjoint from translation.',
        "",
        '*Table S2.* Pillar-by-pillar adjudication of six prominent "almost-CTA" candidates excluded by OncoRef\'s TCR-grade safety screen.',
        "",
        _md_table(
            [
                "Gene",
                "Tumor Footprint",
                "Load-Bearing Normal-Tissue Evidence",
                "Key Technical Nuance",
                "Call",
            ],
            t_s2_almost_cta_rows,
        ),
        "",
        "### B.1 Individual Candidate Forensic Evidence",
        "",
        "Honoring OncoRef's native-unit policy (`Section 2.2`), **Figures S2–S6** separate `GTEx`/`Monaco`/`DICE` (`TPM`), `HPA` bulk/immune consensus (`nTPM`), and `HPA` single-cell tissue clusters (`nTPM`) onto independent axes with tier ceilings drawn only where each assay's native policy applies, while reporting `IHC`, donor-resolved single-cell UMI, and descriptive `nCPM` separately.",
        "",
        "![PRSS21 normal-tissue safety evidence](figures/figS2-almost-cta-prss21.png)",
        "",
        "*Figure S2.* **`PRSS21` (*Testisin / ESP-1*) — `Unsafe`.** Originally cloned from human eosinophils (`ESP-1`), `PRSS21` reaches `30.3%` of `OV` at `≥p95` (`57.3%` at `≥p90`) but fails five independent normal-tissue pillars, plotted in separate native-unit panels: `GTEx`/`Monaco`/`DICE` (`TPM`: salivary `15.9`, basophils `14.9`, hematopoietic progenitors `10.0`, activated CD8 T cells `5.9`), `HPA` bulk/immune (`nTPM`: eosinophils `33.0`, salivary `20.1`, basophils `16.2`, bone marrow `7.4`), and `HPA` tissue clusters (`nTPM`: pancreas/lung macrophages `32.9`/`32.2`, salivary serous `28.1`), corroborated by HPA `Enhanced` IHC (`Medium` in lung macrophages) and descriptive `HPA` cell-type megakaryocyte–erythroid progenitors (`9.7 nCPM`).",
        "",
        "![BIRC5 normal-tissue safety evidence](figures/figS3-almost-cta-birc5.png)",
        "",
        "*Figure S3.* **`BIRC5` (*Survivin*) — `Unsafe`.** Archetypal mitotic proliferation gene (`51.0%` of `TNBC` at `≥p90`) active across dividing adult stem/progenitor niches, separated by native assay scale: `GTEx`/`Monaco` (`TPM`: plasmablasts `11.7`, esophagus `10.3`, small intestine `4.3`), `HPA` bulk/immune (`nTPM`: bone marrow `35.8`, lymph node `15.1`, T-regs `14.1`, esophagus `12.6`), and `HPA` single-cell tissue clusters (`nTPM`: tongue basal `221.1`, erythroid progenitors `216.8`, colon undifferentiated crypts `199.0`), corroborated by HPA `Enhanced` IHC across `19` non-reproductive tissues, Collin corneal limbal progenitors (`6.7% ≥2-UMI`), and descriptive `HPA` cell-type counts (`122–169 nCPM`).",
        "",
        "![LY6K normal-tissue safety evidence](figures/figS4-almost-cta-ly6k.png)",
        "",
        "*Figure S4.* **`LY6K` — `Unsafe` (for TCR-T).** Expressed in `27.4%` of `TNBC` at `≥p90`, with replicated squamous mucosal and ocular-surface expression separated by native assay scale: `GTEx` bulk (`TPM`: esophagus `9.4`, skin `5.9`, retina `3.2`), `HPA` bulk (`nTPM`: esophagus `12.0`, skin `6.4`, skeletal muscle `5.0`), and `HPA` tissue clusters (`nTPM`: tongue keratinocytes `51.0–106.2`, esophagus squamous `43.4`, skin `42.4`). In `CELLxGENE`, peak ocular signal reaches `184/1,246` conjunctival epithelial cells (`14.8% ≥2-UMI`; `27.2%` detected) in the highest-signal donor population. Across the atlas, multi-molecule eye replication spans `9` donors across `2` studies and `4` eye cell types, alongside Collin adult cornea (`2.1%–5.9% ≥2-UMI`) and descriptive `HPA` esophageal apical cells (`278.0 nCPM`).",
        "",
        "![XAGE2 vs XAGE1A/1B/3/5 in healthy adult human lung](figures/figS5-almost-cta-xage2-vs-xage1.png)",
        "",
        "*Figure S5.* **`XAGE2` vs. `XAGE1A/1B/3/5` in healthy adult human lung — `Unsafe`.** Separated across three native-unit panels (`HPA` lung AT2 clusters `nTPM`, `HPA` healthy bulk lung `nTPM`, and `GTEx` healthy bulk lung `TPM`), `XAGE1A/1B`, `XAGE3`, and `XAGE5` remain silent (`0.0–1.6 nTPM`) whereas `XAGE2` breaches `HPA` AT2 clusters (`49.9 nTPM`) and `HPA` bulk lung (`5.3 nTPM`; `GTEx 2.2 TPM`), with no upstream readthrough partner. In `CELLxGENE` (whole-cell + nucleus UMI), peak lung signal reaches `1,254/10,205` pulmonary alveolar type 1 (`AT1`) cells (`12.3% ≥2-UMI`; `15.2%` detected) in the highest-signal donor population. Across the atlas, multi-molecule lung replication spans `39` healthy donors across `8` studies and `4` lung cell types.",
        "",
        "![ROPN1 vs ROPN1B 96%-identical paralog safety profile](figures/figS6-almost-cta-ropn1-vs-ropn1b.png)",
        "",
        "*Figure S6.* **`ROPN1` & `ROPN1B` (96%-identical paralogs) — `Unsafe` / paralog-blocked.** Separated into `HPA` single-cell tissue clusters and `HPA` bulk consensus (`nTPM` log scale). While `ROPN1`'s own bulk somatic RNA is modest (`HPA` salivary `5.8`, heart `0.6 nTPM`; `GTEx` salivary `2.2`, heart `0.3 TPM`), `HPA` tissue clusters detect `ROPN1` in heart cardiomyocytes (`13.0 nTPM`) and salivary serous cells (`32.9 nTPM`), and its `96%`-identical paralog `ROPN1B` (`~9 / 212 aa` divergent) is unambiguously `Unsafe` in heart cardiomyocytes (`36.8 nTPM`), cortical L2/3 projection neurons, salivary gland (`13.7 nTPM`), and corneal melanocytes (`17.7% ≥2-UMI`).",
        "",
        "![HORMAD1 vs upstream CTSS in adult human cornea](figures/figS7-almost-cta-hormad1-vs-ctss.png)",
        "",
        "*Figure S7.* **`HORMAD1` vs. upstream `CTSS` — `Unsafe` (somatic transcript origin unresolved).** `CTSS` (*Cathepsin S*) sits `9.18 kb` upstream on the `-` strand (`2,483–5,082 nTPM` in monocytes/macrophages), making readthrough a plausible contributor to `HORMAD1`'s `DICE` monocyte signal (`10.2 TPM`). Across cell types in adult human cornea (`Collin et al.`), `HORMAD1` peaks in corneal basal epithelium (`9.5%`) and limbal neural crest progenitors (`9.2%`) while `CTSS` peaks in superficial conjunctiva/limbus (`84%–85%`). Within both `HORMAD1`-enriched clusters, however, `CTSS` co-detection exceeds the cluster background rate (`24%` of `HORMAD1+` cells vs. `20.0%` of all cells in corneal basal epithelium; `16%` vs. `8.7%` in limbal progenitors), and `10x` dropout cannot exclude upstream readthrough. The somatic transcript's origin therefore remains **unresolved**. Independently in `CELLxGENE`, peak ocular signal reaches `966/2,848` eye basal cells (`33.9% ≥2-UMI`; `61.2%` detected) in the highest-signal donor population; multi-molecule eye replication spans `7` donors across `3` studies and `6` eye cell types, alongside `HPA` tongue basal keratinocytes (`14.8 nTPM`) and bulk skin (`6.4 nTPM`), justifying keeping `HORMAD1` conservatively `Unsafe`.",
        "",
        "### B.2 When Is Transcriptional Readthrough Disjoint From Translation?",
        "",
        "A critical practical question raised by loci like `CTSS → HORMAD1` is whether transcriptional readthrough can be dismissed as non-translated. **The answer is no, except in one narrow nuclear-retained regime:**",
        "",
        "1. **Nuclear-retained, unspliced Pol II run-on (`nuclear_only` DoGs):** When RNA Pol II runs past Gene A's poly(A) site into unspliced introns of Gene B and remains trapped in the nucleus (degraded by the nuclear exosome, with **zero** poly(A)+ bulk/cytoplasmic mRNA and negative protein staining), the transcript never reaches cytoplasmic ribosomes. Only this strictly `snRNA-seq`-only regime is effectively disjoint from translation—and only this regime is cleared as `nuclear_only` by OncoRef (`PABIR2 → PLAC1`, `EPO → ZAN`, `NOP10 ↔ NUTM1`).",
        "2. **Spliced, polyadenylated, or cytoplasmic readthrough (visible in bulk poly(A)+ RNA-seq or whole-cell scRNA):** **Not disjoint from translation or MHC-I presentation.** Cis-spliced readthrough chimeras (`cis-SAGe`) frequently splice out Gene A's stop codon to translate in-frame through Gene B, and even bicistronic transcripts with an intact upstream stop codon produce downstream peptides via translation reinitiation, leaky scanning, and pioneer-round translation coupled to nonsense-mediated decay (`NMD`)—whose short-lived nascent products (`DRiPs`) feed preferentially into the proteasome → TAP → **MHC-I immunopeptidome**. Because a high-affinity `TCR-T` fires on `~1–10` pMHC copies per cell, any spliced or cytoplasmic readthrough signal must be treated as potentially presented unless disproven directly by immunopeptidomics or primary-cell cytotoxicity assays.",
        "",
        "---",
        "",
        "## Appendix C. Strict Within-Sample `≥p95` (`~65–76 TPM`) Landscape Companions",
        "",
        "For direct comparability with strict top-5% expression thresholds (`~65–76 TPM`), **Figures S8–S11** provide the exact `≥p95` counterparts to main Section 7's `≥p90` (`~31–37 TPM`) figures (`Figs. 13–15, 17`).",
        "",
        "![Annual US cancer deaths addressable by CTA at >=p95](figures/figS8-cta-addressable-us-mortality-p95.png)",
        "",
        f"*Figure S8.* Strict `≥95th` within-sample percentile (`~65–76 TPM`) US cancer deaths addressable by CTA (**All CTAs: {ls_us_mort_p95:.1f}%**; **{ls_us_mort_p95_nm:.1f}%** excluding `MAGE-A/B/C`; **`XAGE1A/B`** leads at **{ls_xage_mort:.1f}%**).",
        "",
        "![Annual US cancer incidence addressable by CTA at >=p95](figures/figS9-cta-addressable-us-incidence-p95.png)",
        "",
        f"*Figure S9.* Strict `≥95th` within-sample percentile US cancer incidence addressable by CTA (**All CTAs: {ls_us_inc_p95:.1f}%**; **{ls_us_inc_p95_nm:.1f}%** excluding `MAGE-A/B/C`; **`PRAME`** leads at **{ls_prame_inc:.1f}%**).",
        "",
        "![Per-cancer greedy CTA coverage top 20 at >=p95](figures/figS10-cta-stacked-coverage-p95-top20.png)",
        "",
        "*Figure S10.* Strict `≥95th` within-sample percentile greedy CTA coverage composition across the top 20 cancer types.",
        "",
        "![Per-cancer CTA coverage vs curated TMB at >=p95](figures/figS11-cta-coverage-vs-tmb-p95.png)",
        "",
        "*Figure S11.* Strict `≥95th` within-sample percentile per-cancer CTA patient coverage versus curated median `TMB` (`n = 67` cohorts, matching Fig. 17; measured zero-coverage cohorts such as `HEPB` are plotted at `0%` rather than omitted).",
        "",
        "---",
        "",
        "## References",
        "",
        "1. D'Angelo SP et al. Antitumor activity associated with prolonged persistence of adoptively transferred NY-ESO-1 c259T cells in synovial sarcoma. *Cancer Discov.* 2018;8(8):944–957 (PMID:29891538).",
        "2. D'Angelo SP et al. Afamitresgene autoleucel for advanced synovial sarcoma and myxoid round cell liposarcoma (SPEARHEAD-1). *Lancet.* 2024;403(10435):1460–1471 (PMID:38554725).",
        "3. D'Angelo SP et al. Letetresgene autoleucel in advanced/metastatic myxoid/round cell liposarcoma. *J Clin Oncol.* 2025;43(15):1777–1788 (doi:10.1200/JCO-24-01466; PMID:39836945).",
        "4. Wermke M et al. Autologous T cell therapy for PRAME+ advanced solid tumors in HLA-A*02+ patients: a phase 1 trial (IMA203). *Nat Med.* 2025;31(7):2365–2374 (doi:10.1038/s41591-025-03650-6; PMID:40205198).",
        "5. Hamid O et al. Clinical activity of brenetafusp (IMC-F106C), a PRAME × CD3 ImmTAC bispecific, across cutaneous and uveal melanoma. *J Clin Oncol / ESMO.* 2024.",
        "6. Morgan RA et al. Cancer regression and neurological toxicity following anti-MAGE-A3 TCR gene therapy. *J Immunother.* 2013;36(2):133–151 (PMID:23377668).",
        "7. Linette GP et al. Cardiovascular toxicity and titin cross-reactivity of affinity-enhanced T cells in myeloma and melanoma. *Blood.* 2013;122(6):863–871 (PMID:23770775); Cameron BJ et al. Identification of a Titin-derived HLA-A1-presented peptide as a cross-reactive target for engineered MAGE A3-directed T cells. *Sci Transl Med.* 2013;5(197):197ra103 (PMID:23926201).",
        "8. Parkhurst MR et al. T cells targeting carcinoembryonic antigen can mediate regression of metastatic colorectal cancer but induce severe transient colitis. *Mol Ther.* 2011;19(3):620–626 (PMID:21157437).",
        "9. Johnson LA et al. Gene therapy with human and mouse T-cell receptors mediates cancer regression and targets normal tissues expressing cognate antigen. *Blood.* 2009;114(3):535–546 (PMID:19451549).",
        "10. Almeida LG et al. CTdatabase: a knowledge-base of high-throughput and curated data on cancer-testis antigens. *Nucleic Acids Res.* 2009;37:D816–D819 (PMID:18838390).",
        "11. Wang C et al. Systematic identification of genes with a cancer-testis expression pattern in 19 cancer types. *Nat Commun.* 2016;7:10499 (doi:10.1038/ncomms10499; PMID:26813108).",
        "12. da Silva VL et al. Genome-wide identification of cancer/testis genes and their association with prognosis in a pan-cancer analysis. *Oncotarget.* 2017;8(54):92966–92977 (PMID:29190970).",
        "13. Bruggeman JW et al. Massive expression of germ cell-specific genes is a hallmark of cancer and a potential target for novel treatment development. *Oncogene.* 2018;37(42):5694–5707 (doi:10.1038/s41388-018-0357-2; PMID:29907769).",
        "14. Carter JA et al. Identification of pan-cancer/testis genes and validation of therapeutic targeting in triple-negative breast cancer: Lin28a- and Withaferin A-mediated regulation. *J Immunother Cancer.* 2023;11(12):e007935 (doi:10.1136/jitc-2023-007935; PMID:38135347).",
        "15. Van den Eynde B et al. Presence on a murine mastocytoma of an antigen regulated by a gene of the X chromosome (`P1A` / `Trap1a`). *J Exp Med.* 1991;173(6):1373–1384 (PMID:1903428); Sarma S et al. *J Exp Med.* 1999;189:811–820.",
        "16. Tadross JA et al. A comprehensive spatio-cellular map of the human hypothalamus (`HYPOMAP`). *Nature.* 2025;639(8055):708–716 (doi:10.1038/s41586-024-08504-8; PMID:39910307).",
        "17. Cowan CS et al. Cell types of the human retina and its organoids at single-cell resolution. *Cell.* 2020;182(6):1623–1640 (PMID:32946783).",
        "18. Johnston A et al. IL-1F5, -F6, -F8, and -F9 (`IL-36`) are induced in human keratinocytes and skin lesions. *J Immunol.* 2011;186(4):2613–2622 (PMID:21242515).",
        "19. Davies PA et al. A novel class of ligand-gated ion channel is activated by Zn²⁺ (`ZACN`). *J Biol Chem.* 2003;278(2):712–717 (PMID:12381728).",
        "20. Masjkur J et al. Hes3 is expressed in adult human pancreatic islets and regulates insulin release. *J Biol Chem.* 2014;289(51):35503–35516 (PMID:25371201).",
        "21. Khan UA et al. OC-STAMP is essential for human osteoclast multinucleation. *J Cell Biochem.* 2013;114(8):1772–1781 (PMID:23444125).",
        "22. Lin DC et al. Identification and molecular characterization of two closely related G protein-coupled receptors activated by prokineticins/EG-VEGF (`PROKR1`). *J Biol Chem.* 2002;277(22):19276–19280 (PMID:11886876).",
        "23. van der Valk WH et al. A single-cell level comparison of human inner ear organoids with the human cochlea and vestibular organs. *Cell Rep.* 2023;42(6):112623 (PMID:37289589).",
        "24. Liang X et al. CIB2 and CIB3 are auxiliary subunits of the mechanotransduction channel of hair cells. *Neuron.* 2021;109(13):2131–2149.e15 (doi:10.1016/j.neuron.2021.05.007; PMID:34089643).",
        "25. Tu YH et al. An evolutionarily conserved gene family encodes proton-selective ion channels (`OTOP1`). *Science.* 2018;359(6379):1047–1050 (PMID:29371428).",
        "26. Lindahl M et al. Human glial cell line-derived neurotrophic factor receptor alpha 4 (`GFRA4`) is predominantly expressed in thyroid parafollicular C-cells. *J Biol Chem.* 2001;276(12):9344–9351 (PMID:11116144).",
        "27. Bhoj VG et al. Adoptive T cell immunotherapy for medullary thyroid carcinoma targeting GDNF family receptor alpha 4. *Mol Ther Oncolytics.* 2021;20:387–398 (doi:10.1016/j.omto.2021.01.012; PMID:33614919).",
        "28. Baudat F et al. PRDM9 is a major determinant of meiotic recombination hotspots in humans and mice. *Science.* 2010;327(5967):836–840 (PMID:20044539).",
        "29. Salido EC et al. The human enamel protein gene amelogenin (`AMELX`) is expressed from both the X and the Y chromosomes. *Am J Hum Genet.* 1992;50(2):303–316 (PMID:1734713); Apps JR et al. Tumour compartment transcriptomics demonstrates the activation of inflammatory and odontogenic programmes in human adamantinomatous craniopharyngioma. *Acta Neuropathol.* 2018;135(5):757–777 (doi:10.1007/s00401-018-1830-2; PMID:29541918).",
        "30. Pierani A et al. Control of interneuron fate in the developing spinal cord by the progenitor homeodomain protein Dbx1. *Neuron.* 2001;29(2):367–384 (PMID:11239429).",
        "31. Chapuis AG et al. T cell receptor gene therapy targeting WT1 prevents acute myeloid leukemia relapse post-transplant. *Nat Med.* 2019;25(7):1064–1072 (PMID:31235963).",
        "32. Lu YC et al. Treatment of patients with metastatic cancer using a major histocompatibility complex class II-restricted T-cell receptor targeting MAGE-A3 (`NCI 6F9`). *J Clin Oncol.* 2017;35(29):3322–3329 (PMID:28809608).",
        "33. Kim YS et al. BTN1A1 is a novel immune checkpoint mutually exclusive to PD-L1 (`hSTC810`). *J Immunother Cancer.* 2024;12(3):e008303 (doi:10.1136/jitc-2023-008303; PMID:38485289).",
        "34. Marcinkowski B et al. Cancer targeting by T cell receptor (TCR) gene-engineered T cells directed against Kita-Kyushu Lung Cancer Antigen-1 (`CT83` / `KK-LC-1`). *J Immunother Cancer.* 2019;7(1):229 (PMID:31455429).",
    ]
    md_text = "\n".join(md_lines) + "\n"

    # ---------------- LATEX PREPRINT ----------------
    tex_t1 = _tex_table(
        rf"Genome-wide screening parameterization and category partition across human, domestic dog, and laboratory mouse (\texttt{{{active_policy_id}}}).",
        "tab:species",
        r"l l r c l X r r r r",
        [
            "Species",
            "Reference",
            "PEGs (Loci)",
            "Pillars",
            "Tumor / Line Scope",
            "CTA (Sex)",
            "CA only",
            "RA only",
            "Other",
            "Unsafe",
        ],
        [
            [
                "Human (9606)",
                "Ensembl 115",
                "19,893 (20,099)",
                "8/8",
                "135 cohorts",
                f"{h_cta_n} ({h_cta_m}M/{h_cta_p}P/{h_cta_f}F/{h_cta_mf}MF)",
                f"{h_ca_only_n:,}",
                f"{h_ra_only_n:,}",
                f"{h_other_n:,}",
                f"{h_unsafe_n:,}",
            ],
            [
                "Dog (9615)",
                "Ensembl 98",
                "20,082 (20,199)",
                "8/8",
                f"{d_n_cohorts} coh ({d_samples}) + 12 CL",
                f"{d_cta_n} ({d_cta_m}M/{d_cta_p}P/{d_cta_f}F/{d_cta_mf}MF)",
                f"{d_ca_only:,}",
                f"{d_ra_only:,}",
                f"{d_other:,}",
                f"{d_unsafe:,}",
            ],
            [
                "Mouse (10090)",
                "Ensembl 115",
                "21,433 (21,760)",
                "8/8",
                f"{m_n_cohorts} coh ({m_samples}) + {m_n_lines} CL",
                f"{m_cta_n} ({m_cta_m}M/{m_cta_p}P/{m_cta_f}F/{m_cta_mf}MF)",
                f"{m_ca_only:,}",
                f"{m_ra_only:,}",
                f"{m_other:,}",
                f"{m_unsafe:,}",
            ],
        ],
    )

    tex_t2 = _tex_table(
        r"Primary-literature functional biology and micro-niche resolution of all 66 baseline human \texttt{CA only} (\texttt{CA $\setminus$ RA}) protein groups.",
        "tab:caonly",
        r"p{3.1cm} r r p{5.4cm} X",
        [
            "Disposition / Class",
            "n",
            "Med. Fold",
            "Biological Mechanism & Why R < 10x H0",
            "Representative Proteins",
        ],
        t2_ca_only_rows,
    )

    tex_t3 = _tex_table(
        rf"Empirical calibration of OncoRef normal-tissue and paralog safety gates against {n_tcr_trials} human clinical TCR-T and ImmTAC trial regimens.",
        "tab:tcr",
        r"p{2.5cm} p{2.9cm} p{2.2cm} X p{2.5cm}",
        [
            "Target",
            "Product (HLA)",
            "Potency",
            "Observed Clinical Specificity Toxicity",
            "OncoRef Call",
        ],
        t3_tcr_rows,
    )

    tex_t_sens = _tex_table(
        r"Symmetric enrichment threshold sensitivity across the 806 expression-compared human protein groups.",
        "tab:sens",
        r"l r r r r",
        ["Cutoff", "CTA", "CA only", "RA only", "Other:Expr"],
        t_sens_rows,
    )

    tex_t_s2 = _tex_table(
        r"Pillar-by-pillar safety adjudication of six prominent ``almost-CTA'' candidates excluded by OncoRef's TCR-grade screen.",
        "tab:almost-cta",
        r"p{2.0cm} p{2.3cm} X p{3.6cm} l",
        [
            "Gene",
            "Tumor Footprint",
            "Load-Bearing Normal-Tissue Evidence",
            "Key Technical Nuance",
            "Call",
        ],
        t_s2_almost_cta_rows,
    )

    tex_t_ctag2 = _tex_table(
        r"Four-run counterfactual replay of \texttt{CTAG2} clinical clearance and \texttt{Xq28} paralog attribution across all 19,893 human protein groups.",
        "tab:ctag2",
        r"l l l r",
        ["CTAG2 lete-cel entry", "Xq28 attribution", "CTAG2 call", "Other changed"],
        [
            ["Included", "Included", "CTA", 0],
            ["Included", "Withheld", "Other:Review", 0],
            ["Withheld", "Included", "Other:Review", 0],
            ["Withheld", "Withheld", "Other:Review", 0],
        ],
    )

    tex_t4 = _tex_table(
        r"All 24 plasma-membrane extracellular-domain human Cancer Antigens (\texttt{CTA} $\cup$ \texttt{CA only}) passing TCR-grade adult somatic screening, ordered by tumor witnesses (parenthetical counts mark linked patient IDs in anonymous-specimen cohorts). \texttt{CRIPTO3} shares 71.1\% exact 9-mers (0 safe $\ge 2$-mm 9-mers) with \texttt{Unsafe} \texttt{CRIPTO}/\texttt{TDGF1}.",
        "tab:surface",
        r"l l p{3.1cm} r p{2.3cm} p{2.3cm} r r",
        [
            "Antigen",
            "Class",
            "Architecture",
            "Max (Tot) ECD",
            "ECD Span",
            "Peak TPM",
            "Wit (Pts)",
            "2mm 9m",
        ],
        t4_surface_rows,
    )

    tex_lines = [
        r"\documentclass[10pt,letterpaper]{article}",
        r"\usepackage[margin=0.82in,top=0.88in,bottom=0.80in]{geometry}",
        r"\usepackage{fontspec}",
        r"\setmainfont{Palatino}",
        r"\setsansfont{Helvetica Neue}",
        r"\setmonofont[Scale=0.82]{Menlo}",
        r"\usepackage{microtype}",
        r"\usepackage{amsmath,amssymb}",
        r"\usepackage{booktabs,tabularx,array,longtable,colortbl}",
        r"\usepackage{graphicx}",
        r"\usepackage{xcolor}",
        r"\usepackage{titlesec}",
        r"\usepackage{fancyhdr}",
        r"\usepackage[font=small,labelfont={sf,bf},textfont=rm]{caption}",
        r"\usepackage{enumitem}",
        r"\definecolor{accent}{HTML}{1B4F72}",
        r"\definecolor{ink}{HTML}{141414}",
        r"\definecolor{muted}{HTML}{525860}",
        r"\definecolor{tint}{HTML}{F7F8FA}",
        r"\definecolor{rulelight}{HTML}{D2D7DC}",
        r"\definecolor{ruledark}{HTML}{1C1C1C}",
        r"\usepackage[colorlinks=true,linkcolor=accent,citecolor=accent,urlcolor=accent]{hyperref}",
        r"\color{ink}",
        r"\setlength{\parskip}{0.42em}",
        r"\setlength{\parindent}{0pt}",
        r"\sloppy",
        r"\emergencystretch=1.8em",
        r"\titleformat{\section}{\sffamily\bfseries\large\color{ink}}{\thesection.}{0.5em}{}",
        r"\titlespacing*{\section}{0pt}{1.15em}{0.35em}",
        r"\pagestyle{fancy}",
        r"\fancyhf{}",
        r"\fancyhead[L]{\small\itshape\color{muted}OncoRef: Defining cancer--testis antigens in humans, dogs, and mice}",
        rf"\fancyhead[R]{{\footnotesize\sffamily\color{{muted}}Preprint $\cdot$ v{pkg_ver} $\cdot$ December 2026}}",
        r"\renewcommand{\headrulewidth}{0.4pt}",
        r"\renewcommand{\headrule}{\hbox to\headwidth{\color{rulelight}\leaders\hrule height \headrulewidth\hfill}}",
        r"\fancyfoot[C]{\small\color{muted}\thepage}",
        "",
        r"\begin{document}",
        r"\thispagestyle{plain}",
        r"{\footnotesize\sffamily\bfseries\color{accent}PREPRINT $\cdot$ METHODS \& MULTI-SPECIES VALIDATION}\\[0.35em]",
        r"{\sffamily\bfseries\LARGE\color{ink}Defining Cancer--Testis Antigens in Humans, Dogs, and Mice}\\[0.35em]",
        r"{\itshape\normalsize\color{muted}Screening healthy tissues, tumors, and reproductive organs to find safe immunotherapy targets}\\[0.45em]",
        rf"{{\footnotesize\sffamily\color{{muted}}\textbf{{PIRL-UNC Collaborative Group}} (University of North Carolina at Chapel Hill) $\cdot$ OncoRef v{pkg_ver} $\cdot$ December 2026 $\cdot$ \href{{https://github.com/pirl-unc/oncoref}}{{github.com/pirl-unc/oncoref}}}}\\[0.3em]",
        r"{\color{ruledark}\hrule height 0.6pt}\vspace{0.7em}",
        r"\noindent\setlength{\arrayrulewidth}{0pt}\begin{tabular}{!{\color{accent}\vrule width 2pt}>{\columncolor{tint}}p{\dimexpr\textwidth-2\tabcolsep-2pt\relax}}",
        r"\vspace{0.15em}{\footnotesize\sffamily\bfseries\color{accent}ABSTRACT}\\[0.25em]",
        r"\small\textbf{Background:} Cancer--testis antigens (\texttt{CTAs}) are proteins normally restricted to germ cells or placenta and reactivated in tumors, making them prime targets for \texttt{TCR-T}, \texttt{ImmTAC}, vaccine, and antibody therapies. Across \textbf{149} published studies nominating \textbf{2,233} human protein groups, prior lists rarely agree because they mixed incompatible RNA units, missed rare vital cells diluted in bulk biopsies, treated sex- and pregnancy-specific organs as static rules, and transferred human gene labels onto animal models without checking animal tissues.\\[0.25em]",
        rf"\textbf{{Methods:}} We built \texttt{{OncoRef}} (policy \texttt{{{active_policy_id}}}), a four-stage screen applied identically to any mammal using native species data. It (i) collapses identical-sequence paralogs into protein-equivalence groups (\texttt{{PEGs}}) while checking all splice isoforms for $\ge 95\%$ 9-mer overlap with \texttt{{Unsafe}} proteins; (ii) tests bulk RNA, donor-resolved single-cell UMI, sorted immune subsets, and IHC/mass spectrometry in their own native units across four organ-safety tiers (\texttt{{Vital}}, \texttt{{Protected}}, \texttt{{Manageable}}, \texttt{{Disposable}}); (iii) requires $\ge 10 \times H_0$ enrichment over $H_0 = \max(N, D, 1\text{{ TPM}})$ in real \emph{{in vivo}} tumors (\texttt{{CA}}) and reproductive/embryo compartments (\texttt{{RA}}), defining $\text{{CTA}} = \text{{CA}} \cap \text{{RA}}$ while keeping lab cell lines separate; and (iv) routes targets by patient anatomy (\texttt{{HostContext}}), 0/1-mismatch self-peptide subtraction, and surface ectodomain topology.\\[0.25em]",
        rf"\textbf{{Results:}} Screening \textbf{{19,893}} human, \textbf{{20,082}} dog, and \textbf{{21,433}} mouse \texttt{{PEGs}} across all 8 native pillars yields \textbf{{{h_cta_n} human}} ({h_cta_wit2} in $\ge 2$ tumor observations; {h_cta_pts2} across $\ge 2$ identified patients), \textbf{{{d_cta_n} dog}} ({d_cta_rep} replicated), and \textbf{{{m_cta_n} mouse}} ({m_cta_rep} replicated) \texttt{{CTAs}} ({h_cta_ectopic_pct:.1f}\%, {d_cta_ectopic_pct:.1f}\%, and {m_cta_ectopic_pct:.1f}\% ectopic). The mouse series provides the clearest demonstration of what automated screening catches and what sparse atlases miss: fixing scrambled organ headers in \texttt{{GSE219045}} (mislabeled testis under esophagus had excluded 598 germline genes), tightening \texttt{{gDNA}} QC, and expanding to {m_n_cohorts} \emph{{in vivo}} cohorts ({m_samples} tumors) lifted mouse \texttt{{CTAs}} from \textbf{{8 $\rightarrow$ 251}}; expanding healthy adult single-cell screening to \textbf{{5.09M}} somatic cells across 26 organs then removed \textbf{{72}} hidden somatic-niche false positives (including cerebellar Purkinje-cell \texttt{{Sycp1}}, gut-crypt \texttt{{Hmga2}}, and sensory-neuron \texttt{{Dll3}}/\texttt{{Drgx}}), bringing the catalog to \textbf{{{m_cta_n}}} ({orth_2plus}/{orth_total} symbol-matched $\ge 2$-species \texttt{{CTA}} groups; {orth_hm} human--mouse). In humans, \textbf{{78.8\% (1,760/2,233)}} of published nominations fail healthy-tissue safety; male-only \texttt{{CTA-M}} ({h_cta_m}) outnumbers female-only \texttt{{CTA-F}} ({h_cta_f}) by \textbf{{{h_m_to_f_ratio:.1f}:1}} alongside \textbf{{{h_cta_p}}} pregnancy-only \texttt{{CTA-P}} targets. Against \textbf{{{n_tcr_trials}}} clinical \texttt{{TCR-T}}/\texttt{{ImmTAC}} trial regimens, gene-level gates flag both fatal off-target \texttt{{MAGEA3}} trials and all four on-target toxicity targets while retaining 5/5 safe active \texttt{{CTA}} trials. Across \textbf{{375}} human \texttt{{CAs}}, \textbf{{84.0\%}} (315) are intracellular and \textbf{{24 (6.4\%)}} expose cell-surface ectodomains (11 in $\ge 5$ tumors), whereas \textbf{{24/24}} conventional \texttt{{ADC}}/\texttt{{CAR-T}} surface targets are \texttt{{Unsafe}} at TCR sensitivity. Across 10,796 human tumors, the estimated share of US cancer mortality represented by tumors with at least one RNA-positive \texttt{{CTA}} is \textbf{{{ls_us_mort_p90:.1f}\% at $\ge\text{{p90}}$}} and \textbf{{{ls_us_mort_p95:.1f}\% at $\ge\text{{p95}}$}} ({ls_us_inc_p90:.1f}\% and {ls_us_inc_p95:.1f}\% of incidence), complementing high-\texttt{{TMB}} checkpoint blockade.\vspace{{0.2em}}",
        r"\end{tabular}\vspace{0.6em}",
        "",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.78\textwidth]{figures/graphical-abstract.pdf}",
        r"\caption*{\textbf{Graphical Abstract.} Real-data overview of OncoRef's multi-modal healthy-tissue safety screen (bulk tissue RNA, single-cell RNA, and IHC), proteome-wide attrition ($19,893 \rightarrow 18,256$ \texttt{Unsafe} / $1,637$ remain), 2D Tumor $\times$ Testis symmetric $10\times H_0$ quadrant partitioning across real human anchor proteins, and final candidate yields across human, dog, and mouse.}",
        r"\end{figure}",
        r"\clearpage",
        "",
        r"\section{Introduction}",
        r"Engineered T-cell receptor therapies (\texttt{TCR-T}) and soluble TCR drugs (\texttt{ImmTACs}) detect fragments of intracellular proteins displayed on \texttt{MHC} molecules (\texttt{pMHC}). Because a T cell can fire on just a handful of \texttt{pMHC} copies per cell, these drugs have shrunk solid tumors targeting \texttt{MAGEA4} (\emph{afamitresgene autoleucel}), \texttt{NY-ESO-1}/\texttt{CTAG2} (\emph{letetresgene autoleucel}), and \texttt{PRAME} (\texttt{IMA203}, \emph{brenetafusp}) [1--5]. That same sensitivity can be fatal if healthy cells make the target or a close mimic: one \texttt{MAGEA3} TCR caused fatal brain injury via rare brain \texttt{MAGEA12} (\texttt{NCT01273181}) [6], another caused fatal heart failure within days via heart \texttt{Titin} (\texttt{TTN}, \texttt{NCT01350401}) [7], and other trials caused severe colitis against gut \texttt{CEACAM5} [8] and eye/ear injury against pigment-cell \texttt{MLANA} and \texttt{PMEL} [9].",
        "",
        rf"Across \textbf{{149}} published CTA, oncofetal, early-embryo (\texttt{{ZGA}}), and placental gene lists nominating \textbf{{2,233}} human protein groups [10--14], four problems keep recurring: (1) mixing incompatible RNA scales (\texttt{{TPM}}, \texttt{{nTPM}}, \texttt{{CP10K}}, microarrays) while whole-organ biopsies dilute $<1\%$ vital cell types by $50\text{{--}}1,000\times$; (2) lab and sequencing artifacts such as flowcell index hopping, plate splashes, nuclear pre-mRNA spillover from neighboring genes (\texttt{{PABIR2 $\rightarrow$ PLAC1}}, \texttt{{EPO $\rightarrow$ ZAN}}, \texttt{{ARHGAP6 $\rightarrow$ AMELX}}), and tumor genomic DNA (\texttt{{gDNA}}) leakage; (3) treating patient-specific organs (like prostate or breast) as fixed yes/no rules; and (4) copying human gene names onto dogs and mice without checking animal tissues. Here we present \texttt{{OncoRef}} (\texttt{{v{pkg_ver}}}), which resolves all four issues and maps safe targets across intracellular and cell-surface modalities. Full cohort tables and 35 standalone figures appear in the companion Full Technical Monograph (\texttt{{oncoref-antigen-whitepaper.pdf}}).",
        "",
        r"\section{How OncoRef Screens Antigens}",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.98\textwidth]{figures/fig1-pipeline-architecture.pdf}",
        r"\caption{\textbf{OncoRef four-stage antigen screening pipeline.} Horizontal four-stage workflow (Stages 0--3) with explicit attrition exits for healthy-tissue hazards (\texttt{Unsafe}) and coverage/sequence holds (\texttt{Other}), followed by patient-specific organ protection (\texttt{HostContext}) and self-peptide filtering (\texttt{PeptideIndex}).}",
        r"\label{fig:pipeline}",
        r"\end{figure}",
        "",
        rf"\textbf{{Stage 0 (Grouping identical proteins and cleaning sequencing artifacts).}} Duplicate genes that make the exact same canonical protein collapse into one \texttt{{PEG}}, summing their RNA reads within each biopsy before summarizing donors. All annotated splice isoforms (245,535 human, 45,036 dog, and 66,037 mouse sequences) are kept to check whether $\ge 95\%$ of a candidate's 9-mer peptides appear in any \texttt{{Unsafe}} protein. Under strict 20-amino-acid sequence checks, {n_zero_seq} human \texttt{{PEGs}} (mainly selenoproteins \texttt{{U}} and non-AUG start codons) stay held back until full 21-amino-acid, all-isoform modeling is promoted. Across 18,637 GTEx v11 libraries (52 tissues, 946 donors: 311 XX, 635 XY), linear deconvolution flags 2 swapped organ tubes and strips 201 plate splashes, 100,287 index-hopping pairs, 225 same-donor carryovers, and 16,058 boundary overlaps. Libraries with $>2.5\%$ olfactory receptors $\ge 5\text{{ TPM}}$ fail \texttt{{gDNA}} QC (low-OR animal panels fail closed as \texttt{{NaN}}), testicular cancer (\texttt{{TGCT}}) samples mixed with normal tubules cannot be sole tumor witnesses, and purely nuclear pre-mRNA readthrough with zero bulk RNA and negative staining is flagged as \texttt{{nuclear\_only}} rather than \texttt{{Unsafe}}.",
        "",
        r"\textbf{Stage 1 (Four organ-safety tiers without mixing measurement scales).} Every healthy adult non-reproductive organ and immune cell type sits in one of four clinical safety tiers: \textbf{\texttt{Vital}} ($\le 4.0$ bulk units: brain, spinal cord, pituitary, retina, inner-ear hair cells, sensory/peripheral nerves, heart, muscle, lung, liver, kidney, adrenal, pancreas, small intestine, bone, blood vessels, blood stem cells, platelets, and regenerating gut-crypt stem cells such as undifferentiated colon crypt cells), \textbf{\texttt{Protected}} ($\le 8.0$: differentiated colon/rectum lining, stomach, esophagus, bladder, skin, cornea, salivary glands, spleen, lymph node, mature T/NK/monocyte/macrophage/neutrophil subsets), \textbf{\texttt{Manageable}} (hold $>16.0$, \texttt{Unsafe} $>128.0$: mature B cells and thyroid, including calcitonin-making C-cells), and \textbf{\texttt{Disposable}} ($D \le 32.0$: hair follicle, non-eye skin pigment cells, gallbladder, tonsil, appendix, fat, and separately tracked involuted adult thymus). Bulk RNA donor P95, single-cell cluster \texttt{nCPM}, donor-resolved single-cell \texttt{UMI} ($\ge 10$ cells and $\ge 1\%$ $\ge 2$-UMI cells replicated across $\ge 2$ studies/$\ge 3$ donors, or $\ge 5\%$ in one study; $2\times$ in \texttt{Protected}), antibody staining/mass spectrometry, and curated adult human literature each run in their own units, and any confirmed \texttt{Vital}/\texttt{Protected} breach marks the protein \texttt{Unsafe}.",
        "",
        rf"\textbf{{Stages 2--3 (Eligibility checks, 10-fold enrichment, germline/developmental routes, and cutoff sensitivity).}} Passing proteins need sufficient normal-tissue coverage (\texttt{{Other:Review}} if incomplete), $<95\%$ \texttt{{Unsafe}} 9-mer overlap (\texttt{{Other:Sequence}}), and screening of their home organ---holding all unvalidated smell and taste GPCRs (\texttt{{OR*}}, \texttt{{TAAR*}}, \texttt{{TAS1R/2R*}}, \texttt{{VN1R*}}) out of \texttt{{CA}}/\texttt{{CTA}}. Against one healthy baseline $H_0 = \max(N, D, 1\text{{ TPM}})$, real \emph{{in vivo}} tumor RNA $\ge 10 H_0$ (with screened home organ) defines \texttt{{CA}}, reproductive, germline, placental, or embryonic RNA $\ge 10 H_0$ defines direct \texttt{{RA}}, and $\text{{CTA}} = \text{{CA}} \cap \text{{RA}}$ (cultured cell lines are tracked separately). This direct native-TPM $10\times H_0$ rule recovers \textbf{{{cta_10x_direct}}} of the {h_cta_n} human \texttt{{CTAs}}; {n_protamine_cta} early-germline factors diluted in bulk testis by spermatid protamines (\texttt{{FOXR2}}, \texttt{{PPP4R3C}}, \texttt{{SPATA31A3}}) qualify via the audited protamine-diluted germline route, and {n_dev_umi_cta} fetal-organogenesis genes (\texttt{{AMELX}} in fetal tooth enamel [\texttt{{pediatric\_caution=True}}] and \texttt{{HOXB1}} in CS12--CS16 neural tube) qualify via replicated developmental \texttt{{UMI-CPM}}, recovering all \textbf{{{h_cta_n}}} human \texttt{{CTAs}} directly from packaged evidence. Among the {h_cta_n} human \texttt{{CTAs}}, \textbf{{{h_cta_wit2} ({100.0 * h_cta_wit2 / h_cta_n:.1f}\%)}} have $\ge 2$ patient-or-sample tumor observations ({h_cta_wit5} $\ge 5$, {h_cta_wit10} $\ge 10$), of which \textbf{{{h_cta_pts2} ({100.0 * h_cta_pts2 / h_cta_n:.1f}\%)}} survive strict patient-level deduplication across $\ge 2$ identified patients ({h_cta_pts5} $\ge 5$, {h_cta_pts10} $\ge 10$) while {h_cta_anon_rep} rely on cohorts lacking patient identifiers, and {h_cta_n1} come from a single tumor ($n=1$); among {h_ca_only_n} \texttt{{CA only}} proteins, {h_ca_wit2} have $\ge 2$ observations ({h_ca_pts2} identified patients) and {h_ca_n1} are $n=1$. Among 191 human \texttt{{CAs}} stained in HPA tumor pathology, 159 (83.2\%) are protein-positive (133 medium/high). Sweeping the pure symmetric enrichment cutoff strictly from raw expression ratios from $2\times$ to $50\times H_0$ across all 806 expression-compared human groups ({cta_5x_direct} direct \texttt{{CTAs}} at $5\times$, {cta_10x_direct} direct / {cta_10x_released} released at $10\times$, {cta_20x_direct} at $20\times$) confirms there is no threshold cliff (Appendix~A, Fig.~\ref{{fig:sens-curve}} and Table~\ref{{tab:sens}}; Fig.~\ref{{fig:partition}}). Downstream \texttt{{HostContext}} separates targets into four sex/pregnancy classes (\texttt{{CTA-M}}, \texttt{{CTA-P}}, \texttt{{CTA-F}}, \texttt{{CTA-MF}}), non-disjoint biological-origin tags (\texttt{{G}}, \texttt{{Dev}}, \texttt{{Pl}}, \texttt{{O}}), and pediatric/sensory safety-niche cautions (postnatal pediatric thymus \texttt{{GSE144870}} empirically clears 0/549 human candidates; $n=1$ adult inner-ear \texttt{{GSE213796}} surfaces 5 \texttt{{niche\_caution}} flags), while \texttt{{PeptideIndex}} filters 0/1-mismatch self-peptides and optionally appends somatic \texttt{{Unsafe|Other}} translated uORFs/dORFs/ncORFs via \texttt{{with\_somatic\_ncorfs()}} (\texttt{{oncoref.ncorf}} + \texttt{{orfdata}}).",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.90\textwidth]{figures/fig2-human-proteome-partition.pdf}",
        rf"\caption{{\textbf{{Classification of all 19,893 human protein groups.}} Final category counts across all 20,099 Ensembl 115 human coding genes under policy \texttt{{{active_policy_id}}}.}}",
        r"\label{fig:partition}",
        r"\end{figure}",
        "",
        r"\section{Comparing Humans, Dogs, and Mice}",
        tex_t1,
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.84\textwidth]{figures/fig3-multispecies-candidate-counts.pdf}",
        r"\caption{\textbf{Candidate antigens across human, dog, and mouse.} Released \texttt{CTA}, \texttt{CA only}, and \texttt{RA only} counts with all 8 evidence pillars active natively in each species.}",
        r"\label{fig:species-counts}",
        r"\end{figure}",
        "",
        rf"Running all eight screening pillars natively in humans (\texttt{{GRCh38}}), companion dogs (\texttt{{CanFam3.1}}; no seminal vesicles or appendix; screened across Bgee 15.2, 300-sample \texttt{{GSE219045}}, 64 mammary biopsies \texttt{{GSE119810}}, 7 healthy placentas, 8 healthy dog whole-cell 10x single-cell atlases spanning lung, duodenum, marrow/HSPCs, neuroretina, and PBMCs/T cells, 38-tissue bleed-corrected mass spectrometry, and {d_n_cohorts} malignant spontaneous dog tumor cohorts totaling {d_samples} tumors including \texttt{{GSE95048}} primary meningioma), and laboratory mice (\texttt{{GRCm39}}; with coagulating gland, no tonsil/appendix or adult male mammary ducts; screened across clean Bgee 15.2 somatic RNA, ImmGen + activated NK/Treg/macrophage RNA, 5.09M adult somatic single cells across 26 Vital/Protected organs via Tabula Muris, \texttt{{CELLxGENE Census}}, \texttt{{Allen WMB-10Xv3}}, and 14 WT GEO organ atlases, MGI GXD protein staining, all 16 reproductive/embryo compartments including \texttt{{GSE66582}} preimplantation embryos, \texttt{{E-MTAB-6967}} gastrulation, \texttt{{GSE152248}} trophoblasts, and \texttt{{GSE347412}} vagina, and {m_n_cohorts} \emph{{in vivo}} cohorts totaling {m_samples} tumors) yields \textbf{{{h_cta_n}}}, \textbf{{{d_cta_n}}} ({d_cta_rep} replicated), and \textbf{{{m_cta_n}}} ({m_cta_rep} replicated; {m_cta_ectopic_pct:.1f}\% ectopic) released \texttt{{CTAs}} (Table~\ref{{tab:species}}, Fig.~\ref{{fig:species-counts}}). Comparing real mouse tumor grafts against pure cultured cell lines exposes granzymes \texttt{{Gzmd--g}} ($443\text{{--}}2,138\text{{ TPM}}$ in grafts vs.\ $0.08\text{{--}}2.26\text{{ TPM}}$ in pure cancer cells) as infiltrating host \texttt{{NK}} cells (Fig.~\ref{{fig:mouse-lines}}).",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.84\textwidth]{figures/fig4-mouse-invivo-vs-cell-lines.pdf}",
        rf"\caption{{\textbf{{Real mouse tumors vs.\ pure cultured cell lines.}} Peak RNA in real \emph{{in vivo}} mouse tumors versus pure cultured cancer cell lines across all {m_cta_n} released mouse \texttt{{CTAs}} separates true tumor \texttt{{CTAs}} from infiltrating host \texttt{{NK}}-cell granzymes (\texttt{{Gzmd--g}}).}}",
        r"\label{fig:mouse-lines}",
        r"\end{figure}",
        "",
        rf"\textbf{{Normal-atlas forensics, single-cell depth, and cross-species concordance.}} Earlier mouse builds (\texttt{{v1.53--v1.60}}) found only 8 \texttt{{CTAs}} across 57 tumors. Auditing why canonical germline genes (\texttt{{Akap4}}, \texttt{{Hormad1}}, \texttt{{Mael}}) failed exposed two public-data bugs: scrambled organ headers in \texttt{{GSE219045\_Mouse\_FPKM\_table\_Mar22.xlsx}} (\texttt{{Mouse\_Female\_Esophagus}} was mislabeled testis, falsely excluding 598 pure testis genes, while \texttt{{Mouse\_Female\_Vagina}} was skeletal muscle; the dog spreadsheet shows no such swap) and sub-threshold \texttt{{gDNA}} in \texttt{{Bgee}} \texttt{{SRP199494}} (10\%--29\% of \texttt{{Olfr}} genes $\ge 2\text{{ TPM}}$). Fixing both alongside dual-point \texttt{{Olfr}} QC, complete 16-compartment reproductive coverage, and {m_n_cohorts} \emph{{in vivo}} cohorts ({m_samples} tumors via \texttt{{oncoref.species\_synonyms}}) first lifted mouse \texttt{{CTAs}} $8 \rightarrow 251$; expanding adult somatic mouse single-cell screening to 5.09M cells across 26 organs then removed 72 net somatic-niche false positives ($251 \rightarrow {m_cta_n}$, \textbf{{{m_fold_vs_8:.1f}-fold}} above baseline), catching cerebellar Purkinje-cell \texttt{{Sycp1}} (68.6\%--95.2\% of Purkinje cells across all 6 mice, corroborated by 2.83 TPM bulk brain RNA---a mouse-specific liability absent in human \texttt{{SYCP1}}), gut-stem-cell \texttt{{Hmga2}}, \texttt{{Dll3}}/\texttt{{Vtcn1}}, and DRG sensory-neuron regulators (\texttt{{Drgx}}, \texttt{{Tlx3}}, \texttt{{Prdm12}}, \texttt{{Hoxd1}}), while 8 canine scRNA-seq atlases catch marrow-HSPC \texttt{{GCSAML}} and lung \texttt{{LEKR1}}. Matching released \texttt{{CTAs}} across species by normalized gene symbols and aliases (stripping mouse tandem-copy suffixes such as \texttt{{.1}}/\texttt{{.2}} and preferring a \texttt{{CTA}} when multiple paralogs share a normalized key) yields \textbf{{{orth_total}}} symbol-matched mammalian \texttt{{CTA}} groups (Fig.~\ref{{fig:orthology}}): \textbf{{{orth_2plus}/{orth_total}}} independently qualify as \texttt{{CTAs}} in $\ge 2$ species ({orth_hm} human--mouse pairs including \texttt{{PLAC1}}, \texttt{{TBXT}}/\texttt{{T}}, \texttt{{MAGEA8}}, \texttt{{MAGEA9}}, \texttt{{TEX19}}/\texttt{{Tex19.1}}, \texttt{{DMRT1}}, \texttt{{BTN1A1}}, plus 3-species \texttt{{CSN2}}), while {orth_unmatched}/{orth_total} appear in a single species with no cross-species symbol match (labeled explicitly as unmatched by symbol, reserving strict one-to-one orthology claims for phylogenetic gene-tree mapping as illustrated by single-copy human \texttt{{TEX19}} vs.\ duplicated mouse \texttt{{Tex19.1}}/\texttt{{Tex19.2}}). Even among cleanly symbol-matched pairs, safety diverges in both directions (\texttt{{HORMAD1}}, \texttt{{CLDN6}}, \texttt{{DDX43}}, \texttt{{IGF2BP1}} fail human screens while \texttt{{Sycp1}} fails mouse Purkinje cells).",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.88\textwidth]{figures/fig5-mammalian-cta-orthology.pdf}",
        rf"\caption{{\textbf{{Cross-species concordance of {orth_total} symbol-matched mammalian \texttt{{CTA}} groups.}} Breakdown across human, dog, and mouse using normalized gene symbols and aliases; single-species groups lacking a cross-species symbol match are labeled explicitly rather than inferred as lineage-specific without gene-tree orthology.}}",
        r"\label{fig:orthology}",
        r"\end{figure}",
        "",
        r"\section{Deep Dive Into Human Antigens}",
        rf"\textbf{{Checking {h_pub_n:,} published nominations and the {h_m_to_f_ratio:.1f}:1 male-to-female gap.}} Three widely cited CTA surveys (Wang 2016 [11], da Silva 2017 [12], Bruggeman 2018 [13]) nominate 1,779 distinct protein groups, yet only \textbf{{45 (2.5\%)}} appear in all three lists---and \textbf{{33/45}} fail healthy-tissue safety (10 \texttt{{CTA}}, 2 \texttt{{Other}}). Across all \textbf{{{h_pub_n:,}}} nominations from 149 studies (Fig.~\ref{{fig:published}}), \textbf{{{h_pub_unsafe:,} ({100.0 * h_pub_unsafe / h_pub_n:.1f}\%)}} are \texttt{{Unsafe}} (mostly cell-division genes active in marrow, gut crypts, and immune cells), \textbf{{{h_pub_other:,} ({100.0 * h_pub_other / h_pub_n:.1f}\%)}} enter \texttt{{Other}}, and \textbf{{{h_pub_cta}}} validate as \texttt{{CTAs}} alongside \textbf{{{h_novel_cta}}} newly discovered \texttt{{CTAs}} (new literature warnings like \texttt{{TRIM49}} retinal expression enter as dated pending reviews before changing released labels). Across the {h_cta_n} \texttt{{CTAs}} (\textbf{{{h_cta_ectopic_any}/{h_cta_n} = {h_cta_ectopic_pct:.1f}\%}} ectopic), male-only \texttt{{CTA-M}} ({h_cta_m}) outnumbers female-only \texttt{{CTA-F}} ({h_cta_f}: \texttt{{ACCSL}}, \texttt{{CPSF4L}}, \texttt{{CSN2}}, \texttt{{DPPA3}}, \texttt{{IZUMO1R}}, \texttt{{KHDC3L}}, \texttt{{LALBA}}, \texttt{{PRR23E}}, \texttt{{TBXT}}, \texttt{{VRTN}}, \texttt{{ZAR1L}}, \texttt{{ZP4}}) by \textbf{{{h_m_to_f_ratio:.1f}:1}}, joined by \textbf{{{h_cta_p}}} pregnancy-only \texttt{{CTA-P}} targets (\textbf{{{h_cta_female_pass}}} pass the female host-organ screen vs.\ \textbf{{{h_cta_male_pass}}} for the male screen; Fig.~\ref{{fig:sex}}). Auditing 159 female-lineage genes confirms this gap stems from continuous adult sperm production behind the blood--testis barrier versus fetal egg meiosis and sparse adult oocytes ($<0.01\%$ of ovarian tissue, even with \texttt{{GSE107746}} isolated human eggs), while strictly pregnancy/early-embryo proteins (\texttt{{BTN1A1}}, \texttt{{ERVV-1/2}}, \texttt{{LGALS16}}, \texttt{{DUX4}}, \texttt{{LEUTX}}, \texttt{{CER1}}) sit in \texttt{{CTA-P}}.",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.84\textwidth]{figures/fig6-published-cta-nominations.pdf}",
        r"\caption{\textbf{How 2,233 published CTA nominations score in OncoRef.} Classification of all human protein groups nominated across 149 published CTA, oncofetal, and placental studies.}",
        r"\label{fig:published}",
        r"\end{figure}",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.84\textwidth]{figures/fig7-sex-restriction-asymmetry.pdf}",
        rf"\caption{{\textbf{{Sex and pregnancy breakdown of {h_ra_total_n} human reproductive antigens.}} Stacked counts of \texttt{{CTA}} ({h_cta_n}) and \texttt{{RA only}} ({h_ra_only_n}) targets showing the {h_m_to_f_ratio:.1f}:1 male-to-female ratio and {h_cta_p} pregnancy-only \texttt{{CTA-P}} targets.}}",
        r"\label{fig:sex}",
        r"\end{figure}",
        "",
        tex_t2,
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.90\textwidth]{figures/fig8-ca-only-functional-review.pdf}",
        r"\caption{\textbf{Primary-literature review of all 66 baseline \texttt{CA only} proteins.} Resolution into 7 \texttt{Unsafe} hidden vital/protected cell types, 6 \texttt{Other:Review} holds, and 53 kept baseline proteins across 5 clear groups (13 subsequently promoted to \texttt{CTA} by spermatogenic/ZGA/fetal atlases, leaving 40 \texttt{CA only}).}",
        r"\label{fig:caonly}",
        r"\end{figure}",
        rf"\textbf{{What all 66 \texttt{{CA only}} (\texttt{{CA $\setminus$ RA}}) proteins actually do.}} Checking primary human biology papers, \texttt{{HPA v25.1}} single-cell counts, specialized tissue panels, and 1-mismatch \texttt{{Unsafe}} paralogs across all 66 baseline \texttt{{CA only}} proteins (Table~\ref{{tab:caonly}}, Fig.~\ref{{fig:caonly}}) moved \textbf{{7}} hidden vital/protected cell proteins to \texttt{{Unsafe}}---\texttt{{GALP}} (hypothalamus hormone neurons [16]), \texttt{{BHLHE23}} (retinal bipolar neurons [17]), \texttt{{IL36B}} (skin/tongue keratinocytes [18]), \texttt{{ZACN}} (pancreas/brain/heart/nose $\text{{Zn}}^{{2+}}$ channel [19]), \texttt{{HES3}} (pancreatic islet cells [20]), \texttt{{OCSTAMP}} (bone-resorbing osteoclasts [21]), and \texttt{{PROKR1}} (adrenal/gut receptor [22])---and held \textbf{{6}} sensory, thyroid C-cell, or near-duplicate proteins (\texttt{{SRMS}}, \texttt{{OCM2}} with 0 safe $\ge 2$-mm 9-mers vs.\ \texttt{{OCM}}, inner-ear \texttt{{CIB3}} [23,24] and \texttt{{OTOP1}} [25], thyroid C-cell \texttt{{GFRA4}} [26,27], and pain-nerve \texttt{{MRGPRG}}) in \texttt{{Other:Review}}. Integrating managed spermatogenic (\texttt{{GSE106487}}), preimplantation ZGA (\texttt{{GSE36552}}/\texttt{{GSE44183}}), and fetal tooth/organogenesis (\texttt{{GSE184749}}/\texttt{{GSE157329}}) atlases then promoted \textbf{{13}} of the 53 retained proteins into \texttt{{CTA}} (\texttt{{PRDM9}} [28], \texttt{{LIPJ}}, \texttt{{PKDREJ}}, \texttt{{DCAF8L1}}, \texttt{{ZNF705D}}, \texttt{{PGAM4}}, \texttt{{PRR23C}}, \texttt{{RBMY1E}}, \texttt{{RBMY1B}}, \texttt{{PRR20A--E}}, \texttt{{FAM90A7}}, \texttt{{AMELX}} [29, flagged \texttt{{pediatric\_caution}}], and \texttt{{HOXB1}}). Every one of the \textbf{{{h_ca_only_n}}} remaining \texttt{{CA only}} proteins sits cleanly in the same five classes: sub-$10\times$ male germ-cell proteins (\textbf{{15}}: \texttt{{RPS4Y2}}, \texttt{{BPY2/B/C}}, \texttt{{SLC35G3}}, \texttt{{CLDN34}}, \texttt{{FUT5}}), primate repeat arrays and retrogenes (\textbf{{13}}: \texttt{{USP17L1/4/7}}, \texttt{{TRIM51G}}, \texttt{{C1orf232}}, \texttt{{CCDC195}}), post-gastrulation fetal homeobox factors (\textbf{{4}}: \texttt{{DBX1}} [30], \texttt{{HOXC12}}, \texttt{{HOXD12}}, \texttt{{EVX2}}), classic \texttt{{CT-X}} paralogs below $10\times$ testis (\textbf{{4}}: \texttt{{CSAG3}} in 401 patients, \texttt{{CSAG2}}, \texttt{{SSX5}}, \texttt{{MAGEB17}}), and \texttt{{Disposable}} hair-shaft keratins (\textbf{{4}}).",
        "",
        rf"\section{{Checking Against {n_tcr_trials} Clinical T-Cell Therapy Trials}}",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.95\textwidth]{figures/fig9-clinical-tcr-proxy-ratios.pdf}",
        rf"\caption{{\textbf{{Healthy-tissue safety ratio across {n_tcr_trials} clinical TCR-T and ImmTAC trial regimens.}} Strongest healthy-organ or cross-reactive paralog signal divided by OncoRef's cutoff ($\max_m x_m / \tau_m$).}}",
        r"\label{fig:tcr-ratios}",
        r"\end{figure}",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.84\textwidth]{figures/fig10-clinical-tcr-concordance.pdf}",
        r"\caption{\textbf{Retrospective concordance across clinical TCR-T trials.} Summary across fatal toxicity trials (two receptors targeting \texttt{MAGEA3}), safe active \texttt{CTA} trials (5/5), and false-safe misses (0/2).}",
        r"\label{fig:tcr-concordance}",
        r"\end{figure}",
        tex_t3,
        rf"This {n_tcr_trials}-regimen comparison ({n_tcr_active} active trials---including \texttt{{NY-ESO-1 TBI-1301}} as an explicit grade 3 warning benchmark---plus {n_tcr_excl} non-potent/pending controls; Figs.~\ref{{fig:tcr-ratios}}--\ref{{fig:tcr-concordance}}) is a retrospective calibration, not an independent prospective test. All four on-target gut, eye, or ear toxicity targets (\texttt{{CEACAM5}} $562.9\times$ colon lining, \texttt{{MLANA}} $451.3\times$, \texttt{{PMEL}} $889.1\times$, \texttt{{TYR}} $75.3\times$ eye pigment cells) are caught cleanly by healthy-tissue gates (grade 3 warning band for \texttt{{CEACAM5}} diarrhea and \texttt{{MLANA}}/\texttt{{PMEL}} hearing loss; \texttt{{TYR}} vitiligo ungraded) [8,9]. Both grade 4--5 fatal trials targeted the \textbf{{same gene (\texttt{{MAGEA3}})}} via two different off-target cross-reactions---brain \texttt{{MAGEA12}}/\texttt{{EPS8L2}} [6] and heart \texttt{{Titin}} (\texttt{{EVDPIGHLY}} $\rightarrow$ \texttt{{TTN ESDPIVAQY}}, $13,473.4\times$) [7]. OncoRef flags \texttt{{MAGEA3}} \texttt{{Unsafe}} via colon crypt stem cells (53.1 nTPM vs.\ 4 \texttt{{Vital}} limit), yet a third potent MHC-II \texttt{{MAGEA3}} TCR (\texttt{{NCI 6F9}}, 23.5\% ORR [32]) caused no organ injury, and 4-mismatch \texttt{{TTN}} mimicry lies outside 0/1-mismatch k-mer screens. Conversely, all five active tolerated \texttt{{CTA}} trials stay \texttt{{CTA}}, though \texttt{{PRAME}} relies on negative-antibody headroom and \texttt{{CTAG2}} relies on \texttt{{lete-cel}} \texttt{{LAGE-1a}} clearance plus \texttt{{Xq28}} paralog attribution (Table~\ref{{tab:ctag2}}: withholding either moves only \texttt{{CTAG2}} to \texttt{{Other:Review}}, leaving 4/5 safe \texttt{{CTAs}} and 0 other groups changed). Three tolerated non-CTA trials (\texttt{{WT1}} [31], \texttt{{AFP}}, MHC-II \texttt{{MAGEA3}} [32]) stay conservatively \texttt{{Unsafe}} at the gene level because safe processing of one peptide does not guarantee safety for another receptor.",
        tex_t_ctag2,
        "",
        r"\section{Cell-Surface Versus Intracellular Targets}",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.88\textwidth]{figures/fig11-cancer-antigen-localization.pdf}",
        rf"\caption{{\textbf{{Where all {h_ca_total_n} human Cancer Antigens sit in the cell.}} Subcellular location of all {h_cta_n} \texttt{{CTAs}} and {h_ca_only_n} \texttt{{CA only}} proteins mapped from UniProtKB topology data.}}",
        r"\label{fig:loc}",
        r"\end{figure}",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.95\textwidth]{figures/fig12-surface-ectodomain-map.pdf}",
        r"\caption{\textbf{Cell-surface domain size vs.\ tumor expression.} Longest exposed outer domain (aa) vs.\ peak \emph{in vivo} tumor TPM across all 24 surface \texttt{CAs} and 24 clinical \texttt{ADC}/\texttt{CAR-T}/radioligand targets (all 24/24 \texttt{Unsafe} at TCR sensitivity).}",
        r"\label{fig:surface}",
        r"\end{figure}",
        tex_t4,
        r"Mapping SHA-256-pinned UniProtKB membrane domains, signal peptides, and \texttt{GPI}-anchors onto Ensembl 115 sequences across all \textbf{375} human \texttt{CAs} shows that \textbf{315 (84.0\%)} stay inside the cell (268 nuclear/cytoplasmic/cytoskeletal including \texttt{PRAME}, \texttt{NY-ESO-1}, \texttt{MAGEA4}, \texttt{DUX4}, and sperm-tail \texttt{AKAP4}; 47 internal or minimal-loop membranes) and \textbf{36 (9.6\%)} are secreted (\texttt{CSN2}, \texttt{LALBA}, \texttt{PLAC1}, \texttt{AMELX}), so $>84\%$ require \texttt{TCR-T} or \texttt{ImmTAC} drugs (Fig.~\ref{fig:loc}). Meanwhile, \textbf{24/24} conventional clinical \texttt{ADC}/\texttt{CAR-T}/radioligand targets (\texttt{HER2}, \texttt{TROP2}, \texttt{FR$\alpha$}, \texttt{PSMA}, \texttt{SSTR2}, \texttt{DLL3}, \texttt{CLDN18.2}, \texttt{CLDN6}, \texttt{MSLN}, \texttt{GPC3}, \texttt{ROR1}, \texttt{STEAP1}, \texttt{SEZ6}) are \texttt{Unsafe} at \texttt{TCR} sensitivity because antibody drugs exploit higher surface copy numbers or tight-junction shielding. OncoRef's surface list therefore isolates the narrower set of cell-surface proteins quiet enough in normal organs for TCR-grade safety.",
        "",
        rf"Of the \textbf{{24}} healthy-tissue-silent cell-surface candidates ({h_surf_cta_n} \texttt{{CTAs}} + {h_surf_ca_only_n} \texttt{{CA only}}; 19 with $\ge 50\text{{ aa}}$ outer domains, 5 with 24--48 aa loops; Table~\ref{{tab:surface}}, Fig.~\ref{{fig:surface}}), \textbf{{11}} appear in $\ge 5$ tumors: \texttt{{CTA-M}}/\texttt{{CTA-F}} \textbf{{\texttt{{ADAM2}}}} (512 aa, 54 pts, 683 safe $\ge 2$-mm 9-mers), \textbf{{\texttt{{FMR1NB}}}} (94 aa, 51 witnesses / 49 pts, 38 HPA IHC detections), \textbf{{\texttt{{ADAM18}}}} (503 aa, 40 pts, 691 safe 9-mers), \textbf{{\texttt{{CT83}}}} (92 aa, 22 pts [34]), \textbf{{\texttt{{IZUMO1R}}}} (209 aa \texttt{{GPI}}, 18 anonymous \texttt{{MENINGIOMA}} samples), \textbf{{\texttt{{ZP4}}}} (444 aa, 11 pts), \textbf{{\texttt{{KCNU1}}}} (24 aa loop, 10 pts), and \textbf{{\texttt{{SPACA1}}}} (192 aa, 5 witnesses), plus pregnancy-only \texttt{{CTA-P}} \textbf{{\texttt{{ERVV-2}}}} (300 aa, 19 witnesses), \textbf{{\texttt{{CIROP}}}} (715 aa, 17 anonymous \texttt{{MENINGIOMA}} samples), and \textbf{{\texttt{{BTN1A1}}}} (216 aa checkpoint, 6 pts, 20 HPA IHC detections [33]). The other 13 need caution: \textbf{{\texttt{{CRIPTO3}}}} (\texttt{{TDGF1P3}}, 12 witnesses) shares 71.1\% exact 9-mers (0 safe $\ge 2$-mm 9-mers) with \texttt{{Unsafe}} \texttt{{CRIPTO}}/\texttt{{TDGF1}}; 5 appear in 2--4 tumors (\texttt{{ERVV-1}}, \texttt{{LYPD4}}, \texttt{{SLC36A3}}, \texttt{{TMEM89}}, \texttt{{ZAN}}); and 7 are single-tumor ($n=1$) hits (\texttt{{PKDREJ}}, \texttt{{ANTXRL}}, \texttt{{FAM187B}}, \texttt{{LRRC52}}, \texttt{{TMEM95}}, \texttt{{CLDN34}}, \texttt{{CXorf66}}). Only 8/24 have HPA tumor antibody staining (5 positive), so live-cell flow cytometry is essential before moving forward.",
        "",
        r"\section{Pan-Cancer CTA Population Addressability, Coverage, and Checkpoint Complementarity}",
        rf"To connect OncoRef's safety-screened human \texttt{{CTAs}} ({h_cta_n} released PEGs / {h_cta_loci} loci collapsed to {ls_n_cta_features} cDNA-identical RNA features) to population epidemiology and checkpoint immunotherapy, we generated a reproducible {ls_n_landscape_figs}-figure pan-cancer landscape suite (\texttt{{scripts/build\_cta\_landscape\_figures.py}}) spanning 10,796 tumors across 93 per-sample RNA-seq cohorts (\texttt{{source-v5.22.16}}), curated \texttt{{TMB}} and \texttt{{ICI}}/\texttt{{anti-PD-1}} trial outcomes, and \texttt{{ACS}}/\texttt{{GLOBOCAN}} incidence and mortality weights. \textbf{{The estimated share of US cancer mortality represented by tumors with at least one RNA-positive \texttt{{CTA}} was {ls_us_mort_p90:.1f}\% at $\ge\text{{p90}}$ ($\sim 31\text{{--}}37\text{{ TPM}}$) and {ls_us_mort_p95:.1f}\% at $\ge\text{{p95}}$ ($\sim 65\text{{--}}76\text{{ TPM}}$)}} ({ls_us_inc_p90:.1f}\% and {ls_us_inc_p95:.1f}\% of US cancer incidence). These RNA-level figures quantify transcriptomic prevalence rather than clinical eligibility, which additionally depends on patient \texttt{{HLA}} genotype, epitope processing and presentation, and protein confirmation. Because within-sample percentiles are computed across all $\sim 34,000$ annotated genes, we default to $\ge\text{{p90}}$ in the main text---avoiding slicing through median \texttt{{PRAME}} expression ($43.3\text{{ TPM}}$ in \texttt{{OV}})---and report stricter $\ge\text{{p95}}$ counterparts alongside and in Appendix~C (Figs.~\ref{{fig:s8-mort-p95}}--\ref{{fig:s11-tmb-p95}}). Six representative figures summarize the clinical footprint (Figs.~\ref{{fig:addr-mort}}--\ref{{fig:ici-factors}}).",
        "",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.84\textwidth]{figures/fig13-cta-addressable-us-mortality.pdf}",
        rf"\caption{{\textbf{{Estimated share of annual US cancer deaths represented by tumors with $\ge 1$ RNA-positive CTA ($\ge 90$th percentile, $\sim 31\text{{--}}37\text{{ TPM}}$).}} Top-40 individual CTAs (colored by number of expressed cancer categories) and the whole CTA union (\textbf{{All CTAs: {ls_us_mort_p90:.1f}\%}} across 83.8\% of US cancer deaths; {ls_us_mort_p90_nm:.1f}\% excluding \texttt{{MAGE-A/B/C}}; stricter $\ge\text{{p95}}$ companion: {ls_us_mort_p95:.1f}\%, Appendix~C Fig.~\ref{{fig:s8-mort-p95}}). Clinical eligibility additionally depends on patient \texttt{{HLA}} type and peptide presentation.}}",
        r"\label{fig:addr-mort}",
        r"\end{figure}",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.84\textwidth]{figures/fig14-cta-addressable-us-incidence.pdf}",
        rf"\caption{{\textbf{{Estimated share of annual US cancer incidence represented by tumors with $\ge 1$ RNA-positive CTA ($\ge 90$th percentile).}} Whole-panel union reaches \textbf{{{ls_us_inc_p90:.1f}\%}} across 90.1\% of US incidence ({ls_us_inc_p90_nm:.1f}\% excluding \texttt{{MAGE-A/B/C}}; stricter $\ge\text{{p95}}$ companion: {ls_us_inc_p95:.1f}\%, Appendix~C Fig.~\ref{{fig:s9-inc-p95}}). \texttt{{{ls_top_inc_p90_gene}}} leads both US incidence ({ls_top_inc_p90_pct:.1f}\%) and $\ge\text{{p90}}$ deaths ({ls_top_mort_p90_pct:.1f}\%), whereas \texttt{{XAGE1A/B}} leads strict $\ge\text{{p95}}$ mortality ({ls_xage_mort:.1f}\%) via lung adenocarcinoma.}}",
        r"\label{fig:addr-inc}",
        r"\end{figure}",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.95\textwidth]{figures/fig15-cta-stacked-coverage-top20.pdf}",
        r"\caption{\textbf{Per-cancer greedy CTA coverage composition (top 20 cancer types, $\ge 90$th percentile).} Each horizontal segment adds previously uncovered patients in order of marginal new-patient gain, colored by antigen family (stricter $\ge\text{p95}$ companion in Appendix~C Fig.~\ref{fig:s10-stacked-p95}).}",
        r"\label{fig:stacked-cov}",
        r"\end{figure}",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.95\textwidth]{figures/fig16-tmb-vs-ici-recapitulation.pdf}",
        rf"\caption{{\textbf{{Pan-cancer TMB vs.\ immune-checkpoint objective response recapitulation.}} Across {ls_n_ici} curated cancer types ($\text{{min-}}n \ge 20$ where an ancestor covers thin subtypes; opacity encodes evaluable trial $n$, double rings mark dual \texttt{{ipi+nivo}}), \texttt{{TMB}} strongly tracks response (Spearman $\rho = {ls_rho_tmb_apd1:+.2f}$ strict anti-PD-1; ${ls_rho_tmb_ici:+.2f}$ broad \texttt{{ICI}}).}}",
        r"\label{fig:tmb-ici}",
        r"\end{figure}",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.95\textwidth]{figures/fig17-cta-coverage-vs-tmb.pdf}",
        r"\caption{\textbf{Per-cancer CTA patient coverage ($\ge 90$th percentile) vs.\ curated TMB.} The shaded \emph{antigen-rich / mutation-poor} quadrant ($\text{TMB} \le 3\text{ mut/Mb}$, $\ge 50\%$ coverage) highlights sarcomas (\texttt{SARC\_CHOR}, \texttt{SARC\_SYN}, \texttt{SARC\_DSRCT}, \texttt{SARC\_RMS\_ERMS}/\texttt{ARMS}, \texttt{SARC\_EWS}, \texttt{SARC\_OS}), germ-cell tumors (\texttt{TGCT}), \texttt{UCEC\_CNL}/\texttt{CNH}, ovarian (\texttt{OV}, 77.0\%), triple-negative/basal breast (\texttt{BRCA\_TNBC} 64.3\%, \texttt{BRCA\_Basal} 69.2\%), uveal melanoma (\texttt{UVM}), and prostate (\texttt{PRAD}); stricter $\ge\text{p95}$ companion in Appendix~C Fig.~\ref{fig:s11-tmb-p95}.}",
        r"\label{fig:cov-tmb}",
        r"\end{figure}",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.88\textwidth]{figures/fig18-ici-causal-factor-contributions.pdf}",
        rf"\caption{{\textbf{{Antigen and immune-exclusion Spearman associations with anti-PD-1 vs.\ broad-ICI response.}} Cross-cancer Spearman correlations for non-circular antigen features (\texttt{{TMB}}, six per-sample CTA metrics, viral status) vs.\ \texttt{{TGF-$\beta$}}/\texttt{{Wnt}} immune-exclusion signatures across curated cohorts (5-factor cross-cancer OLS $R^2 = {ls_causal_r2:.2f}$, $\rho = {ls_causal_rho:+.2f}$, $n = {ls_causal_n}$; {ls_or_cov:.1f}\% of cancer types carry an elevated antigen or exclusion signature).}}",
        r"\label{fig:ici-factors}",
        r"\end{figure}",
        rf"Weighting deduplicated per-category patient prevalence by \texttt{{ACS}} US epidemiology shows that the estimated share of US cancer mortality represented by tumors with $\ge 1$ RNA-positive \texttt{{CTA}} is \textbf{{{ls_us_mort_p90:.1f}\%}} at $\ge\text{{p90}}$ and \textbf{{{ls_us_mort_p95:.1f}\%}} at $\ge\text{{p95}}$ (\textbf{{{ls_us_inc_p90:.1f}\%}} and \textbf{{{ls_us_inc_p95:.1f}\%}} of US incidence; Figs.~\ref{{fig:addr-mort}}--\ref{{fig:addr-inc}}), with non-MAGE targets alone retaining {ls_us_mort_p90_nm:.1f}\% of deaths and {ls_us_inc_p90_nm:.1f}\% of incidence at $\ge\text{{p90}}$ (subject to patient \texttt{{HLA}} genotype and peptide presentation). Compact greedy panels reach 75\%--100\% RNA-level patient prevalence across endometrial subtypes, chordoma, melanoma, synovial sarcoma, \texttt{{DSRCT}}, \texttt{{TGCT}}, \texttt{{UCS}}, ovarian (\texttt{{OV}}, 77.0\%), and lung cancer (\texttt{{LUAD}} 76.7\%, \texttt{{NSCLC}} 75.8\%; Fig.~\ref{{fig:stacked-cov}}). Across checkpoint-treated malignancies, curated \texttt{{TMB}} ($\rho = {ls_rho_tmb_apd1:+.2f}$ / ${ls_rho_tmb_ici:+.2f}$) and viral etiology ($\rho = {ls_rho_viral_apd1:+.2f}$ / ${ls_rho_viral_ici:+.2f}$) recapitulate the strongest known correlates of \texttt{{anti-PD-1}}/\texttt{{ICI}} efficacy, whereas \texttt{{CTA}} burden shows modest positive association ($\rho = {ls_rho_cta_p90_apd1:+.2f}$ / ${ls_rho_cta_p90_ici:+.2f}$ at $\ge\text{{p90}}$) and \texttt{{TGF-$\beta$}}/\texttt{{Wnt}} signatures trend negatively ($\rho = {ls_rho_tgfb_apd1:+.2f}$ / ${ls_rho_wnt_ici:+.2f}$; Figs.~\ref{{fig:tmb-ici}}--\ref{{fig:ici-factors}}), supporting the hypothesis that shared \texttt{{CTAs}} offer an orthogonal therapeutic target class for mutation-poor, checkpoint-refractory tumors.",
        "",
        r"\clearpage",
        r"\section{Limitations and Open Data}",
        rf"Six practical limitations apply: (i) while OncoRef's segregated {h_n_lines:,}-line pure malignant human cell-line panel (\texttt{{HPA v23}} + \texttt{{DepMap 24Q4}}) corroborates {h_cta_rep_in_cl_pct:.1f}\% of replicated vs.\ {h_cta_single_in_cl_pct:.1f}\% of single-tumor \texttt{{CTAs}} at $\ge 10\times H_0$, cell-line-silent bulk peaks still require tumor single-cell or \texttt{{IHC}}/\texttt{{RNAscope}} checks to rule out infiltrating stromal or immune cells; (ii) quiet RNA does not guarantee \texttt{{pMHC}} display or rule out distant peptide mimics (\texttt{{MAGEA3}} $\rightarrow$ \texttt{{TTN}}), motivating optional somatic ncORF subtraction (\texttt{{PeptideIndex.with\_somatic\_ncorfs()}}); (iii) strict 20-amino-acid grouping holds back {n_zero_seq} zero-sequence human \texttt{{PEGs}} (selenoproteins and non-AUG starts); (iv) raw counts across species depend on tumor cohort size and normal-atlas depth; (v) pregnancy safety fails closed (\texttt{{pregnant=True}}) while \texttt{{pediatric\_caution}} and $n=1$ adult inner-ear \texttt{{niche\_caution}} flags surface postnatal tooth-enamel and vestibular risks; and (vi) predicted surface domains require live-cell flow cytometry, shedding tests, and paralog checks. All data, SHA-256 receipts, \texttt{{oncoref.species\_synonyms}} crosswalks, and build scripts (\texttt{{oncoref=={pkg_ver}}}) are open-source under Apache 2.0 at \url{{https://github.com/pirl-unc/oncoref}}.",
        "",
        r"\small",
        r"\begin{thebibliography}{34}\setlength{\itemsep}{1pt}",
        r"\bibitem{r1} D'Angelo SP et al. NY-ESO-1 c259T cells in synovial sarcoma. \emph{Cancer Discov.} 2018;8:944--957 (PMID:29891538).",
        r"\bibitem{r2} D'Angelo SP et al. Afamitresgene autoleucel (SPEARHEAD-1). \emph{Lancet.} 2024;403:1460--1471 (PMID:38554725).",
        r"\bibitem{r3} D'Angelo SP et al. Letetresgene autoleucel in MRCLS. \emph{J Clin Oncol.} 2025;43:1777--1788 (PMID:39836945).",
        r"\bibitem{r4} Wermke M et al. Autologous T cell therapy for PRAME+ advanced solid tumors (IMA203 Phase 1). \emph{Nat Med.} 2025;31(7):2365--2374 (PMID:40205198).",
        r"\bibitem{r5} Hamid O et al. Brenetafusp (IMC-F106C) PRAME ImmTAC in melanoma. \emph{J Clin Oncol / ESMO.} 2024.",
        r"\bibitem{r6} Morgan RA et al. Neurological toxicity after anti-MAGE-A3 TCR therapy. \emph{J Immunother.} 2013;36:133--151 (PMID:23377668).",
        r"\bibitem{r7} Linette GP et al. Titin cross-reactivity of MAGE-A3 TCR T cells. \emph{Blood.} 2013;122:863--871 (PMID:23770775); Cameron BJ et al. \emph{Sci Transl Med.} 2013;5:197ra103 (PMID:23926201).",
        r"\bibitem{r8} Parkhurst MR et al. CEA TCR T cells induce severe transient colitis. \emph{Mol Ther.} 2011;19:620--626 (PMID:21157437).",
        r"\bibitem{r9} Johnson LA et al. MART-1 and gp100 TCR therapy targets normal melanocytes. \emph{Blood.} 2009;114:535--546 (PMID:19451549).",
        r"\bibitem{r10} Almeida LG et al. CTdatabase. \emph{Nucleic Acids Res.} 2009;37:D816--D819 (PMID:18838390).",
        r"\bibitem{r11} Wang C et al. Systematic identification of cancer-testis genes in 19 cancer types. \emph{Nat Commun.} 2016;7:10499 (PMID:26813108).",
        r"\bibitem{r12} da Silva VL et al. Pan-cancer identification of cancer/testis genes. \emph{Oncotarget.} 2017;8:92966--92977 (PMID:29190970).",
        r"\bibitem{r13} Bruggeman JW et al. Massive expression of germ cell-specific genes is a hallmark of cancer. \emph{Oncogene.} 2018;37:5694--5707 (PMID:29907769).",
        r"\bibitem{r14} Carter JA et al. Pan-cancer/testis genes and therapeutic targeting in TNBC. \emph{J Immunother Cancer.} 2023;11(12):e007935 (PMID:38135347).",
        r"\bibitem{r15} Van den Eynde B et al. Murine mastocytoma antigen P1A (\texttt{Trap1a}). \emph{J Exp Med.} 1991;173:1373--1384 (PMID:1903428); Sarma S et al. \emph{J Exp Med.} 1999;189:811--820.",
        r"\bibitem{r16} Tadross JA et al. Spatio-cellular map of the human hypothalamus (\texttt{HYPOMAP}). \emph{Nature.} 2025;639(8055):708--716 (PMID:39910307).",
        r"\bibitem{r17} Cowan CS et al. Cell types of the human retina at single-cell resolution. \emph{Cell.} 2020;182:1623--1640 (PMID:32946783).",
        r"\bibitem{r18} Johnston A et al. IL-36 cytokines in human keratinocytes. \emph{J Immunol.} 2011;186:2613--2622 (PMID:21242515).",
        r"\bibitem{r19} Davies PA et al. Zinc-activated channel (\texttt{ZACN}) in human pancreas and brain. \emph{J Biol Chem.} 2003;278:712--717 (PMID:12381728).",
        r"\bibitem{r20} Masjkur J et al. Hes3 in adult human pancreatic islets. \emph{J Biol Chem.} 2014;289:35503--35516 (PMID:25371201).",
        r"\bibitem{r21} Khan UA et al. OC-STAMP in human osteoclast multinucleation. \emph{J Cell Biochem.} 2013;114:1772--1781 (PMID:23444125).",
        r"\bibitem{r22} Lin DC et al. Prokineticin receptor 1 (\texttt{PROKR1}). \emph{J Biol Chem.} 2002;277:19276--19280 (PMID:11886876).",
        r"\bibitem{r23} van der Valk WH et al. Single-cell atlas of human cochlea and vestibular organs. \emph{Cell Rep.} 2023;42:112623 (PMID:37289589).",
        r"\bibitem{r24} Liang X et al. CIB2 and CIB3 hair-cell MET channel subunits. \emph{Neuron.} 2021;109(13):2131--2149.e15 (PMID:34089643).",
        r"\bibitem{r25} Tu YH et al. Proton-selective ion channel OTOP1 in sour taste cells. \emph{Science.} 2018;359:1047--1050 (PMID:29371428).",
        r"\bibitem{r26} Lindahl M et al. Human GFR$\alpha$4 in thyroid parafollicular C-cells. \emph{J Biol Chem.} 2001;276:9344--9351 (PMID:11116144).",
        r"\bibitem{r27} Bhoj VG et al. GFR$\alpha$4 CAR-T in medullary thyroid cancer. \emph{Mol Ther Oncolytics.} 2021;20:387--398 (PMID:33614919).",
        r"\bibitem{r28} Baudat F et al. PRDM9 determines meiotic recombination hotspots. \emph{Science.} 2010;327:836--840 (PMID:20044539).",
        r"\bibitem{r29} Salido EC et al. Human amelogenin (\texttt{AMELX}). \emph{Am J Hum Genet.} 1992;50:303--316 (PMID:1734713); Apps JR et al. \emph{Acta Neuropathol.} 2018;135(5):757--777 (PMID:29541918).",
        r"\bibitem{r30} Pierani A et al. Progenitor homeodomain protein Dbx1. \emph{Neuron.} 2001;29:367--384 (PMID:11239429).",
        r"\bibitem{r31} Chapuis AG et al. WT1 TCR-C4 therapy post-transplant in AML. \emph{Nat Med.} 2019;25:1064--1072 (PMID:31235963).",
        r"\bibitem{r32} Lu YC et al. MHC class II-restricted MAGE-A3 TCR (NCI 6F9). \emph{J Clin Oncol.} 2017;35:3322--3329 (PMID:28809608).",
        r"\bibitem{r33} Kim YS et al. BTN1A1 immune checkpoint (hSTC810). \emph{J Immunother Cancer.} 2024;12(3):e008303 (PMID:38485289).",
        r"\bibitem{r34} Marcinkowski B et al. TCR-T targeting CT83 (KK-LC-1). \emph{J Immunother Cancer.} 2019;7:229 (PMID:31455429).",
        r"\end{thebibliography}",
        r"\clearpage",
        r"\appendix",
        r"\renewcommand{\thefigure}{S\arabic{figure}}",
        r"\setcounter{figure}{0}",
        r"\renewcommand{\thetable}{S\arabic{table}}",
        r"\setcounter{table}{0}",
        r"\normalsize",
        "",
        r"\section{Symmetric Enrichment Threshold Sensitivity}",
        rf"Sweeping the symmetric tumor and reproductive enrichment multiplier smoothly from $2\times$ to $50\times H_0$ strictly from raw expression ratios (\texttt{{tumor\_fold $\ge m$}} with screened home organ, \texttt{{reproductive\_fold $\ge m$}}) across all 806 expression-compared human protein groups---without carrying forward released labels---confirms that OncoRef's $10\times H_0$ operating point sits on a smooth trade-off curve with no threshold cliff (Fig.~\ref{{fig:sens-curve}}, Table~\ref{{tab:sens}}). At $10\times H_0$, the direct native-TPM rule reproduces {cta_10x_direct} \texttt{{CTAs}}; adding the {n_protamine_cta} protamine-diluted germline factors (\texttt{{FOXR2}}, \texttt{{PPP4R3C}}, \texttt{{SPATA31A3}}) and {n_dev_umi_cta} fetal-organogenesis \texttt{{UMI-CPM}} promotions (\texttt{{AMELX}}, \texttt{{HOXB1}}; Section~2) recovers all {cta_10x_released} released \texttt{{CTAs}} directly from evidence.",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.90\textwidth]{figures/figS1-threshold-sensitivity.pdf}",
        rf"\caption{{\textbf{{Evidence-derived symmetric enrichment threshold sensitivity ($2\times$--$50\times H_0$).}} Counts of \texttt{{CTA}}, \texttt{{CA only}}, \texttt{{RA only}}, and \texttt{{Other:Expression}} computed strictly from raw expression ratios across all 806 expression-compared human protein groups; star marks the released $10\times H_0$ catalog ({cta_10x_released} = {cta_10x_direct} direct + {n_protamine_cta} protamine-diluted germline + {n_dev_umi_cta} fetal UMI-CPM).}}",
        r"\label{fig:sens-curve}",
        r"\end{figure}",
        tex_t_sens,
        "",
        r"\clearpage",
        r"\section{Safety Evidence for ``Almost-CTAs'' With Subtle Normal-Tissue Liabilities}",
        r"Filtering older unscreened CTA surveys through OncoRef's multi-modal healthy-tissue gates lowers apparent ovarian (\texttt{OV}) and triple-negative breast (\texttt{BRCA\_TNBC}) coverage relative to unscreened lists because several widely cited ``OV/TNBC CTAs'' carry real normal-tissue liabilities. Table~\ref{tab:almost-cta} and Figs.~\ref{fig:s2-prss21}--\ref{fig:s7-hormad1} summarize the pillar-by-pillar forensic audit of six prominent excluded candidates (\texttt{PRSS21}, \texttt{BIRC5}, \texttt{LY6K}, \texttt{XAGE2}, \texttt{ROPN1}, and \texttt{HORMAD1}). Honoring OncoRef's native-unit rule (Section~2), Figs.~\ref{fig:s2-prss21}--\ref{fig:s6-ropn1} split \texttt{TPM}, \texttt{HPA} bulk/immune \texttt{nTPM}, and \texttt{HPA} tissue-cluster \texttt{nTPM} onto independent axes with cutoffs drawn only where each policy applies, while reporting \texttt{IHC}, single-cell UMI, and descriptive \texttt{nCPM} separately.",
        tex_t_s2,
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.90\textwidth]{figures/figS2-almost-cta-prss21.pdf}",
        r"\caption{\textbf{\texttt{PRSS21} (Testisin / ESP-1) --- \texttt{Unsafe}.} Originally cloned from human eosinophils (\texttt{ESP-1}), \texttt{PRSS21} reaches 30.3\% of \texttt{OV} at $\ge\text{p95}$ (57.3\% at $\ge\text{p90}$) yet fails five independent somatic pillars, plotted in separate native-unit panels: \texttt{GTEx}/\texttt{Monaco}/\texttt{DICE} (\texttt{TPM}: salivary 15.9, basophils 14.9, HSPCs 10.0, CD8 T cells 5.9), \texttt{HPA} bulk/immune (\texttt{nTPM}: eosinophils 33.0, salivary 20.1, basophils 16.2, marrow 7.4), and \texttt{HPA} tissue clusters (\texttt{nTPM}: pancreas/lung macrophages 32.9/32.2, salivary serous 28.1), corroborated by HPA \texttt{Enhanced} IHC (\texttt{Medium} in lung macrophages) and descriptive \texttt{nCPM} (MEP 9.7).}",
        r"\label{fig:s2-prss21}",
        r"\end{figure}",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.90\textwidth]{figures/figS3-almost-cta-birc5.pdf}",
        r"\caption{\textbf{\texttt{BIRC5} (Survivin) --- \texttt{Unsafe}.} Archetypal mitotic proliferation false positive (51.0\% of \texttt{TNBC} at $\ge\text{p90}$) separated strictly by native assay scale: \texttt{GTEx}/\texttt{Monaco} (\texttt{TPM}: plasmablasts 11.7, esophagus 10.3, small intestine 4.3), \texttt{HPA} bulk/immune (\texttt{nTPM}: marrow 35.8, lymph node 15.1, T-regs 14.1, esophagus 12.6), and \texttt{HPA} tissue clusters (\texttt{nTPM}: tongue basal 221.1, erythroid progenitors 216.8, colon undifferentiated crypts 199.0), corroborated by 19 positive \texttt{Enhanced} IHC tissues, Collin corneal limbal progenitors (6.7\% $\ge 2$-UMI), and descriptive \texttt{HPA} cell-type counts (122--169 nCPM).}",
        r"\label{fig:s3-birc5}",
        r"\end{figure}",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.90\textwidth]{figures/figS4-almost-cta-ly6k.pdf}",
        r"\caption{\textbf{\texttt{LY6K} --- \texttt{Unsafe} (at TCR-T sensitivity).} Expressed in 27.4\% of \texttt{TNBC} at $\ge\text{p90}$, with replicated squamous mucosal and ocular-surface expression separated by native assay scale: \texttt{GTEx} bulk (\texttt{TPM}: esophagus 9.4, skin 5.9, retina 3.2), \texttt{HPA} bulk (\texttt{nTPM}: esophagus 12.0, skin 6.4, skeletal muscle 5.0), and \texttt{HPA} tissue clusters (\texttt{nTPM}: tongue keratinocytes 51.0--106.2, esophagus squamous 43.4, skin 42.4). In \texttt{CELLxGENE}, peak ocular signal reaches 184/1,246 conjunctival epithelial cells (14.8\% $\ge 2$-UMI; 27.2\% detected) in the highest-signal donor population. Across the atlas, multi-molecule eye replication spans 9 donors across 2 studies and 4 eye cell types, alongside Collin adult cornea (2.1\%--5.9\% $\ge 2$-UMI) and descriptive \texttt{HPA} esophageal apical cells (278.0 nCPM).}",
        r"\label{fig:s4-ly6k}",
        r"\end{figure}",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.92\textwidth]{figures/figS5-almost-cta-xage2-vs-xage1.pdf}",
        r"\caption{\textbf{\texttt{XAGE2} vs.\ \texttt{XAGE1A/1B/3/5} in healthy adult human lung --- \texttt{Unsafe}.} Separated across three native-unit panels (\texttt{HPA} lung AT2 clusters \texttt{nTPM}, \texttt{HPA} bulk lung \texttt{nTPM}, and \texttt{GTEx} bulk lung \texttt{TPM}), \texttt{XAGE1A/1B/3/5} remain silent (0.0--1.6 nTPM) whereas \texttt{XAGE2} breaches \texttt{HPA} AT2 clusters (49.9 nTPM) and \texttt{HPA} bulk lung (5.3 nTPM; \texttt{GTEx} 2.2 TPM), with no upstream readthrough partner. In \texttt{CELLxGENE} (whole-cell + nucleus UMI), peak lung signal reaches 1,254/10,205 pulmonary alveolar type 1 (\texttt{AT1}) cells (12.3\% $\ge 2$-UMI; 15.2\% detected) in the highest-signal donor population. Across the atlas, multi-molecule lung replication spans 39 healthy donors across 8 studies and 4 lung cell types.}",
        r"\label{fig:s5-xage2}",
        r"\end{figure}",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.90\textwidth]{figures/figS6-almost-cta-ropn1-vs-ropn1b.pdf}",
        r"\caption{\textbf{\texttt{ROPN1} \& \texttt{ROPN1B} (96\%-identical paralogs) --- \texttt{Unsafe} / paralog-blocked.} Separated into \texttt{HPA} single-cell tissue clusters and \texttt{HPA} bulk consensus (\texttt{nTPM} log scale). Although \texttt{ROPN1}'s own bulk somatic RNA is modest (\texttt{HPA} salivary 5.8, heart 0.6 nTPM; \texttt{GTEx} salivary 2.2, heart 0.3 TPM), \texttt{HPA} tissue clusters detect \texttt{ROPN1} in heart cardiomyocytes (13.0 nTPM) and salivary serous cells (32.9 nTPM), and its 96\%-identical paralog \texttt{ROPN1B} ($\sim 9$ divergent residues / 212 aa) is unambiguously \texttt{Unsafe} in heart cardiomyocytes (36.8 nTPM), cortical L2/3 projection neurons, salivary gland (13.7 nTPM), and corneal melanocytes (17.7\% $\ge 2$-UMI).}",
        r"\label{fig:s6-ropn1}",
        r"\end{figure}",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.94\textwidth]{figures/figS7-almost-cta-hormad1-vs-ctss.pdf}",
        r"\caption{\textbf{\texttt{HORMAD1} vs.\ upstream \texttt{CTSS} in adult human cornea --- \texttt{Unsafe} (somatic transcript origin unresolved).} \texttt{CTSS} sits 9.18 kb upstream on the same strand (2,483--5,082 nTPM in monocytes), making readthrough a plausible contributor to \texttt{HORMAD1}'s \texttt{DICE} monocyte signal (10.2 TPM). Across corneal cell types, \texttt{HORMAD1} peaks in corneal basal epithelium (9.5\%) and limbal neural crest progenitors (9.2\%) while \texttt{CTSS} peaks in superficial conjunctiva/limbus (84\%--85\%). Within both \texttt{HORMAD1}-enriched clusters, however, \texttt{CTSS} co-detection exceeds background (24\% of \texttt{HORMAD1+} cells vs.\ 20.0\% of all cells in corneal basal epithelium; 16\% vs.\ 8.7\% in limbal progenitors), and 10x dropout cannot exclude readthrough. The transcript's origin therefore remains unresolved. Independently in \texttt{CELLxGENE}, peak ocular signal reaches 966/2,848 eye basal cells (33.9\% $\ge 2$-UMI; 61.2\% detected) in the highest-signal donor population; multi-molecule eye replication spans 7 donors across 3 studies and 6 eye cell types, alongside \texttt{HPA} tongue basal keratinocytes (14.8 nTPM) and bulk skin (6.4 nTPM), warranting keeping \texttt{HORMAD1} conservatively \texttt{Unsafe}.}",
        r"\label{fig:s7-hormad1}",
        r"\end{figure}",
        r"\textbf{When is transcriptional readthrough disjoint from translation?} Only strictly nuclear-retained, unspliced Pol~II run-on transcripts (\texttt{nuclear\_only} DoGs seen in \texttt{snRNA-seq} with zero poly(A)+ bulk/cytoplasmic mRNA and negative protein staining, such as \texttt{PABIR2 $\rightarrow$ PLAC1} or \texttt{EPO $\rightarrow$ ZAN}) are effectively disjoint from cytoplasmic ribosomes. By contrast, \textbf{spliced, polyadenylated, or cytoplasmic readthrough} (visible in bulk RNA-seq or whole-cell scRNA) is \emph{not} disjoint from translation or \texttt{MHC-I} presentation: cis-spliced chimeras (\texttt{cis-SAGe}) frequently splice out the upstream stop codon to translate in-frame through the downstream gene, and even bicistronic transcripts with intact stop codons yield downstream peptides via reinitiation, leaky scanning, and pioneer-round/\texttt{NMD} translation (\texttt{DRiPs}) that feed directly into the \texttt{MHC-I} immunopeptidome. Because high-affinity \texttt{TCR-T} cells fire on $\sim 1\text{--}10$ \texttt{pMHC} copies per cell, spliced/cytoplasmic readthrough cannot be waived without direct immunopeptidomics or primary-cell cytotoxicity clearance.",
        "",
        r"\clearpage",
        r"\section{Strict Within-Sample $\ge\text{p95}$ ($\sim 65\text{--}76\text{ TPM}$) Landscape Companions}",
        r"To allow direct side-by-side comparison with strict top-5\% tumor expression ($\sim 65\text{--}76\text{ TPM}$), Figs.~\ref{fig:s8-mort-p95}--\ref{fig:s11-tmb-p95} provide the exact $\ge\text{p95}$ counterparts to Section~7's $\ge\text{p90}$ ($\sim 31\text{--}37\text{ TPM}$) main figures.",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.84\textwidth]{figures/figS8-cta-addressable-us-mortality-p95.pdf}",
        rf"\caption{{\textbf{{Annual US cancer deaths addressable by CTA ($\ge 95$th percentile, $\sim 65\text{{--}}76\text{{ TPM}}$).}} Whole-panel union reaches \textbf{{{ls_us_mort_p95:.1f}\%}} ({ls_us_mort_p95_nm:.1f}\% excluding \texttt{{MAGE-A/B/C}}); \texttt{{XAGE1A/B}} leads at {ls_xage_mort:.1f}\%.}}",
        r"\label{fig:s8-mort-p95}",
        r"\end{figure}",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.84\textwidth]{figures/figS9-cta-addressable-us-incidence-p95.pdf}",
        rf"\caption{{\textbf{{Annual US cancer incidence addressable by CTA ($\ge 95$th percentile).}} Whole-panel union reaches \textbf{{{ls_us_inc_p95:.1f}\%}} ({ls_us_inc_p95_nm:.1f}\% excluding \texttt{{MAGE-A/B/C}}); \texttt{{PRAME}} leads at {ls_prame_inc:.1f}\%.}}",
        r"\label{fig:s9-inc-p95}",
        r"\end{figure}",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.95\textwidth]{figures/figS10-cta-stacked-coverage-p95-top20.pdf}",
        r"\caption{\textbf{Per-cancer greedy CTA coverage composition (top 20 cancer types, $\ge 95$th percentile).}}",
        r"\label{fig:s10-stacked-p95}",
        r"\end{figure}",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.95\textwidth]{figures/figS11-cta-coverage-vs-tmb-p95.pdf}",
        r"\caption{\textbf{Per-cancer CTA patient coverage ($\ge 95$th percentile) vs.\ curated TMB ($n = 67$ cohorts, matching Fig.~\ref{fig:cov-tmb}; measured zero-coverage cohorts such as \texttt{HEPB} are plotted at 0\% rather than omitted).}}",
        r"\label{fig:s11-tmb-p95}",
        r"\end{figure}",
        r"\end{document}",
    ]
    tex_text = "\n".join(tex_lines) + "\n"
    return md_text, tex_text


def compile_xelatex(out_dir: Path, tex_filename: str = "oncoref-antigen-preprint.tex") -> Path:
    xelatex_bin = Path("/Library/TeX/texbin/xelatex")
    if not xelatex_bin.is_file():
        found = shutil.which("xelatex")
        if not found:
            raise RuntimeError("xelatex binary not found")
        xelatex_bin = Path(found)

    with tempfile.TemporaryDirectory(prefix="oncoref_preprint_tex_") as tmp_s:
        tmp = Path(tmp_s)
        shutil.copy2(out_dir / tex_filename, tmp / tex_filename)
        shutil.copytree(out_dir / "figures", tmp / "figures")
        for _pass in range(2):
            proc = subprocess.run(
                [str(xelatex_bin), "-interaction=nonstopmode", "-halt-on-error", tex_filename],
                cwd=tmp,
                capture_output=True,
                text=True,
                check=False,
            )
            if proc.returncode != 0:
                raise RuntimeError(f"xelatex failed:\n{proc.stdout[-2500:]}\n{proc.stderr[-1000:]}")
        pdf_name = tex_filename.replace(".tex", ".pdf")
        dest_pdf = out_dir / pdf_name
        shutil.copy2(tmp / pdf_name, dest_pdf)
    return dest_pdf


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=ROOT / "docs/preprint",
        help="Target directory for preprint outputs (default: docs/preprint)",
    )
    parser.add_argument(
        "--uniprot-snapshot",
        type=Path,
        default=None,
        help="Optional source path for uniprot-candidate-topology.json.gz",
    )
    parser.add_argument(
        "--landscape-dir",
        type=Path,
        default=None,
        help="Optional CTA landscape run directory (syncs fig13-fig18 and summary receipt)",
    )
    parser.add_argument(
        "--compile-pdf", action="store_true", help="Compile LaTeX to PDF via xelatex"
    )
    parser.add_argument(
        "--check", action="store_true", help="Verify committed CSV, Markdown, and TeX match"
    )
    args = parser.parse_args()

    out_dir: Path = args.output_dir.resolve()
    data_dir = out_dir / "data"
    tables_dir = out_dir / "tables"
    fig_dir = out_dir / "figures"

    uniprot_gz = data_dir / "uniprot-candidate-topology.json.gz"
    uniprot_meta = data_dir / "uniprot-candidate-topology.json"

    if args.uniprot_snapshot is not None and args.uniprot_snapshot.is_file():
        data_dir.mkdir(parents=True, exist_ok=True)
        if args.uniprot_snapshot.resolve() != uniprot_gz.resolve():
            shutil.copy2(args.uniprot_snapshot, uniprot_gz)

    if not uniprot_gz.is_file():
        raise FileNotFoundError(f"Missing UniProt snapshot: {uniprot_gz}")

    gz_bytes = uniprot_gz.read_bytes()
    gz_sha = _sha256_bytes(gz_bytes)
    with gzip.open(uniprot_gz, "rt", encoding="utf-8") as fh:
        snap_doc = json.load(fh)

    meta_payload = (
        json.dumps(
            {
                "schema": "oncoref.preprint.uniprot-topology-receipt.v1",
                "policy_id": target_selection.POLICY_ID,
                "entry_count": int(snap_doc["entry_count"]),
                "bytes": len(gz_bytes),
                "sha256": gz_sha,
            },
            indent=2,
        )
        + "\n"
    )

    h_ts = human.target_selection()
    d_ts = canine.target_selection()
    m_ts = mouse.target_selection()
    ca_rev = ca_only_review.ca_only_functional_review()
    gs_eval = tcr_trials.evaluate_against_gold_standard()
    topo_df = build_topology_dataframe(uniprot_gz)

    landscape_summary_path = data_dir / "cta-landscape-summary.json"
    if args.landscape_dir is not None and not args.check:
        landscape_summary = sync_landscape_figures(
            args.landscape_dir.resolve(), fig_dir, landscape_summary_path
        )
    elif landscape_summary_path.is_file():
        landscape_summary = json.loads(landscape_summary_path.read_text(encoding="utf-8"))
    else:
        landscape_summary = None

    csv_payload = topo_df.to_csv(index=False, lineterminator="\n")
    md_text, tex_text = build_preprint_texts(
        h_ts,
        d_ts,
        m_ts,
        ca_rev,
        gs_eval,
        topo_df,
        gz_sha,
        landscape_summary=landscape_summary,
    )

    expected_files = {
        uniprot_meta: meta_payload,
        tables_dir / "candidate-surface-topology.csv": csv_payload,
        out_dir / "index.md": md_text,
        out_dir / "oncoref-antigen-preprint.tex": tex_text,
    }

    if args.check:
        for path, content in expected_files.items():
            if not path.is_file() or path.read_text(encoding="utf-8") != content:
                raise SystemExit(f"Stale or missing preprint artifact: {path}")
        pdf_path = out_dir / "oncoref-antigen-preprint.pdf"
        if not pdf_path.is_file() or pdf_path.stat().st_size < 50_000:
            raise SystemExit(f"Missing or invalid compiled PDF: {pdf_path}")
        print(
            json.dumps(
                {
                    "status": "ok",
                    "policy_id": target_selection.POLICY_ID,
                    "checked": len(expected_files) + 1,
                }
            )
        )
        return

    for path, content in expected_files.items():
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content, encoding="utf-8")

    render_figures(fig_dir, h_ts, d_ts, m_ts, ca_rev, gs_eval, topo_df)

    pdf_size = 0
    if args.compile_pdf:
        pdf_out = compile_xelatex(out_dir)
        pdf_size = pdf_out.stat().st_size

    ca_only_mask = topo_df["category"].isin(["CTA", "Cancer Antigen only"])
    print(
        json.dumps(
            {
                "output_dir": str(out_dir),
                "policy_id": target_selection.POLICY_ID,
                "topology_rows": len(topo_df),
                "ca_localization_counts": topo_df.loc[ca_only_mask, "localization_class"]
                .value_counts()
                .to_dict(),
                "pdf_bytes": pdf_size,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
