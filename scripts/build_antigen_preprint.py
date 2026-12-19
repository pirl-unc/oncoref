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
            "Group Proteins & Clean",
            [
                "• Collapse identical proteins",
                "  into ProteinGroups",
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
            ("Stage 4: HostContext (M/P/F/MF)\n+ 0/1/2-mm PeptideIndex", "#ede9fe", "#5b21b6"),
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
        ("CTA (CA & RA ≥10× H₀)", int(h_ts["category"].eq("CTA").sum()), PALETTE["cta"]),
        (
            "Other:Expression (<10× H₀)",
            int(h_ts["classification"].eq("Other:Expression").sum()),
            "#94a3b8",
        ),
        (
            "RA only (reproductive / embryo ≥10×)",
            int(h_ts["category"].eq("Reproductive Antigen only").sum()),
            PALETTE["ra_only"],
        ),
        (
            "CA only",
            int(h_ts["category"].eq("Cancer Antigen only").sum()),
            PALETTE["ca_only"],
        ),
        (
            "Other:Sequence (≥95% Unsafe 9-mers)",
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
    ax1.set_title("Candidate Antigens Across Human, Dog, and Mouse", loc="left", pad=8)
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
            "Symbol matched, but Unsafe or\n<10× tumor RNA in other species",
            n_divergent,
            "#64748b",
        ),
        (
            "Symbol-matched CTA + RA\nacross ≥2 species",
            n_2plus_ra,
            PALETTE["ra_only"],
        ),
        ("Symbol-matched CTA in\n≥2 species", n_2plus_cta, PALETTE["cta"]),
    ]
    compara_csv = fig_dir.parent / "data" / "preprint-compara-human-mouse.csv"
    if compara_csv.is_file():
        plt.close(fig)
        fig, (ax3, ax4) = plt.subplots(
            1, 2, figsize=(11.2, 4.3), gridspec_kw={"width_ratios": [1.05, 1.0]}
        )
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
        ax3.set_yticklabels([x[0] for x in orth_cats], fontsize=8.4)
        ax3.set_xlim(0, max(x[1] for x in orth_cats) * 1.32)
        ax3.set_xlabel(f"Symbol-matched mammalian CTA groups (n = {len(orth)})", fontsize=8.8)
        ax3.set_title(
            f"Tri-Species Symbol-Matched Groups (n = {len(orth):,})",
            loc="left",
            fontsize=9.6,
            pad=8,
        )
        for yp, (_, cnt, _) in zip(yo, orth_cats):
            ax3.text(
                cnt + 4,
                yp,
                f"{cnt} ({100.0 * cnt / len(orth):.1f}%)",
                va="center",
                fontsize=8.4,
                fontweight="bold",
            )
        cdf = pd.read_csv(compara_csv)
        h_cta_ids = set(h_ts.loc[h_ts["is_cta"].astype(bool), "entity_id"])
        by_h: dict[str, set[str]] = {}
        for r in cdf.itertuples(index=False):
            if r.human_entity_id in h_cta_ids:
                by_h.setdefault(r.human_entity_id, set()).add(str(r.mouse_category))
        n_c_cta = sum("CTA" in s for s in by_h.values())
        n_c_ra = sum("CTA" not in s and "Reproductive Antigen only" in s for s in by_h.values())
        n_c_other = sum(
            "CTA" not in s and "Reproductive Antigen only" not in s for s in by_h.values()
        )
        n_c_none = len(h_cta_ids) - len(by_h)
        comp_cats = [
            ("Primate-specific / no\nEnsembl 115 mouse ortholog", n_c_none, "#7c3aed"),
            ("Mouse ortholog Unsafe,\nOther, or CA only", n_c_other, "#64748b"),
            ("Mouse ortholog RA only\n(conserved germline)", n_c_ra, PALETTE["ra_only"]),
            ("Mouse ortholog is CTA\n(15 1:1 + 28 1:many/m:m)", n_c_cta, PALETTE["cta"]),
        ]
        yc = np.arange(len(comp_cats))[::-1]
        ax4.barh(
            yc,
            [x[1] for x in comp_cats],
            color=[x[2] for x in comp_cats],
            height=0.58,
            edgecolor="#1e293b",
            linewidth=0.55,
        )
        ax4.set_yticks(yc)
        ax4.set_yticklabels([x[0] for x in comp_cats], fontsize=8.4)
        ax4.set_xlim(0, max(x[1] for x in comp_cats) * 1.36)
        ax4.set_xlabel(f"Human CTAs (n = {len(h_cta_ids)})", fontsize=8.8)
        ax4.set_title(
            "Ensembl Compara 115 Fate of 335 Human CTAs in Mouse",
            loc="left",
            fontsize=9.6,
            pad=8,
        )
        for yp, (_, cnt, _) in zip(yc, comp_cats):
            ax4.text(
                cnt + 2,
                yp,
                f"{cnt} ({100.0 * cnt / len(h_cta_ids):.1f}%)",
                va="center",
                fontsize=8.4,
                fontweight="bold",
            )
    else:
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
    from oncoref import antigens as _antigens_fig7

    n_fem_screen = len(_antigens_fig7.table("CTA", species="human", sex="female"))
    n_male_screen = len(_antigens_fig7.table("CTA", species="human", sex="male"))
    ax2.text(
        0.98,
        0.68,
        f"Adult host eligibility (≥10× margin):\n"
        f"• Non-pregnant female: {n_fem_screen} CTAs ({cta_s[0] + cta_s[1]} organ-absent)\n"
        f"• Adult male: {n_male_screen} CTAs ({cta_s[3] + cta_s[1]} organ-absent)",
        transform=ax2.transAxes,
        ha="right",
        va="top",
        fontsize=8.0,
        color="#1e293b",
        bbox={"boxstyle": "round,pad=0.38", "fc": "#f8fafc", "ec": "#cbd5e1", "lw": 0.9},
    )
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

    # --- Figure 9: Healthy-tissue ratios in the clinical benchmark ---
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
        "safe_cta_potency_proven": "Tolerated active CTA examples",
        "toxic_on_target": "Organ events or vitiligo (attribution varies)",
        "toxic_cross_reactivity": "Fatal events (2/2 Unsafe)",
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

    def _fmt_ratio(v: float) -> str:
        if v <= 0:
            return "0×"
        if v >= 100:
            return f"{int(v + 0.5):,}×"
        if v >= 10:
            return f"{int(v * 10 + 0.5) / 10:.1f}×"
        if v >= 0.1:
            return f"{int(v * 100 + 0.5) / 100:.2f}×"
        return f"{int(v * 1000 + 0.5) / 1000:.3f}×"

    calibrated_bids = {"prame_ima203", "ctag2_lete_cel_c259"}
    lbls_g = []
    for r in gs_sorted.itertuples(index=False):
        bid = str(getattr(r, "benchmark_id", ""))
        cross_raw = (
            str(r.cross_recognized_symbols).replace(";", ", ")
            if pd.notna(r.cross_recognized_symbols) and str(r.cross_recognized_symbols)
            else ""
        )
        cross = f" → {cross_raw}" if cross_raw else ""
        if bid == "magea3_a1_titin":
            cross += "*"
        dagger = "†" if bid in calibrated_bids else ""
        short_prod = {
            "prame_ima203": "IMA203",
            "pmel_gp100_tcr_imm": "gp100 TCR-T",
            "mlana_dmf5_tcr": "DMF5",
            "ct83_kklc1_phase1": "anti-KK-LC-1",
        }.get(bid, str(r.product_name).split(" / ")[0])
        lbls_g.append(f"{r.target_symbol}{dagger}{cross} ({short_prod})")
    ax1.set_yticks(yg)
    ax1.set_yticklabels(lbls_g, fontsize=8.4)
    ax1.set_xlabel(
        "Strongest healthy-organ or cross-reactive paralog ratio (signal / cutoff, log scale)"
    )
    ax1.set_title(
        f"Healthy-Tissue Safety Ratio Across {len(gs_sorted)} Clinical Benchmarks",
        loc="left",
        pad=8,
    )
    for yp, r in zip(yg, gs_sorted.itertuples(index=False)):
        rv = max(float(r.strongest_proxy_ratio), 0.008)
        label_txt = f"{_fmt_ratio(float(r.strongest_proxy_ratio))} [{r.oncoref_classification}]"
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
    fig.text(
        0.50,
        -0.02,
        "† Retrospectively used to calibrate negative-IHC ceiling (PRAME) or LAGE-1a isoform scope (CTAG2). "
        "* TTN ratio shown post hoc; MAGEA3 itself fails somatic safety (13.3×).",
        ha="center",
        va="top",
        fontsize=7.6,
        color="#475569",
    )
    fig.tight_layout()
    _save_fig(fig, fig_dir, "fig9-clinical-tcr-proxy-ratios")

    # --- Figure 10: Curated Clinical Trial ORR vs. Specificity SAE Severity Stratified by OncoRef Label ---
    fig, (ax_sc, ax_bar) = plt.subplots(
        1, 2, figsize=(11.2, 4.7), gridspec_kw={"width_ratios": [1.55, 1.0]}
    )

    # Keep non-response endpoints out of the numerical ORR scale.
    ax_sc.axvspan(
        -0.50, 0.58, ymin=29.0 / 91.0, ymax=74.0 / 91.0, color="#ecfdf5", alpha=0.85, zorder=0
    )
    ax_sc.axhspan(65.0, 82.0, color="#f8fafc", alpha=0.95, zorder=0)
    ax_sc.axhline(65.0, color="#64748b", linestyle="-", linewidth=0.9, alpha=0.8, zorder=1)
    ax_sc.axhline(20.0, color="#0f766e", linestyle="--", linewidth=0.9, alpha=0.65, zorder=1)
    ax_sc.axvline(1.5, color="#dc2626", linestyle=":", linewidth=1.0, alpha=0.65, zorder=1)
    ax_sc.text(
        3.32,
        81.2,
        "No ORR endpoint",
        fontsize=7.3,
        fontstyle="italic",
        color="#475569",
        ha="right",
        va="top",
    )
    ax_sc.text(
        -0.45,
        63.4,
        "ORR ≥ 20% & no Gr3–5 organ SAE",
        fontsize=7.4,
        fontweight="bold",
        color="#065f46",
        va="top",
    )

    cat_style = {
        "CTA": (PALETTE["cta"], "o"),
        "Unsafe": (PALETTE["unsafe"], "D"),
        "Cancer Antigen only": (PALETTE["ca_only"], "s"),
        "Reproductive Antigen only": (PALETTE["ra_only"], "^"),
        "Other": (PALETTE["other"], "v"),
    }

    # Deterministic small x-offsets and annotation offsets (dx, dy, ha) so zero trial labels overlap
    # X bins: 0 = No specificity SAE, 1 = Skin only (vitiligo), 2 = Gr3 organ SAE, 3 = Gr5 fatal SAE
    plot_specs: dict[str, tuple[float, str, tuple[float, float, str]]] = {
        "ny_eso_1_1g4_c259": (-0.02, "1G4 (sarcoma + melanoma)", (8, 0, "left")),
        "prame_ima203": (0.04, "IMA203† (incl. unconfirmed)", (8, -2, "left")),
        "magea4_afami_cel": (-0.04, "MAGEA4 (afami-cel, FDA)", (9, 2, "left")),
        "ctag2_lete_cel_c259": (0.02, "lete-cel† (MRCLS)", (8, 0, "left")),
        "magea3_dp4_6f9": (0.14, "MAGEA3 CD4+ (DP4)", (8, -2, "left")),
        "afp_adp_a2afp": (0.16, "AFP (low-avidity)", (8, 0, "left")),
        "magea10_adp_a2m10": (-0.12, "MAGEA10", (0, 9, "center")),
        "wt1_ttcr_c4": (0.08, "WT1 (100% RFS)", (9, 0, "left")),
        "magea1_ima202": (-0.14, "MAGEA1 (0% ORR)", (0, -14, "center")),
        "ct83_kklc1_phase1": (1.5, "CT83 pending", (8, 0, "left")),
        "tyr_til1383i_tcr": (1.00, "TYR (vitiligo)", (0, -15, "center")),
        "ceacam5_nci_tcr": (1.92, "CEACAM5 (colitis)", (-8, 6, "right")),
        "ny_eso_1_tbi1301": (2.12, "NY-ESO-1 TBI-1301\n(1 Gr3 lung)", (8, -3, "left")),
        "mlana_dmf5_tcr": (1.98, "MLANA (ear/eye)", (-9, -6, "right")),
        "pmel_gp100_tcr_imm": (2.02, "PMEL (ear/eye)", (-9, -4, "right")),
        "magea3_a2_neuro": (3.00, "MAGEA3\n(2/9 fatal CNS)", (-9, -3, "right")),
        "magea3_a1_titin": (3.00, "TTN* (fatal)", (-9, 0, "right")),
    }

    for r in gs_eval.itertuples(index=False):
        bid = str(getattr(r, "benchmark_id", ""))
        cat_lbl = str(getattr(r, "oncoref_category", "Other"))
        col, mk = cat_style.get(cat_lbl, (PALETTE["other"], "o"))
        x_v, txt, (dx, dy, ha) = plot_specs[bid]
        y_v = (
            72.5
            if bid in {"wt1_ttcr_c4", "magea3_a1_titin", "ct83_kklc1_phase1"}
            else float(r.orr_pct)
        )
        n_pts = getattr(r, "patients_treated", np.nan)
        sz = 42.0 + 3.2 * (float(n_pts) if pd.notna(n_pts) else 6.0)
        is_special = bid in {"wt1_ttcr_c4", "magea3_a1_titin", "ct83_kklc1_phase1", "magea1_ima202"}
        ax_sc.scatter(
            x_v,
            y_v,
            s=sz,
            c="white" if is_special else col,
            marker=mk,
            edgecolors=col,
            linewidths=1.8 if is_special else 0.9,
            alpha=0.95,
            zorder=4,
        )
        ax_sc.annotate(
            txt,
            (x_v, y_v),
            xytext=(dx, dy),
            textcoords="offset points",
            ha=ha,
            va="center",
            fontsize=7.3,
            fontweight="bold" if cat_lbl == "CTA" and y_v >= 25 else "normal",
            color="#0f172a",
            zorder=5,
        )

    ax_sc.set_xticks([0, 1, 2, 3])
    ax_sc.set_xticklabels(
        [
            "None /\nManageable CRS",
            "Skin Only\n(Vitiligo)",
            "Grade 3\nOrgan SAE",
            "Grade 5\nFatal SAE",
        ],
        fontsize=8.2,
    )
    ax_sc.set_xlim(-0.50, 3.38)
    ax_sc.set_ylim(-9, 82)
    ax_sc.set_yticks([0, 10, 20, 30, 40, 50, 60])
    ax_sc.set_ylabel("Clinical Objective Response Rate (ORR, %)", fontsize=8.8)
    ax_sc.set_xlabel("Reported toxicity category", fontsize=8.8)
    ax_sc.set_title(
        f"Clinical response and toxicity across {len(gs_eval)} benchmarks",
        loc="left",
        fontsize=9.5,
        fontweight="bold",
        pad=8,
    )
    ax_sc.grid(axis="y", linestyle=":", alpha=0.4)

    sc_handles = [
        plt.Line2D(
            [0],
            [0],
            marker=cat_style[k][1],
            color="w",
            markerfacecolor=cat_style[k][0],
            markeredgecolor="#0f172a",
            markersize=7.0,
            label=f"{k} (n={int(gs_eval['oncoref_category'].eq(k).sum())})",
        )
        for k in ("CTA", "Unsafe", "Cancer Antigen only", "Reproductive Antigen only", "Other")
    ]
    ax_sc.legend(
        handles=sc_handles,
        frameon=True,
        facecolor="white",
        edgecolor="#cbd5e1",
        fontsize=7.3,
        loc="lower center",
        bbox_to_anchor=(0.5, -0.32),
        ncol=3,
    )

    # Right panel: Stratified trial outcomes across all 5 OncoRef categories
    all_cats = ["CTA", "Unsafe", "Cancer Antigen only", "Reproductive Antigen only", "Other"]
    short_cats = ["CTA", "Unsafe", "CA only", "RA only", "Other"]
    out_buckets = [
        ("Clinically active, no Gr3–5 SAE", "#0f766e"),
        ("Grade 3 organ SAE / Vitiligo", "#d97706"),
        ("Grade 5 fatal organ SAE", "#dc2626"),
        ("0% ORR / Phase 1 pending", "#94a3b8"),
    ]
    counts_mat = np.zeros((len(all_cats), len(out_buckets)), dtype=float)
    for i, c_name in enumerate(all_cats):
        sub = gs_eval[gs_eval["oncoref_category"].eq(c_name)]
        for r in sub.itertuples(index=False):
            if not bool(getattr(r, "potency_proven", False)):
                counts_mat[i, 3] += 1
            elif bool(getattr(r, "severe_specificity_toxicity", False)):
                counts_mat[i, 2] += 1
            elif getattr(r, "clinical_stratum", "") in {
                "toxic_on_target",
                "toxic_cross_reactivity",
            }:
                counts_mat[i, 1] += 1
            else:
                counts_mat[i, 0] += 1

    yb = np.arange(len(all_cats))[::-1]
    left = np.zeros(len(all_cats))
    for j, (b_lbl, b_col) in enumerate(out_buckets):
        vals = counts_mat[:, j]
        ax_bar.barh(
            yb,
            vals,
            left=left,
            color=b_col,
            height=0.55,
            edgecolor="#1e293b",
            linewidth=0.5,
            label=b_lbl,
        )
        for yi, v, lft in zip(yb, vals, left):
            if v >= 1:
                ax_bar.text(
                    lft + v / 2.0,
                    yi,
                    f"{int(v)}",
                    ha="center",
                    va="center",
                    color="white",
                    fontsize=8.2,
                    fontweight="bold",
                )
        left += vals

    for yi, tot in zip(yb, counts_mat.sum(axis=1)):
        ax_bar.text(tot + 0.25, yi, f"n={int(tot)}", va="center", fontsize=8.0, color="#334155")
    ax_bar.set_yticks(yb)
    ax_bar.set_yticklabels(short_cats, fontsize=8.5, fontweight="bold")
    ax_bar.set_xlim(0, 12.2)
    ax_bar.set_xlabel("Clinical benchmarks", fontsize=8.8)
    ax_bar.set_title(
        "Clinical outcomes by OncoRef category",
        loc="left",
        fontsize=9.5,
        fontweight="bold",
        pad=8,
    )
    ax_bar.grid(axis="x", linestyle=":", alpha=0.4)
    ax_bar.legend(
        frameon=True,
        facecolor="white",
        edgecolor="#cbd5e1",
        fontsize=7.2,
        loc="lower center",
        bbox_to_anchor=(0.5, -0.32),
        ncol=2,
    )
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
            "Surface short loop, 15–49 aa\n(loop mAb / CAR-T / RLT)",
            "#f59e0b",
        ),
        (
            "Cell-surface ectodomain (>=50 aa)",
            "Surface outer domain ≥50 aa\n(CAR-T / ADC / RLT / TCE)",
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
        "≥50 aa continuous outer domain (antibody / CAR-T / ADC)",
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

    # --- Fig 19: Pure malignant cancer cell-line corroboration (1,037 DepMap/HPA lines) ---
    fig, (ax_cl1, ax_cl2) = plt.subplots(
        1, 2, figsize=(10.5, 4.1), gridspec_kw={"width_ratios": [1.0, 1.55]}
    )
    h_ctas = h_ts[h_ts["is_cta"].astype(bool)].copy()
    cl_qual = (
        h_ctas["qualifying_cell_lines"].fillna("").astype(str).str.strip().ne("")
        if "qualifying_cell_lines" in h_ctas.columns
        else pd.Series(False, index=h_ctas.index)
    )
    rep_m = h_ctas["tumor_support"].eq("replicated")
    sgl_m = h_ctas["tumor_support"].eq("single_sample")
    rep_n, rep_q = int(rep_m.sum()), int((rep_m & cl_qual).sum())
    sgl_n, sgl_q = int(sgl_m.sum()), int((sgl_m & cl_qual).sum())
    rep_pct = 100.0 * rep_q / max(rep_n, 1)
    sgl_pct = 100.0 * sgl_q / max(sgl_n, 1)
    purity_ratio = rep_pct / max(sgl_pct, 0.1)

    bars_cl = ax_cl1.bar(
        [f"Replicated CTAs\n(n={rep_n})", f"Single-sample CTAs\n(n={sgl_n})"],
        [rep_pct, sgl_pct],
        color=[PALETTE["cta"], "#94a3b8"],
        width=0.52,
        edgecolor="#0f172a",
        linewidth=0.7,
    )
    for b, pct, num, den in zip(bars_cl, [rep_pct, sgl_pct], [rep_q, sgl_q], [rep_n, sgl_n]):
        ax_cl1.text(
            b.get_x() + b.get_width() / 2.0,
            pct + 1.6,
            f"{pct:.1f}%\n({num}/{den})",
            ha="center",
            va="bottom",
            fontsize=8.6,
            fontweight="bold",
            color="#0f172a",
        )
    ax_cl1.set_ylim(0, 62)
    ax_cl1.set_ylabel("CTAs reaching ≥10× H₀ in pure cell lines (%)")
    ax_cl1.set_title(
        f"Pure Malignant Cell-Line Purity ({purity_ratio:.1f}× Separation)",
        loc="left",
        pad=8,
        fontsize=9.8,
        fontweight="bold",
    )
    ax_cl1.spines[["top", "right"]].set_visible(False)

    flagship_cl = [
        "PRAME",
        "XAGE1A/B",
        "NY-ESO-1",
        "MAGEA4",
        "CTAG2",
        "MAGEA6",
        "MAGEA1",
        "MAGEC2",
        "SSX1",
        "SSX2/B",
        "CT83",
        "PLAC1",
        "TBXT",
        "DUX4",
    ]
    h_idx = h_ts.set_index("protein_group_label")
    cl_rows: list[tuple[str, float, str]] = []
    for sym in flagship_cl:
        if sym in h_idx.index:
            rr = h_idx.loc[sym]
            if isinstance(rr, pd.DataFrame):
                rr = rr.iloc[0]
            tpm_v = float(rr["cell_line_max_tpm"]) if pd.notna(rr.get("cell_line_max_tpm")) else 0.0
            mdl = str(rr.get("cell_line_top_model", "") or "")
            if tpm_v > 0:
                cl_rows.append((sym, tpm_v, mdl))
    cl_rows.sort(key=lambda x: x[1])
    y_pos = np.arange(len(cl_rows))
    ax_cl2.barh(
        y_pos,
        [r[1] for r in cl_rows],
        color=PALETTE["cta_m"],
        alpha=0.88,
        edgecolor="#0f172a",
        linewidth=0.5,
        height=0.68,
    )
    ax_cl2.set_xscale("log")
    ax_cl2.set_yticks(y_pos)
    ax_cl2.set_yticklabels([r[0] for r in cl_rows], fontsize=8.3)
    for yp, (_, val, mdl) in zip(y_pos, cl_rows):
        ax_cl2.text(
            val * 1.15,
            yp,
            f"{val:,.0f} ({mdl})",
            va="center",
            fontsize=7.3,
            color="#334155",
        )
    ax_cl2.set_xlim(10, 45000)
    ax_cl2.set_xlabel("Peak pure malignant cell-line expression (nTPM, 1,037 lines)")
    ax_cl2.set_title(
        "Prominent CTA Expression in Pure Cancer Cell Lines",
        loc="left",
        pad=8,
        fontsize=9.8,
        fontweight="bold",
    )
    ax_cl2.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    _save_fig(fig, fig_dir, "fig19-malignant-cell-line-purity")

    # --- Fig 20: Paralog-aware peptide subtraction across all 335 human CTAs ---
    fig, ax_p = plt.subplots(figsize=(10.4, 4.3))
    ov = h_ctas["unsafe_sequence_overlap_pct"].fillna(0.0).astype(float)
    s2 = h_ctas["safe_2mm_9mers"].fillna(0.0).astype(float)
    sex_colors = {
        "CTA-M": PALETTE["cta_m"],
        "CTA-P": PALETTE["cta_p"],
        "CTA-F": PALETTE["cta_f"],
        "CTA-MF": PALETTE["cta_mf"],
    }
    for code, col in sex_colors.items():
        m_c = h_ctas["sex_restriction_code"].eq(code)
        ax_p.scatter(
            ov[m_c],
            s2[m_c] + 1.0,
            s=36,
            alpha=0.78,
            color=col,
            edgecolors="#0f172a",
            linewidths=0.4,
            label=f"{code} (n={int(m_c.sum())})",
        )
    ax_p.set_yscale("log")
    ax_p.set_xlim(-2.5, 99.0)
    ax_p.set_ylim(0.55, 5500)
    ax_p.axvline(20.0, ls="--", lw=1.0, color="#d97706", alpha=0.8)
    ax_p.axhline(21.0, ls=":", lw=1.0, color="#dc2626", alpha=0.8)
    ax_p.text(
        21.5,
        3400,
        f">20% Unsafe 9-mer overlap (n={int((ov > 20).sum())})",
        fontsize=8.1,
        color="#b45309",
        fontweight="bold",
    )
    ax_p.text(
        56.0,
        1.15,
        "High-homology families\n(0–16 safe 2-mm 9-mers)",
        fontsize=8.0,
        color="#991b1b",
        fontweight="bold",
    )
    pep_labels = {
        "ADAM2": (18, 14),
        "PRAME": (24, 15),
        "DUX4": (28, -11),
        "BTN1A1": (16, 12),
        "PLAC1": (42, -5),
        "CTAG2": (24, -14),
        "NY-ESO-1": (44, -22),
        "XAGE1A/B": (14, -14),
        "MAGEA4": (14, 10),
        "TBXT": (14, 14),
        "SSX1": (-28, -16),
        "SSX2/B": (10, -14),
        "MAGEA6": (-46, 10),
        "GAGE1": (-56, 22),
        "CT45A1": (-26, 34),
        "POTEH": (-18, 12),
    }
    for r in h_ctas.itertuples(index=False):
        lbl = str(getattr(r, "protein_group_label", ""))
        if lbl in pep_labels:
            ox, oy = pep_labels[lbl]
            xv = float(getattr(r, "unsafe_sequence_overlap_pct", 0.0) or 0.0)
            yv = float(getattr(r, "safe_2mm_9mers", 0.0) or 0.0) + 1.0
            ax_p.annotate(
                lbl,
                (xv, yv),
                xytext=(ox, oy),
                textcoords="offset points",
                fontsize=7.8,
                fontweight="bold",
                color="#0f172a",
                arrowprops={"arrowstyle": "-", "lw": 0.5, "color": "#64748b"},
            )
    ax_p.set_xlabel("9-mer sequence overlap with Unsafe somatic proteome (%)")
    ax_p.set_ylabel("2-mismatch-safe 9-mer peptides (+1, log scale)")
    ax_p.set_title(
        f"Paralog-Aware Peptide Subtraction Across All {len(h_ctas)} Safety-Gated Human CTAs "
        f"(Median {int(s2.median())} Safe 2-mm 9-mers; {int((ov > 0).sum())} Share ≥1 Unsafe 9-mer)",
        loc="left",
        pad=8,
        fontsize=9.8,
        fontweight="bold",
    )
    ax_p.legend(frameon=False, fontsize=8.0, loc="upper right", ncol=2)
    ax_p.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    _save_fig(fig, fig_dir, "fig20-peptide-subtraction-landscape")

    # --- Appendix Figures S1-S7 (threshold sensitivity sweep + 6 almost-CTA safety audits) ---
    plot_almost_cta_appendix.render_appendix_figures(fig_dir, h_ts)

    # --- BioRxiv 7 composite multi-panel main figures (fig-main-1 through fig-main-7) ---
    import compose_preprint_biorxiv

    compose_preprint_biorxiv.compose_main_figures(fig_dir)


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
    data_dir: Path,
    h_ts: pd.DataFrame,
    d_ts: pd.DataFrame,
    m_ts: pd.DataFrame,
    ca_rev: pd.DataFrame,
    gs_eval: pd.DataFrame,
    topo_df: pd.DataFrame,
    uniprot_sha: str,
    landscape_summary: dict | None = None,
) -> tuple[str, str]:
    """Build synchronized bioRxiv-style Markdown (index.md) and LaTeX (.tex) manuscripts."""
    import compose_preprint_biorxiv

    return compose_preprint_biorxiv.build_biorxiv_preprint_texts(
        ROOT,
        data_dir,
        h_ts,
        d_ts,
        m_ts,
        ca_rev,
        gs_eval,
        topo_df,
        uniprot_sha,
        landscape_summary=landscape_summary,
    )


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
        log = (tmp / Path(tex_filename).with_suffix(".log")).read_text(errors="replace")
        problems = [
            line
            for line in log.splitlines()
            if "Float too large" in line or "Overfull" in line or "Missing character:" in line
        ]
        if problems:
            raise RuntimeError("Preprint layout errors:\n" + "\n".join(problems))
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
        data_dir,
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
