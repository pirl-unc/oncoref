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

    # Compute exact threshold & exception counts from live evidence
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
    ca_10x = (elig_expr["tumor_fold"].fillna(0) >= 10.0) & (~unmeas_home)
    ra_10x = elig_expr["reproductive_fold"].fillna(0) >= 10.0
    cta_10x_direct = int((ca_10x & ra_10x).sum())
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
    h_ca_total_n = h_cta_n + h_ca_only_n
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
    h_pub_cta = int(h_pub_df["category"].eq("CTA").sum())
    h_novel_cta = h_cta_n - h_pub_cta
    h_surf_cta_n = (
        int(surf_all["category"].eq("CTA").sum()) if "category" in surf_all.columns else 23
    )
    h_surf_ca_only_n = len(surf_all) - h_surf_cta_n
    active_policy_id = target_selection.POLICY_ID
    h_cta_wit2 = int(h_cta_df["patient_or_sample_witnesses_at_tenfold"].fillna(0).ge(2).sum())
    h_cta_pts2 = int(h_cta_df["independent_patients_at_tenfold"].fillna(0).ge(2).sum())
    h_cta_n1 = int(h_cta_df["samples_at_tenfold"].fillna(0).eq(1).sum())
    n_zero_seq = int((~h_ts["identity_translation_pass"].fillna(False).astype(bool)).sum())
    n_ca_rev = len(ca_rev)
    _ = uniprot_sha
    pkg_ver = oncoref_version.__version__

    # Table 1: 20 Most Important Human CTAs (computed live from target-selection)
    spotlight_specs = [
        ("PRAME", "Most prevalent solid-tumor CTA; IMA203 (50-67% ORR) & brenetafusp"),
        ("NY-ESO-1", "Benchmark TCR-T target (42-61% ORR in sarcoma/melanoma; CTAG1A/B PEG)"),
        ("MAGEA4", "First FDA-approved solid-tumor TCR-T (afami-cel, 39% ORR in synovial sarcoma)"),
        ("CTAG2", "LAGE-1 homolog co-targeted with NY-ESO-1; 0 healthy somatic MHC-IP MS hits"),
        ("XAGE1A/B", "Top mortality-weighted CTA in lung adenocarcinoma & BRCA"),
        (
            "MAGEA6",
            "Highest patient count across pan-cancer cohorts; broad epithelial reactivation",
        ),
        ("MAGEA1", "Original Van der Bruggen MAGE prototype; strong SCLC/melanoma/HNSCC signal"),
        ("MAGEA10", "Active clinical TCR-T target in lung, urothelial, and head-and-neck cancers"),
        ("MAGEC2", "High-frequency melanoma, lung, and neuroendocrine tumor antigen"),
        ("CSAG1", "Broad pan-cancer Xq28 antigen (thyroid, sarcoma, melanoma, lung)"),
        ("SSX1", "Canonical synovial sarcoma & osteosarcoma cancer-germline target"),
        ("SSX2/B", "Identical-paralog PEG (SSX2/SSX2B); strong renal & melanoma reactivation"),
        ("PAGE2", "High-TPM neuroblastoma, lung, and myeloma antigen"),
        ("CT83", "KK-LC-1; clinical TCR-T target in gastric, cervical, lung, and TNBC tumors"),
        ("PLAC1", "Trophoblast-lineage CTA with accessible cell-surface ectodomain"),
        ("TBXT", "Brachyury; defining chordoma driver and female-restricted CTA-F target"),
        ("DUX4", "Cleavage-stage ZGA master regulator reactivated in B-ALL & solid tumors"),
        ("ADAM2", "Cell-surface metalloprotease ectodomain (598 aa) in breast & lung cancers"),
        ("FMR1NB", "Cell-surface ectodomain CTA in myeloma, melanoma, and sarcoma"),
        ("BTN1A1", "Lactation-restricted surface checkpoint (CTA-P); Phase 1 antibody hSTC810"),
    ]
    h_by_label = h_ts.set_index("protein_group_label")
    t_spotlight_rows = []
    for sym, note in spotlight_specs:
        if sym not in h_by_label.index:
            continue
        r = h_by_label.loc[sym]
        if isinstance(r, pd.DataFrame):
            r = r.iloc[0]
        pts = (
            int(r["independent_patients_at_tenfold"])
            if pd.notna(r["independent_patients_at_tenfold"])
            else 0
        )
        top_ca = str(r["tumor_top_cancer_code"]) if pd.notna(r["tumor_top_cancer_code"]) else "-"
        max_tpm = float(r["tumor_max_tpm"]) if pd.notna(r["tumor_max_tpm"]) else 0.0
        cl_model = (
            str(r["cell_line_top_model"])
            if pd.notna(r["cell_line_top_model"]) and str(r["cell_line_top_model"]).strip()
            else "-"
        )
        cl_tpm = float(r["cell_line_max_tpm"]) if pd.notna(r["cell_line_max_tpm"]) else 0.0
        cl_str = f"{cl_model} ({cl_tpm:,.0f})" if cl_model != "-" and cl_tpm > 0 else "-"
        t_spotlight_rows.append(
            [
                sym,
                str(r["sex_restriction_code"]),
                f"{pts:,}",
                f"{top_ca} ({max_tpm:,.0f})",
                cl_str,
                note,
            ]
        )

    # Table 2: 12 Popular Literature Near-CTAs That Fail OncoRef Safety
    t_near_cta_rows = [
        [
            "IGF2BP1",
            "Unsafe (1.7x)",
            "Kidney proximal tubule (1.8x), GI enteroendocrine, retina; 0 healthy somatic MS hits",
            "Closest boundary near-CTA, but lowering the gate to admit it lets in ~140 somatic genes",
        ],
        [
            "ROPN1",
            "Unsafe (4.1x)",
            "Cardiomyocytes (13.0 nTPM) & salivary serous cells; 96%-identical paralog ROPN1B in heart (36.8) & cortex",
            "Cardiomyocyte + near-identical paralog cross-reactivity blocks gene-level TCR safety",
        ],
        [
            "CLDN6",
            "Unsafe (8.1x)",
            "Adult kidney distal tubules (4.8% UMI) & bronchial epithelium; 0 healthy somatic MS hits",
            "TCR-T sees intracellular peptides anywhere CLDN6 is transcribed; CAR-T/ADC may still exploit buried tight junctions",
        ],
        [
            "DDX43",
            "Unsafe (11.6x)",
            "Lung alveolar macrophages & skin basal keratinocytes across independent donors",
            "Replicated somatic RNA signal outside germline despite zero bulk healthy MS hits",
        ],
        [
            "XAGE2",
            "Unsafe (12.5x)",
            "Pulmonary AT1 (12.3% UMI, 39 donors / 8 studies) & AT2 clusters (49.9 nTPM); bulk lung 5.3 nTPM",
            "Genuine lung alveolar expression (XAGE1A/1B remain silent); high risk of lethal pneumonitis",
        ],
        [
            "MAGEA3 / MAGEA12",
            "Unsafe (13.3x)",
            "Cerebellar & cortical neurons (MAGEA12); cross-reactive cardiac Titin (TTN); 0 healthy somatic MS hits",
            "Fatal clinical neurotoxicity (NCT01273181) & cardiotoxicity (NCT01350401) validate rare-cell RNA gating",
        ],
        [
            "LY6K",
            "Unsafe (14.8x)",
            "Conjunctival epithelium (14.8% UMI, 9 donors), esophageal mucosa (12.0 nTPM), tongue (106 nTPM)",
            "Replicated squamous mucosal and ocular-surface liability at TCR sensitivity",
        ],
        [
            "HORMAD1",
            "Unsafe (33.9x)",
            "Eye basal/corneal epithelium (33.9% UMI, 7 donors / 3 studies), tongue basal (14.8 nTPM), skin (6.4 nTPM)",
            "Strong multi-study ocular and mucosal signal; upstream CTSS readthrough cannot explain it away",
        ],
        [
            "PRSS21 (ESP-1)",
            "Unsafe (8.8x)",
            "Lung macrophages (Medium IHC), eosinophils (33.0 nTPM), HSPCs (10.0 TPM), salivary & marrow",
            "Originally cloned from eosinophils; fails five independent healthy somatic pillars",
        ],
        [
            "BIRC5 (Survivin)",
            "Unsafe (35.8x)",
            "19 Enhanced IHC tissues; colon crypts (199 nTPM), marrow progenitors (155 nCPM), cornea limbus",
            "Classic mitotic proliferation false positive expressed across dividing adult stem niches",
        ],
        [
            "WT1",
            "Unsafe (31.5x)",
            "Renal podocytes (98% UMI), pleura/mesothelium, marrow stroma; 7 healthy somatic MS peptides (5 PMIDs)",
            "Vital kidney & serosal expression confirmed by both scRNA and healthy MHC-IP MS",
        ],
        [
            "AFP",
            "Unsafe (3.6x)",
            "Adult hepatic stellate/hepatocyte sub-populations & regenerating liver",
            "Oncofetal liver antigen; active hepatic expression breaches strict TCR-safe baseline",
        ],
    ]

    # Table 5: Cross-species summary table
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
    ls_us_mort_p95 = float(ls.get("us_mortality_p95", {}).get("all_ctas_pct", 27.6))
    ls_us_mort_p90 = float(ls.get("us_mortality_p90", {}).get("all_ctas_pct", 37.0))
    ls_us_mort_p90_nm = float(ls.get("us_mortality_p90_nomage", {}).get("all_ctas_pct", 32.3))
    ls_xage_mort = float(ls.get("us_mortality_p95", {}).get("top_cta_pct", 10.2))
    ls_top_mort_p90_pct = float(ls.get("us_mortality_p90", {}).get("top_cta_pct", 12.9))
    ls_us_inc_p95 = float(ls.get("us_incidence_p95", {}).get("all_ctas_pct", 31.1))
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
    cm = ls.get("causal_model", {})
    ls_causal_r2 = float(cm.get("r2", 0.565))
    ls_causal_rho = float(cm.get("spearman", 0.683))
    ls_causal_n = int(cm.get("n_cohorts", 44))

    # ---------------- MARKDOWN PREPRINT ----------------
    md_lines = [
        "# Defining Safe Cancer–Testis Antigens in Humans, Dogs, and Mice",
        "",
        "Multi-modal healthy-tissue screening, clinical toxicity calibration, and population-scale immunotherapy reach",
        "",
        f"**December 2026** · **OncoRef v{pkg_ver}** (`{active_policy_id}`) · [Download PDF](oncoref-antigen-preprint.pdf) · [LaTeX source](oncoref-antigen-preprint.tex) · [Comprehensive Technical Report (Appendices A–J)](../antigen-technical-report.md) · [Technical Report PDF](../antigen-whitepaper/oncoref-antigen-technical-report.pdf) · [Surface topology CSV](tables/candidate-surface-topology.csv)",
        "",
        "## Abstract",
        "",
        "**Background:** Cancer–testis antigens (`CTAs`) are proteins restricted to germline, placental, or early-embryonic tissues in healthy adults and reactivated in tumors, making them prime targets for `TCR-T`, `ImmTAC`, vaccine, and antibody therapies. Yet across **149** published studies nominating **2,233** human protein groups, prior lists rarely agree because they mixed incompatible RNA units, missed rare vital cells diluted in whole-organ biopsies, treated sex- and pregnancy-specific organs as static rules, and copied human gene lists straight onto dogs and mice.",
        "",
        f"**Methods:** We built **OncoRef** (policy `{active_policy_id}`), a four-stage screen applied uniformly to any mammal using native species data. It collapses identical-sequence paralogs into protein-equivalence groups (`PEGs`) while checking all splice isoforms for `≥95%` 9-mer overlap with `Unsafe` proteins; evaluates bulk tissue RNA, donor-resolved single-cell UMI, sorted immune cells, and IHC/proteomics in their own native units across four organ-safety tiers (`Vital`, `Protected`, `Manageable`, `Disposable`); requires symmetric `≥10 × H₀` enrichment over $H_0 = \\max(N, D, 1\\text{{ TPM}})$ in real *in vivo* tumors (`CA`) and reproductive/developmental compartments (`RA`), defining `CTA = CA ∩ RA` while keeping cancer cell lines strictly separate; and routes candidates by patient anatomy (`HostContext`), self-peptide subtraction, and cell-surface ectodomain topology.",
        "",
        f"**Results:** Screening **19,893** human, **20,082** dog, and **21,433** mouse `PEGs` across all 8 native pillars yields **{h_cta_n} human** (`{h_cta_loci}` gene loci; `{h_cta_wit2}` in `≥2` tumor observations, `{h_cta_pts2}` across `≥2` identified patients), **{d_cta_n} dog** (`{d_cta_rep}` replicated), and **{m_cta_n} mouse** (`{m_cta_rep}` replicated) `CTAs` (**{h_cta_ectopic_pct:.1f}%**, **{d_cta_ectopic_pct:.1f}%**, and **{m_cta_ectopic_pct:.1f}%** ectopic). In humans, **78.8% (`{h_pub_unsafe:,}/{h_pub_n:,}`)** of published CTA nominations fail healthy-tissue safety—including popular near-CTAs such as `MAGEA3`, `WT1`, `BIRC5`, `PRSS21`, `LY6K`, `XAGE2`, `ROPN1`, `HORMAD1`, `CLDN6`, `DDX43`, `AFP`, and `IGF2BP1`. Male-only `CTA-M` (`{h_cta_m}`) outnumbers female-only `CTA-F` (`{h_cta_f}`) by **{h_m_to_f_ratio:.1f}:1** alongside **{h_cta_p}** pregnancy/lactation `CTA-P` targets. Across **{n_tcr_trials}** clinical `TCR-T`/`ImmTAC` trial regimens, OncoRef flags both fatal off-target `MAGEA3` trials (`MAGEA12` in brain; `TTN` in heart) and all four on-target toxicity targets while retaining `5/5` safe active `CTA` trials (`PRAME` `50–67%` ORR, `NY-ESO-1` `42–61%` ORR, `MAGEA4` `39%` ORR). At the population scale (`10,796` tumors), tumors with at least one RNA-positive `CTA` account for **{ls_us_mort_p90:.1f}% of US cancer mortality at `≥p90`** (`{ls_us_mort_p95:.1f}%` at `≥p95`) and **{ls_us_inc_p90:.1f}% of US incidence** (`{ls_us_inc_p95:.1f}%` at `≥p95`). Critically, whereas median `TMB` strongly predicts checkpoint-blockade response as a positive control (`ρ = {ls_rho_tmb_apd1:.3f}` anti-PD-1; `{ls_rho_tmb_ici:.3f}` pooled ICI), `CTA` burden is largely orthogonal to both `TMB` and checkpoint-blockade response (`ρ = {ls_rho_cta_p90_apd1:.3f}`–`{ls_rho_cta_p90_ici:.3f}`), reaching low-`TMB`, ICI-refractory cancers. Across `{h_ca_total_n}` human `CAs`, **84.0%** (`315`) are intracellular and **24 (`6.4%`)** expose cell-surface ectodomains, while **24/24** conventional `ADC`/`CAR-T` targets are `Unsafe` at TCR sensitivity. Cross-species screening identifies `{orth_2plus}/{orth_total}` symbol-matched `≥2`-species mammalian `CTA` groups (`{orth_hm}` human–mouse).",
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
        "Targeted cancer immunotherapy lives and dies by the expression gap between tumor cells and healthy organs. Engineered T-cell receptor therapies (`TCR-T`) and soluble TCR bispecifics (`ImmTACs`) can recognize intracellular peptides presented on `MHC` molecules (`pMHC`), expanding immunotherapy far beyond the cell surface. Because an engineered T cell can fire on just a handful of `pMHC` copies per cell, `MAGEA4` (`afamitresgene autoleucel`), `NY-ESO-1`/`CTAG2` (`letetresgene autoleucel`), and `PRAME` (`IMA203`, `brenetafusp`) have produced durable solid-tumor regressions [1–5].",
        "",
        "That same sensitivity turns minor healthy-tissue expression—or sequence cross-reactivity—into catastrophic toxicity. One `MAGEA3` TCR-T trial caused fatal brain injury by cross-recognizing `MAGEA12` in rare CNS neurons [6]; a second caused fatal cardiogenic shock within days by cross-recognizing cardiac `Titin` (`TTN`) [7]. On-target trials against `CEACAM5`, `MLANA` (`MART-1`), and `PMEL` (`gp100`) caused severe colitis, uveitis, and hearing loss [8, 9].",
        "",
        "For three decades, **Cancer–Testis Antigens (`CTAs`)** have promised a cleaner window: proteins silent across healthy somatic organs, active only in germ cells, placenta, or early embryonic stages, and reactivated in cancer [10–14]. Yet pooling **149** published CTA, oncofetal, zygotic genome activation (`ZGA`), and placental gene lists yields **2,233** proposed human protein groups with strikingly poor agreement. Four recurring pitfalls explain why:",
        "",
        "1. **Diluting rare vital cells in whole-organ bulk RNA:** Grinding up a whole brain, eye, lung, or heart dilutes `<1%` cell types—such as hypothalamic neurons (`GALP`), retinal interneurons (`BHLHE23`), pulmonary alveolar type-1/2 cells (`XAGE2`), corneal limbal stem cells (`HORMAD1`), or renal podocytes (`WT1`)—by `50–1,000×` below bulk cutoffs.",
        "2. **Mixing incompatible units and missing lab artifacts:** Merging `TPM`, `nTPM`, microarrays, and single-cell counts onto one numerical threshold warps safety calls. Meanwhile, cross-sample index hopping, nuclear readthrough spillover (`snRNA-seq`), and genomic DNA (`gDNA`) contamination in degraded tumor biopsies create persistent false positives and false negatives.",
        "3. **Treating sex- and pregnancy-specific anatomy as static rules:** Calling a prostate, ovarian, placental, or lactation protein (`SEMG2`, `TBXT`, `PLAC1`, `BTN1A1`) universally safe or unsafe ignores the actual patient. Organ safety depends on whether the patient is male, female, pregnant, lactating, or post-resection.",
        "4. **Copying human gene names onto dogs and mice:** Rapid evolution of primate X-chromosome CTA clusters and species-specific tissue expression mean preclinical mouse and comparative canine studies must screen each species in its own native atlases.",
        "",
        f"Here we present **OncoRef** (`v{pkg_ver}`, policy `{active_policy_id}`), a unified, open-source antigen-selection framework applied across humans, dogs, and mice. This preprint focuses on the core selection logic, flagship human CTAs, why popular literature near-CTAs fail safety, clinical toxicity and TCR-T response benchmarks, population-scale coverage relative to `TMB` and checkpoint blockade, surface-vs-intracellular routing, and the mammalian extension to dogs and mice. Complete cohort inventories, threshold sensitivity sweeps, per-gene forensic audits, and full canine/murine/orthology tables live in the companion [Comprehensive Technical Report (Appendices A–J)](../antigen-technical-report.md) ([PDF](../antigen-whitepaper/oncoref-antigen-technical-report.pdf)).",
        "",
        "---",
        "",
        "## 2. How OncoRef Screens Antigens",
        "",
        "![OncoRef four-stage antigen screening pipeline](figures/fig1-pipeline-architecture.png)",
        "",
        "*Figure 1.* OncoRef's four-stage screening pipeline (`Stage 0` protein-equivalence grouping through `Stage 3` symmetric `10 × H₀` enrichment), followed by patient-specific organ routing (`HostContext`) and peptide self-subtraction (`PeptideIndex`).",
        "",
        "### 2.1 Protein-Equivalence Grouping and Artifact Hygiene (`Stage 0`)",
        "",
        "Many classic CTAs sit in tandem duplicated arrays that encode the **exact same protein sequence** (`CTAG1A`/`CTAG1B` both encode `NY-ESO-1`; the same holds for `MAGEA2`/`MAGEA2B`, `SSX2`/`SSX2B`, `XAGE1A`/`XAGE1B`, `GAGE*`, `SPANX*`, and `CT45A*`). Scoring copies separately splits RNA reads—masking both normal-tissue leaks and tumor signal—and treats identical twins as off-target liabilities. OncoRef merges genes with identical canonical protein sequences into **Protein-Equivalence Groups (`PEGs`)** and sums their RNA abundance *inside each sample* before summarizing donors. At the same time, it scans **all** annotated splice isoforms (`245,535` human, `45,036` dog, `66,037` mouse proteins) to flag any candidate sharing `≥95%` of its 9-mer peptides with an `Unsafe` protein (`"
        + str(n_zero_seq)
        + "` non-standard selenocysteine/non-AUG human PEGs remain held back pending full 21-amino-acid modeling).",
        "",
        "Three upstream data-hygiene filters protect both safety and sensitivity: (i) donor-level contamination guards reject single-donor flowcell/plate bleed while preserving real multi-donor rare-cell expression; (ii) strictly nuclear, unspliced single-nucleus readthrough from busy upstream genes (`PABIR2 → PLAC1`, `EPO → ZAN`, `ARHGAP6 → AMELX`, `NOP10 ↔ NUTM1`) is distinguished from cytoplasmic poly(A)+ mRNA; and (iii) tumor samples with elevated olfactory-receptor `gDNA` spillover (`>2.5%` OR-gene read share) are filtered out before cancer calling.",
        "",
        "### 2.2 Four Organ Tiers and Native-Unit Multi-Modal Safety (`Stage 1`)",
        "",
        "OncoRef assigns every healthy anatomical compartment to one of four clinical risk tiers—**`Vital`** (brain, heart, lung, liver, kidney, marrow, GI mucosa, eye), **`Protected`** (endocrine, sensory, peripheral nerve, salivary, reproductive-adjacent), **`Manageable`** (hormone-replaceable tissues like thyroid/adrenal), and **`Disposable`** (hair follicle, keratinized epidermis, adipose, tonsil)—while evaluating sex- and pregnancy-restricted organs (`testis`, `ovary`, `placenta`, `lactating breast`, `prostate`) separately in `Stage 3` and patient-level `HostContext`.",
        "",
        "Crucially, **OncoRef never mixes assays onto a single synthetic unit.** Every healthy-tissue modality is gated in its own native scale across eight pillars: bulk tissue RNA (`TPM`/`nTPM`), sorted immune subsets (`TPM`/`nTPM`), donor-resolved single-cell UMI atlases (requiring multi-donor `≥2`-UMI detection to rule out ambient dropout), single-cell tissue clusters (`nTPM`), and protein-level immunohistochemistry (`IHC`) plus proteomics. Any replicated breach in a `Vital`, `Protected`, or `Manageable` compartment marks the PEG **`Unsafe`**; `Disposable` skin/hair expression is capped at `≤32 TPM`.",
        "",
        "### 2.3 Symmetric `10 × H₀` Enrichment and Transparent Exceptions (`Stages 2–3`)",
        "",
        "Every PEG that clears healthy somatic safety is scored on a symmetric two-axis rule against its somatic floor $H_0 = \\max(N, D, 1\\text{ TPM})$, where $N$ is peak healthy non-disposable bulk TPM and $D$ is peak disposable bulk TPM:",
        "",
        "- **Cancer Antigen (`CA`):** `≥10 × H₀` in at least one QC-passing *in vivo* patient tumor (cell lines are never allowed to nominate a `CA`).",
        "- **Reproductive / Developmental Antigen (`RA`):** `≥10 × H₀` in healthy adult germline, placenta, or native-TPM early-embryo/spermatogenic compartments.",
        "- **Cancer–Testis Antigen (`CTA`):** `CTA = CA ∩ RA`, with `CA only` (`CA \\ RA`), `RA only` (`RA \\ CA`), and `Other` completing the partition.",
        "",
        f"Of the **{h_cta_n}** human CTAs, **{cta_10x_direct}** meet both symmetric `10 × H₀` native-TPM thresholds directly (including 11 rescued by native-TPM preimplantation embryo and sorted spermatogenic-stage references). Exactly **five** CTAs qualify via two narrowly bounded, explicitly labeled exceptions—each documented verbatim in `decision_reason` and `reproductive_supported_context` rather than folded into generic TPM: (i) **`{n_protamine_cta}` protamine-diluted germline transcription factors** (`FOXR2`, `PPP4R3C`, `SPATA31A3`, `5.8–8.9×` whole-testis TPM because late spermatid `PRM1/PRM2` mRNA dilutes spermatocyte transcripts in bulk testis); and (ii) **`{n_dev_umi_cta}` replicated fetal UMI-CPM developmental genes** (`AMELX` in fetal ameloblasts—flagged with an explicit pediatric tooth-enamel caution—and `HOXB1` in embryonic spinal cord). Every threshold, replication floor (`min_tumor_samples`, `min_tumor_patients`), normal-tissue ceiling (`normal_max_tpm`, `disposable_max_tpm`, `tissue_max_tpm`), and tissue set (`reproductive_tissues`, `protected_tissues`, `disposable_tissues`, `exempt_tissues`) is exposed through `oncoref.antigens.AntigenCriteria`, `evaluate()`, and `sweep()`, powering the tri-species and policy sensitivity curves directly without ad hoc re-implementation (Technical Report Appendix G, Fig. G1). Detailed provenance for all {n_ca_rev} `CA only` micro-niche reviews is in Technical Report Appendices C and F.",
        "",
        "### 2.4 Patient Anatomy (`HostContext`) and Peptide Self-Subtraction (`Stage 4`)",
        "",
        "Biological classification separates cleanly from clinical eligibility. A female-restricted ovarian antigen (`CTA-F`, e.g., `TBXT`) or pregnancy/lactation antigen (`CTA-P`, e.g., `BTN1A1`) is completely absent in adult male patients (`HostContext`), while a male-only testis antigen (`CTA-M`, e.g., `NY-ESO-1`, `MAGEA4`) has zero adult female target organ. Finally, `PeptideIndex` indexes all 8–11-mer peptides from `Unsafe` proteins across all splice isoforms to strip 0-mismatch and 1-mismatch self-peptides before epitope selection.",
        "",
        "---",
        "",
        "## 3. The Human CTA Catalog: Flagship Targets and Why Popular Near-CTAs Fail Safety",
        "",
        "### 3.1 Proteome Partition, Literature Attrition, and Cell-Line Purity",
        "",
        "![Human proteome safety attrition and 2D Tumor x Testis quadrant](figures/fig2-human-proteome-partition.png)",
        "",
        "*Figure 2.* Human proteome partition (`19,893` PEGs): `18,256` (`91.8%`) fail healthy-tissue safety (`Unsafe`), leaving `1,637` safe PEGs partitioned cleanly along the symmetric `10 × H₀` Tumor and Reproductive/Developmental axes into **`"
        + str(h_cta_n)
        + "` CTAs**, `"
        + str(h_ca_only_n)
        + "` `CA only`, `"
        + str(h_ra_only_n)
        + "` `RA only`, and `"
        + str(h_other_n)
        + "` `Other`.",
        "",
        f"Across **149** published CTA, oncofetal, ZGA, and placental studies (**{h_pub_n:,}** nominated human PEGs), **78.8% (`{h_pub_unsafe:,}/{h_pub_n:,}`)** fail OncoRef's healthy-tissue safety gates (Figure 3). Only `{h_pub_cta}` published nominations survive as safe `CTAs`, while OncoRef surfaces **`{h_novel_cta}`** additional safe `CTAs` missed by prior lists.",
        "",
        "![Published CTA literature audit](figures/fig6-published-cta-nominations.png)",
        "",
        "*Figure 3.* Fate of `2,233` published human CTA/oncofetal nominations under OncoRef's 8-pillar safety screen: `78.8%` (`1,760`) are `Unsafe` in healthy somatic organs.",
        "",
        f"Sex-stratified biological restriction is sharply asymmetric (Figure 4): male-only `CTA-M` (**{h_cta_m}**) outnumbers female-only `CTA-F` (**{h_cta_f}**: {cta_f_md}) by **{h_m_to_f_ratio:.1f}:1**, alongside **{h_cta_p}** pregnancy/lactation `CTA-P` and **{h_cta_mf}** dual-sex `CTA-MF` targets (meaning `{h_cta_female_pass}` CTAs have zero adult non-pregnant female target organ and `{h_cta_male_pass}` have zero adult male target organ). Moreover, cross-checking against OncoRef's curated panel of **`{h_n_lines:,}` verified pure malignant human cancer cell lines** (kept strictly outside `CA` nomination) yields a **6.2× purity separation**: **{h_cta_rep_in_cl_n}/{h_cta_rep_n} (`{h_cta_rep_in_cl_pct:.1f}%`)** of replicated human CTAs reach `≥10 × H₀` in pure malignant cells vs. only **{h_cta_single_in_cl_n}/{h_cta_n1} (`{h_cta_single_in_cl_pct:.1f}%`)** of single-sample CTAs—confirming that replicated CTAs represent genuine tumor-cell transcription rather than stromal noise.",
        "",
        "![Sex-specific restriction asymmetry across human CTAs](figures/fig7-sex-restriction-asymmetry.png)",
        "",
        "*Figure 4.* Biological sex- and pregnancy-restriction breakdown of human CTAs (`CTA-M`, `CTA-F`, `CTA-P`, `CTA-MF`) and resulting host-context eligibility for adult female and male patients.",
        "",
        "### 3.2 Twenty Most Important Human CTAs",
        "",
        "Table 1 highlights twenty flagship human CTAs spanning clinically validated TCR-T/ImmTAC benchmarks, top pan-cancer mortality and incidence drivers, developmental master regulators, and accessible cell-surface ectodomains—paired directly with their top verified malignant cancer cell-line model for immediate preclinical assay design.",
        "",
        "**Table 1.** Twenty flagship human CTAs in OncoRef (`"
        + active_policy_id
        + "`), showing biological sex class, independent patients at `≥10 × H₀`, peak tumor cohort (`TPM`), top pure malignant cancer cell line (`nTPM`), and translational role.",
        "",
        _md_table(
            [
                "CTA (PEG)",
                "Sex Class",
                "Patients (>=10x)",
                "Peak Tumor (TPM)",
                "Top Pure Cell Line (nTPM)",
                "Clinical / Translational Highlight",
            ],
            t_spotlight_rows,
        ),
        "",
        "### 3.3 Why Popular Literature Near-CTAs Fail Safety (and Why scRNA Complements Mass Spectrometry)",
        "",
        "A common question from translational teams is why several heavily studied cancer antigens—such as `IGF2BP1`, `CLDN6`, `ROPN1`, `MAGEA3`, `DDX43`, `XAGE2`, `LY6K`, `HORMAD1`, `PRSS21`, `BIRC5`, `WT1`, and `AFP`—do **not** qualify as OncoRef CTAs. Every single one of these twelve fails a reproducible healthy somatic tissue barrier (Table 2; full pillar-by-pillar measurements, threshold counterfactuals, and per-gene forensic plots `Figs. S2–S7` are in Technical Report Appendix G and downloadable in `near-cta-literature-audit.csv`).",
        "",
        "**Table 2.** Why twelve iconic literature near-CTAs fail OncoRef's healthy-tissue safety gates.",
        "",
        _md_table(
            [
                "Near-CTA",
                "OncoRef Call (Peak Breach)",
                "Reproduced Healthy Somatic Liability",
                "Translational Takeaway",
            ],
            t_near_cta_rows,
        ),
        "",
        "Two mechanistic insights stand out from this audit:",
        "",
        "- **TCR-T vs. tight-junction CAR-T / ADC modality physics (`CLDN6`):** Because `TCR-T` and `ImmTAC` therapies recognize processed intracellular peptides on `MHC-I` whenever a gene is transcribed, `CLDN6`'s replicated expression in adult kidney distal tubules (`4.8%` UMI) and bronchial epithelium makes it `Unsafe` at TCR sensitivity. By contrast, an antibody, `ADC`, or `CAR-T` targeting an extracellular loop buried inside intact adult tight junctions can sometimes achieve a physical accessibility window that a TCR cannot—which is why OncoRef keeps gene-level TCR safety strict while noting modality-specific exceptions explicitly.",
        "- **Why single-cell RNA and bulk MHC-IP mass spectrometry are complementary, not interchangeable:** Cross-checking our catalog against `5.92M` endogenous `MHC`-eluted peptides across healthy and tumor immunopeptidomics (`hitlist`) reveals a striking pattern: `IGF2BP1`, `CLDN6`, `ROPN1`, `DDX43`, `XAGE2`, `LY6K`, `HORMAD1`, and even **`MAGEA3`** all show **zero** healthy ex-vivo somatic peptides in bulk `MHC-IP` mass spectrometry—yet `MAGEA3` caused **fatal CNS neurotoxicity** in human patients! Bulk `MHC-IP` MS requires millions of cells and is blind to rare `<1–5%` somatic subpopulations (`AT1/AT2` lung cells, corneal basal stem cells, cerebellar neurons, distal renal tubules) that donor-resolved `scRNA-seq` detects cleanly. Conversely, tumor `MHC-IP` MS confirms genuine antigen processing and `pMHC` presentation for true CTAs like `PRAME` (`26` ex-vivo / `97` total cancer peptides), `MAGEA4` (`15` / `51`), and `NY-ESO-1` (`5` / `9`), and confirms `CTAG2` has `0` healthy somatic MS hits. Relaxing OncoRef's safety boundary even just enough to admit the closest near-CTA (`IGF2BP1`, `1.7×` breach) immediately floods the catalog with `~140` non-germline somatic genes—confirming that strict rare-cell RNA gating is indispensable for TCR safety.",
        "",
        "---",
        "",
        "## 4. Clinical Safety Ground Truths and TCR-T Objective Response Rates",
        "",
        f"To test whether OncoRef's safety rules predict real human clinical outcomes—and whether they preserve clinically active targets—we benchmarked all **{n_tcr_trials}** curated human `TCR-T` and `ImmTAC` trial regimens (`{n_tcr_active}` potency-proven active regimens across clinical toxicity and objective response rate [`ORR`] ground truths; Table 3, Figures 5–6).",
        "",
        "![OncoRef safety proxy ratios across clinical TCR-T trials](figures/fig9-clinical-tcr-proxy-ratios.png)",
        "",
        "*Figure 5.* Maximum healthy-tissue safety breach ratios (`max proxy / limit`) across clinical `TCR-T`/`ImmTAC` trial targets. Every regimen with severe or fatal on-target/off-target toxicity exceeds `1.0×` (marked `Unsafe`), whereas all five active safe `CTA` targets sit well below `1.0×`.",
        "",
        "![Clinical TCR-T safety and response concordance](figures/fig10-clinical-tcr-concordance.png)",
        "",
        "*Figure 6.* Concordance between OncoRef classifications, observed clinical organ toxicities, and clinical objective response rates (`ORR`) across potency-proven human `TCR-T` and `ImmTAC` trials.",
        "",
        "**Table 3.** Calibration of OncoRef safety gates against human clinical `TCR-T` and `ImmTAC` trial safety and objective response outcomes.",
        "",
        _md_table(
            [
                "Target (-> Cross-Reactivity)",
                "Regimen (HLA)",
                "Clinical Activity / ORR",
                "Observed Clinical Toxicity",
                "OncoRef Call (Peak Breach)",
            ],
            t3_tcr_rows,
        ),
        "",
        "The empirical separation is exact:",
        "",
        "- **Fatal and severe toxicity benchmarks (`6/6` flagged `Unsafe`):** OncoRef flags both fatal `MAGEA3` cross-reactive targets (`MAGEA12` in CNS neurons; `TTN` in myocardium) as well as all four severe on-target toxicity targets (`CEACAM5` colitis, `MLANA` and `PMEL` uveitis/ototoxicity, `WT1` renal podocyte/serosal risk; `MAGEA3` itself is also `Unsafe` at `13.3×`).",
        "- **Clinically effective safe CTA benchmarks (`5/5` retained as `CTA`):** OncoRef preserves every potency-proven safe solid-tumor CTA regimen—**`PRAME`** (`IMA203`, `50–67%` ORR in melanoma/solid tumors; `brenetafusp`), **`NY-ESO-1`** (`letetresgene autoleucel` / `GSK3377794`, `42–61%` ORR in synovial sarcoma, MRCLS, and melanoma), **`MAGEA4`** (`afamitresgene autoleucel`, `39%` ORR in synovial sarcoma—the first FDA-approved solid-tumor TCR-T), **`CTAG2`**, and **`CT83` (`KK-LC-1`)**—with zero fatal on-target somatic organ failure.",
        "",
        "---",
        "",
        "## 5. Population-Scale Coverage, TMB, and Immune Checkpoint Blockade",
        "",
        f"How many cancer patients can safe CTAs actually reach, and do they merely duplicate patients who already respond to anti-PD-1/PD-L1 checkpoint blockade? To measure real-world clinical reach, we mapped our live **{h_cta_n}-CTA** catalog (`{h_cta_loci}` gene loci) across **10,796** human tumors in **68** harmonized cancer cohorts, weighted by annual US cancer mortality and incidence (Figures 7–9). We evaluate both a primary **`≥p90`** within-sample expression cutoff (`~31–37 TPM`, capturing robust tumor transcripts) and a stringent **`≥p95`** cutoff (`~65–76 TPM`, top 5% of all protein-coding transcripts; full `≥p95` companion plots are in Technical Report Appendix G).",
        "",
        "![US cancer mortality addressable by CTA at p90](figures/fig13-cta-addressable-us-mortality.png)",
        "",
        "*Figure 7.* Share of annual US cancer mortality represented by tumors expressing at least one OncoRef CTA at `≥p90` (`~31–37 TPM`). Whole-panel union reaches **"
        + f"{ls_us_mort_p90:.1f}%"
        + "** (`"
        + f"{ls_us_mort_p90_nm:.1f}%"
        + "` excluding `MAGE-A/B/C`; `"
        + f"{ls_us_mort_p95:.1f}%"
        + "` at strict `≥p95`).",
        "",
        "![US cancer incidence addressable by CTA at p90](figures/fig14-cta-addressable-us-incidence.png)",
        "",
        "*Figure 8.* Share of annual US cancer incidence represented by tumors expressing at least one OncoRef CTA at `≥p90`. Whole-panel union reaches **"
        + f"{ls_us_inc_p90:.1f}%"
        + "** (`"
        + f"{ls_us_inc_p90_nm:.1f}%"
        + "` excluding `MAGE-A/B/C`; `"
        + f"{ls_us_inc_p95:.1f}%"
        + "` at `≥p95`), led by `"
        + ls_top_inc_p90_gene
        + "` (`"
        + f"{ls_top_inc_p90_pct:.1f}%"
        + "`).",
        "",
        "![Greedy per-cancer CTA coverage across top 20 cancers](figures/fig15-cta-stacked-coverage-top20.png)",
        "",
        "*Figure 9.* Greedy per-cancer CTA coverage across the top 20 human cancer types (`≥p90`), showing how a compact multi-antigen portfolio (`PRAME`, `XAGE1A/B`, `MAGEA4`, `MAGEA6`, `NY-ESO-1`, `CSAG1`, `MAGEC2`, `CTAG2`) captures the majority of RNA-positive tumors in lung, melanoma, sarcoma, ovarian, esophageal, head-and-neck, and bladder cancers.",
        "",
        f"Across all US cancer deaths, **`{ls_us_mort_p90:.1f}%`** (`{ls_us_mort_p95:.1f}%` at `≥p95`) arise from tumor types and patient subsets expressing at least one safe OncoRef CTA, led in mortality weight by `XAGE1A/B` (`{ls_top_mort_p90_pct:.1f}%` at `≥p90`; `{ls_xage_mort:.1f}%` at `≥p95`) and in incidence weight by `{ls_top_inc_p90_gene}` (`{ls_top_inc_p90_pct:.1f}%` at `≥p90`; `{ls_prame_inc:.1f}%` at `≥p95`). Even excluding the entire `MAGE-A/B/C` superfamily, non-MAGE CTAs still cover `{ls_us_mort_p90_nm:.1f}%` of mortality and `{ls_us_inc_p90_nm:.1f}%` of incidence.",
        "",
        "### 5.1 TMB vs. ICI Response (Positive Control), CTA Burden vs. TMB, and CTA Burden vs. ICI Response",
        "",
        f"Because high tumor mutational burden (`TMB`) drives neoantigen load and response to immune checkpoint inhibitors (`ICIs`), we first verified **`TMB` vs. clinical `ICI` objective response rate** across `{ls_n_ici}` cancer cohorts as a positive control (Figure 10). As expected from Yarchoan et al., median `TMB` strongly tracks clinical anti-PD-1 response (**`ρ = {ls_rho_tmb_apd1:.3f}`**) and pooled `ICI` response (**`ρ = {ls_rho_tmb_ici:.3f}`**), with viral status (`ρ = {ls_rho_viral_apd1:.3f}`–`{ls_rho_viral_ici:.3f}`) providing a secondary independent boost (multivariate causal model `R² = {ls_causal_r2:.3f}`, `ρ = {ls_causal_rho:.3f}` across `{ls_causal_n}` cohorts; Figure 12).",
        "",
        "![TMB vs ICI response positive control](figures/fig16-tmb-vs-ici-recapitulation.png)",
        "",
        "*Figure 10.* Positive control: curated median `TMB` strongly recapitulates clinical anti-PD-1 and pooled `ICI` objective response rates across `"
        + str(ls_n_ici)
        + "` cancer types (`ρ = "
        + f"{ls_rho_tmb_apd1:.3f}"
        + "` / `"
        + f"{ls_rho_tmb_ici:.3f}"
        + "`).",
        "",
        "![CTA patient coverage vs TMB across 67 cancer cohorts](figures/fig17-cta-coverage-vs-tmb.png)",
        "",
        "*Figure 11.* Per-cancer CTA patient coverage (`≥p90`) plotted against curated median `TMB` (`n = 67` cohorts). High-CTA, low-`TMB` malignancies—including synovial sarcoma, uveal melanoma, ovarian, testicular, neuroblastoma, and multiple myeloma—populate the upper-left quadrant where checkpoint blockade routinely underperforms.",
        "",
        "![Causal factor contributions to ICI response](figures/fig18-ici-causal-factor-contributions.png)",
        "",
        "*Figure 12.* Comparative correlation of `TMB`, viral etiology, and `CTA` burden with clinical `ICI` response rates (`anti-PD-1` and pooled `ICI`). Unlike `TMB` (`ρ = "
        + f"{ls_rho_tmb_apd1:.3f}"
        + "`), endogenous `CTA` burden correlates only weakly with spontaneous `ICI` response (`ρ = "
        + f"{ls_rho_cta_p90_apd1:.3f}"
        + "`–`"
        + f"{ls_rho_cta_p90_ici:.3f}"
        + "`).",
        "",
        f"Comparing Figure 11 and Figure 12 yields a pivotal translational conclusion: **CTA reactivation is largely orthogonal to both `TMB` and spontaneous checkpoint-blockade response (`ρ = {ls_rho_cta_p90_apd1:.3f}` anti-PD-1; `{ls_rho_cta_p90_ici:.3f}` pooled ICI).** Tumors with low `TMB` and poor spontaneous `ICI` response—such as synovial sarcoma, uveal melanoma (`PRAME`), ovarian carcinoma, neuroblastoma, and multiple myeloma—frequently express safe, high-abundance CTAs. Because spontaneous T-cell repertoires rarely clear these non-mutated self-germline proteins under checkpoint blockade alone, engineered `TCR-T`, `ImmTAC`, and vaccine modalities directed at CTAs directly complement `ICI` rather than duplicating it.",
        "",
        "---",
        "",
        "## 6. Cell-Surface vs. Intracellular Modality Routing",
        "",
        f"To route candidates cleanly between intracellular (`TCR-T`, `ImmTAC`, mRNA/peptide vaccines) and extracellular (`CAR-T`, `ADC`, bispecific antibody) modalities, we mapped transmembrane topology and signal peptides across all **{h_ca_total_n}** human Cancer Antigens (`{h_cta_n}` `CTA` + `{h_ca_only_n}` `CA only`; Figures 13–14, Table 4).",
        "",
        "![Intracellular vs cell-surface localization of human CAs](figures/fig11-cancer-antigen-localization.png)",
        "",
        "*Figure 13.* Subcellular routing of `375` human Cancer Antigens: `84.0%` (`315`) are intracellular (`TCR-T`/`ImmTAC`/vaccine targets), whereas `24` (`6.4%`) expose extracellular ectodomains (`≥15 aa`). In sharp contrast, `24/24` conventional clinical `ADC`/`CAR-T` targets (`ERBB2`, `TACSTD2`, `NECTIN4`, `MSLN`, `CD19`, `CLDN18.2`, `CLDN6`, etc.) fail TCR-sensitivity healthy-tissue safety (`Unsafe`).",
        "",
        "![Cell-surface ectodomain map of human CTAs and CAs](figures/fig12-surface-ectodomain-map.png)",
        "",
        "*Figure 14.* Extracellular ectodomain length, tumor witness replication, and 2-mismatch-safe 9-mer counts across the `24` cell-surface human Cancer Antigen candidates (`"
        + str(h_surf_cta_n)
        + "` `CTA`, `"
        + str(h_surf_ca_only_n)
        + "` `CA only`).",
        "",
        "**Table 4.** All 24 cell-surface ectodomain human Cancer Antigens (`≥15 aa` extracellular exposure) with tumor replication and 2-mismatch-safe 9-mer counts.",
        "",
        _md_table(
            [
                "Protein (PEG)",
                "Class",
                "Architecture",
                "Max ECD (Total aa)",
                "ECD Intervals",
                "Peak Tumor (Cohort)",
                "Witnesses",
                "Safe 2-mm 9-mers",
            ],
            t4_surface_rows,
        ),
        "",
        "The routing split is stark: **84.0% (`315/375`)** of safe human Cancer Antigens are intracellular and require `MHC`-restricted modalities (`TCR-T`, `ImmTAC`, vaccines). Only **24 (`6.4%`)** expose cell-surface ectodomains—led by **`ADAM2`** (`598 aa` ECD, `54` witnesses), **`FMR1NB`** (`51` witnesses), **`PLAC1`** (`50` witnesses), **`TM4SF19`**, **`TDGF1`**, and lactation-restricted checkpoint **`BTN1A1`** (currently in Phase 1 with `hSTC810` [33]). Meanwhile, **24/24** conventional clinical `ADC` and `CAR-T` targets are `Unsafe` under TCR-level sensitivity, underscoring that antibodies and `CAR-T` rely on density thresholds, shedding, or junctional shielding rather than absolute transcriptional silence.",
        "",
        "---",
        "",
        "## 7. Extending OncoRef to Dogs and Mice (and Mammalian Orthologs)",
        "",
        f"Preclinical immunotherapy studies in mice and comparative oncology trials in companion dogs routinely inherit human CTA lists without verifying safety or tumor reactivation in the animal's own organs. Applying the exact same 8-pillar, symmetric `10 × H₀` framework natively to **dog (`9615`)** and **mouse (`10090`)** yields **{d_cta_n} canine CTAs** (`{d_cta_rep}` replicated across `{d_n_cohorts}` spontaneous tumor cohorts / `{d_samples}` patients + `12` cell lines) and **{m_cta_n} murine CTAs** (`{m_cta_rep}` replicated across `{m_n_cohorts}` *in vivo* tumor cohorts / `{m_samples}` tumors + `{m_n_lines}` syngeneic cell lines; Table 5, Figure 15).",
        "",
        "**Table 5.** Unified genome-wide OncoRef parameterization and category counts across human, domestic dog, and laboratory mouse (`"
        + active_policy_id
        + "`).",
        "",
        _md_table(
            [
                "Species",
                "Reference",
                "PEGs (Loci)",
                "Pillars",
                "Tumor & Cell-Line Scope",
                "CTA (Sex)",
                "CA only",
                "RA only",
                "Other",
                "Unsafe",
            ],
            t1_species_rows,
        ),
        "",
        "![Multi-species candidate yields across human, dog, and mouse](figures/fig3-multispecies-candidate-counts.png)",
        "",
        "*Figure 15.* Category yields and sex-restriction composition across human (`"
        + str(h_cta_n)
        + "` CTAs), dog (`"
        + str(d_cta_n)
        + "` CTAs), and mouse (`"
        + str(m_cta_n)
        + "` CTAs) under identical 8-pillar screening.",
        "",
        f"The mouse series provides a textbook lesson in why automated, deep multi-modal screening matters: correcting scrambled tissue headers in a public bulk atlas (where mislabeled testis under esophagus had masked `598` germline genes), enforcing `gDNA` QC, and expanding to `{m_n_cohorts}` *in vivo* cohorts lifted mouse CTAs from **`8 → 251`**; deepening healthy adult single-cell screening to **5.09M** somatic cells across `26` organs then eliminated **72** hidden somatic-niche false positives (such as cerebellar Purkinje-cell `Sycp1`, gut-crypt `Hmga2`, and sensory-neuron `Dll3`/`Drgx`), converging cleanly on **`{m_cta_n}` CTAs**—while confirming that classical murine `P1A` (`Trap1a`) is a bona fide `CTA-M` (`405×` tumor fold). Notably, as in humans, dog and mouse cancer cell lines do not substitute for *in vivo* tumor calling.",
        "",
        "![Mammalian CTA orthology across human, dog, and mouse](figures/fig5-mammalian-cta-orthology.png)",
        "",
        "*Figure 16.* Cross-species symbol-matched mammalian `CTA` orthology across human, dog, and mouse (`"
        + f"{orth_2plus}/{orth_total}"
        + "` `≥2`-species conserved CTA groups; `"
        + str(orth_hm)
        + "` shared human–mouse).",
        "",
        f"Cross-species orthology (Figure 16) reveals why blindly translating human CTAs into mouse models fails: primate-expanded X-chromosome arrays (`MAGEA*`, `CTAG1A/B` [`NY-ESO-1`], `SSX*`, `GAGE*`, `SPANX*`, `XAGE*`) lack strict 1:1 murine orthologs. Conversely, **`{orth_2plus}/{orth_total}`** symbol-matched mammalian CTA groups (`{orth_hm}` shared between human and mouse)—anchored by evolutionarily conserved germline and meiotic proteins such as `PRAME`/`Prame` family members, `MAGEB*`/`Mageb*`, `DDX4`/`Ddx4`, `SYCP3`/`Sycp3`, `TEX14`/`Tex14`, `MEIOB`/`Meiob`, and `STRA8`/`Stra8`—provide true cross-species anchors for translational modeling. Full canine cohort audits, murine `P1A` & 5.09M-cell safety sweeps, the human `1,037`-line purity ledger, and the complete mammalian orthology table are detailed in **Technical Report Appendices H, I, and J**.",
        "",
        "---",
        "",
        "## 8. Limitations, Open Resources, and References",
        "",
        "**Key limitations:** (i) RNA-seq expression is a necessary precondition rather than proof of `HLA`-restricted peptide presentation; downstream `TCR-T` programs should pair OncoRef candidates with allele-specific `pMHC` binding, `PeptideIndex` 0/1/2-mismatch subtraction, and direct immunopeptidomics or primary-cell cytotoxicity assays. (ii) Bulk single-sample (`n = 1`) CTAs should be prioritized below replicated CTAs (`≥2` independent patients or pure malignant cell-line corroboration). (iii) Adult normal atlases still under-sample a few tiny sensory micro-niches (olfactory epithelium, taste buds, inner-ear hair cells), and pediatric targeting requires checking developmental postnatal cautions such as `AMELX` (developing tooth enamel).",
        "",
        "**Open-source code, data, and companion Technical Report:** All data tables, CLI/Python APIs (`pip install oncoref`), interactive Antigen Explorer (`docs/antigen-explorer.html`), and reproducible build scripts are open-source at [github.com/pirl-unc/oncoref](https://github.com/pirl-unc/oncoref). For full methodological details, accession inventories, threshold sensitivity sweeps, forensic audits of all near-CTAs (`Figs. S1–S7`, `near-cta-literature-audit.csv`), and full canine/murine/orthology/cell-line appendices, see the companion **[OncoRef Comprehensive Technical Report (Appendices A–J)](../antigen-technical-report.md)** ([PDF](../antigen-whitepaper/oncoref-antigen-technical-report.pdf)).",
        "",
        "### References",
        "",
        "1. D'Angelo SP et al. Afamitresgene autoleucel for advanced synovial sarcoma and myxoid round cell liposarcoma (`SPEARHEAD-1`). *Lancet.* 2024;403(10435):1460–1471 (PMID:38554725).",
        "2. Robbins PF et al. A pilot trial using lymphocytes genetically engineered with an `NY-ESO-1`-reactive T-cell receptor. *Clin Cancer Res.* 2015;21(5):1019–1027 (PMID:25538264).",
        "3. D'Angelo SP et al. Antitumor activity associated with prolonged persistence of adoptively transferred `NY-ESO-1` c259T cells in synovial sarcoma. *Cancer Discov.* 2018;8(8):944–957 (PMID:29891538).",
        "4. Wermke M et al. Autologous T cell therapy for `PRAME+` advanced solid tumors in HLA-A*02+ patients (`IMA203`). *Nat Med.* 2025;31:2365–2374 (doi:10.1038/s41591-025-03650-6).",
        "5. Hamid O et al. Safety and efficacy of `IMC-F106C` (`brenetafusp`), a `PRAME × CD3` ImmTAC, in advanced solid tumors. *Nat Med.* 2025 (doi:10.1038/s41591-025-03516-x).",
        "6. Morgan RA et al. Cancer regression and neurological toxicity following anti-`MAGE-A3` TCR gene therapy (`NCT01273181`). *J Immunother.* 2013;36(2):133–151 (PMID:23377668).",
        "7. Linette GP et al. Cardiovascular toxicity and titin cross-reactivity of affinity-enhanced T cells in myeloma and melanoma (`NCT01350401`). *Blood.* 2013;122(6):863–871 (PMID:23770775).",
        "8. Parkhurst MR et al. T cells targeting carcinoembryonic antigen (`CEACAM5`) can mediate regression of metastatic colorectal cancer but induce severe transient colitis. *Mol Ther.* 2011;19(3):620–626 (PMID:21157437).",
        "9. Johnson LA et al. Gene therapy with human and mouse T-cell receptors mediates cancer regression and targets normal tissues expressing cognate antigen (`MART-1`/`gp100`). *Blood.* 2009;114(3):535–546 (PMID:19451549).",
        "10. van der Bruggen P et al. A gene encoding an antigen recognized by cytolytic T lymphocytes on a human melanoma (`MAGEA1`). *Science.* 1991;254(5038):1643–1647 (PMID:1840703).",
        "11. Almeida LG et al. `CTdatabase`: a knowledge-base of high-throughput and curated data on cancer-testis antigens. *Nucleic Acids Res.* 2009;37:D816–D819 (PMID:18838390).",
        "12. Wang C et al. Systematic identification of genes with a cancer-testis expression pattern in 19 cancer types. *Nat Commun.* 2016;7:10499 (PMID:26817651).",
        "13. Bruggeman JW et al. Massive expression of germ cell-specific genes is a hallmark of cancer and a potential target for cancer treatment. *Oncogene.* 2018;37(42):5694–5700 (PMID:29915390).",
        "14. Carter JA et al. Cancer-testis antigen landscape across human cancers (`GTEx`/`TCGA`). *Cancer Immunol Res.* 2023;11(4):435–448.",
        "15. Yarchoan M, Hopkins A, Jaffee EM. Tumor mutational burden and response rate to PD-1 inhibition. *N Engl J Med.* 2017;377(25):2500–2501 (PMID:29262275).",
        "16. Chapuis AG et al. T cell receptor gene therapy targeting `WT1` prevents acute myeloid leukemia relapse post-transplant. *Nat Med.* 2019;25(7):1064–1072 (PMID:31235963).",
        "17. Lu YC et al. Treatment of patients with metastatic cancer using an MHC class II-restricted TCR targeting `MAGE-A3` (`NCI 6F9`). *J Clin Oncol.* 2017;35(29):3322–3329 (PMID:28809608).",
        "18. Marcinkowski B et al. Cancer targeting by TCR gene-engineered T cells directed against `CT83` (`KK-LC-1`). *J Immunother Cancer.* 2019;7(1):229 (PMID:31455429).",
        "19. Mackensen A et al. `CLDN6`-specific CAR-T cells plus amplifying RNA vaccine in relapsed or refractory solid tumors (`BNT211`). *Nat Med.* 2023;29(11):2844–2853 (PMID:37872225).",
        "20. Kim YS et al. `BTN1A1` is a novel immune checkpoint mutually exclusive to PD-L1 (`hSTC810`). *J Immunother Cancer.* 2024;12(3):e008303 (PMID:38485289).",
        "21. Van den Eynde B et al. The gene coding for a major tumor rejection antigen of tumor `P815` (`P1A`/`Trap1a`) is identical to the normal gene of syngeneic DBA/2 mice. *J Exp Med.* 1991;173(6):1373–1384 (PMID:1903428).",
    ]
    md_text = "\n".join(md_lines) + "\n"

    # ---------------- LATEX PREPRINT ----------------
    tex_t_spotlight = _tex_table(
        rf"Twenty flagship human CTAs in OncoRef (\texttt{{{active_policy_id}}}), showing biological sex class, independent patients at $\ge 10\times H_0$, peak tumor cohort (TPM), top pure malignant cancer cell line (nTPM), and translational role.",
        "tab:spotlight",
        r"p{1.9cm} p{1.2cm} r p{2.3cm} p{2.6cm} X",
        [
            "CTA (PEG)",
            "Sex Class",
            "Patients",
            "Peak Tumor (TPM)",
            "Top Cell Line (nTPM)",
            "Clinical / Translational Highlight",
        ],
        t_spotlight_rows,
    )

    tex_t_near = _tex_table(
        r"Why twelve popular literature near-CTAs fail OncoRef's healthy-tissue safety gates (full pillar sweeps and Figs.\ S1--S7 in Technical Report Appendix G).",
        "tab:nearcta",
        r"p{2.2cm} p{2.0cm} p{5.5cm} X",
        [
            "Near-CTA",
            "OncoRef Call",
            "Reproduced Healthy Somatic Liability",
            "Translational Takeaway",
        ],
        t_near_cta_rows,
    )

    tex_t3 = _tex_table(
        rf"Empirical calibration of OncoRef safety gates against {n_tcr_trials} human clinical TCR-T and ImmTAC trial regimens (safety toxicities and objective response rates).",
        "tab:tcr",
        r"p{2.5cm} p{2.9cm} p{2.2cm} X p{2.5cm}",
        [
            "Target",
            "Regimen (HLA)",
            "Activity / ORR",
            "Observed Clinical Toxicity",
            "OncoRef Call",
        ],
        t3_tcr_rows,
    )

    tex_t4 = _tex_table(
        r"All 24 cell-surface ectodomain human Cancer Antigens ($\ge 15$ aa extracellular exposure) with tumor replication and 2-mismatch-safe 9-mer counts.",
        "tab:surface",
        r"p{2.1cm} p{1.2cm} p{2.1cm} p{1.5cm} p{2.3cm} p{2.1cm} r r",
        [
            "Protein",
            "Class",
            "Architecture",
            "Max (Tot) aa",
            "ECD Intervals",
            "Peak Tumor",
            "Wit.",
            "2-mm 9-mers",
        ],
        t4_surface_rows,
    )

    tex_t5 = _tex_table(
        rf"Unified genome-wide OncoRef screening parameterization and category partition across human, domestic dog, and laboratory mouse (\texttt{{{active_policy_id}}}).",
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
                f"135 coh + {h_n_lines:,} CL",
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

    tex_lines = [
        r"\documentclass[10.5pt,letterpaper]{article}",
        r"\usepackage[margin=0.82in]{geometry}",
        r"\usepackage{fontspec}",
        r"\setmainfont{Georgia}",
        r"\setsansfont{Helvetica Neue}",
        r"\setmonofont[Scale=0.84]{Menlo}",
        r"\usepackage{amsmath,amssymb}",
        r"\usepackage{graphicx}",
        r"\usepackage{booktabs,tabularx,array,longtable}",
        r"\usepackage{xcolor}",
        r"\usepackage[colorlinks=true,linkcolor=NavyBlue,citecolor=NavyBlue,urlcolor=NavyBlue]{hyperref}",
        r"\usepackage{caption}",
        r"\usepackage{titlesec}",
        r"\usepackage{fancyhdr}",
        r"\definecolor{NavyBlue}{HTML}{1B4F72}",
        r"\definecolor{InkGray}{HTML}{334155}",
        r"\definecolor{BoxBg}{HTML}{F8FAFC}",
        r"\definecolor{BoxBorder}{HTML}{CBD5E1}",
        r"\captionsetup{font=small,labelfont=bf,skip=4pt}",
        r"\titleformat{\section}{\large\sffamily\bfseries\color{NavyBlue}}{\thesection.}{0.5em}{}",
        r"\titleformat{\subsection}{\normalsize\sffamily\bfseries\color{InkGray}}{\thesubsection}{0.5em}{}",
        r"\pagestyle{fancy}",
        r"\fancyhf{}",
        r"\fancyhead[L]{\footnotesize\sffamily\color{InkGray}OncoRef Preprint --- Cancer--Testis Antigens in Humans, Dogs, and Mice}",
        rf"\fancyhead[R]{{\footnotesize\sffamily\color{{InkGray}}v{pkg_ver} (\texttt{{{active_policy_id}}})}}",
        r"\fancyfoot[C]{\footnotesize\sffamily\thepage}",
        r"\renewcommand{\headrulewidth}{0.4pt}",
        r"\setlength{\parskip}{4.5pt}",
        r"\setlength{\parindent}{0pt}",
        r"\begin{document}",
        r"\begin{center}",
        r"{\LARGE\sffamily\bfseries\color{NavyBlue} Defining Safe Cancer--Testis Antigens in Humans, Dogs, and Mice}\\[6pt]",
        r"{\large\sffamily\color{InkGray} Multi-modal healthy-tissue screening, clinical toxicity calibration, and population-scale immunotherapy reach}\\[8pt]",
        r"{\normalsize OncoRef / PIRL-UNC · December 2026}\\[3pt]",
        rf"{{\small\color{{InkGray}} OncoRef v{pkg_ver} · Policy \texttt{{{active_policy_id}}} · \href{{https://github.com/pirl-unc/oncoref}}{{github.com/pirl-unc/oncoref}}}}",
        r"\end{center}",
        r"\vspace{4pt}",
        r"\noindent\fcolorbox{BoxBorder}{BoxBg}{\parbox{\dimexpr\linewidth-2\fboxsep-2\fboxrule\relax}{",
        r"{\sffamily\bfseries\color{NavyBlue} Abstract}\\[4pt]",
        r"\textbf{Background:} Cancer--testis antigens (\texttt{CTAs}) are proteins restricted to germline, placental, or early-embryonic tissues in healthy adults and reactivated in tumors, making them prime targets for \texttt{TCR-T}, \texttt{ImmTAC}, vaccine, and antibody therapies. Yet across 149 published studies nominating 2,233 human protein groups, prior lists rarely agree because they mixed incompatible RNA units, missed rare vital cells diluted in whole-organ biopsies, treated sex- and pregnancy-specific organs as static rules, and copied human gene lists straight onto dogs and mice.\\[3pt]",
        rf"\textbf{{Methods:}} We built \textbf{{OncoRef}} (policy \texttt{{{active_policy_id}}}), a four-stage screen applied uniformly to any mammal using native species data. It collapses identical-sequence paralogs into protein-equivalence groups (\texttt{{PEGs}}) while checking all splice isoforms for $\ge 95\%$ 9-mer overlap with \texttt{{Unsafe}} proteins; evaluates bulk tissue RNA, donor-resolved single-cell UMI, sorted immune cells, and IHC/proteomics in their own native units across four organ-safety tiers (\texttt{{Vital}}, \texttt{{Protected}}, \texttt{{Manageable}}, \texttt{{Disposable}}); requires symmetric $\ge 10\times H_0$ enrichment over $H_0=\max(N,D,1\text{{ TPM}})$ in real \emph{{in vivo}} tumors (\texttt{{CA}}) and reproductive/developmental compartments (\texttt{{RA}}), defining $\texttt{{CTA}}=\texttt{{CA}}\cap\texttt{{RA}}$ while keeping cell lines strictly separate; and routes candidates by patient anatomy (\texttt{{HostContext}}), self-peptide subtraction, and surface ectodomain topology.\\[3pt]",
        rf"\textbf{{Results:}} Screening 19,893 human, 20,082 dog, and 21,433 mouse \texttt{{PEGs}} across 8 native pillars yields \textbf{{{h_cta_n} human}} ({h_cta_loci} loci; {h_cta_wit2} in $\ge 2$ observations, {h_cta_pts2} across $\ge 2$ patients), \textbf{{{d_cta_n} dog}} ({d_cta_rep} replicated), and \textbf{{{m_cta_n} mouse}} ({m_cta_rep} replicated) \texttt{{CTAs}}. In humans, \textbf{{78.8\% ({h_pub_unsafe:,}/{h_pub_n:,})}} of published nominations fail healthy-tissue safety---including iconic near-CTAs (\texttt{{MAGEA3}}, \texttt{{WT1}}, \texttt{{BIRC5}}, \texttt{{PRSS21}}, \texttt{{LY6K}}, \texttt{{XAGE2}}, \texttt{{ROPN1}}, \texttt{{HORMAD1}}, \texttt{{CLDN6}}, \texttt{{DDX43}}, \texttt{{AFP}}, \texttt{{IGF2BP1}}). Across {n_tcr_trials} clinical \texttt{{TCR-T}}/\texttt{{ImmTAC}} trial regimens, OncoRef flags both fatal off-target \texttt{{MAGEA3}} trials and all four on-target toxicity targets while retaining 5/5 safe active \texttt{{CTA}} trials (\texttt{{PRAME}} 50--67\% ORR, \texttt{{NY-ESO-1}} 42--61\% ORR, \texttt{{MAGEA4}} 39\% ORR). At the US population scale (10,796 tumors), CTA-positive tumors represent \textbf{{{ls_us_mort_p90:.1f}\%}} of cancer mortality at $\ge\text{{p90}}$ ({ls_us_mort_p95:.1f}\% at $\ge\text{{p95}}$) and \textbf{{{ls_us_inc_p90:.1f}\%}} of incidence ({ls_us_inc_p95:.1f}\% at $\ge\text{{p95}}$). Whereas median \texttt{{TMB}} strongly predicts checkpoint-blockade response as a positive control ($\rho={ls_rho_tmb_apd1:.3f}$ anti-PD-1; {ls_rho_tmb_ici:.3f} pooled ICI), \texttt{{CTA}} burden is orthogonal to both \texttt{{TMB}} and spontaneous ICI response ($\rho={ls_rho_cta_p90_apd1:.3f}\text{{--}}{ls_rho_cta_p90_ici:.3f}$), reaching low-TMB, ICI-refractory cancers. Across {h_ca_total_n} human \texttt{{CAs}}, 84.0\% (315) are intracellular and 24 (6.4\%) expose cell-surface ectodomains, whereas 24/24 legacy \texttt{{ADC}}/\texttt{{CAR-T}} targets are \texttt{{Unsafe}} at TCR sensitivity. Cross-species screening identifies {orth_2plus}/{orth_total} symbol-matched $\ge 2$-species mammalian \texttt{{CTA}} groups ({orth_hm} human--mouse).",
        r"}}",
        r"\vspace{6pt}",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.98\textwidth]{figures/graphical-abstract.pdf}",
        r"\caption*{\textbf{Graphical Abstract.} Real-data overview of OncoRef's multi-modal healthy-tissue safety screen (bulk tissue RNA, single-cell RNA, and IHC), proteome-wide attrition, symmetric $10\times H_0$ quadrant partitioning, and candidate yields across human, dog, and mouse.}",
        r"\end{figure}",
        r"\section{Introduction}",
        r"Targeted cancer immunotherapy lives and dies by the expression gap between tumor cells and healthy organs. Engineered T-cell receptor therapies (\texttt{TCR-T}) and soluble TCR bispecifics (\texttt{ImmTACs}) recognize intracellular peptides presented on \texttt{MHC} molecules (\texttt{pMHC}), expanding immunotherapy beyond the cell surface. Because an engineered T cell can fire on just a handful of \texttt{pMHC} copies per cell, \texttt{MAGEA4} (afamitresgene autoleucel), \texttt{NY-ESO-1}/\texttt{CTAG2} (letetresgene autoleucel), and \texttt{PRAME} (\texttt{IMA203}, brenetafusp) have produced durable solid-tumor regressions [1--5]. That same sensitivity turns minor healthy-tissue expression or cross-reactivity into catastrophic toxicity: \texttt{MAGEA3} TCR trials caused fatal brain injury via \texttt{MAGEA12} [6] and fatal cardiac arrest via \texttt{Titin} (\texttt{TTN}) [7], while on-target \texttt{CEACAM5}, \texttt{MLANA}, and \texttt{PMEL} trials caused severe colitis, uveitis, and hearing loss [8, 9].",
        r"Cancer--Testis Antigens (\texttt{CTAs}) promise a cleaner window: proteins silent across healthy somatic organs, active only in germline, placenta, or early embryonic tissues, and reactivated in cancer [10--14]. Yet pooling 149 published lists yields 2,233 human nominations with poor agreement due to four recurring pitfalls: (1) diluting rare vital cells in whole-organ bulk RNA; (2) mixing incompatible RNA scales and missing flowcell bleed, nuclear readthrough, or tumor \texttt{gDNA} contamination; (3) treating sex- and pregnancy-specific organs as static rules; and (4) copying human gene lists onto dogs and mice without native screening.",
        rf"Here we present \textbf{{OncoRef}} (v{pkg_ver}, policy \texttt{{{active_policy_id}}}), focusing on the selection method, twenty flagship human CTAs, why twelve iconic near-CTAs fail safety, clinical toxicity and TCR-T response benchmarks, population-scale coverage relative to \texttt{{TMB}} and checkpoint blockade, surface routing, and mammalian orthologs. Full cohort inventories, threshold sensitivity sweeps, per-gene forensic audits (\texttt{{Figs.\ S1--S7}}), and full canine/murine/orthology tables live in the companion \emph{{OncoRef Comprehensive Technical Report (Appendices A--J)}}.",
        r"\section{How OncoRef Screens Antigens}",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.98\textwidth]{figures/fig1-pipeline-architecture.pdf}",
        r"\caption{\textbf{OncoRef four-stage screening pipeline.} \texttt{Stage 0} protein-equivalence grouping through \texttt{Stage 3} symmetric $10\times H_0$ enrichment, followed by patient anatomy (\texttt{HostContext}) and peptide self-subtraction (\texttt{PeptideIndex}).}",
        r"\label{fig:pipeline}",
        r"\end{figure}",
        r"\subsection{Protein-Equivalence Grouping and Artifact Hygiene (Stage 0)}",
        rf"Tandem CTA paralogs encoding identical proteins (\texttt{{CTAG1A}}/\texttt{{CTAG1B}} $\rightarrow$ \texttt{{NY-ESO-1}}, \texttt{{MAGEA2}}/\texttt{{B}}, \texttt{{SSX2}}/\texttt{{B}}, \texttt{{XAGE1A}}/\texttt{{B}}, \texttt{{GAGE*}}, \texttt{{SPANX*}}, \texttt{{CT45A*}}) are merged into \textbf{{Protein-Equivalence Groups (\texttt{{PEGs}})}} with within-sample RNA summation, while all annotated splice isoforms (245,535 human, 45,036 dog, 66,037 mouse) are checked for $\ge 95\%$ 9-mer overlap with \texttt{{Unsafe}} proteins ({n_zero_seq} non-standard selenocysteine/non-AUG human PEGs remain held back). Upstream hygiene guards exclude single-donor cross-sample bleed, distinguish strictly nuclear unspliced readthrough (\texttt{{PABIR2 $\rightarrow$ PLAC1}}, \texttt{{EPO $\rightarrow$ ZAN}}, \texttt{{ARHGAP6 $\rightarrow$ AMELX}}, \texttt{{NOP10 $\leftrightarrow$ NUTM1}}) from cytoplasmic poly(A)+ mRNA, and filter tumor biopsies with $>2.5\%$ olfactory-receptor \texttt{{gDNA}} contamination.",
        r"\subsection{Four Organ Tiers and Native-Unit Multi-Modal Safety (Stage 1)}",
        r"Healthy anatomical compartments are assigned to \texttt{Vital}, \texttt{Protected}, \texttt{Manageable}, or \texttt{Disposable} tiers, while sex- and pregnancy-restricted organs are evaluated separately. OncoRef never mixes assays onto one synthetic unit: bulk tissue RNA, sorted immune subsets, donor-resolved single-cell UMI atlases ($\ge 2$-UMI multi-donor replication), tissue clusters, and IHC/proteomics are each gated in their native units across eight pillars. Any replicated breach in a \texttt{Vital}, \texttt{Protected}, or \texttt{Manageable} compartment marks the PEG \texttt{Unsafe}; \texttt{Disposable} skin/hair is capped at $\le 32$ TPM.",
        r"\subsection{Symmetric $10\times H_0$ Enrichment and Transparent Exceptions (Stages 2--3)}",
        rf"Safe PEGs are scored symmetrically against their somatic floor $H_0=\max(N,D,1\text{{ TPM}})$: \texttt{{CA}} requires $\ge 10\times H_0$ in at least one QC-passing \emph{{in vivo}} patient tumor (cell lines never nominate \texttt{{CA}}); \texttt{{RA}} requires $\ge 10\times H_0$ in adult germline, placenta, or native-TPM embryo/spermatogenic compartments; and $\texttt{{CTA}}=\texttt{{CA}}\cap\texttt{{RA}}$. Of {h_cta_n} human CTAs, {cta_10x_direct} meet both native-TPM $10\times H_0$ thresholds directly. Exactly five qualify through two explicitly documented exceptions: {n_protamine_cta} protamine-diluted germline transcription factors (\texttt{{FOXR2}}, \texttt{{PPP4R3C}}, \texttt{{SPATA31A3}}, 5.8--8.9$\times$ whole-testis TPM) and {n_dev_umi_cta} replicated fetal UMI-CPM developmental genes (\texttt{{AMELX}} in fetal ameloblasts, carrying an explicit pediatric enamel caution, and \texttt{{HOXB1}} in embryonic spinal cord). Every threshold, sample/patient replication floor, normal ceiling, and tissue set (\texttt{{reproductive\_tissues}}, \texttt{{protected\_tissues}}, \texttt{{disposable\_tissues}}, \texttt{{exempt\_tissues}}, \texttt{{tissue\_max\_tpm}}) is parameterizable via \texttt{{AntigenCriteria}}, \texttt{{antigens.evaluate()}}, and \texttt{{antigens.sweep()}}, directly powering the tri-species and policy sensitivity curves (Technical Report Appendix~G, Fig.~G1). Patient anatomy (\texttt{{HostContext}}) and 0/1-mismatch self-peptide subtraction (\texttt{{PeptideIndex}}) operate downstream in Stage~4.",
        r"\section{The Human CTA Catalog: Flagship Targets and Why Near-CTAs Fail Safety}",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.96\textwidth]{figures/fig2-human-proteome-partition.pdf}",
        rf"\caption{{\textbf{{Human proteome safety attrition and 2D Tumor $\times$ Testis quadrant.}} Of 19,893 PEGs, 18,256 (91.8\%) fail safety (\texttt{{Unsafe}}), leaving 1,637 safe PEGs partitioned into {h_cta_n} \texttt{{CTAs}}, {h_ca_only_n} \texttt{{CA only}}, {h_ra_only_n} \texttt{{RA only}}, and {h_other_n} \texttt{{Other}}.}}",
        r"\label{fig:partition}",
        r"\end{figure}",
        rf"Across 149 published CTA, oncofetal, ZGA, and placental lists ({h_pub_n:,} human PEGs), \textbf{{78.8\% ({h_pub_unsafe:,}/{h_pub_n:,})}} fail OncoRef healthy-tissue safety (Fig.~\ref{{fig:lit}}), leaving {h_pub_cta} safe published CTAs plus {h_novel_cta} novel CTAs. Male-only \texttt{{CTA-M}} ({h_cta_m}) outnumbers female-only \texttt{{CTA-F}} ({h_cta_f}) by {h_m_to_f_ratio:.1f}:1 alongside {h_cta_p} pregnancy/lactation \texttt{{CTA-P}} and {h_cta_mf} dual-sex \texttt{{CTA-MF}} targets (Fig.~\ref{{fig:sex}}). Cross-checking against our curated panel of {h_n_lines:,} verified pure malignant human cancer cell lines yields a 6.2$\times$ purity separation: {h_cta_rep_in_cl_n}/{h_cta_rep_n} ({h_cta_rep_in_cl_pct:.1f}\%) of replicated CTAs qualify at $\ge 10\times H_0$ in pure malignant cells vs.\ {h_cta_single_in_cl_n}/{h_cta_n1} ({h_cta_single_in_cl_pct:.1f}\%) of single-sample CTAs.",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.92\textwidth]{figures/fig6-published-cta-nominations.pdf}",
        r"\caption{\textbf{Fate of 2,233 published human CTA/oncofetal nominations.} 78.8\% (1,760) fail healthy somatic tissue safety under OncoRef's 8-pillar screen.}",
        r"\label{fig:lit}",
        r"\end{figure}",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.92\textwidth]{figures/fig7-sex-restriction-asymmetry.pdf}",
        r"\caption{\textbf{Sex- and pregnancy-restriction asymmetry across human CTAs} and resulting \texttt{HostContext} eligibility for adult female and male patients.}",
        r"\label{fig:sex}",
        r"\end{figure}",
        r"\subsection{Twenty Most Important Human CTAs}",
        r"Table~\ref{tab:spotlight} spotlights twenty flagship human CTAs spanning clinical TCR-T/ImmTAC benchmarks, top US mortality and incidence drivers, developmental regulators, and cell-surface ectodomains, paired with their top verified pure malignant cancer cell-line model.",
        tex_t_spotlight,
        r"\subsection{Why Popular Literature Near-CTAs Fail Safety (and How scRNA Complements MS)}",
        r"Twelve heavily cited cancer antigens---\texttt{IGF2BP1}, \texttt{ROPN1}, \texttt{CLDN6}, \texttt{DDX43}, \texttt{XAGE2}, \texttt{MAGEA3}/\texttt{MAGEA12}, \texttt{LY6K}, \texttt{HORMAD1}, \texttt{PRSS21}, \texttt{BIRC5}, \texttt{WT1}, and \texttt{AFP}---fail OncoRef safety on reproducible healthy somatic niches (Table~\ref{tab:nearcta}; full pillar sweeps, threshold curves, and per-gene forensic plots \texttt{Figs.\ S2--S7} in Technical Report Appendix G).",
        tex_t_near,
        r"Two principles explain these exclusions. First, \textbf{TCR-T and tight-junction CAR-T/ADC modalities obey different biophysics (\texttt{CLDN6}):} TCR-T cells recognize intracellular peptides wherever \texttt{CLDN6} is transcribed (including adult kidney distal tubules at 4.8\% UMI and bronchial epithelium), whereas an antibody or CAR-T may sometimes exploit physical burial inside intact tight junctions. Second, \textbf{scRNA-seq and bulk MHC-IP mass spectrometry are complementary, not interchangeable:} across 5.92M endogenous MHC-eluted peptides (\texttt{hitlist}), \texttt{IGF2BP1}, \texttt{CLDN6}, \texttt{ROPN1}, \texttt{DDX43}, \texttt{XAGE2}, \texttt{LY6K}, \texttt{HORMAD1}, and even \texttt{MAGEA3} all have \emph{zero} healthy ex-vivo somatic MS hits---yet \texttt{MAGEA3} caused fatal human CNS toxicity. Bulk MHC-IP MS is blind to $<1\text{--}5\%$ rare vital cell subpopulations that donor-resolved scRNA catches cleanly, whereas tumor MHC-IP MS validates genuine presentation for true CTAs (\texttt{PRAME} 26 ex-vivo / 97 cancer peptides, \texttt{MAGEA4} 15 / 51, \texttt{NY-ESO-1} 5 / 9, and \texttt{CTAG2} with 0 healthy somatic MS hits). Loosening the safety gate even to admit \texttt{IGF2BP1} (1.7$\times$ breach) lets in $\sim 140$ non-germline somatic genes.",
        r"\section{Clinical Safety Ground Truths and TCR-T Objective Response Rates}",
        rf"Benchmarking all {n_tcr_trials} curated human \texttt{{TCR-T}} and \texttt{{ImmTAC}} trial regimens ({n_tcr_active} potency-proven active regimens; Table~\ref{{tab:tcr}}, Figs.~\ref{{fig:tcr-ratio}}--\ref{{fig:tcr-conc}}) confirms exact separation between toxicity and efficacy. OncoRef flags both fatal off-target \texttt{{MAGEA3}} trials (\texttt{{MAGEA12}} in brain; \texttt{{TTN}} in heart) and all four on-target toxicity targets (\texttt{{CEACAM5}}, \texttt{{MLANA}}, \texttt{{PMEL}}, \texttt{{WT1}}) as \texttt{{Unsafe}}, while retaining 5/5 safe active \texttt{{CTA}} trials---\texttt{{PRAME}} (50--67\% ORR), \texttt{{NY-ESO-1}} (42--61\% ORR), \texttt{{MAGEA4}} (39\% ORR, FDA-approved afami-cel), \texttt{{CTAG2}}, and \texttt{{CT83}}.",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.92\textwidth]{figures/fig9-clinical-tcr-proxy-ratios.pdf}",
        r"\caption{\textbf{Healthy-tissue safety breach ratios across clinical TCR-T/ImmTAC trial targets.} Every toxicity regimen exceeds $1.0\times$ (\texttt{Unsafe}); all five safe active CTA regimens sit well below $1.0\times$.}",
        r"\label{fig:tcr-ratio}",
        r"\end{figure}",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.92\textwidth]{figures/fig10-clinical-tcr-concordance.pdf}",
        r"\caption{\textbf{Concordance of OncoRef classifications with clinical organ toxicities and objective response rates (ORR)} across potency-proven human TCR-T/ImmTAC regimens.}",
        r"\label{fig:tcr-conc}",
        r"\end{figure}",
        tex_t3,
        r"\section{Population-Scale Coverage, TMB, and Immune Checkpoint Blockade}",
        rf"Mapping our {h_cta_n}-CTA catalog ({h_cta_loci} loci) across 10,796 human tumors in 68 harmonized cohorts weighted by US cancer mortality and incidence (Figs.~\ref{{fig:mort}}--\ref{{fig:stacked}}) shows that CTA-positive tumors represent \textbf{{{ls_us_mort_p90:.1f}\%}} of US cancer mortality at $\ge\text{{p90}}$ ({ls_us_mort_p90_nm:.1f}\% non-MAGE; {ls_us_mort_p95:.1f}\% at strict $\ge\text{{p95}}$) and \textbf{{{ls_us_inc_p90:.1f}\%}} of US incidence ({ls_us_inc_p90_nm:.1f}\% non-MAGE; {ls_us_inc_p95:.1f}\% at $\ge\text{{p95}}$), led in mortality by \texttt{{XAGE1A/B}} ({ls_top_mort_p90_pct:.1f}\%) and in incidence by \texttt{{{ls_top_inc_p90_gene}}} ({ls_top_inc_p90_pct:.1f}\%).",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.86\textwidth]{figures/fig13-cta-addressable-us-mortality.pdf}",
        rf"\caption{{\textbf{{US cancer mortality addressable by OncoRef CTAs ($\ge\text{{p90}}$, $\sim 31\text{{--}}37$ TPM).}} Whole-panel union reaches {ls_us_mort_p90:.1f}\% ({ls_us_mort_p90_nm:.1f}\% non-MAGE; {ls_us_mort_p95:.1f}\% at $\ge\text{{p95}}$).}}",
        r"\label{fig:mort}",
        r"\end{figure}",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.86\textwidth]{figures/fig14-cta-addressable-us-incidence.pdf}",
        rf"\caption{{\textbf{{US cancer incidence addressable by OncoRef CTAs ($\ge\text{{p90}}$).}} Whole-panel union reaches {ls_us_inc_p90:.1f}\% ({ls_us_inc_p90_nm:.1f}\% non-MAGE; {ls_us_inc_p95:.1f}\% at $\ge\text{{p95}}$), led by \texttt{{{ls_top_inc_p90_gene}}} ({ls_top_inc_p90_pct:.1f}\%).}}",
        r"\label{fig:inc}",
        r"\end{figure}",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.95\textwidth]{figures/fig15-cta-stacked-coverage-top20.pdf}",
        r"\caption{\textbf{Greedy per-cancer CTA coverage across the top 20 human cancer types ($\ge\text{p90}$).}}",
        r"\label{fig:stacked}",
        r"\end{figure}",
        rf"As a positive control across {ls_n_ici} cohorts, curated median \texttt{{TMB}} strongly predicts clinical anti-PD-1 ($\rho={ls_rho_tmb_apd1:.3f}$) and pooled \texttt{{ICI}} ($\rho={ls_rho_tmb_ici:.3f}$) response rates (Fig.~\ref{{fig:tmb-ici}}), with viral status adding an independent boost (multivariate $R^2={ls_causal_r2:.3f}$, $\rho={ls_causal_rho:.3f}$ across {ls_causal_n} cohorts; Fig.~\ref{{fig:ici-factors}}). By contrast, per-cancer \texttt{{CTA}} burden is largely orthogonal to both \texttt{{TMB}} (Fig.~\ref{{fig:cov-tmb}}) and spontaneous \texttt{{ICI}} response ($\rho={ls_rho_cta_p90_apd1:.3f}\text{{--}}{ls_rho_cta_p90_ici:.3f}$). Low-TMB, ICI-refractory cancers such as synovial sarcoma, uveal melanoma, ovarian cancer, neuroblastoma, and multiple myeloma frequently express safe CTAs, positioning CTA-directed TCR-T/ImmTAC therapies as orthogonal complements to checkpoint blockade.",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.92\textwidth]{figures/fig16-tmb-vs-ici-recapitulation.pdf}",
        rf"\caption{{\textbf{{Positive control: median TMB vs.\ clinical ICI objective response rate}} across {ls_n_ici} cancer types ($\rho={ls_rho_tmb_apd1:.3f}$ anti-PD-1; {ls_rho_tmb_ici:.3f} pooled ICI).}}",
        r"\label{fig:tmb-ici}",
        r"\end{figure}",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.95\textwidth]{figures/fig17-cta-coverage-vs-tmb.pdf}",
        r"\caption{\textbf{Per-cancer CTA coverage ($\ge\text{p90}$) vs.\ curated median TMB ($n=67$ cohorts).} High-CTA, low-TMB malignancies occupy the upper-left quadrant.}",
        r"\label{fig:cov-tmb}",
        r"\end{figure}",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.92\textwidth]{figures/fig18-ici-causal-factor-contributions.pdf}",
        rf"\caption{{\textbf{{Comparative factor correlations with clinical ICI response.}} Median \texttt{{TMB}} ($\rho={ls_rho_tmb_apd1:.3f}$) and viral status ($\rho={ls_rho_viral_apd1:.3f}$) dominate spontaneous ICI response, whereas endogenous \texttt{{CTA}} burden correlates only weakly ($\rho={ls_rho_cta_p90_apd1:.3f}\text{{--}}{ls_rho_cta_p90_ici:.3f}$).}}",
        r"\label{fig:ici-factors}",
        r"\end{figure}",
        r"\section{Cell-Surface vs.\ Intracellular Modality Routing}",
        rf"Across {h_ca_total_n} human Cancer Antigens, 84.0\% (315) are intracellular (\texttt{{TCR-T}}/\texttt{{ImmTAC}}/vaccine targets) and only 24 (6.4\%; {h_surf_cta_n} \texttt{{CTA}}, {h_surf_ca_only_n} \texttt{{CA only}}) expose cell-surface ectodomains $\ge 15$ aa (Figs.~\ref{{fig:loc}}--\ref{{fig:surf}}, Table~\ref{{tab:surface}}), led by \texttt{{ADAM2}}, \texttt{{FMR1NB}}, \texttt{{PLAC1}}, \texttt{{TM4SF19}}, \texttt{{TDGF1}}, and lactation-restricted checkpoint \texttt{{BTN1A1}} [20]. Meanwhile, 24/24 conventional clinical \texttt{{ADC}}/\texttt{{CAR-T}} surface targets fail TCR-sensitivity safety.",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.92\textwidth]{figures/fig11-cancer-antigen-localization.pdf}",
        r"\caption{\textbf{Subcellular localization of 375 human Cancer Antigens} vs.\ 24 conventional clinical ADC/CAR-T targets (24/24 \texttt{Unsafe} at TCR sensitivity).}",
        r"\label{fig:loc}",
        r"\end{figure}",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.94\textwidth]{figures/fig12-surface-ectodomain-map.pdf}",
        r"\caption{\textbf{Cell-surface ectodomain map} of the 24 surface-accessible human Cancer Antigens.}",
        r"\label{fig:surf}",
        r"\end{figure}",
        tex_t4,
        r"\section{Extending OncoRef to Dogs and Mice (and Mammalian Orthologs)}",
        rf"Applying the identical 8-pillar symmetric $10\times H_0$ pipeline natively to dog (9615) and mouse (10090) yields \textbf{{{d_cta_n} canine CTAs}} ({d_cta_rep} replicated across {d_n_cohorts} cohorts / {d_samples} patients + 12 lines) and \textbf{{{m_cta_n} murine CTAs}} ({m_cta_rep} replicated across {m_n_cohorts} cohorts / {m_samples} tumors + {m_n_lines} lines; Table~\ref{{tab:species}}, Fig.~\ref{{fig:species}}). The mouse series illustrates why deep multi-modal screening matters: fixing scrambled tissue headers and expanding \emph{{in vivo}} tumor cohorts lifted mouse CTAs from $8\rightarrow 251$; deepening adult healthy single-cell screening to 5.09M somatic cells across 26 organs then removed 72 hidden somatic-niche false positives (e.g., Purkinje-cell \texttt{{Sycp1}}, gut-crypt \texttt{{Hmga2}}, sensory \texttt{{Dll3}}/\texttt{{Drgx}}), converging on {m_cta_n} CTAs while confirming classical \texttt{{P1A}} (\texttt{{Trap1a}}) as a bona fide \texttt{{CTA-M}} [21].",
        tex_t5,
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.94\textwidth]{figures/fig3-multispecies-candidate-counts.pdf}",
        rf"\caption{{\textbf{{Multi-species candidate yields across human ({h_cta_n}), dog ({d_cta_n}), and mouse ({m_cta_n}) CTAs}} under identical 8-pillar screening.}}",
        r"\label{fig:species}",
        r"\end{figure}",
        r"\begin{figure}[htbp]",
        r"\centering",
        r"\includegraphics[width=0.92\textwidth]{figures/fig5-mammalian-cta-orthology.pdf}",
        rf"\caption{{\textbf{{Mammalian CTA orthology across human, dog, and mouse}} ({orth_2plus}/{orth_total} symbol-matched $\ge 2$-species groups; {orth_hm} human--mouse).}}",
        r"\label{fig:orth}",
        r"\end{figure}",
        rf"Primate-expanded X-chromosome CTA arrays (\texttt{{MAGEA*}}, \texttt{{NY-ESO-1}}, \texttt{{SSX*}}, \texttt{{GAGE*}}, \texttt{{SPANX*}}, \texttt{{XAGE*}}) lack strict 1:1 murine orthologs, explaining why copying human lists onto mouse models fails; conversely, {orth_2plus}/{orth_total} symbol-matched $\ge 2$-species mammalian CTA groups ({orth_hm} human--mouse; Fig.~\ref{{fig:orth}}) provide genuine cross-species anchors. Full canine/murine cohorts, \texttt{{P1A}} audits, the 1,037-line human cell-line purity panel, and the complete orthology ledger are in \textbf{{Technical Report Appendices H, I, and J}}.",
        r"\section{Limitations, Open Resources, and References}",
        r"RNA expression is a necessary precondition rather than proof of \texttt{HLA}-restricted peptide presentation; downstream \texttt{TCR-T} development should pair OncoRef with allele-specific \texttt{pMHC} binding, \texttt{PeptideIndex} self-subtraction, and direct immunopeptidomics or primary-cell cytotoxicity assays. Replicated CTAs ($\ge 2$ patients or pure malignant cell-line corroboration) should be prioritized over single-sample hits, and pediatric applications should review postnatal cautions such as \texttt{AMELX}. All code, data, interactive explorer, and the companion \emph{Comprehensive Technical Report (Appendices A--J)} are open-source at \href{https://github.com/pirl-unc/oncoref}{github.com/pirl-unc/oncoref}.",
        r"\subsection*{References}",
        r"\small",
        r"\begin{enumerate}",
        r"\setlength{\itemsep}{1pt}",
        r"\item D'Angelo SP et al.\ Afamitresgene autoleucel for synovial sarcoma (\texttt{SPEARHEAD-1}). \emph{Lancet.} 2024;403:1460--1471.",
        r"\item Robbins PF et al.\ \texttt{NY-ESO-1}-reactive TCR-T pilot trial. \emph{Clin Cancer Res.} 2015;21:1019--1027.",
        r"\item D'Angelo SP et al.\ \texttt{NY-ESO-1} c259T cells in synovial sarcoma. \emph{Cancer Discov.} 2018;8:944--957.",
        r"\item Wermke M et al.\ \texttt{IMA203} TCR-T targeting \texttt{PRAME} in solid tumors. \emph{Nat Med.} 2025;31:2365--2374.",
        r"\item Hamid O et al.\ \texttt{IMC-F106C} (brenetafusp) \texttt{PRAME $\times$ CD3} ImmTAC. \emph{Nat Med.} 2025.",
        r"\item Morgan RA et al.\ Neurological toxicity after anti-\texttt{MAGE-A3} TCR-T (\texttt{NCT01273181}). \emph{J Immunother.} 2013;36:133--151.",
        r"\item Linette GP et al.\ Cardiovascular toxicity and titin cross-reactivity (\texttt{NCT01350401}). \emph{Blood.} 2013;122:863--871.",
        r"\item Parkhurst MR et al.\ \texttt{CEACAM5} TCR-T regression and severe colitis. \emph{Mol Ther.} 2011;19:620--626.",
        r"\item Johnson LA et al.\ \texttt{MART-1}/\texttt{gp100} TCR-T on-target toxicity. \emph{Blood.} 2009;114:535--546.",
        r"\item van der Bruggen P et al.\ Melanoma antigen \texttt{MAGEA1}. \emph{Science.} 1991;254:1643--1647.",
        r"\item Almeida LG et al.\ \texttt{CTdatabase}. \emph{Nucleic Acids Res.} 2009;37:D816--D819.",
        r"\item Wang C et al.\ Cancer-testis expression across 19 cancers. \emph{Nat Commun.} 2016;7:10499.",
        r"\item Bruggeman JW et al.\ Germ cell-specific genes in cancer. \emph{Oncogene.} 2018;37:5694--5700.",
        r"\item Carter JA et al.\ Cancer-testis antigen landscape (\texttt{GTEx}/\texttt{TCGA}). \emph{Cancer Immunol Res.} 2023;11:435--448.",
        r"\item Yarchoan M, Hopkins A, Jaffee EM.\ TMB and response rate to PD-1 inhibition. \emph{N Engl J Med.} 2017;377:2500--2501.",
        r"\item Chapuis AG et al.\ \texttt{WT1} TCR-T preventing AML relapse. \emph{Nat Med.} 2019;25:1064--1072.",
        r"\item Lu YC et al.\ MHC-II TCR targeting \texttt{MAGE-A3} (\texttt{NCI 6F9}). \emph{J Clin Oncol.} 2017;35:3322--3329.",
        r"\item Marcinkowski B et al.\ TCR-T targeting \texttt{CT83} (\texttt{KK-LC-1}). \emph{J Immunother Cancer.} 2019;7:229.",
        r"\item Mackensen A et al.\ \texttt{CLDN6} CAR-T plus RNA vaccine (\texttt{BNT211}). \emph{Nat Med.} 2023;29:2844--2853.",
        r"\item Kim YS et al.\ \texttt{BTN1A1} immune checkpoint (\texttt{hSTC810}). \emph{J Immunother Cancer.} 2024;12:e008303.",
        r"\item Van den Eynde B et al.\ Murine tumor rejection antigen \texttt{P1A} (\texttt{Trap1a}). \emph{J Exp Med.} 1991;173:1373--1384.",
        r"\end{enumerate}",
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
