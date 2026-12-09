#!/usr/bin/env python3
"""Build the packaged 2,540-gene CTA nomination completeness & unmapped-nomination ledger (#638).

Reconciles the frozen 2026-10-25 search/adjudication baseline (2,540 mapped nominations,
6,013 queries, 41,980 gene-paper leads, 8 proposed changes) and the 2026-11-29 individual
primary-paper adjudication pass across all 459 remaining non-Unsafe nominations against
current versioned evidence tables (gene_knowledge, cta_policy.adjudications, ca_only_review,
tcr_trials, cta_literature, and target_selection) while preserving:
  1. Unmapped nominations (140 rows including BAGE and GAGE2B) strictly outside the
     mapped 2,540 denominator, with zero surrogate paralog mapping.
  2. Independently measurable search completeness, full-text access, individual
     primary-paper adjudication completion (754 genes), and quantitative normal-screen
     Unsafe exclusions (1,786 genes), never conflating a search hit or a quantitative
     screen pass with completed primary-paper review.
  3. Original Oct-25, Oct-25 proposed, current versioned, and primary-literature
     adjudicated proposed memberships separately.
  4. Explicit alias/paralog collision guards (e.g. MRP8: ABCC11 vs S100A8).
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

import yaml

from oncoref import (
    cta_nomination_ledger,
)
from oncoref.audit_archive import audit_dir, audit_path

ROOT = Path(__file__).resolve().parents[1]
OCT25_DIR = audit_dir("cta-literature-20261025", root=ROOT)
NOV29_ADJ_CSV = audit_path("cta-nomination-adjudications-20261129/adjudications.csv", root=ROOT)
DEFAULT_OUTPUT = (
    ROOT / "oncoref" / "data" / "species" / "human" / "cta-nomination-adjudication-ledger.json.gz"
)

DEFAULT_RECONSIDERATION_EVIDENCE = (
    "Individual primary-paper review of normal protein, isoform specificity, and "
    "reagent controls required before clinical target endorsement."
)


def _compact_url(url: str) -> str:
    m_pmc = re.fullmatch(r"https://pmc\.ncbi\.nlm\.nih\.gov/articles/PMC(\d+)/?", url)
    if m_pmc:
        return f"C{m_pmc.group(1)}"
    m_pmid = re.fullmatch(r"https://pubmed\.ncbi\.nlm\.nih\.gov/(\d+)/?", url)
    if m_pmid:
        return f"P{m_pmid.group(1)}"
    if url.startswith("https://doi.org/"):
        return f"D:{url[len('https://doi.org/') :]}"
    return url


def _pack_mapped_baseline(records: list[dict[str, object]]) -> dict[str, object]:
    sorted_records = sorted(records, key=lambda r: int(str(r["gene_id"])[4:]))
    source_vocab = sorted(
        {str(tag) for rec in sorted_records for tag in rec["nomination_sources"]}  # type: ignore[union-attr]
    )
    source_idx = {tag: bit for bit, tag in enumerate(source_vocab)}
    state_vocab: list[list[str]] = []
    state_idx: dict[tuple[str, str, str, str], int] = {}

    gene_deltas: list[int] = []
    source_masks: list[int] = []
    packed_codes: list[int] = []
    hit_counts: list[int] = []
    sparse: dict[str, dict[str, object]] = defaultdict(dict)

    prev_gid = 0
    for i, rec in enumerate(sorted_records):
        key = str(i)
        gid_num = int(str(rec["gene_id"])[4:])
        gene_deltas.append(gid_num - prev_gid)
        prev_gid = gid_num

        mask = 0
        for tag in rec["nomination_sources"]:  # type: ignore[union-attr]
            mask |= 1 << source_idx[str(tag)]
        source_masks.append(mask)

        st = (
            str(rec["oct25_category"]),
            str(rec["oct25_proposed_category"]),
            str(rec["adjudication_status"]),
            str(rec["review_depth"]),
        )
        sc = state_idx.get(st)
        if sc is None:
            sc = len(state_vocab)
            state_vocab.append(list(st))
            state_idx[st] = sc

        succ_q = int(rec["successful_searches"])  # type: ignore[arg-type]
        trunc_q = int(rec["truncated_searches"])  # type: ignore[arg-type]
        zero_q = int(rec["zero_hit_topic_searches"])  # type: ignore[arg-type]
        if not (0 <= succ_q < 16 and 0 <= trunc_q < 16 and 0 <= zero_q < 16):
            raise ValueError(f"Query count out of nibble range on {rec['gene_id']}")
        packed_codes.append((sc << 12) | (succ_q << 8) | (trunc_q << 4) | zero_q)
        hit_counts.append(int(rec["search_result_count"]))  # type: ignore[arg-type]

        if rec["symbol"] != rec["_protein_group_label"]:
            sparse["symbol"][key] = rec["symbol"]
        if rec["oct25_change_proposed"]:
            sparse["oct25_change_proposed"][key] = True
        if rec["adjudicated_proposed_category"] != rec["current_category"]:
            sparse["adjudicated_proposed_category"][key] = rec["adjudicated_proposed_category"]
        if rec["boundary_flag"]:
            sparse["boundary_flag"][key] = True
        if int(rec["primary_normal_staining_rows"]):  # type: ignore[arg-type]
            sparse["primary_normal_staining_rows"][key] = rec["primary_normal_staining_rows"]
        if int(rec["primary_vital_medium_high_rows"]):  # type: ignore[arg-type]
            sparse["primary_vital_medium_high_rows"][key] = rec["primary_vital_medium_high_rows"]
        if int(rec["failed_searches"]):  # type: ignore[arg-type]
            sparse["failed_searches"][key] = rec["failed_searches"]
        if rec["_oct25_review_urls"]:
            sparse["oct25_review_urls"][key] = [
                _compact_url(str(u))
                for u in rec["_oct25_review_urls"]  # type: ignore[union-attr]
            ]
        if rec["_oct25_limitations"]:
            sparse["oct25_limitations"][key] = rec["_oct25_limitations"]
        if rec["_oct25_reconsideration"]:
            sparse["oct25_reconsideration"][key] = rec["_oct25_reconsideration"]

    return {
        "n": len(sorted_records),
        "gene_id_deltas": gene_deltas,
        "source_vocab": source_vocab,
        "nomination_source_masks": source_masks,
        "state_vocab": state_vocab,
        "packed_codes": packed_codes,
        "search_result_count": hit_counts,
        "sparse": dict(sparse),
    }


ALIAS_COLLISIONS = [
    {
        "alias": "MRP8",
        "primary_gene_id": "ENSG00000121270",
        "primary_symbol": "ABCC11",
        "colliding_gene_ids": ["ENSG00000143546"],
        "colliding_symbols": ["S100A8"],
        "collision_kind": "unrelated_gene_symbol_synonym",
        "guard_rule": (
            "MRP8 denotes both ABCC11 (multidrug resistance-associated protein 8) and "
            "S100A8 (migration inhibitory factor-related protein 8 / calgranulin A); "
            "myeloid calprotectin papers must never be assigned to ABCC11 or vice versa."
        ),
    },
    {
        "alias": "BAGE",
        "primary_gene_id": None,
        "primary_symbol": "BAGE",
        "colliding_gene_ids": ["ENSG00000187268"],
        "colliding_symbols": ["BAGE2"],
        "collision_kind": "unmapped_ancestral_locus_vs_paralog",
        "guard_rule": (
            "Historical Boel1995_BAGE (NCBI Gene 574) and Seager2024_CTA BAGE remain "
            "unmapped outside the 2,540 mapped denominator; BAGE2 is never used as a "
            "surrogate locus."
        ),
    },
    {
        "alias": "GAGE2B",
        "primary_gene_id": None,
        "primary_symbol": "GAGE2B",
        "colliding_gene_ids": ["ENSG00000215269", "ENSG00000189064"],
        "colliding_symbols": ["GAGE1", "GAGE2A"],
        "collision_kind": "unmapped_tandem_repeat_paralog",
        "guard_rule": (
            "Jamin2021_CT GAGE2B/GAGE2C/GAGE2D/GAGE3-GAGE8/GAGE12I remain unmapped "
            "outside the 2,540 denominator; GAGE1 or GAGE2A must not absorb unmapped "
            "paralog nominations."
        ),
    },
    {
        "alias": "NY-ESO-1 / LAGE-1",
        "primary_gene_id": "ENSG00000184033",
        "primary_symbol": "CTAG1A",
        "colliding_gene_ids": ["ENSG00000268651", "ENSG00000126890"],
        "colliding_symbols": ["CTAG1B", "CTAG2"],
        "collision_kind": "identical_duplication_and_distinct_paralog",
        "guard_rule": (
            "CTAG1A and CTAG1B encode identical NY-ESO-1 protein (shared sequence group, "
            "locus-specific RNA unresolved by peptide/IHC), whereas CTAG2 (LAGE-1) is a "
            "distinct paralog whose donor-variable somatic RNA must be evaluated separately."
        ),
    },
    {
        "alias": "XAGE-1 / XAGE-5",
        "primary_gene_id": "ENSG00000204382",
        "primary_symbol": "XAGE1A",
        "colliding_gene_ids": ["ENSG00000204380", "ENSG00000171425"],
        "colliding_symbols": ["XAGE1B", "XAGE5"],
        "collision_kind": "identical_duplication_and_distinct_paralog",
        "guard_rule": (
            "XAGE1A and XAGE1B share identical XAGE-1b protein translations, whereas "
            "XAGE5 is a distinct locus; XAGE-1 clinical/immunogenic interest never "
            "rescues XAGE5 antibody or RNA questions."
        ),
    },
    {
        "alias": "MAGE-A3 / MAGE-A12 / TTN",
        "primary_gene_id": "ENSG00000221867",
        "primary_symbol": "MAGEA3",
        "colliding_gene_ids": ["ENSG00000213401", "ENSG00000155657"],
        "colliding_symbols": ["MAGEA12", "TTN"],
        "collision_kind": "receptor_cross_reactivity_and_paralog_family",
        "guard_rule": (
            "Affinity-enhanced TCR cross-reactivity with TTN (cardiac) or MAGEA12/MAGEA9 "
            "(neural) is receptor-specific clinical toxicity evidence and must remain "
            "distinct from endogenous MAGEA3 colon-cell RNA exclusion."
        ),
    },
    {
        "alias": "ACTL7A / ACTL7B",
        "primary_gene_id": "ENSG00000187003",
        "primary_symbol": "ACTL7A",
        "colliding_gene_ids": ["ENSG00000187005"],
        "colliding_symbols": ["ACTL7B"],
        "collision_kind": "tandem_paralog_divergence",
        "guard_rule": (
            "Testis-restricted ACTL7B expression must not substitute for ACTL7A, whose "
            "primary cloning study reported broader adult RT-PCR signals."
        ),
    },
    {
        "alias": "HORMAD1 / HORMAD2",
        "primary_gene_id": "ENSG00000143452",
        "primary_symbol": "HORMAD1",
        "colliding_gene_ids": ["ENSG00000176040"],
        "colliding_symbols": ["HORMAD2"],
        "collision_kind": "paralog_family_divergence",
        "guard_rule": (
            "HORMAD1 repeated DICE immune-cell RNA signals and HORMAD2 low-level liver "
            "RT-PCR context belong to separate loci and must not be merged."
        ),
    },
    {
        "alias": "CRES",
        "primary_gene_id": "ENSG00000125815",
        "primary_symbol": "CST8",
        "colliding_gene_ids": ["ENSG00000101439"],
        "colliding_symbols": ["CST3"],
        "collision_kind": "acronym_and_cystatin_paralog_collision",
        "guard_rule": (
            "CRES (cystatin-related epididymal spermatogenic protein, CST8) collides with "
            "cis-regulatory elements ('CREs') in PubMed topic searches and shares family-2 "
            "cystatin epitopes with abundant brain CST3; require ENSG00000125815/CST8 "
            "co-mention and paralog-controlled antibodies."
        ),
    },
    {
        "alias": "TRIM49 / TRIM49B / TRIM49C / TRIM49D1-D2",
        "primary_gene_id": "ENSG00000168930",
        "primary_symbol": "TRIM49",
        "colliding_gene_ids": [
            "ENSG00000182053",
            "ENSG00000204449",
            "ENSG00000229116",
            "ENSG00000233802",
        ],
        "colliding_symbols": ["TRIM49B", "TRIM49C", "TRIM49D1", "TRIM49D2"],
        "collision_kind": "segmental_duplication_paralog_cluster",
        "guard_rule": (
            "Adult human RPE protein expression and Mendelian Retinitis Pigmentosa genetics "
            "belong to canonical 11q14.3 TRIM49 (ENSG00000168930), while ~40% exact and ~51% "
            "1-mismatch 9-mer sharing across TRIM49B/C and Unsafe TRIM49D1/D2 requires "
            "paralog-resolved sequence subtraction."
        ),
    },
]


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _normalize_review_depth(
    oct25_basis: str, gk_rows: list[dict], has_ab: bool, has_ca: bool
) -> str:
    basis_low = oct25_basis.lower()
    if "full text" in basis_low:
        return "full_text"
    if gk_rows:
        locs = " ".join(str(r.get("source_location", "")) for r in gk_rows).lower()
        urls = " ".join(str(r.get("source_url", "")) for r in gk_rows).lower()
        if "pmc.ncbi.nlm.nih.gov" in urls or any(
            k in locs for k in ("figure", "table", "results", "methods", "supplement")
        ):
            return "full_text_or_structured_section"
        return "abstract_only"
    if "primary abstract" in basis_low and "annotation" in basis_low:
        return "abstract_plus_pinned_annotation"
    if "primary abstract" in basis_low:
        return "abstract_only"
    if has_ca:
        return "functional_literature_review"
    if has_ab:
        return "antibody_profile_adjudication"
    if oct25_basis != "Source flags and policy only; new papers not individually adjudicated":
        return "carried_forward_source_review"
    return "source_flags_only"


def build_ledger() -> dict[str, object]:
    oct25_csv = OCT25_DIR / "all-genes.csv"
    oct25_yml = OCT25_DIR / "adjudications.yml"
    oct25_summary = json.loads((OCT25_DIR / "summary.json").read_text(encoding="utf-8"))

    with oct25_csv.open(encoding="utf-8", newline="") as handle:
        oct25_rows = list(csv.DictReader(handle))
    if len(oct25_rows) != 2540 or len({r["Gene ID"] for r in oct25_rows}) != 2540:
        raise ValueError("Expected 2,540 unique mapped nominations in Oct-25 baseline")

    with NOV29_ADJ_CSV.open(encoding="utf-8", newline="") as handle:
        nov29_rows = list(csv.DictReader(handle))
    nov29_by_gid = {r["gene_id"].strip(): r for r in nov29_rows}
    if len(nov29_by_gid) != 459:
        raise ValueError(f"Expected 459 Nov-29 primary adjudications, got {len(nov29_by_gid)}")

    yml_data = yaml.safe_load(oct25_yml.read_text(encoding="utf-8"))
    yml_by_sym: dict[str, dict] = {}
    for rec in yml_data["records"]:
        for sym in rec["genes"]:
            yml_by_sym[sym] = rec

    gk_by_gene, ab_by_gene, ca_by_gene, trial_by_gene, claims_by_gene = (
        cta_nomination_ledger._collect_external_gene_links()
    )

    ts_by_gene = cta_nomination_ledger._load_target_selection_gene_index()

    mapped_records = []
    for row in oct25_rows:
        gid = row["Gene ID"].strip()
        sym = row["Gene"].strip()
        ts_row = ts_by_gene.get(gid)
        if ts_row is None:
            raise ValueError(f"Mapped nomination {gid} ({sym}) missing from target_selection")

        gk_items = gk_by_gene.get(gid, [])
        ab_items = ab_by_gene.get(gid, [])
        ca_item = ca_by_gene.get(gid)
        yml_item = yml_by_sym.get(sym)
        nov29_item = nov29_by_gid.get(gid)

        oct25_cat = row["Category"].strip()
        oct25_prop = (
            (row["Proposed category"].strip() or oct25_cat)
            if row["Change proposed"] == "True"
            else oct25_cat
        )
        entity_id, cur_cat, group_label, ts_reason = ts_row
        nov29_change_proposed = bool(
            nov29_item
            and str(nov29_item.get("adjudicated_change_proposed", "")).strip().lower() == "true"
        )
        adj_prop_cat = (
            str(nov29_item["adjudicated_proposed_category"]).strip()
            if nov29_change_proposed and nov29_item is not None
            else cur_cat
        )

        basis = row["Assessment basis"].strip()
        depth = _normalize_review_depth(basis, gk_items, bool(ab_items), ca_item is not None)

        has_primary_yml = (
            yml_item is not None and "primary" in str(yml_item.get("depth", "")).lower()
        )
        if gk_items or has_primary_yml:
            adj_status = "adjudicated_primary_literature"
        elif nov29_item is not None:
            adj_status = str(nov29_item["adjudication_status"]).strip()
            depth = str(nov29_item["review_depth"]).strip()
        elif ab_items:
            adj_status = "adjudicated_antibody_specificity"
        elif ca_item is not None:
            adj_status = "adjudicated_functional_review"
        elif yml_item is not None:
            adj_status = "carried_forward_source_review"
        elif cur_cat == "Unsafe":
            adj_status = "excluded_by_quantitative_normal_screen"
        else:
            adj_status = "unassessed_pending_primary_adjudication"

        oct25_urls = sorted(
            {
                u.strip()
                for u in row["New review sources"].split("|")
                if u.strip().startswith("http")
            }
        )
        nov29_urls = (
            sorted(
                {
                    u.strip()
                    for u in nov29_item["reviewed_source_urls"].split("|")
                    if u.strip().startswith("http")
                }
            )
            if nov29_item
            else []
        )
        gk_urls = {str(r["source_url"]) for r in gk_items if r.get("source_url")}
        ca_urls = (
            {u.strip() for u in str(ca_item.get("primary_urls") or "").split("|") if u.strip()}
            if ca_item
            else set()
        )
        extra_urls = sorted((set(oct25_urls) | set(nov29_urls)) - gk_urls - ca_urls)
        reviewed_urls = sorted(gk_urls | ca_urls | set(extra_urls))

        gk_lim = "; ".join(
            dict.fromkeys(str(r["limitations"]) for r in gk_items if r.get("limitations"))
        )
        nov29_lim = str(nov29_item["limitations_and_controls"]).strip() if nov29_item else ""
        oct25_lim = (
            nov29_lim
            or (str(yml_item["implication"]) if yml_item else "")
            or row["Limitations"].strip()
        )
        ca_lim = str(ca_item.get("adjudication_rationale") or "").strip() if ca_item else ""
        runtime_quant_lim = (
            f"Excluded by quantitative normal-tissue expression screen ({ts_reason or 'Vital/Important normal expression gates'}); "
            "individual primary-paper review not performed because measured normal "
            "expression already excludes clinical CTA eligibility."
            if adj_status == "excluded_by_quantitative_normal_screen"
            else ""
        )
        limitations = gk_lim or oct25_lim or ca_lim or runtime_quant_lim

        gk_rec = "; ".join(
            dict.fromkeys(str(r["decision_reason"]) for r in gk_items if r.get("decision_reason"))
        )
        nov29_rec = str(nov29_item["reconsideration_evidence"]).strip() if nov29_item else ""
        oct25_rec = (
            nov29_rec
            or (str(yml_item["next"]) if yml_item else "")
            or row["Reconsideration evidence"].strip()
        )
        reconsideration = gk_rec or oct25_rec or DEFAULT_RECONSIDERATION_EVIDENCE

        succ_q = int(row["Successful searches"])
        fail_q = int(row["Failed searches"])
        hits = int(row["Search result count"])
        trunc_q = int(row["Truncated searches"])
        zero_q = int(row["Zero-hit topic searches"])

        boundary = bool(
            row["Boundary review"].strip()
            or (yml_item is not None and row["Change proposed"] != "True")
            or (nov29_item is not None and nov29_item["boundary_flag"] == "True")
        )

        mapped_records.append(
            {
                "gene_id": gid,
                "symbol": sym,
                "_protein_group_label": group_label,
                "_oct25_review_urls": extra_urls,
                "_oct25_limitations": "" if gk_lim else oct25_lim,
                "_oct25_reconsideration": ""
                if (gk_rec or oct25_rec == DEFAULT_RECONSIDERATION_EVIDENCE)
                else oct25_rec,
                "entity_id": entity_id,
                "nomination_sources": sorted(
                    {s.strip() for s in row["Nomination sources"].split("|") if s.strip()}
                ),
                "oct25_category": oct25_cat,
                "oct25_proposed_category": oct25_prop,
                "oct25_change_proposed": row["Change proposed"] == "True",
                "current_category": cur_cat,
                "adjudicated_proposed_category": adj_prop_cat,
                "adjudicated_change_proposed": adj_prop_cat != cur_cat,
                "adjudication_status": adj_status,
                "review_depth": depth,
                "gene_knowledge_finding_ids": sorted(str(r["id"]) for r in gk_items),
                "antibody_adjudication_ids": sorted(str(r["Review ID"]) for r in ab_items),
                "has_ca_only_functional_review": ca_item is not None,
                "clinical_trial_regimen_ids": list(trial_by_gene.get(gid, ())),
                "curated_paper_claim_count": len(claims_by_gene.get(gid, ())),
                "reviewed_source_urls": reviewed_urls,
                "boundary_flag": boundary,
                "primary_normal_staining_rows": int(row["Primary normal staining rows"]),
                "primary_vital_medium_high_rows": int(row["Primary vital Medium/High rows"]),
                "successful_searches": succ_q,
                "failed_searches": fail_q,
                "search_result_count": hits,
                "truncated_searches": trunc_q,
                "zero_hit_topic_searches": zero_q,
                "limitations_and_controls": limitations,
                "reconsideration_evidence": reconsideration,
            }
        )

    unmapped_records = cta_nomination_ledger.unmapped_nominations().to_dict("records")

    status_counts = dict(Counter(r["adjudication_status"] for r in mapped_records))
    depth_counts = dict(Counter(r["review_depth"] for r in mapped_records))
    quant_excluded = status_counts.get("excluded_by_quantitative_normal_screen", 0)
    pending_primary = status_counts.get("unassessed_pending_primary_adjudication", 0)
    adjudicated_total = len(mapped_records) - quant_excluded - pending_primary

    summary = {
        "mapped_nominations": len(mapped_records),
        "unmapped_nomination_rows": len(unmapped_records),
        "unmapped_distinct_identifiers": len(
            {(r["source_gene_id"], r["source_symbol"]) for r in unmapped_records}
        ),
        "surrogate_paralog_mappings": 0,
        "search_completeness": {
            "genes_searched": len(mapped_records),
            "total_queries": sum(
                r["successful_searches"] + r["failed_searches"] for r in mapped_records
            ),
            "failed_queries": sum(r["failed_searches"] for r in mapped_records),
            "gene_paper_leads": oct25_summary["gene_paper_leads"],
            "unique_paper_leads": oct25_summary["unique_paper_leads"],
            "truncated_queries": sum(r["truncated_searches"] for r in mapped_records),
            "genes_with_truncated_queries": sum(
                r["truncated_searches"] > 0 for r in mapped_records
            ),
            "genes_with_no_hits_in_either_topic_query": oct25_summary[
                "genes_with_no_hits_in_either_topic_query"
            ],
            "zero_hits_not_safety_evidence": True,
        },
        "full_text_access": {
            "review_depth_counts": depth_counts,
            "genes_with_full_text_or_structured_section": (
                depth_counts.get("full_text", 0)
                + depth_counts.get("full_text_or_structured_section", 0)
            ),
            "genes_with_abstract_only_or_annotation": (
                depth_counts.get("abstract_only", 0)
                + depth_counts.get("abstract_plus_pinned_annotation", 0)
            ),
            "genes_with_functional_literature_review": depth_counts.get(
                "functional_literature_review", 0
            ),
            "genes_with_carried_forward_or_antibody_review": (
                depth_counts.get("carried_forward_source_review", 0)
                + depth_counts.get("antibody_profile_adjudication", 0)
            ),
            "genes_with_nomination_and_atlas_only": depth_counts.get(
                "nomination_and_atlas_only", 0
            ),
            "genes_with_source_flags_only": depth_counts.get("source_flags_only", 0),
        },
        "adjudication_completion": {
            "status_counts": status_counts,
            "individually_adjudicated_genes": adjudicated_total,
            "excluded_by_quantitative_normal_screen": quant_excluded,
            "unassessed_pending_primary_adjudication": pending_primary,
            "non_unsafe_adjudication_complete": pending_primary == 0,
            "issue_638_complete": pending_primary == 0,
        },
        "category_reconciliation": {
            "oct25_categories": dict(Counter(r["oct25_category"] for r in mapped_records)),
            "oct25_proposed_categories": dict(
                Counter(r["oct25_proposed_category"] for r in mapped_records)
            ),
            "current_categories": dict(Counter(r["current_category"] for r in mapped_records)),
            "adjudicated_proposed_categories": dict(
                Counter(r["adjudicated_proposed_category"] for r in mapped_records)
            ),
            "adjudicated_changes_proposed": sum(
                bool(r["adjudicated_change_proposed"]) for r in mapped_records
            ),
        },
        "alias_collision_guards": len(ALIAS_COLLISIONS),
        "input_hashes": {
            "docs/audits/cta-literature-20261025/all-genes.csv": _sha256(oct25_csv),
            "docs/audits/cta-literature-20261025/adjudications.yml": _sha256(oct25_yml),
            "docs/audits/cta-nomination-adjudications-20261129/adjudications.csv": _sha256(
                NOV29_ADJ_CSV
            ),
        },
    }

    return {
        "schema": "oncoref.cta-nomination-adjudication-ledger",
        "schema_version": 1,
        "issue": "https://github.com/pirl-unc/oncoref/issues/638",
        "default_reconsideration_evidence": DEFAULT_RECONSIDERATION_EVIDENCE,
        "summary": summary,
        "alias_collisions": ALIAS_COLLISIONS,
        "mapped_nominations": _pack_mapped_baseline(mapped_records),
        "pending_reviews": [
            {
                "entity_id": r["entity_id"],
                "current_category": r["current_category"],
                "pending_review_category": r["adjudicated_proposed_category"],
                "pending_review_reason": r["limitations_and_controls"],
                "pending_review_date": "2026-11-29",
                "pending_review_sources": "|".join(r["reviewed_source_urls"]),
            }
            for r in mapped_records
            if r["adjudicated_change_proposed"]
        ],
    }


def canonical_ledger_bytes(ledger: dict[str, object]) -> bytes:
    return json.dumps(ledger, separators=(",", ":"), sort_keys=True).encode("utf-8")


def serialize_ledger(ledger: dict[str, object]) -> bytes:
    return gzip.compress(canonical_ledger_bytes(ledger), compresslevel=9, mtime=0)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    ledger = build_ledger()
    if args.check:
        if not args.output.is_file() or gzip.decompress(
            args.output.read_bytes()
        ) != canonical_ledger_bytes(ledger):
            raise SystemExit(f"Out-of-date ledger: {args.output}")
        print("CTA nomination adjudication ledger reproduces identically.")
        return
    compressed = serialize_ledger(ledger)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_bytes(compressed)
    print(json.dumps(ledger["summary"], indent=2))


if __name__ == "__main__":
    main()
