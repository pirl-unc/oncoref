# Licensed under the Apache License, Version 2.0.
"""2,540-gene CTA nomination adjudication ledger, unmapped nominations, and alias guards (#638).

Preserves search completeness, full-text review depth, and individual primary-paper
adjudication completion as separate, independently measurable quantities; retains
original Oct-25, Oct-25 proposed, current versioned, and primary-literature adjudicated
proposed memberships side by side; and keeps unmapped historical nominations (such as
BAGE and GAGE2B) strictly outside the 2,540 mapped-gene denominator without surrogate
paralog mapping.
"""

from __future__ import annotations

import copy
import csv
import functools
import gzip
import io
import json
import re
from collections import defaultdict
from importlib.resources import files

import pandas as pd

from . import (
    ca_only_review,
    cta_literature,
    cta_policy,
    cta_provenance,
    gene_knowledge,
    tcr_trials,
)

__all__ = [
    "alias_collisions",
    "nomination_completeness_summary",
    "nomination_ledger",
    "unmapped_nominations",
]

_MAPPED_COLUMN_ORDER = [
    "gene_id",
    "symbol",
    "entity_id",
    "nomination_sources",
    "oct25_category",
    "oct25_proposed_category",
    "oct25_change_proposed",
    "current_category",
    "adjudicated_proposed_category",
    "adjudicated_change_proposed",
    "adjudication_status",
    "review_depth",
    "gene_knowledge_finding_ids",
    "antibody_adjudication_ids",
    "has_ca_only_functional_review",
    "clinical_trial_regimen_ids",
    "curated_paper_claim_count",
    "reviewed_source_urls",
    "boundary_flag",
    "primary_normal_staining_rows",
    "primary_vital_medium_high_rows",
    "successful_searches",
    "failed_searches",
    "search_result_count",
    "truncated_searches",
    "zero_hit_topic_searches",
    "limitations_and_controls",
    "reconsideration_evidence",
]


def _parse_member_gene_ids(raw: object) -> list[str]:
    text = str(raw or "").strip()
    if not text:
        return []
    items = json.loads(text) if text.startswith("[") else re.split(r"[;|]", text)
    return [str(item).strip() for item in items if str(item).strip()]


def _expand_compact_url(token: str) -> str:
    if token.startswith("C") and token[1:].isdigit():
        return f"https://pmc.ncbi.nlm.nih.gov/articles/PMC{token[1:]}/"
    if token.startswith("P") and token[1:].isdigit():
        return f"https://pubmed.ncbi.nlm.nih.gov/{token[1:]}/"
    if token.startswith("D:"):
        return f"https://doi.org/{token[2:]}"
    return token


def _classify_unmapped_reason(source_gene_id: str, source_symbol: str) -> str:
    sym = source_symbol.strip()
    gid = source_gene_id.strip()
    if sym.startswith("unannotated:") or gid.endswith("_at"):
        return "unannotated_microarray_probeset"
    if sym in {
        "BAGE",
        "GAGE2",
        "GAGE2B",
        "GAGE2C",
        "GAGE2D",
        "GAGE3",
        "GAGE4",
        "GAGE5",
        "GAGE6",
        "GAGE7",
        "GAGE8",
        "GAGE12I",
        "PRY2",
    }:
        return "multi_copy_family_locus_unresolved"
    if gid.startswith("ENSG"):
        return "retired_or_non_protein_coding_ensembl_id"
    if (
        any(tag in sym for tag in ("pseudogene", "AS1", "LINC"))
        or sym.endswith("P")
        or sym[-2:-1] == "P"
    ):
        return "pseudogene_or_noncoding_locus"
    return "unreconciled_historical_symbol"


@functools.lru_cache(maxsize=1)
def _build_unmapped_records() -> list[dict]:
    pm = cta_provenance.paper_membership()
    unm = pm[
        pm["source_tag"].isin(cta_literature.NOMINATION_SOURCE_TAGS)
        & (pm["Ensembl_Gene_ID"].isna() | (pm["Ensembl_Gene_ID"].astype(str).str.strip() == ""))
    ]
    unmapped_records: list[dict] = []
    for rec in unm.to_dict("records"):
        src_gid = (
            ""
            if rec["source_gene_id"] != rec["source_gene_id"]
            else str(rec["source_gene_id"]).strip()
        )
        src_sym = (
            ""
            if rec["source_symbol"] != rec["source_symbol"]
            else str(rec["source_symbol"]).strip()
        )
        unmapped_records.append(
            {
                "source_tag": str(rec["source_tag"]),
                "source_gene_id": src_gid or None,
                "source_symbol": src_sym or None,
                "source_biotype": None
                if rec["source_biotype"] != rec["source_biotype"]
                else str(rec["source_biotype"]),
                "mapping_status": str(rec["mapping_status"]),
                "unmapped_reason": _classify_unmapped_reason(src_gid, src_sym),
                "surrogate_paralog_mapping": False,
                "included_in_mapped_2540": False,
                "citation": str(rec["citation"]),
                "doi": str(rec["doi"]),
            }
        )
    return unmapped_records


def _load_target_selection_gene_index() -> dict[str, tuple[str, str, str, str]]:
    raw = files("oncoref").joinpath("data/target-selection.csv.gz").read_bytes()
    text = gzip.decompress(raw).decode("utf-8")
    index: dict[str, tuple[str, str, str, str]] = {}
    for row in csv.DictReader(io.StringIO(text)):
        entity_id = row["entity_id"]
        category = row["category"]
        label = row["protein_group_label"]
        reason = (row.get("decision_reason") or row.get("Unsafe_reasons") or "").strip()
        for gid in json.loads(row["member_gene_ids"]):
            index[str(gid)] = (entity_id, category, label, reason)
    return index


def _collect_external_gene_links() -> tuple[
    dict[str, list[dict]],
    dict[str, list[dict]],
    dict[str, dict],
    dict[str, list[str]],
    dict[str, set[str]],
]:
    gk_by_gene: dict[str, list[dict]] = defaultdict(list)
    for rec in gene_knowledge.findings(include_updates=True).to_dict("records"):
        for gid in rec["gene_ids"]:
            gk_by_gene[str(gid)].append(rec)

    ab_by_gene: dict[str, list[dict]] = defaultdict(list)
    for rec in cta_policy.adjudications().to_dict("records"):
        ab_by_gene[str(rec["Gene ID"])].append(rec)

    ca_by_gene: dict[str, dict] = {}
    for rec in ca_only_review.ca_only_functional_review().to_dict("records"):
        for gid in _parse_member_gene_ids(rec["member_gene_ids"]):
            ca_by_gene[gid] = rec

    # Link clinical TCR-T / ImmTAC regimens strictly by Ensembl gene_id (never by symbol).
    trials_df = tcr_trials.gold_standard()
    linked_products_by_gid: dict[str, set[str]] = defaultdict(set)
    trial_ids_by_gid: dict[str, set[str]] = defaultdict(set)
    for rec in trials_df.to_dict("records"):
        bid = str(rec["benchmark_id"]).strip()
        raw_lpid = rec.get("linked_product_id")
        lpid = "" if pd.isna(raw_lpid) else str(raw_lpid).strip()
        for gid in _parse_member_gene_ids(rec["ensembl_gene_ids"]):
            if bid:
                trial_ids_by_gid[gid].add(bid)
            if lpid:
                linked_products_by_gid[gid].add(lpid)

    for prod in tcr_trials.products().to_dict("records"):
        pid = str(prod["product_id"]).strip()
        for target in prod["targets"]:
            gid = str(target["gene_id"]).strip()
            if pid and pid not in linked_products_by_gid[gid]:
                trial_ids_by_gid[gid].add(pid)

    trial_by_gene = {gid: sorted(ids) for gid, ids in trial_ids_by_gid.items()}

    claims_by_gene: dict[str, set[str]] = defaultdict(set)
    for rec in cta_literature.paper_gene_claims().to_dict("records"):
        claims_by_gene[str(rec["gene_id"])].add(str(rec["source_id"]))

    return gk_by_gene, ab_by_gene, ca_by_gene, trial_by_gene, claims_by_gene


def _unpack_mapped_baseline(
    table: dict,
    *,
    default_reconsideration: str,
) -> list[dict]:
    n = int(table["n"])
    deltas: list[int] = table["gene_id_deltas"]
    source_vocab: list[str] = table["source_vocab"]
    source_masks: list[int] = table["nomination_source_masks"]
    state_vocab: list[list[str]] = table["state_vocab"]
    packed_codes: list[int] = table["packed_codes"]
    hit_counts: list[int] = table["search_result_count"]
    sparse: dict[str, dict[str, object]] = table["sparse"]

    ts_index = _load_target_selection_gene_index()
    gk_by_gene, ab_by_gene, ca_by_gene, trial_by_gene, claims_by_gene = (
        _collect_external_gene_links()
    )

    sym_overrides = sparse.get("symbol", {})
    change_overrides = sparse.get("oct25_change_proposed", {})
    adj_prop_overrides = sparse.get("adjudicated_proposed_category", {})
    boundary_overrides = sparse.get("boundary_flag", {})
    norm_stain_overrides = sparse.get("primary_normal_staining_rows", {})
    vital_mh_overrides = sparse.get("primary_vital_medium_high_rows", {})
    failed_q_overrides = sparse.get("failed_searches", {})
    oct25_url_overrides = sparse.get("oct25_review_urls", {})
    oct25_lim_overrides = sparse.get("oct25_limitations", {})
    oct25_rec_overrides = sparse.get("oct25_reconsideration", {})

    unpacked: list[dict] = []
    gid_acc = 0
    for i in range(n):
        key = str(i)
        gid_acc += deltas[i]
        gid = f"ENSG{gid_acc:011d}"
        entity_id, cur_cat, label, ts_reason = ts_index[gid]
        sym = str(sym_overrides.get(key, label))
        adj_prop_cat = str(adj_prop_overrides.get(key, cur_cat))
        mask = source_masks[i]
        nom_sources = [s for bit, s in enumerate(source_vocab) if mask & (1 << bit)]
        pcode = packed_codes[i]
        oct25_cat, oct25_prop, adj_status, depth = state_vocab[pcode >> 12]
        succ_q = (pcode >> 8) & 0xF
        trunc_q = (pcode >> 4) & 0xF
        zero_q = pcode & 0xF

        gk_items = gk_by_gene.get(gid, [])
        ab_items = ab_by_gene.get(gid, [])
        ca_item = ca_by_gene.get(gid)
        ca_urls = (
            [u.strip() for u in str(ca_item.get("primary_urls") or "").split("|") if u.strip()]
            if ca_item
            else []
        )

        extra_urls = [_expand_compact_url(str(u)) for u in oct25_url_overrides.get(key, [])]  # type: ignore[union-attr]
        reviewed_urls = sorted(
            {str(r["source_url"]) for r in gk_items if r.get("source_url")}
            | set(ca_urls)
            | set(extra_urls)
        )
        limitations = (
            "; ".join(
                dict.fromkeys(str(r["limitations"]) for r in gk_items if r.get("limitations"))
            )
            or str(oct25_lim_overrides.get(key, ""))
            or (str(ca_item.get("adjudication_rationale") or "").strip() if ca_item else "")
        )
        if not limitations and adj_status == "excluded_by_quantitative_normal_screen":
            basis = ts_reason or "Vital/Important normal expression gates"
            limitations = (
                f"Excluded by quantitative normal-tissue expression screen ({basis}); "
                "individual primary-paper review not performed because measured normal "
                "expression already excludes clinical CTA eligibility."
            )

        reconsideration = (
            "; ".join(
                dict.fromkeys(
                    str(r["decision_reason"]) for r in gk_items if r.get("decision_reason")
                )
            )
            or str(oct25_rec_overrides.get(key, ""))
            or default_reconsideration
        )

        row_dict = {
            "gene_id": gid,
            "symbol": sym,
            "entity_id": entity_id,
            "nomination_sources": nom_sources,
            "oct25_category": oct25_cat,
            "oct25_proposed_category": oct25_prop,
            "oct25_change_proposed": bool(change_overrides.get(key, False)),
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
            "boundary_flag": bool(boundary_overrides.get(key, False)),
            "primary_normal_staining_rows": int(norm_stain_overrides.get(key, 0)),  # type: ignore[arg-type]
            "primary_vital_medium_high_rows": int(vital_mh_overrides.get(key, 0)),  # type: ignore[arg-type]
            "successful_searches": succ_q,
            "failed_searches": int(failed_q_overrides.get(key, 0)),  # type: ignore[arg-type]
            "search_result_count": int(hit_counts[i]),
            "truncated_searches": trunc_q,
            "zero_hit_topic_searches": zero_q,
            "limitations_and_controls": limitations,
            "reconsideration_evidence": reconsideration,
        }
        unpacked.append({c: row_dict[c] for c in _MAPPED_COLUMN_ORDER})
    return unpacked


@functools.lru_cache(maxsize=1)
def _packed_payload() -> dict:
    raw = (
        files("oncoref")
        .joinpath("data/species/human/cta-nomination-adjudication-ledger.json.gz")
        .read_bytes()
    )
    payload = json.loads(gzip.decompress(raw).decode("utf-8"))
    if (
        payload.get("schema") != "oncoref.cta-nomination-adjudication-ledger"
        or payload.get("schema_version") != 1
    ):
        raise ValueError("Unsupported CTA nomination adjudication ledger schema")
    return payload


REVIEW_FIELDS = (
    "pending_review_category",
    "pending_review_reason",
    "pending_review_date",
    "pending_review_sources",
)


def annotate_release(frame: pd.DataFrame, species: str) -> pd.DataFrame:
    """Validate released membership and attach dated proposals to exact protein groups."""
    genes = frame.member_gene_ids.map(json.loads).explode()
    category = frame["category"]
    ca = category.isin(["CTA", "Cancer Antigen only"])
    ra = category.isin(["CTA", "Reproductive Antigen only"])
    if (
        not frame.entity_id.is_unique
        or frame.entity_id.isna().any()
        or not genes.is_unique
        or genes.isna().any()
        or not category.isin(
            ["CTA", "Cancer Antigen only", "Reproductive Antigen only", "Other", "Unsafe"]
        ).all()
        or not category.eq(frame.classification.str.split(":").str[0]).all()
        or not ca.eq(frame.is_cancer_antigen).all()
        or not ra.eq(frame.is_reproductive_antigen).all()
        or not (ca & ra).eq(frame.is_cta).all()
        or not (ca | ra).eq(frame.is_target_candidate).all()
    ):
        raise ValueError(f"Inconsistent released protein-group membership for {species}")
    for col in REVIEW_FIELDS:
        frame[col] = ""
    if species == "human":
        by_id = frame.set_index("entity_id").category
        seen = set()
        for review in _packed_payload()["pending_reviews"]:
            eid = review["entity_id"]
            if eid in seen or by_id.get(eid) != review["current_category"]:
                raise ValueError(f"Duplicate or stale pending review for {eid}")
            seen.add(eid)
            frame.loc[frame.entity_id.eq(eid), list(REVIEW_FIELDS)] = [
                review[col] for col in REVIEW_FIELDS
            ]
    return frame


@functools.lru_cache(maxsize=1)
def _load_payload() -> dict:
    payload = _packed_payload().copy()
    default_reconsideration = str(payload.get("default_reconsideration_evidence", ""))
    mapped_raw = payload["mapped_nominations"]
    if isinstance(mapped_raw, list):
        payload["mapped_nominations"] = mapped_raw
    else:
        payload["mapped_nominations"] = _unpack_mapped_baseline(
            mapped_raw,
            default_reconsideration=default_reconsideration,
        )
    return payload


def nomination_completeness_summary() -> dict:
    """Return independent search, full-text access, adjudication, and unmapped metrics."""
    return copy.deepcopy(_load_payload()["summary"])


def nomination_ledger(
    gene: str | None = None,
    *,
    adjudication_status: str | None = None,
    current_category: str | None = None,
) -> pd.DataFrame:
    """Return the 2,540-row mapped CTA nomination adjudication and membership ledger."""
    rows = copy.deepcopy(_load_payload()["mapped_nominations"])
    if gene is not None:
        needle = gene.strip()
        rows = [
            r
            for r in rows
            if r["gene_id"] == needle
            or r["entity_id"] == needle
            or r["symbol"].casefold() == needle.casefold()
        ]
    if adjudication_status is not None:
        rows = [r for r in rows if r["adjudication_status"] == adjudication_status]
    if current_category is not None:
        rows = [r for r in rows if r["current_category"] == current_category]
    return pd.DataFrame(rows, columns=_MAPPED_COLUMN_ORDER if not rows else None)


def unmapped_nominations(source_tag: str | None = None) -> pd.DataFrame:
    """Return unmapped CTA nominations (e.g. BAGE, GAGE2B) outside the 2,540 denominator."""
    rows = copy.deepcopy(_build_unmapped_records())
    if source_tag is not None:
        rows = [r for r in rows if r["source_tag"] == source_tag]
    return pd.DataFrame(rows)


def alias_collisions(alias_or_gene: str | None = None) -> pd.DataFrame:
    """Return explicit symbol/paralog collision guards (e.g. MRP8: ABCC11 vs S100A8)."""
    rows = copy.deepcopy(_load_payload()["alias_collisions"])
    if alias_or_gene is not None:
        needle = alias_or_gene.strip().casefold()
        rows = [
            r
            for r in rows
            if r["alias"].casefold() == needle
            or (r["primary_gene_id"] and r["primary_gene_id"].casefold() == needle)
            or r["primary_symbol"].casefold() == needle
            or any(g.casefold() == needle for g in r["colliding_gene_ids"])
            or any(s.casefold() == needle for s in r["colliding_symbols"])
        ]
    return pd.DataFrame(rows)
