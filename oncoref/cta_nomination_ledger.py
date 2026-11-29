# Licensed under the Apache License, Version 2.0.
"""2,540-gene CTA nomination adjudication ledger, unmapped nominations, and alias guards (#638).

Preserves search completeness, full-text review depth, and individual primary-paper
adjudication completion as separate, independently measurable quantities; retains
original Oct-25, Oct-25 proposed, and current versioned memberships side by side;
and keeps unmapped historical nominations (such as BAGE and GAGE2B) strictly outside
the 2,540 mapped-gene denominator without surrogate paralog mapping.
"""

from __future__ import annotations

import copy
import functools
import gzip
import json
from importlib.resources import files

import pandas as pd

__all__ = [
    "alias_collisions",
    "nomination_completeness_summary",
    "nomination_ledger",
    "unmapped_nominations",
]


@functools.lru_cache(maxsize=1)
def _load_payload() -> dict:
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
    return pd.DataFrame(rows)


def unmapped_nominations(source_tag: str | None = None) -> pd.DataFrame:
    """Return unmapped CTA nominations (e.g. BAGE, GAGE2B) outside the 2,540 denominator."""
    rows = copy.deepcopy(_load_payload()["unmapped_nominations"])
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
