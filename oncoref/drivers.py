# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0

"""Structured entity-level driver spectra.

Diagnosis and molecular status are separate axes. This table records driver
events observed across a cancer entity; it never assigns an event to an
individual sample. Sample-level evidence lives in :mod:`oncoref.samples`.
"""

from __future__ import annotations

import warnings
from functools import lru_cache

import pandas as pd

from .cancer_types import resolve_cancer_type
from .gene_ids import canonical_gene_id, canonical_gene_space, is_ensembl_gene_id
from .load_dataset import _register_derived_cache, get_data

DRIVER_EVIDENCE_SCOPE_KINDS = frozenset({"pan_cancer", "source_cancer_code"})
DRIVER_MIGRATION_STATUSES = frozenset({"migrated", "rejected", "awaiting_source"})


class DriverGeneIdentityWarning(UserWarning):
    """A source driver symbol needs its recorded Ensembl ID to resolve safely."""


@lru_cache(maxsize=1)
def _driver_symbol_index() -> tuple[dict[str, frozenset[str]], dict[str, frozenset[str]]]:
    """Exact and case-folded bundled symbol/alias candidates, without choosing a hit."""
    candidates: dict[str, set[str]] = {}
    for row in canonical_gene_space().itertuples(index=False):
        if pd.notna(row.symbol) and str(row.symbol).strip():
            candidates.setdefault(str(row.symbol).strip(), set()).add(str(row.ensembl_gene_id))
    # Resolve synonym targets against canonical symbols only: alias order must
    # not create chains or let a synonym overwrite an unrelated current symbol.
    canonical = {symbol: frozenset(ids) for symbol, ids in candidates.items()}
    for row in get_data("ncbi-symbol-synonyms", copy=False).itertuples(index=False):
        if pd.notna(row.alias) and pd.notna(row.official_symbol):
            alias = str(row.alias).strip()
            if alias:
                candidates.setdefault(alias, set()).update(canonical.get(row.official_symbol, ()))
    folded: dict[str, set[str]] = {}
    for symbol, ids in candidates.items():
        folded.setdefault(symbol.upper(), set()).update(ids)
    return (
        {symbol: frozenset(ids) for symbol, ids in candidates.items() if ids},
        {symbol: frozenset(ids) for symbol, ids in folded.items() if ids},
    )


def _symbol_gene_ids(symbol: str) -> frozenset[str]:
    symbol = str(symbol).strip()
    exact, folded = _driver_symbol_index()
    return exact.get(symbol) or folded.get(symbol.upper(), frozenset())


def _validate_gene_identities(frame: pd.DataFrame, dataset: str) -> None:
    """Validate source labels against their recorded IDs without changing rows."""
    for row in frame.itertuples(index=False):
        if pd.isna(row.gene_symbol) or not str(row.gene_symbol).strip():
            raise ValueError(f"{dataset} record {row.record_id} is missing its source gene symbol")
        candidates = _symbol_gene_ids(str(row.gene_symbol))
        identity = f"{dataset} record {row.record_id}: {row.gene_symbol}/{row.ensembl_gene_id}"
        if candidates:
            if row.ensembl_gene_id not in candidates:
                raise ValueError(
                    f"{identity} has a symbol/Ensembl mismatch; "
                    f"symbol resolves to {sorted(candidates)}"
                )
            if len(candidates) > 1:
                warnings.warn(
                    f"{identity} has an ambiguous source symbol ({sorted(candidates)}); "
                    "the recorded Ensembl ID disambiguates this row",
                    DriverGeneIdentityWarning,
                    stacklevel=3,
                )
            continue

        aliases = [] if pd.isna(row.aliases) else str(row.aliases).split(";")
        resolved_aliases = {
            alias.strip(): _symbol_gene_ids(alias) for alias in aliases if alias.strip()
        }
        matching = [alias for alias, ids in resolved_aliases.items() if row.ensembl_gene_id in ids]
        detail = (
            "; ".join(
                f"{alias} -> {', '.join(sorted(ids)) or 'unresolved'}"
                for alias, ids in resolved_aliases.items()
            )
            or "no aliases"
        )
        if not matching:
            raise ValueError(
                f"{identity} has a symbol/Ensembl mismatch; source symbol is unresolved "
                f"and no recorded alias supports this Ensembl ID ({detail})"
            )
        warnings.warn(
            f"{identity} has an unresolved source symbol; validated using recorded "
            f"alias(es) {', '.join(matching)} and the recorded Ensembl ID. "
            f"All alias candidates: {detail}. Source identifiers are preserved",
            DriverGeneIdentityWarning,
            stacklevel=3,
        )


def _require_columns(frame: pd.DataFrame, dataset: str, required: set[str]) -> None:
    missing = sorted(required - set(frame.columns))
    if missing:
        raise ValueError(f"{dataset} is missing required columns: {missing}")


@lru_cache(maxsize=1)
def _driver_gene_evidence_frame() -> pd.DataFrame:
    dataset = "driver-gene-evidence"
    frame = get_data(dataset, copy=False)
    _require_columns(
        frame,
        dataset,
        {
            "record_id",
            "gene_symbol",
            "aliases",
            "ensembl_gene_id",
            "scope_kind",
            "source_scope",
            "source_record_key",
            "pmid",
            "source_locator",
            "source_file_sha256",
        },
    )
    if frame["record_id"].duplicated().any():
        raise ValueError(f"{dataset} contains duplicate record_id values")
    if frame["source_record_key"].duplicated().any():
        raise ValueError(f"{dataset} contains duplicate source_record_key values")
    invalid_scopes = sorted(set(frame["scope_kind"].astype(str)) - DRIVER_EVIDENCE_SCOPE_KINDS)
    if invalid_scopes:
        raise ValueError(f"{dataset} contains invalid scope_kind values: {invalid_scopes}")
    _validate_gene_identities(frame, dataset)
    return frame


@lru_cache(maxsize=1)
def _driver_variant_evidence_frame() -> pd.DataFrame:
    dataset = "driver-variant-evidence"
    frame = get_data(dataset, copy=False)
    _require_columns(
        frame,
        dataset,
        {
            "record_id",
            "gene_symbol",
            "aliases",
            "ensembl_gene_id",
            "ensembl_transcript_id",
            "protein_change",
            "variant_notation",
            "scope_kind",
            "source_scope",
            "pmid",
            "source_locator",
            "source_file_sha256",
        },
    )
    if frame["record_id"].duplicated().any():
        raise ValueError(f"{dataset} contains duplicate record_id values")
    key = ["ensembl_gene_id", "ensembl_transcript_id", "protein_change"]
    if frame.duplicated(key).any():
        raise ValueError(f"{dataset} contains duplicate gene/transcript/protein-change keys")
    if not frame["ensembl_transcript_id"].astype(str).str.fullmatch(r"ENST\d+").all():
        raise ValueError(f"{dataset} contains a malformed Ensembl transcript ID")
    if not frame["protein_change"].astype(str).str.fullmatch(r"p\.[A-Z*][A-Za-z0-9_*?=]+").all():
        raise ValueError(f"{dataset} contains non-normalized protein-change notation")
    _validate_gene_identities(frame, dataset)
    return frame


@lru_cache(maxsize=2)
def _driver_source_symbol_index(
    dataset: str,
) -> tuple[dict[str, frozenset[str]], dict[str, frozenset[str]]]:
    frame = (
        _driver_gene_evidence_frame()
        if dataset == "driver-gene-evidence"
        else _driver_variant_evidence_frame()
    )
    exact: dict[str, set[str]] = {}
    folded: dict[str, set[str]] = {}
    for row in frame.itertuples(index=False):
        aliases = [] if pd.isna(row.aliases) else str(row.aliases).split(";")
        for symbol in [row.gene_symbol, *aliases]:
            symbol = str(symbol).strip()
            if symbol:
                exact.setdefault(symbol, set()).add(str(row.ensembl_gene_id))
                folded.setdefault(symbol.upper(), set()).add(str(row.ensembl_gene_id))
    return (
        {symbol: frozenset(ids) for symbol, ids in exact.items()},
        {symbol: frozenset(ids) for symbol, ids in folded.items()},
    )


_register_derived_cache(_driver_symbol_index.cache_clear)
_register_derived_cache(_driver_source_symbol_index.cache_clear)
_register_derived_cache(_driver_gene_evidence_frame.cache_clear)
_register_derived_cache(_driver_variant_evidence_frame.cache_clear)


def driver_gene_evidence_df() -> pd.DataFrame:
    """Source-anchored cancer-driver gene evidence as a defensive copy.

    Rows preserve Bailey et al. Table S1's source cancer scope, Ensembl release
    92 gene identity, driver role, decision, and frequencies. ``scope_kind``
    distinguishes the source's pan-cancer rows from its cancer-code-scoped rows;
    it does not invent an oncoref cancer entity.

    Validation uses the bundled gene reference, without the genome extra. A
    retired source symbol is accepted only when a recorded alias supports its
    recorded Ensembl ID, with :class:`DriverGeneIdentityWarning` on first load.
    All source identifiers and aliases remain unchanged.
    """
    return _driver_gene_evidence_frame().copy()


def driver_variant_evidence_df() -> pd.DataFrame:
    """Source-anchored recurrent driver variants as a defensive copy.

    These are Bailey et al. Table S4's pan-cancer records. Each row preserves
    the Ensembl release 92 gene/transcript identifiers and normalized HGVS
    protein notation, without assigning a context-free variant to a cancer type.
    Symbol validation and warnings follow :func:`driver_gene_evidence_df`.
    """
    return _driver_variant_evidence_frame().copy()


def _filter_gene(frame: pd.DataFrame, gene: str | None, *, dataset: str) -> pd.DataFrame:
    if gene is None:
        return frame
    query = str(gene).strip()
    if is_ensembl_gene_id(query) or query.isdigit():
        ensembl_id = canonical_gene_id(query)
        if ensembl_id is None:
            return frame.iloc[0:0]
        return frame.loc[frame["ensembl_gene_id"].eq(ensembl_id)]

    # Source labels/aliases are scoped to these validated records. Do not add
    # them to the global synonym map: CBWD3, for example, is shared in NCBI.
    exact, folded = _driver_symbol_index()
    source_exact, source_folded = _driver_source_symbol_index(dataset)
    exact_hits = exact.get(query, frozenset()) | source_exact.get(query, frozenset())
    folded_hits = folded.get(query.upper(), frozenset()) | source_folded.get(
        query.upper(), frozenset()
    )
    candidates = exact_hits or folded_hits
    if len(candidates) > 1:
        raise ValueError(
            f"Ambiguous driver gene symbol {gene!r}: {sorted(candidates)}; use an Ensembl gene ID"
        )
    if not candidates:
        return frame.iloc[0:0]
    ensembl_id = next(iter(candidates))
    return frame.loc[frame["ensembl_gene_id"].eq(ensembl_id)]


def _resolved_driver_cancer_codes(frame: pd.DataFrame) -> pd.Series:
    """Resolve ``source_cancer_code`` rows to canonical ``cancer_code`` (``pd.NA`` for pan-cancer/unmapped)."""
    values = []
    for kind, scope in zip(frame["scope_kind"], frame["source_scope"]):
        if str(kind) != "source_cancer_code":
            values.append(pd.NA)
            continue
        code = resolve_cancer_type(str(scope).strip(), strict=False)
        values.append(code if code is not None else pd.NA)
    return pd.Series(values, index=frame.index, dtype="string")


def driver_cancer_codes() -> tuple[str, ...]:
    """Sorted canonical cancer codes represented in ``driver_gene_evidence_df()``."""
    resolved = _resolved_driver_cancer_codes(_driver_gene_evidence_frame()).dropna()
    return tuple(sorted(set(resolved.astype(str))))


def driver_gene_evidence(
    gene: str | None = None,
    *,
    source_scope: str | None = None,
    cancer_code: str | None = None,
    include_cancer_code: bool = False,
) -> pd.DataFrame:
    """Driver-gene evidence filtered by gene, source-native scope, and/or canonical ``cancer_code``."""
    frame = _filter_gene(_driver_gene_evidence_frame(), gene, dataset="driver-gene-evidence")
    if source_scope is not None:
        frame = frame.loc[
            frame["source_scope"].astype(str).str.upper().eq(str(source_scope).strip().upper())
        ]
    if cancer_code is not None:
        target = resolve_cancer_type(cancer_code)
        resolved = _resolved_driver_cancer_codes(frame)
        frame = frame.loc[resolved.eq(target)]
    out = frame.reset_index(drop=True).copy()
    if include_cancer_code:
        out["cancer_code"] = _resolved_driver_cancer_codes(out)
    return out


def driver_variant_evidence(
    gene: str | None = None, *, protein_change: str | None = None
) -> pd.DataFrame:
    """Pan-cancer recurrent-driver evidence filtered by gene/protein change."""
    frame = _filter_gene(_driver_variant_evidence_frame(), gene, dataset="driver-variant-evidence")
    if protein_change is not None:
        frame = frame.loc[frame["protein_change"].eq(str(protein_change).strip())]
    return frame.reset_index(drop=True).copy()


def driver_legacy_migration_audit_df(dataset: str | None = None) -> pd.DataFrame:
    """Disposition of every frozen driver row in its canonical evidence table.

    ``migration_status`` is one of ``migrated``, ``rejected``, or
    ``awaiting_source``. The current pinned snapshots are byte-identical to the
    documented OpenVax exports, so all rows have a publication-anchored
    destination. The audit is computed from the shipped legacy and canonical
    tables, making future drift visible instead of silently dropping a row.
    """
    accepted = {"cancer-driver-genes", "cancer-driver-variants"}
    if dataset is not None and dataset not in accepted:
        raise ValueError(f"dataset must be one of {sorted(accepted)}")

    specs = (
        (
            "cancer-driver-genes",
            "driver-gene-evidence",
            "bailey2018-s1-",
            "KEY",
            _driver_gene_evidence_frame(),
        ),
        (
            "cancer-driver-variants",
            "driver-variant-evidence",
            "bailey2018-s4-",
            None,
            _driver_variant_evidence_frame(),
        ),
    )
    audit_rows = []
    for legacy_name, destination_name, prefix, key_column, destination in specs:
        if dataset is not None and legacy_name != dataset:
            continue
        legacy = get_data(legacy_name, copy=False)
        destinations = destination.set_index("record_id", drop=False)
        for position, row in enumerate(legacy.itertuples(index=False), start=1):
            record_id = f"{prefix}{position:04d}"
            if key_column is not None:
                legacy_key = str(getattr(row, key_column))
            else:
                legacy_key = "|".join(
                    (
                        str(row.Ensembl_Gene_ID),
                        str(row.Ensembl_Transcript_ID),
                        str(row.Mutation),
                    )
                )
            migrated = record_id in destinations.index
            destination_row = destinations.loc[record_id] if migrated else None
            if destination_row is not None and legacy_name == "cancer-driver-genes":
                observed = (
                    str(destination_row["gene_symbol"]),
                    str(destination_row["ensembl_gene_id"]),
                    str(destination_row["source_scope"]),
                    str(destination_row["source_record_key"]),
                )
                expected = (
                    str(row.Symbol),
                    str(row.Ensembl_Gene_ID),
                    str(row.Cancer),
                    str(row.KEY),
                )
                if observed != expected:
                    raise ValueError(
                        f"{destination_name} record {record_id} does not match its legacy row"
                    )
            elif destination_row is not None:
                observed = (
                    str(destination_row["gene_symbol"]),
                    str(destination_row["ensembl_gene_id"]),
                    str(destination_row["ensembl_transcript_id"]),
                    str(destination_row["protein_change"]),
                )
                expected = (
                    str(row.Symbol),
                    str(row.Ensembl_Gene_ID),
                    str(row.Ensembl_Transcript_ID),
                    str(row.Mutation),
                )
                if observed != expected:
                    raise ValueError(
                        f"{destination_name} record {record_id} does not match its legacy row"
                    )
            audit_rows.append(
                {
                    "legacy_dataset": legacy_name,
                    "legacy_row_number": position,
                    "legacy_key": legacy_key,
                    "migration_status": "migrated" if migrated else "awaiting_source",
                    "destination_dataset": destination_name if migrated else "",
                    "destination_record_id": record_id if migrated else "",
                    "source": destination_row["pmid"] if destination_row is not None else "",
                    "source_locator": (
                        destination_row["source_locator"] if destination_row is not None else ""
                    ),
                    "reason": (
                        "source-identical pinned row with publication locator"
                        if migrated
                        else "no source-anchored destination row"
                    ),
                }
            )
    return pd.DataFrame(audit_rows)


def driver_legacy_migration_summary() -> pd.DataFrame:
    """Per-table counts for all driver migration disposition states."""
    audit = driver_legacy_migration_audit_df()
    counts = (
        audit.groupby(["legacy_dataset", "migration_status"])
        .size()
        .unstack(fill_value=0)
        .reindex(columns=sorted(DRIVER_MIGRATION_STATUSES), fill_value=0)
    )
    counts.insert(0, "total", counts.sum(axis=1))
    return counts.reset_index()


def cancer_driver_spectrum_df() -> pd.DataFrame:
    """All entity-driver relationships as a defensive dataframe copy.

    Each row is one observed event or explicitly unresolved group. Counts are
    study-level evidence and may overlap when two drivers co-occur in a case.
    """
    return get_data("cancer-entity-driver-spectrum").copy()


def cancer_driver_spectrum(cancer_type: str) -> pd.DataFrame:
    """Driver-spectrum rows for one alias-resolved cancer entity."""
    code = resolve_cancer_type(cancer_type)
    return (
        cancer_driver_spectrum_df()
        .loc[lambda df: df["cancer_code"].eq(code)]
        .reset_index(drop=True)
    )


def observed_driver_events(
    cancer_type: str, *, include_unresolved: bool = False
) -> tuple[str, ...]:
    """Distinct published driver events for an entity, preserving table order.

    ``include_unresolved=True`` also returns the explicit molecularly unresolved
    state. The result describes an entity spectrum, not a diagnosis requirement.
    """
    rows = cancer_driver_spectrum(cancer_type)
    if not include_unresolved:
        rows = rows.loc[~rows["driver_class"].eq("unresolved")]
    return tuple(dict.fromkeys(rows["driver_event"].dropna().astype(str)))
