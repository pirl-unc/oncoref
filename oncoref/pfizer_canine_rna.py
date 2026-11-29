# Licensed under the Apache License, Version 2.0.
"""Pfizer canine RNA source metadata; native canine matrix reconciliation is pending.

Use ``source()`` to inspect provenance and acquisition status without a download,
and ``series_metadata()`` to parse the SHA-256-pinned GEO GSE325523 series record
(which documents the multi-species batch structure and humanized-Entrez supplements).
"""

from __future__ import annotations

from . import expression_registry as _registry
from . import species_expression as _expression
from .expression_registry import ExpressionSource
from .species_assets import DEFAULT_MAX_BYTES, ensure_asset, species_asset
from .species_expression import ExpressionDataset, parse_geo_series_metadata

__all__ = ["read", "series_metadata", "source"]


def source() -> ExpressionSource:
    """Return the bundled source record, including its measurement contract."""
    record = _registry.expression_source("pfizer-dog-rna", species=9615)
    if record is None:
        raise KeyError("Missing bundled canine source: pfizer-dog-rna")
    return record


def series_metadata(
    *,
    offline: bool = False,
    cache_root=None,
    local_overrides=None,
    max_bytes: int = DEFAULT_MAX_BYTES,
) -> dict:
    """Parse the SHA-256-pinned GEO GSE325523 series record for pfizer-dog-rna."""
    src = source()
    asset = species_asset("pfizer-dog-rna-metadata", species=9615)
    expected = src.expression_contract.content_provenance["metadata"]
    if asset.sha256 != expected:
        raise ValueError("pfizer-dog-rna metadata asset SHA-256 disagrees with contract")
    path = ensure_asset(
        asset,
        offline=offline,
        cache_root=cache_root,
        local_overrides=local_overrides,
        max_bytes=max_bytes,
    )
    return parse_geo_series_metadata(path, expected_sha256=expected)


def read(
    *,
    offline: bool = False,
    cache_root=None,
    local_overrides=None,
    max_bytes: int = DEFAULT_MAX_BYTES,
    qc=None,
    cleanup=None,
    normalize: str | None = None,
) -> ExpressionDataset:
    """Raises with the recorded integration gap before downloading.

    Assets use the shared verified cache or taxon-qualified local overrides.
    """
    return _expression.read_species_expression(
        "pfizer-dog-rna",
        species=9615,
        offline=offline,
        cache_root=cache_root,
        local_overrides=local_overrides,
        max_bytes=max_bytes,
        qc=qc,
        cleanup=cleanup,
        normalize=normalize,
    )
