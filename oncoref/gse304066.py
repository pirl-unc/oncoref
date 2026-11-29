# Licensed under the Apache License, Version 2.0.
"""GSE304066 canine osteosarcoma metadata, 26-dog sample audit, and RSEM provenance.

Use ``source()``, ``provenance_audit()``, and ``reconciled_samples()`` without any
network download to inspect the 26 reconciled COTC-030 primary osteosarcoma dogs
and the RSEM v1.3.1 ``expected_count`` versus FPKM/raw-count metadata conflict.
Use ``series_metadata()`` to parse the SHA-256-pinned GEO series record.
"""

from __future__ import annotations

import copy
import gzip
import json
from importlib.resources import files

import pandas as pd

from . import expression_registry as _registry
from . import species_expression as _expression
from .expression_registry import ExpressionSource
from .species_assets import DEFAULT_MAX_BYTES, ensure_asset, species_asset
from .species_expression import ExpressionDataset, parse_geo_series_metadata

__all__ = [
    "provenance_audit",
    "read",
    "reconciled_samples",
    "series_metadata",
    "source",
]


def source() -> ExpressionSource:
    """Return the bundled source record, including its measurement contract."""
    record = _registry.expression_source("gse304066-osteosarcoma", species=9615)
    if record is None:
        raise KeyError("Missing bundled canine source: gse304066-osteosarcoma")
    return record


def series_metadata(
    *,
    offline: bool = False,
    cache_root=None,
    local_overrides=None,
    max_bytes: int = DEFAULT_MAX_BYTES,
) -> dict:
    """Parse the SHA-256-pinned GEO GSE304066 series record."""
    src = source()
    asset = species_asset("gse304066-osteosarcoma-metadata", species=9615)
    expected = src.expression_contract.content_provenance["metadata"]
    if asset.sha256 != expected:
        raise ValueError("gse304066 metadata asset SHA-256 disagrees with contract")
    path = ensure_asset(
        asset,
        offline=offline,
        cache_root=cache_root,
        local_overrides=local_overrides,
        max_bytes=max_bytes,
    )
    return parse_geo_series_metadata(path, expected_sha256=expected)


def provenance_audit() -> dict:
    """Return the packaged SHA-256-backed RSEM/FPKM provenance and 26-dog audit."""
    raw = (
        files("oncoref")
        .joinpath("data/species/dog/gse304066-osteosarcoma-audit.json.gz")
        .read_bytes()
    )
    payload = json.loads(gzip.decompress(raw).decode("utf-8"))
    return copy.deepcopy(payload)


def reconciled_samples() -> pd.DataFrame:
    """Return the 26 reconciled independent COTC-030 osteosarcoma dogs (no download)."""
    audit = provenance_audit()
    frame = pd.DataFrame(audit["samples"])
    frame.attrs["source_id"] = audit["source_id"]
    frame.attrs["accession"] = audit["accession"]
    frame.attrs["independent_dogs"] = audit["quantification_audit"]["independent_dogs"]
    frame.attrs["inferred_native_quantity"] = audit["quantification_audit"][
        "inferred_native_quantity"
    ]
    return frame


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
    """Raises with the recorded provenance conflict before downloading.

    Assets use the shared verified cache or taxon-qualified local overrides.
    """
    return _expression.read_species_expression(
        "gse304066-osteosarcoma",
        species=9615,
        offline=offline,
        cache_root=cache_root,
        local_overrides=local_overrides,
        max_bytes=max_bytes,
        qc=qc,
        cleanup=cleanup,
        normalize=normalize,
    )
