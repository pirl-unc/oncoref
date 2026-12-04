# Licensed under the Apache License, Version 2.0.
"""DoGA canine atlas metadata and categorical supplements; quantitative matrix is pending.

Use ``source()`` to inspect provenance and acquisition status without a download.
Use ``metadata_samples()``, ``tissue_enriched_genes()``, and
``tissue_enriched_promoters()`` to inspect the SHA-256-pinned DoGA supplement
archive while preserving separate gene versus promoter feature scopes and
keeping STRT2 ERCC-normalized signals distinct from transcript TPM.
"""

from __future__ import annotations

import io
import zipfile
from datetime import date, datetime
from pathlib import Path

import pandas as pd

from . import expression_registry as _registry
from . import species_expression as _expression
from .expression_registry import ExpressionSource
from .species_assets import DEFAULT_MAX_BYTES, ensure_asset, species_asset
from .species_expression import ExpressionDataset, _sha256

__all__ = [
    "metadata_samples",
    "read",
    "source",
    "tissue_enriched_genes",
    "tissue_enriched_promoters",
]

_WORKBOOK_MEMBER = "Supplementary Data 1, 4-6.xlsx"


def source() -> ExpressionSource:
    """Return the bundled source record, including its measurement contract."""
    record = _registry.expression_source("doga", species=9615)
    if record is None:
        raise KeyError("Missing bundled canine source: doga")
    return record


def _ensure_doga_archive(
    *,
    offline: bool = False,
    cache_root=None,
    local_overrides=None,
    max_bytes: int = DEFAULT_MAX_BYTES,
) -> tuple[Path, str]:
    src = source()
    asset = species_asset("doga-metadata", species=9615)
    expected = src.expression_contract.content_provenance["metadata"]
    if asset.sha256 != expected:
        raise ValueError("DoGA metadata asset SHA-256 disagrees with source contract")
    path = ensure_asset(
        asset,
        offline=offline,
        cache_root=cache_root,
        local_overrides=local_overrides,
        max_bytes=max_bytes,
    )
    if _sha256(path) != expected:
        raise ValueError("DoGA metadata archive checksum mismatch")
    return path, expected


def _read_doga_sheet(
    sheet_name: str,
    *,
    offline: bool = False,
    cache_root=None,
    local_overrides=None,
    max_bytes: int = DEFAULT_MAX_BYTES,
) -> tuple[list[tuple[object, ...]], str]:
    from openpyxl import load_workbook

    archive_path, digest = _ensure_doga_archive(
        offline=offline,
        cache_root=cache_root,
        local_overrides=local_overrides,
        max_bytes=max_bytes,
    )
    with zipfile.ZipFile(archive_path) as zf:
        if _WORKBOOK_MEMBER not in zf.namelist():
            raise ValueError(f"Missing {_WORKBOOK_MEMBER!r} in DoGA supplement archive")
        wb = load_workbook(io.BytesIO(zf.read(_WORKBOOK_MEMBER)), read_only=True, data_only=True)
        if sheet_name not in wb.sheetnames:
            wb.close()
            raise ValueError(f"Missing sheet {sheet_name!r} in DoGA supplement workbook")
        rows = [
            tuple(row)
            for row in wb[sheet_name].iter_rows(values_only=True)
            if row and any(v is not None and str(v).strip() != "" for v in row)
        ]
        wb.close()
    if len(rows) < 2:
        raise ValueError(f"DoGA sheet {sheet_name!r} contains no data rows")
    return rows, digest


def metadata_samples(
    *,
    offline: bool = False,
    cache_root=None,
    local_overrides=None,
    max_bytes: int = DEFAULT_MAX_BYTES,
) -> pd.DataFrame:
    """Read the 463-library DoGA STRT2 sample and sequencing QC supplement table."""
    rows, digest = _read_doga_sheet(
        "Data 1. Metadata_qc",
        offline=offline,
        cache_root=cache_root,
        local_overrides=local_overrides,
        max_bytes=max_bytes,
    )
    headers = [str(col).strip() for col in rows[0]]
    records = []
    for row in rows[1:]:
        record = {}
        for key, value in zip(headers, row):
            if value is None or str(value).strip() in {"", "NA"}:
                record[key] = None
            elif isinstance(value, datetime):
                record[key] = value.date().isoformat()
            elif isinstance(value, date):
                record[key] = value.isoformat()
            else:
                record[key] = value
        records.append(record)
    frame = pd.DataFrame(records, columns=headers)
    frame.attrs["source_id"] = "doga"
    frame.attrs["taxon_id"] = 9615
    frame.attrs["asset_sha256"] = digest
    return frame


def tissue_enriched_genes(
    *,
    offline: bool = False,
    cache_root=None,
    local_overrides=None,
    max_bytes: int = DEFAULT_MAX_BYTES,
) -> pd.DataFrame:
    """Read DoGA categorical tissue-enriched gene calls (distinct from transcript TPM)."""
    rows, digest = _read_doga_sheet(
        "Data 4.Tissue_enriched_genes",
        offline=offline,
        cache_root=cache_root,
        local_overrides=local_overrides,
        max_bytes=max_bytes,
    )
    if [str(c).strip() for c in rows[0][:3]] != ["Gene name", "Tissue", "Group"]:
        raise ValueError("Unexpected DoGA Data 4 column headers")
    frame = pd.DataFrame(
        [
            {
                "gene_name": str(r[0]).strip(),
                "tissue": str(r[1]).strip(),
                "group": str(r[2]).strip(),
                "feature_level": "gene",
            }
            for r in rows[1:]
        ]
    )
    frame.attrs["source_id"] = "doga"
    frame.attrs["taxon_id"] = 9615
    frame.attrs["feature_level"] = "gene"
    frame.attrs["unit"] = None
    frame.attrs["asset_sha256"] = digest
    return frame


def tissue_enriched_promoters(
    *,
    offline: bool = False,
    cache_root=None,
    local_overrides=None,
    max_bytes: int = DEFAULT_MAX_BYTES,
) -> pd.DataFrame:
    """Read DoGA categorical promoter calls without conflating promoters with isoforms."""
    rows, digest = _read_doga_sheet(
        "Data 5. Tis_enriched_promoters",
        offline=offline,
        cache_root=cache_root,
        local_overrides=local_overrides,
        max_bytes=max_bytes,
    )
    if [str(c).strip() for c in rows[0][:3]] != ["Gene name", "Tissue", "Group"]:
        raise ValueError("Unexpected DoGA Data 5 column headers")
    frame = pd.DataFrame(
        [
            {
                "promoter_or_gene": str(r[0]).strip(),
                "tissue": str(r[1]).strip(),
                "group": str(r[2]).strip(),
                "feature_level": "promoter",
            }
            for r in rows[1:]
        ]
    )
    frame.attrs["source_id"] = "doga"
    frame.attrs["taxon_id"] = 9615
    frame.attrs["feature_level"] = "promoter"
    frame.attrs["unit"] = None
    frame.attrs["asset_sha256"] = digest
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
    """Raises with the recorded integration gap before downloading.

    Assets use the shared verified cache or taxon-qualified local overrides.
    """
    return _expression.read_species_expression(
        "doga",
        species=9615,
        offline=offline,
        cache_root=cache_root,
        local_overrides=local_overrides,
        max_bytes=max_bytes,
        qc=qc,
        cleanup=cleanup,
        normalize=normalize,
    )
