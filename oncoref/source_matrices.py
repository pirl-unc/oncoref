# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Raw per-sample TPM matrices, fetched **per cohort**.

These are the rawest cohort expression — the build inputs every derived artifact
(percentiles, exemplars, within-sample, proteoform sums, CTA regen) is computed
from. They total ~21 GB across 130 cohorts, so each cohort's matrix is an
individually fetchable release asset: pull only the cohorts you need rather than
one monolithic blob.

    from oncoref import source_matrices as sm
    sm.available_cohorts()            # the 130 cohorts with a per-sample matrix
    sm.ensure("LUAD")                 # download LUAD's matrix -> Path
    pd.read_parquet(sm.ensure("LUAD"))

A shipped registry (``source-matrices.csv``: cancer_code, source_cohort,
n_samples, source_matrix_version) lists what's available without any download.
Each cohort is pinned to the release that contains its exact matrix, so correcting
one cohort does not require copying every unchanged multi-gigabyte asset into a
new release. Cache layout:

    ~/.cache/oncoref/source-matrices/v<cohort source_matrix_version>/<CODE>.parquet
"""

from __future__ import annotations

import inspect
import re
import shutil
import tempfile
import time
import urllib.error
import urllib.request
from dataclasses import dataclass
from functools import lru_cache
from http.client import HTTPException
from pathlib import Path
from typing import Any

import datacache
import pandas as pd
from filelock import FileLock

from . import _downloads
from .cancer_types import resolve_cancer_type
from .load_dataset import get_data
from .version import SOURCE_MATRIX_VERSION

#: The newest per-cohort source-matrix release. Individual cohorts remain pinned by
#: ``source-matrices.csv`` to the release containing their exact matrix.
GITHUB_REPO = "pirl-unc/oncoref"
RELEASE_TAG = f"source-v{SOURCE_MATRIX_VERSION}"

#: Env var overriding the per-cohort cache root.
CACHE_DIR_ENV_VAR = "CANCERDATA_SOURCE_MATRICES"

# The named Treehouse PolyA cohorts are filtered or annotated views of one
# physical compendium matrix. A sample present in two views is the same vector.
_TREEHOUSE_POLYA_SAMPLE_NAMESPACE = "TREEHOUSE_POLYA_25_01"

#: Published upstream source matrices whose exported gene tables omit technical-RNA
#: rows (leaving the 9% technical compartment unfilled while preserving 75% biological
#: and 16% ribosomal compartments cleanly).
PARTIAL_TECHNICAL_COMPARTMENT_COHORTS: dict[str, str] = {
    "SCLC": (
        "sclc_ucologne_2015 upstream expression table omits the 9% other-technical RNA "
        "compartment in 81 samples; biological (75%) and ribosomal (16%) clean-TPM "
        "compartments remain intact"
    ),
}


def partial_technical_compartment_cohorts() -> dict[str, str]:
    """Audited cohorts whose upstream raw matrix omits technical-compartment rows."""
    return dict(PARTIAL_TECHNICAL_COMPARTMENT_COHORTS)


class SourceMatrixError(RuntimeError):
    """Unknown cohort or per-cohort download failure."""


@dataclass(frozen=True)
class SelectedSourceMatrix:
    """One published matrix returned by a source-ID resolution."""

    cancer_code: str
    source_cohort: str
    n_samples: int


@dataclass(frozen=True)
class SourceMatrixResolution:
    """How an expression source maps to currently selected published matrices."""

    source_id: str
    resolution_method: str
    matrices: tuple[SelectedSourceMatrix, ...]
    availability_reason: str | None = None

    @property
    def codes(self) -> tuple[str, ...]:
        """Selected cancer codes, in the source registry's declared order."""
        return tuple(matrix.cancer_code for matrix in self.matrices)


REGENERATION_AUDIT_COLUMNS = (
    "cancer_code",
    "source_cohort",
    "source_id",
    "builder",
    "builder_args",
    "external_build_exemption",
    "status",
)


@lru_cache(maxsize=1)
def registry() -> pd.DataFrame:
    """The per-cohort registry (``cancer_code``, ``source_cohort``, ``n_samples``)
    — every cohort with a raw per-sample matrix. Defensive copy."""
    return get_data("source-matrices").copy()


def available_cohorts() -> list[str]:
    """Cancer codes that have a per-sample matrix (sorted)."""
    return sorted(registry()["cancer_code"].astype(str))


def _registry_index() -> dict[str, dict]:
    return {str(r["cancer_code"]): r for r in registry().to_dict("records")}


def _resolve(code: str) -> str:
    resolved = resolve_cancer_type(code, strict=False) or code
    if resolved not in _registry_index():
        raise SourceMatrixError(
            f"no per-sample matrix for {code!r}; see source_matrices.available_cohorts()"
        )
    return resolved


def cohort_info(code: str) -> dict:
    """Registry row for a cohort (``source_cohort``, ``n_samples``)."""
    row = _registry_index()[_resolve(code)]
    return {
        "cancer_code": str(row["cancer_code"]),
        "source_cohort": str(row["source_cohort"]),
        "n_samples": int(row["n_samples"]),
    }


def source_matrix_version(code: str) -> str:
    """Exact raw-matrix release version selected for ``code``."""
    return str(_registry_index()[_resolve(code)]["source_matrix_version"])


def _selected_matrices_for_codes(codes: tuple[str, ...]) -> tuple[SelectedSourceMatrix, ...]:
    selected_by_code = _registry_index()
    matrices = []
    for declared_code in codes:
        code = resolve_cancer_type(declared_code, strict=False) or declared_code
        row = selected_by_code.get(code)
        if row is None:
            continue
        matrices.append(
            SelectedSourceMatrix(
                cancer_code=code,
                source_cohort=str(row["source_cohort"]),
                n_samples=int(row["n_samples"]),
            )
        )
    return tuple(matrices)


def resolution_for_source(source_id: str) -> SourceMatrixResolution:
    """Resolve an acquisition source to its selected published matrices.

    An exact match requires both a declared cancer code and the same physical
    ``source_cohort``. If no exact match exists, the source's declared cancer
    codes are resolved to the matrices currently selected for those codes. The
    latter is a routing result, not a provenance rewrite: each returned matrix
    retains its actual ``source_cohort``.

    Unknown source IDs raise :class:`SourceMatrixError`. A known source with no
    selected matrix returns ``resolution_method="unavailable"`` and a stable
    ``availability_reason``.
    """
    from .expression_registry import expression_source

    source = expression_source(source_id)
    if source is None:
        raise SourceMatrixError(f"unknown expression source {source_id!r}")

    selected = _selected_matrices_for_codes(source.cancer_codes)
    physical_matches = tuple(
        matrix for matrix in selected if matrix.source_cohort == source.source_cohort
    )
    if physical_matches:
        return SourceMatrixResolution(
            source_id=source_id,
            resolution_method="physical_source",
            matrices=physical_matches,
        )
    if selected:
        return SourceMatrixResolution(
            source_id=source_id,
            resolution_method="declared_cancer_code",
            matrices=selected,
        )
    return SourceMatrixResolution(
        source_id=source_id,
        resolution_method="unavailable",
        matrices=(),
        availability_reason="no_selected_matrix_for_declared_cancer_codes",
    )


def codes_for_source(source_id: str) -> list[str]:
    """Cancer codes with selected matrices for an expression source ID.

    Use :func:`resolution_for_source` when the caller must distinguish an exact
    physical-source match from routing through the source's declared codes.
    """
    return list(resolution_for_source(source_id).codes)


def source_matrix_regeneration_audit(
    project_root: str | Path | None = None,
) -> pd.DataFrame:
    """Audit exact build ownership for every published source matrix.

    Ownership is physical-source specific: both ``cancer_code`` and
    ``source_cohort`` must match one expression-registry entry. An owner must
    declare exactly one of:

    - an existing repository-relative ``builder`` script; or
    - a nonempty ``external_build_exemption`` explaining why public
      regeneration is impossible.

    ``project_root`` defaults to the source checkout root containing
    ``oncoref/`` and ``scripts/``. Passing it explicitly is useful when auditing
    an unpacked source distribution.
    """
    from .expression_registry import expression_source_registry_entries

    root = (
        Path(project_root).expanduser().resolve()
        if project_root is not None
        else Path(__file__).resolve().parents[1]
    )
    entries = expression_source_registry_entries()
    rows = []
    for matrix in registry().itertuples(index=False):
        cancer_code = str(matrix.cancer_code)
        source_cohort = str(matrix.source_cohort)
        candidates = [
            entry
            for entry in entries
            if cancer_code in {str(code) for code in entry.get("cancer_codes", ())}
            and str(entry.get("source_cohort") or "") == source_cohort
        ]
        owners = [
            entry
            for entry in candidates
            if str(entry.get("builder") or "").strip()
            or str(entry.get("external_build_exemption") or "").strip()
        ]

        source_id = ""
        builder = ""
        builder_args = ""
        exemption = ""
        if not owners:
            status = "missing_owner"
        elif len(owners) > 1:
            source_id = ";".join(sorted(str(entry["id"]) for entry in owners))
            status = "ambiguous_owner"
        else:
            owner = owners[0]
            source_id = str(owner["id"])
            builder = str(owner.get("builder") or "").strip()
            raw_builder_args = owner.get("builder_args") or ()
            if isinstance(raw_builder_args, str):
                builder_args = raw_builder_args
            else:
                builder_args = " ".join(str(arg) for arg in raw_builder_args)
            exemption = str(owner.get("external_build_exemption") or "").strip()
            if builder and exemption:
                status = "invalid_owner"
            elif exemption:
                status = "external_build_exemption"
            elif not builder:
                status = "missing_owner"
            else:
                builder_path = (root / builder).resolve()
                try:
                    builder_path.relative_to(root)
                except ValueError:
                    status = "invalid_builder_path"
                else:
                    status = (
                        "executable_builder" if builder_path.is_file() else "missing_builder_script"
                    )

        rows.append(
            {
                "cancer_code": cancer_code,
                "source_cohort": source_cohort,
                "source_id": source_id,
                "builder": builder,
                "builder_args": builder_args,
                "external_build_exemption": exemption,
                "status": status,
            }
        )
    return pd.DataFrame(rows, columns=REGENERATION_AUDIT_COLUMNS)


def validate_source_matrix_regeneration(
    project_root: str | Path | None = None,
) -> pd.DataFrame:
    """Return the regeneration audit or raise for missing/ambiguous ownership."""
    audit = source_matrix_regeneration_audit(project_root)
    acceptable = {"executable_builder", "external_build_exemption"}
    invalid = audit.loc[~audit["status"].isin(acceptable)]
    if not invalid.empty:
        details = ", ".join(
            f"{row.cancer_code}/{row.source_cohort}: {row.status}"
            for row in invalid.itertuples(index=False)
        )
        raise SourceMatrixError(f"source-matrix regeneration ownership is incomplete: {details}")
    return audit


def source_sample_namespace(source_cohort: str) -> str:
    """Stable namespace for physical sample identity across derived cohorts.

    Treehouse PolyA selection cohorts all originate from one compendium matrix,
    so their identical sample IDs must group together. Other sources keep their
    exact cohort name as the namespace.
    """
    source_cohort = str(source_cohort)
    if source_cohort == _TREEHOUSE_POLYA_SAMPLE_NAMESPACE or source_cohort.startswith(
        f"{_TREEHOUSE_POLYA_SAMPLE_NAMESPACE}_"
    ):
        return _TREEHOUSE_POLYA_SAMPLE_NAMESPACE
    return source_cohort


def cache_root() -> Path:
    """Base source-matrix cache root without creating directories."""
    return _downloads.resolve_cache_subdir("source-matrices", envkeys=(CACHE_DIR_ENV_VAR,))


def cache_dir(*, version: str = SOURCE_MATRIX_VERSION) -> Path:
    """Source-matrix cache directory for ``version`` (created on demand)."""
    out = cache_root() / f"v{version}"
    out.mkdir(parents=True, exist_ok=True)
    return out


def resolve_version(code: str, version: str | None = None) -> str:
    """Resolve the default cohort release or an explicit historical release.

    Historical release availability is checked by the download endpoint; an
    unavailable version never falls back to the current matrix. Version labels
    describe OncoRef matrix builds, separately from upstream study accessions.
    """
    current = source_matrix_version(code)
    if version is None or version == "latest":
        return current
    value = version.removeprefix("v")
    if not re.fullmatch(r"[0-9]+(?:\.[0-9]+){2}", value):
        raise SourceMatrixError(f"Invalid matrix release {version!r}; use a numeric X.Y.Z release")
    return value


def local_path(code: str, version: str | None = None) -> Path:
    """Expected cache path for a cohort's matrix (may not exist yet)."""
    resolved = _resolve(code)
    return cache_dir(version=resolve_version(resolved, version)) / f"{resolved}.parquet"


def is_cached(code: str, version: str | None = None) -> bool:
    return local_path(code, version).exists()


def release_url(code: str, version: str | None = None) -> str:
    resolved = _resolve(code)
    release_tag = f"source-v{resolve_version(resolved, version)}"
    return (
        f"https://github.com/{GITHUB_REPO}/releases/download/"
        f"{release_tag}/{resolved}_per_sample_tpm.parquet"
    )


def fetch(
    code: str, *, version: str | None = None, force: bool = False, verbose: bool = True
) -> Path:
    """Download one cohort's per-sample matrix into the cache. Returns the path.

    Concurrent cold callers share one download, locked per cohort/version path.
    Each explicit ``force=True`` call refreshes the file, even after waiting for
    another writer. A failed refresh leaves the previous matrix intact.
    """
    dest = local_path(code, version)
    label = f"per-sample matrix {dest.stem}"
    if dest.parent.name.startswith("v"):
        label += f" ({dest.parent.name})"
    if dest.exists() and not force:
        _downloads.report_cached(label, dest, verbose=verbose)
        return dest
    url = release_url(code, version)
    safe_url = datacache.redact_url(url)
    if _downloads.is_offline():
        raise SourceMatrixError(
            f"offline mode is enabled; refusing to download per-sample matrix for {code!r} ({safe_url})"
        )
    try:
        dest.parent.mkdir(parents=True, exist_ok=True)
        with FileLock(str(dest.with_name(f".{dest.name}.oncoref.lock"))):
            # Another process may have populated the cache while we waited.
            if dest.exists() and not force:
                _downloads.report_cached(label, dest, verbose=verbose)
                return dest
            _downloads.report(
                f"downloading {label}\n  from {safe_url}\n  to   {dest}",
                verbose=verbose,
            )
            started = time.monotonic()
            tmp = None
            try:
                with tempfile.NamedTemporaryFile(
                    dir=dest.parent, prefix=f".{dest.name}.", suffix=".part", delete=False
                ) as handle:
                    tmp = Path(handle.name)
                    urlopen_fn = urllib.request.urlopen
                    try:
                        has_timeout = "timeout" in inspect.signature(urlopen_fn).parameters
                    except (TypeError, ValueError):
                        has_timeout = False
                    response_cm = urlopen_fn(url, timeout=180) if has_timeout else urlopen_fn(url)
                    with response_cm as response:
                        expected_size = getattr(response, "headers", {}).get("Content-Length")
                        if expected_size is not None and not getattr(response, "chunked", False):
                            try:
                                expected_size = int(expected_size)
                                if expected_size < 0:
                                    raise ValueError("negative length")
                            except ValueError as error:
                                raise HTTPException("invalid Content-Length") from error
                        else:
                            expected_size = None
                        shutil.copyfileobj(response, handle, length=1024 * 1024)
                        # HTTPResponse.read(size) can silently return a short body.
                        if expected_size is not None and handle.tell() != expected_size:
                            raise HTTPException(
                                f"expected {expected_size} bytes, received {handle.tell()}"
                            )
                # Close the staging file before atomic publication, including on Windows.
                tmp.replace(dest)
                elapsed = max(time.monotonic() - started, 0.001)
                size = dest.stat().st_size / (1024 * 1024)
                _downloads.report(
                    f"downloaded {label}: {size:.2f} MiB in "
                    f"{elapsed:.1f}s ({size / elapsed:.2f} MiB/s)",
                    verbose=verbose,
                )
            finally:
                # Also clean up on cancellation; never remove another writer's partial.
                if tmp is not None:
                    tmp.unlink(missing_ok=True)
    except (urllib.error.URLError, OSError, HTTPException) as e:
        msg = datacache.redact_urls_in_text(str(e))
        raise SourceMatrixError(
            f"failed to download per-sample matrix for {code!r} ({safe_url}): {msg}"
        ) from e
    return dest


def ensure(code: str, version: str | None = None) -> Path:
    """Local path to a cohort's per-sample matrix, downloading if absent."""
    dest = local_path(code, version)
    return dest if dest.exists() else fetch(code, version=version)


def read(
    code: str,
    *,
    version: str | None = None,
    auto_fetch: bool = True,
    qc=None,
    cleanup=None,
    normalize: str | None = None,
    use_cache: bool = True,
) -> pd.DataFrame:
    """Load a cohort's per-sample bulk TPM matrix under ``(qc=, cleanup=, normalize=)`` (#780).

    - ``qc``: ``("broad_background", "unrelated_tissues", "normal_swaps")``, ``"all"``, or ``None``.
      Drops technically corrupted or gross foreign-organ swap libraries while strictly retaining
      coordinated reproductive/CTA tumor expression (``library_qc`` Note ``R``).
    - ``cleanup``: ``("index_hopping", "adjacent_normal_stroma")``, ``"all"``, or ``None``.
      Subtracts stoichiometric lane bleed and off-lineage somatic normal spillover while
      mathematically protecting all reproductive, oncofetal, and CTA genes from subtraction.
    - ``normalize``: ``None`` (native linear TPM) or ``"clean_tpm"`` (16/9/75 compartment scale).
    """
    from . import bulk_qc, library_qc

    qc_set = bulk_qc.expand_ops(
        qc,
        allowed=library_qc.ALL_TUMOR_QC,
        aliases=library_qc.TUMOR_QC_ALIASES,
        param_name="qc",
        domain_label="tumor bulk",
    )
    cleanup_set = bulk_qc.expand_ops(
        cleanup,
        allowed=library_qc.ALL_TUMOR_CLEANUP,
        aliases=library_qc.TUMOR_CLEANUP_ALIASES,
        param_name="cleanup",
        domain_label="tumor bulk",
    )
    norm = bulk_qc.resolve_normalize_option(normalize, domain_label="tumor bulk")

    resolved = _resolve(code)
    resolved_ver = resolve_version(resolved, version)
    if auto_fetch:
        path = ensure(resolved, version=resolved_ver)
    else:
        path = local_path(resolved, version=resolved_ver)
        if not path.exists():
            raise FileNotFoundError(
                f"per-sample matrix for {resolved!r} not cached at {path}. "
                f"Run source_matrices.fetch({resolved!r}) to download it."
            )

    if not qc_set and not cleanup_set and norm is None:
        raw_df = pd.read_parquet(path)
        raw_df.attrs["bulk_spec"] = {
            "cancer_code": resolved,
            "version": resolved_ver,
            "qc": [],
            "cleanup": [],
            "normalize": None,
            "dropped_samples": [],
            "reproductive_cta_protected": True,
        }
        return raw_df

    stat = path.stat()
    spec = bulk_qc.BulkProcessingSpec(
        domain="tumor_bulk",
        source_id=resolved,
        source_version=resolved_ver,
        qc=qc_set,
        cleanup=cleanup_set,
        normalize=norm,
        extra=(("size_bytes", int(stat.st_size)), ("mtime_ns", int(stat.st_mtime_ns))),
    )
    proc_dir = cache_root() / "processed"
    return bulk_qc.read_or_compute_cached_parquet(
        proc_dir,
        spec.cache_key(),
        spec.manifest(),
        lambda: library_qc.apply_tumor_bulk_spec(
            pd.read_parquet(path),
            cancer_code=resolved,
            qc=qc_set,
            cleanup=cleanup_set,
            normalize=norm,
        ),
        use_cache=use_cache,
        spec_attr_name="bulk_spec",
    )


def sample_qc(
    code: str,
    *,
    auto_fetch: bool = True,
    min_detected_genes: int | None = None,
    min_housekeeping_detected: int | None = None,
    min_housekeeping_fraction_above_floor: float | None = None,
    housekeeping_detection_floor_tpm: float | None = None,
    max_zero_fraction: float | None = None,
    max_top_gene_fraction: float | None = None,
    max_top10_gene_fraction: float | None = None,
) -> pd.DataFrame:
    """Compute source-matrix sample QC for one cohort.

    This is the ``source_matrices``-side entry point for the shared QC policy used
    by expression reads and expression-artifact rebuilds. It delegates to
    :func:`oncoref.expression.sample_expression_qc`, preserving the same columns:
    detected-gene counts, source-scale class, top-gene concentration,
    housekeeping-panel detection, ``sample_qc_status``, and reasons.

    Optional threshold arguments default to the expression module's policy values.
    """
    from . import expression

    kwargs: dict[str, Any] = {
        "auto_fetch": auto_fetch,
    }
    if min_detected_genes is not None:
        kwargs["min_detected_genes"] = min_detected_genes
    if min_housekeeping_detected is not None:
        kwargs["min_housekeeping_detected"] = min_housekeeping_detected
    if min_housekeeping_fraction_above_floor is not None:
        kwargs["min_housekeeping_fraction_above_floor"] = min_housekeeping_fraction_above_floor
    if housekeeping_detection_floor_tpm is not None:
        kwargs["housekeeping_detection_floor_tpm"] = housekeeping_detection_floor_tpm
    if max_zero_fraction is not None:
        kwargs["max_zero_fraction"] = max_zero_fraction
    if max_top_gene_fraction is not None:
        kwargs["max_top_gene_fraction"] = max_top_gene_fraction
    if max_top10_gene_fraction is not None:
        kwargs["max_top10_gene_fraction"] = max_top10_gene_fraction
    return expression.sample_expression_qc(code, **kwargs)


def sample_qc_manifest(
    cancer_type=None,
    *,
    sample_qc: str = "all",
    auto_fetch: bool = True,
    on_missing: str = "empty",
) -> pd.DataFrame:
    """Read the generated source-matrix sample-QC manifest from the data bundle.

    This is a semantic alias for
    :func:`oncoref.expression.source_matrix_sample_qc_manifest`. It represents the
    QC rows recorded during expression-artifact generation, not a live recompute
    from a raw per-sample matrix. Use :func:`sample_qc` for live per-cohort QC.
    """
    from . import expression

    return expression.source_matrix_sample_qc_manifest(
        cancer_type,
        sample_qc=sample_qc,
        auto_fetch=auto_fetch,
        on_missing=on_missing,
    )
