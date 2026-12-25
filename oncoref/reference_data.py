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

"""Versioned reference-data sources fetched on demand (Human Protein Atlas).

These are per-file downloads (usually a ``.zip`` extracting to one ``.tsv``),
distinct from the heavy per-cohort expression bundle (:mod:`oncoref.data_bundle`,
a single tarball). They back the CTA tissue-restriction definition and the
protein-level / single-cell normal-tissue comparisons.

Each source defaults to its newest registered concrete release. Historical
analyses explicitly pin HPA ``v23`` for the matched RNA/IHC panel. Unversioned
provider URLs are accepted only under a concrete snapshot label and checksum.
Cancer sources have their own release, archived URLs, and mandatory raw/content
hashes in ``hpa-cancer-sources.json``. The large sample RNA source stays gzipped.

Cache layout (one subdir per source+version):

    <cache>/sources/<name>/<version>/<filename>

The cache root is ``~/.cache/oncoref/sources`` (override with
``CANCERDATA_DATA_DIR``). A ``manifest.json`` records URL / size / sha256 /
download time for provenance.
"""

from __future__ import annotations

import contextlib
import hashlib
import json
import os
import shutil
import tempfile
import zipfile
from datetime import datetime, timezone
from pathlib import Path

import datacache
from filelock import FileLock

from . import _downloads

#: Default HPA release (matched RNA + IHC pair).
DEFAULT_HPA_VERSION = "v23"

#: Registry of reference sources. ``urls`` maps a version label to a download
#: URL; ``.zip`` URLs are transparently extracted to ``filename``.
REFERENCE_SOURCES: dict[str, dict] = {
    "hpa_rna_consensus": {
        "description": "HPA RNA consensus tissue nTPM (per-tissue normal expression)",
        "filename": "rna_tissue_consensus.tsv",
        "urls": {
            "v23": "https://v23.proteinatlas.org/download/rna_tissue_consensus.tsv.zip",
        },
    },
    "hpa_normal_tissue": {
        "description": "HPA IHC protein expression (normal_tissue, per tissue/cell type)",
        "filename": "normal_tissue.tsv",
        "urls": {
            "v23": "https://v23.proteinatlas.org/download/normal_tissue.tsv.zip",
        },
    },
    "hpa_single_cell": {
        "description": "HPA single-cell type RNA nTPM (per cell-type normal expression)",
        "filename": "rna_single_cell_type.tsv",
        "urls": {
            "v23": "https://v23.proteinatlas.org/download/rna_single_cell_type.tsv.zip",
        },
    },
}

_cancer_manifest = json.loads(
    (Path(__file__).parent / "data" / "hpa-cancer-sources.json").read_text()
)
for _name, _artifact in _cancer_manifest["artifacts"].items():
    _version = _cancer_manifest["reference_version"]
    REFERENCE_SOURCES[_name] = {
        **_artifact,
        "default_version": _version,
        "urls": {_version: _artifact["url"]},
        "pins": {_version: _artifact},
    }

# Cell-resolved normal evidence uses the same transfer, locking, checksum and
# provenance contract as the original HPA tables. External studies retain their
# own accession/version instead of being mislabeled as an HPA release.
_normal_manifest = json.loads(
    (Path(__file__).parent / "data" / "normal-cell-sources.json").read_text()
)
for _name, _artifact in _normal_manifest["artifacts"].items():
    _version = _artifact["version"]
    REFERENCE_SOURCES[_name] = {
        **_artifact,
        "default_version": _version,
        "urls": {_version: _artifact["url"]},
        **({"pins": {_version: _artifact}} if "sha256" in _artifact else {}),
    }

_annotation_manifest = json.loads(
    (Path(__file__).parent / "data" / "protein-annotation-sources.json").read_text()
)
for _name, _artifact in _annotation_manifest["artifacts"].items():
    _version = _artifact["version"]
    REFERENCE_SOURCES[_name] = {
        **_artifact,
        "kind": "reference",
        "default_version": _version,
        "urls": {_version: _artifact["url"]},
        "pins": {_version: _artifact},
    }

_developmental_manifest = json.loads(
    (Path(__file__).parent / "data" / "developmental-sources.json").read_text()
)
for _name, _artifact in _developmental_manifest["artifacts"].items():
    _version = _artifact["version"]
    REFERENCE_SOURCES[_name] = {
        **_artifact,
        "kind": "reference",
        "default_version": _version,
        "urls": {_version: _artifact["url"]},
        "pins": {_version: _artifact},
    }

# One stable source identifier can own several concrete upstream releases.
# A moving selector is never used as the cache/provenance version.
_release_manifest = json.loads(
    (Path(__file__).parent / "data" / "reference-releases.json").read_text()
)
for _name, _source_spec in _release_manifest["sources"].items():
    _previous = REFERENCE_SOURCES.get(_name, {})
    REFERENCE_SOURCES[_name] = {
        **_previous,
        **{k: v for k, v in _source_spec.items() if k != "versions"},
        "urls": {
            **_previous.get("urls", {}),
            **{v: record["url"] for v, record in _source_spec["versions"].items()},
        },
        "pins": {**_previous.get("pins", {}), **_source_spec["versions"]},
    }

#: Env vars overriding the reference-data cache root (CANCERDATA_DATA_DIR takes precedence).
CACHE_DIR_ENV_KEY = "CANCERDATA_DATA_DIR"
ONCOREF_CACHE_DIR_ENV_KEY = "ONCOREF_CACHE_DIR"


class ReferenceDataError(RuntimeError):
    """Raised for unknown sources/versions or download failures."""


def cache_base_dir() -> Path:
    """Base reference cache root without creating directories."""
    base = _downloads.oncoref_cache_root(
        envkeys=(CACHE_DIR_ENV_KEY, ONCOREF_CACHE_DIR_ENV_KEY),
    )
    if not _downloads.has_explicit_cache_override(
        envkeys=(CACHE_DIR_ENV_KEY, ONCOREF_CACHE_DIR_ENV_KEY)
    ):
        legacy_base = (Path.home() / ".cache" / "oncoref").expanduser()
        if (
            legacy_base != base
            and (legacy_base / "sources").exists()
            and (
                not (base / "sources").exists()
                or (
                    not _downloads._has_cached_payload(base / "sources")
                    and _downloads._has_cached_payload(legacy_base / "sources")
                )
            )
        ):
            return legacy_base
    return base


def cache_dir() -> Path:
    """Reference-data cache directory (``<root>/sources``), created on demand."""
    sources = cache_base_dir() / "sources"
    sources.mkdir(parents=True, exist_ok=True)
    return sources


def _source(name: str) -> dict:
    try:
        return REFERENCE_SOURCES[name]
    except KeyError:
        avail = ", ".join(sorted(REFERENCE_SOURCES))
        raise ReferenceDataError(f"unknown reference source {name!r}; available: {avail}") from None


def resolve_version(name: str, version: str | None = None) -> str:
    """Concrete newest registered release, or the exact requested historical pin."""
    spec = _source(name)
    if version is None or version == "latest":
        version = spec.get("default_version", DEFAULT_HPA_VERSION)
    if version not in spec["urls"]:
        avail = ", ".join(sorted(spec["urls"]))
        raise ReferenceDataError(f"{name!r} has no version {version!r}; available: {avail}")
    return version


def versions(name: str) -> tuple[str, ...]:
    """Registered concrete versions, default first; upstream labels are opaque."""
    spec = _source(name)
    default = resolve_version(name)
    return (default, *(version for version in reversed(spec["urls"]) if version != default))


def pinned_sha256_for_filename(filename: str) -> str | None:
    """Return the default-version pinned SHA-256 for a registered asset filename.

    Read-only and offline: inspects packaged reference manifests without touching
    the local cache or network. Returns ``None`` if no registered reference source
    maps uniquely to ``filename`` or its default version lacks a SHA-256 pin.

    Parameters
    ----------
    filename : str
        Basename of a managed reference asset (for example
        ``"translation-qualification.csv.gz"``).

    Returns
    -------
    str or None
        Lowercase hex SHA-256 digest of the default pinned version, or ``None``.
    """
    matches: set[str] = set()
    for source_name, spec in REFERENCE_SOURCES.items():
        if spec.get("filename") != filename:
            continue
        version = resolve_version(source_name)
        sha = (spec.get("pins") or {}).get(version, {}).get("sha256")
        if sha:
            matches.add(str(sha))
    if len(matches) == 1:
        return next(iter(matches))
    return None


def local_path(name: str, version: str | None = None) -> Path:
    """Expected cache path for *name*/*version* (may not exist yet)."""
    version = resolve_version(name, version)
    spec = _source(name)
    return cache_dir() / name / version / spec["filename"]


def is_cached(
    name: str,
    version: str | None = None,
    *,
    include_bundled: bool = False,
    bundled_dir: Path | None = None,
) -> bool:
    """Return True when *name*/*version* is locally available without downloading (#762).

    Checks the local reference cache by default; pass ``include_bundled=True`` to
    also count packaged ``oncoref/data/<filename>`` copies in source/sdist checkouts.
    Never creates cache directories or initiates network requests.
    """
    resolved_version = resolve_version(name, version)
    spec = _source(name)
    if include_bundled:
        pin = spec.get("pins", {}).get(resolved_version)
        data_root = Path(__file__).parent / "data" if bundled_dir is None else Path(bundled_dir)
        local_bundled = data_root / spec["filename"]
        if local_bundled.is_file() and (not pin or _matches_pin(local_bundled, pin)):
            return True
    candidate = cache_base_dir() / "sources" / name / resolved_version / spec["filename"]
    return candidate.is_file() and _cached_file_ok(name, resolved_version, candidate)


def preflight(
    name: str,
    version: str | None = None,
    *,
    bundled_dir: Path | None = None,
) -> dict:
    """Read-only local availability check for a reference or externalized asset (#762).

    Performs zero network calls and creates no directories on disk.
    """
    resolved_version = resolve_version(name, version)
    spec = _source(name)
    pin = spec.get("pins", {}).get(resolved_version)
    data_root = Path(__file__).parent / "data" if bundled_dir is None else Path(bundled_dir)
    local_bundled = data_root / spec["filename"]
    bundled_ok = local_bundled.is_file() and (not pin or _matches_pin(local_bundled, pin))
    cache_candidate = cache_base_dir() / "sources" / name / resolved_version / spec["filename"]
    cached_ok = cache_candidate.is_file() and _cached_file_ok(
        name, resolved_version, cache_candidate
    )
    if bundled_ok:
        origin = "bundled"
        resolved_path = str(local_bundled)
    elif cached_ok:
        origin = "cache"
        resolved_path = str(cache_candidate)
    else:
        origin = "missing"
        resolved_path = str(cache_candidate)
    return {
        "name": name,
        "version": resolved_version,
        "available": bool(bundled_ok or cached_ok),
        "is_bundled": bool(bundled_ok),
        "is_cached": bool(cached_ok),
        "origin": origin,
        "path": resolved_path,
        "url": spec["urls"][resolved_version],
        "bytes": pin.get("bytes") if pin else None,
        "sha256": pin.get("sha256") if pin else None,
    }


def _manifest_path() -> Path:
    return cache_dir() / "manifest.json"


def _manifest_key(name: str, version: str) -> str:
    """Manifest record key. Keyed by ``(name, version)`` so each cached version of
    a multi-version source (e.g. ``hpa_rna_consensus`` v23 + v25.1) keeps its own
    size/sha256 record — a single per-name record would only validate whichever
    version was downloaded last."""
    return f"{name}@{version}"


def _manifest_record(name: str, version: str) -> dict:
    """The manifest record for ``(name, version)``. Falls back to a legacy
    per-name record (pre-versioned-key manifests) so an existing cache keeps its
    provenance until the next download rewrites it in the new layout."""
    manifest = _read_manifest()
    record = manifest.get(_manifest_key(name, version))
    if record is not None:
        return record
    legacy = manifest.get(name) or {}
    return legacy if legacy.get("version") == version else {}


def _read_manifest() -> dict:
    path = _manifest_path()
    if not path.exists():
        return {}
    try:
        return json.loads(path.read_text())
    except (json.JSONDecodeError, OSError):
        return {}


def _write_manifest(manifest: dict) -> None:
    # provenance manifest is best-effort
    with contextlib.suppress(OSError):
        path = _manifest_path()
        staged = None
        try:
            with tempfile.NamedTemporaryFile(
                mode="w",
                encoding="utf-8",
                dir=path.parent,
                prefix=".manifest-",
                suffix=".json",
                delete=False,
            ) as handle:
                staged = Path(handle.name)
                json.dump(manifest, handle, indent=2, sort_keys=True)
            staged.replace(path)
        finally:
            if staged is not None:
                staged.unlink(missing_ok=True)


def _cached_file_ok(name: str, version: str, dest: Path) -> bool:
    """Pinned sources require a package-content hash match on every reuse.

    Legacy sources use a cheap check: trust a cached file only if its size matches
    the size recorded in the manifest for this ``(name, version)`` (when one
    exists). Catches a TSV left truncated by a process killed mid-extract — a
    partial write that the old ``exists()``-only reuse would have served forever
    (issue #21). A file with no manifest record is trusted (can't disprove;
    preserves back-compat). The full content hash is checked only on explicit
    :func:`verify` for those legacy sources."""
    pin = _source(name).get("pins", {}).get(version)
    if pin:
        # New, immutable references are checked against the package's pin, not
        # merely a mutable cache manifest (or an unrecorded legacy cache).
        return _matches_pin(dest, pin)
    expected = _manifest_record(name, version).get("bytes")
    if expected is None:
        return True
    try:
        return dest.stat().st_size == int(expected)
    except OSError:
        return False


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(4 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _matches_pin(path: Path, pin: dict) -> bool:
    try:
        return path.stat().st_size == pin["bytes"] and _sha256(path) == pin["sha256"]
    except OSError:
        return False


def download(
    name: str, version: str | None = None, *, force: bool = False, verbose: bool = True
) -> Path:
    """Download *name*/*version* into the cache (extracting the ``.zip``) and
    record it in the manifest. A cached copy is reused unless ``force=True`` —
    or it fails the manifest size check (a truncated/partial cache), in which
    case it is re-fetched."""
    version = resolve_version(name, version)
    spec = _source(name)
    dest = local_path(name, version)
    url = spec["urls"][version]
    pin = spec.get("pins", {}).get(version)

    dest.parent.mkdir(parents=True, exist_ok=True)
    safe_url = datacache.redact_url(url)
    with FileLock(str(dest.with_name(f".{dest.name}.oncoref.lock"))):
        # Recheck after waiting: another caller may have populated this cache.
        if dest.exists() and not force and _cached_file_ok(name, version, dest):
            _downloads.report_cached(f"{name} ({version})", dest, verbose=verbose)
            return dest

        is_raw_file = spec.get("archive_format") == "file"
        try:
            with tempfile.TemporaryDirectory(prefix=".hpa-", dir=dest.parent) as staging:
                tmp_zip = Path(staging) / (spec["filename"] + ".zip.part")
                tmp_tsv = Path(staging) / (spec["filename"] + ".part")
                try:
                    _downloads.fetch_file(
                        url,
                        tmp_zip,
                        label=f"{name} ({version})",
                        force=True,
                        verbose=verbose,
                        display_path=dest,
                        expected_sha256=pin["archive_sha256"] if pin else None,
                        expected_size=int(pin["bytes"]) if (pin and is_raw_file) else None,
                    )
                except datacache.FileValidationError as err:
                    raise ReferenceDataError(
                        f"archive checksum/size does not match the pinned source ({err.reason})"
                    ) from err
                if pin:
                    _downloads.report(f"verifying {name} ({version}) archive", verbose=verbose)
                archive_sha256 = pin["archive_sha256"] if pin else _sha256(tmp_zip)
                if is_raw_file:
                    os.replace(tmp_zip, tmp_tsv)
                    content_bytes = tmp_tsv.stat().st_size
                    content_sha256 = archive_sha256
                else:
                    _downloads.report(f"extracting {name} ({version})", verbose=verbose)
                    with zipfile.ZipFile(tmp_zip) as zf:
                        member = _zip_member(zf, spec["filename"])
                        with zf.open(member) as src, tmp_tsv.open("wb") as out:
                            shutil.copyfileobj(src, out, length=1024 * 1024)
                    content_bytes = tmp_tsv.stat().st_size
                    content_sha256 = _sha256(tmp_tsv)
                if pin and (content_bytes != pin["bytes"] or content_sha256 != pin["sha256"]):
                    raise ReferenceDataError(
                        "content checksum/size does not match the pinned source "
                        f"(received {content_bytes} bytes, expected {pin['bytes']} bytes; "
                        f"sha256={content_sha256}, expected_sha256={pin['sha256']})"
                    )
                # A prior good copy survives a failed download or extraction.
                os.replace(tmp_tsv, dest)
                _downloads.report(f"{name} ({version}) ready at {dest}", verbose=verbose)
        except Exception as e:  # network / zip / IO — surface uniformly
            msg = datacache.redact_urls_in_text(str(e))
            raise ReferenceDataError(f"failed to download {name} ({safe_url}): {msg}") from e

        record = {
            "name": name,
            "version": version,
            "url": url,
            "path": str(dest),
            "bytes": content_bytes,
            "sha256": content_sha256,
            "archive_sha256": archive_sha256,
            "downloaded_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        }
        manifest_path = _manifest_path()
        with FileLock(str(manifest_path.with_name(".manifest.oncoref.lock"))):
            manifest = _read_manifest()
            manifest[_manifest_key(name, version)] = record
            _write_manifest(manifest)
    return dest


def verify(name: str, version: str | None = None) -> bool:
    """Full-content check against the package pin (or legacy cache manifest).

    Returns ``True`` on a matching sha256, ``False`` on mismatch or a missing
    file. Raises if neither a package pin nor a manifest checksum is available.
    Cancer references always use the package pin, never a mutable cache record.
    This re-hashes the file; legacy sources only check size on ordinary reuse.
    """
    record = provenance(name, version, verify_content=True)
    if not record["sha256"]:
        raise ReferenceDataError(
            f"no manifest sha256 recorded for {name!r} {record['version']}; nothing to verify"
        )
    return record["checksum_matches"] is True


def provenance(
    name: str,
    version: str | None = None,
    *,
    verify_content: bool = False,
) -> dict:
    """Return source and cache provenance for one concrete reference artifact.

    The returned dictionary is a defensive, scalar-only snapshot; changing it
    cannot mutate the cache manifest. ``verify_content=False`` avoids hashing
    large HPA TSVs and reports ``verification_state="not_checked"`` when a
    checksum is available. Opting into content verification reports one of
    ``"verified"`` or ``"checksum_mismatch"``. The other explicit states are
    ``"no_manifest"``, ``"missing_checksum"``, and ``"missing_file"``.
    """
    version = resolve_version(name, version)
    spec = _source(name)
    dest = local_path(name, version)
    record = dict(_manifest_record(name, version))
    exists = dest.exists()
    try:
        local_bytes = dest.stat().st_size if exists else None
    except OSError:
        exists = False
        local_bytes = None

    recorded_bytes = record.get("bytes")
    try:
        recorded_bytes = int(recorded_bytes) if recorded_bytes is not None else None
    except (TypeError, ValueError):
        recorded_bytes = None

    pin = spec.get("pins", {}).get(version)
    expected = pin["sha256"] if pin else record.get("sha256") or None
    checksum_matches = None
    if not record and not pin:
        verification_state = "no_manifest"
    elif not expected:
        verification_state = "missing_checksum"
    elif not exists:
        verification_state = "missing_file"
        checksum_matches = False
    elif verify_content:
        checksum_matches = _sha256(dest) == expected
        verification_state = "verified" if checksum_matches else "checksum_mismatch"
    else:
        verification_state = "not_checked"

    return {
        **{
            field: pin.get(field) if pin else None
            for field in (
                "reference",
                "processing_pipeline",
                "unit",
                "statistic",
                "retrieved_at",
                "publication_url",
                "upstream_url",
            )
        },
        "name": name,
        "version": version,
        "url": spec["urls"][version] if pin else record.get("url") or spec["urls"][version],
        "path": str(dest),
        "bytes": local_bytes,
        "recorded_bytes": recorded_bytes,
        "sha256": expected,
        "downloaded_at": record.get("downloaded_at") or None,
        "exists": exists,
        "manifest_recorded": bool(record),
        "checksum_matches": checksum_matches,
        "verification_state": verification_state,
    }


def _zip_member(zf: zipfile.ZipFile, preferred: str) -> str:
    """Pick the .tsv member to extract (preferred name, else the first .tsv)."""
    names = zf.namelist()
    if preferred in names:
        return preferred
    tsvs = [n for n in names if n.endswith(".tsv")]
    if not tsvs:
        raise ReferenceDataError(f"no .tsv found in archive (members: {names})")
    return tsvs[0]


def ensure(
    name: str,
    version: str | None = None,
    *,
    allow_download: bool = True,
) -> Path:
    """Return a local path to *name*/*version*, downloading if absent or if the
    cached copy fails the manifest size check (a truncated/partial file).

    Pass ``allow_download=False`` to fail fast with :class:`ReferenceDataError`
    when the asset is not already cached locally (#762).
    """
    version = resolve_version(name, version)
    candidate = cache_base_dir() / "sources" / name / version / _source(name)["filename"]
    if candidate.exists() and _cached_file_ok(name, version, candidate):
        return candidate
    if not allow_download:
        raise ReferenceDataError(
            f"reference asset {name!r} ({version}) is not cached locally and allow_download=False; "
            f"run `oncoref data fetch {name}`"
        )
    return download(name, version)


def bundled_or_managed_path(
    name: str,
    version: str | None = None,
    *,
    bundled_dir: Path | None = None,
    allow_download: bool = True,
) -> Path:
    """Return a verified packaged data file when present locally, else fetch via ``ensure``.

    Source checkouts and sdists retain ``oncoref/data/<filename>`` for offline builds and CI,
    while slimmed wheels omit externalized archival/calibration tables and materialize them on
    demand into ``cache_dir()`` with full SHA-256 verification (#738). Pass
    ``allow_download=False`` to raise :class:`ReferenceDataError` immediately if neither a
    bundled copy nor a cached copy is present (#762).
    """
    resolved_version = resolve_version(name, version)
    spec = _source(name)
    pin = spec.get("pins", {}).get(resolved_version)
    data_root = Path(__file__).parent / "data" if bundled_dir is None else Path(bundled_dir)
    local_bundled = data_root / spec["filename"]
    if local_bundled.is_file():
        if pin and not _matches_pin(local_bundled, pin):
            raise ReferenceDataError(
                f"packaged {spec['filename']} checksum/size does not match pinned {name}/{resolved_version}"
            )
        return local_bundled
    return ensure(name, resolved_version, allow_download=allow_download)


def pinned_path(name: str, version: str, *, import_path: str | Path | None = None) -> Path:
    """Resolve verified reference bytes in a cache addressed by their SHA-256.

    ``import_path`` seeds the cache from an existing local download, after checking
    the registered size and digest. Rebuilds need only source/version identifiers;
    a historical working directory is never part of the input contract.
    """
    version = resolve_version(name, version)
    spec = _source(name)
    pin = spec.get("pins", {}).get(version)
    if not pin or not pin.get("sha256"):
        raise ReferenceDataError("Content-addressed references require a registered checksum")
    dest = cache_dir() / "sha256" / pin["sha256"] / spec["filename"]
    if dest.is_file() and _matches_pin(dest, pin):
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    with FileLock(str(dest.with_name(".materialize.lock"))):
        if dest.is_file() and _matches_pin(dest, pin):
            return dest
        source = Path(import_path) if import_path is not None else ensure(name, version)
        if not _matches_pin(source, pin):
            raise ReferenceDataError(f"Reference import does not match {name}/{version}")
        with tempfile.TemporaryDirectory(prefix=".reference-", dir=dest.parent) as staging:
            candidate = Path(staging) / spec["filename"]
            shutil.copyfile(source, candidate)
            if not _matches_pin(candidate, pin):
                raise ReferenceDataError("Reference changed during materialization")
            os.replace(candidate, dest)
    return dest


def status(*, verify_content: bool = False) -> list[dict]:
    """One row per source with default-version cache and provenance status.

    Set ``verify_content=True`` to hash each present artifact and populate a
    definitive checksum verification state. The default is deliberately cheap.
    """
    rows = []
    for name, spec in REFERENCE_SOURCES.items():
        source_provenance = provenance(name, verify_content=verify_content)
        rows.append(
            {
                **source_provenance,
                "cached": source_provenance["exists"],
                "bytes": source_provenance["bytes"] or 0,
                "default_version": resolve_version(name),
                "available_versions": sorted(spec["urls"]),
                "cached_version": (
                    source_provenance["version"] if source_provenance["manifest_recorded"] else None
                ),
                "description": spec["description"],
            }
        )
    return rows
