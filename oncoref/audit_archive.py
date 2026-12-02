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

"""Resolve archived historical audit artifacts on demand with SHA-256 checks.

Large historical audit files removed from ``HEAD`` remain permanently recorded
in Git history at the pinned revision in ``docs/audits/archive-manifest.json``.
When a caller needs an archived file (e.g. ``oncoref.curation check`` or an
audit regression test), this module materializes it once into a version-pinned
local cache (from local Git objects when available, otherwise from GitHub's
immutable raw URL for that commit SHA) and verifies its SHA-256 digest.
"""

from __future__ import annotations

import fnmatch
import functools
import hashlib
import json
import os
import subprocess
import tempfile
import threading
import time
from pathlib import Path, PurePosixPath
from typing import Any
from urllib.parse import quote

import requests
from filelock import FileLock
from requests.adapters import HTTPAdapter

ARCHIVE_MANIFEST_REL = "docs/audits/archive-manifest.json"
CACHE_DIR_ENV_KEY = "ONCOREF_AUDIT_ARCHIVE_CACHE"
DEFAULT_REPO_ROOT = Path(__file__).resolve().parents[1]

_RETRYABLE_STATUS_CODES = frozenset({429, 500, 502, 503, 504})
_HTTP_MAX_ATTEMPTS = 4
_HTTP_BACKOFF_BASE_SECONDS = 0.5
_HTTP_SESSION_LOCK = threading.Lock()
_HTTP_SESSION: requests.Session | None = None
_VERIFIED_CACHE_LOCK = threading.Lock()
_VERIFIED_CACHE: dict[Path, tuple[int, int, str]] = {}


def _normalize_rel(rel: str | os.PathLike[str], root: Path) -> str:
    raw = os.fspath(rel)
    path = Path(raw)
    if path.is_absolute():
        try:
            return path.resolve().relative_to(root.resolve()).as_posix()
        except ValueError:
            return PurePosixPath(raw.replace("\\", "/")).as_posix()
    return PurePosixPath(raw.replace("\\", "/")).as_posix().lstrip("./")


@functools.lru_cache(maxsize=8)
def load_manifest(root: Path = DEFAULT_REPO_ROOT) -> dict[str, Any]:
    """Load ``docs/audits/archive-manifest.json`` for ``root`` if present."""
    manifest_path = Path(root).resolve() / ARCHIVE_MANIFEST_REL
    if not manifest_path.is_file():
        return {"schema": "oncoref.audit-archive.v1", "repo": "", "revision": "", "files": {}}
    return json.loads(manifest_path.read_text(encoding="utf-8"))


def clear_manifest_cache() -> None:
    load_manifest.cache_clear()
    with _VERIFIED_CACHE_LOCK:
        _VERIFIED_CACHE.clear()


def cache_root(revision: str) -> Path:
    base = os.environ.get(CACHE_DIR_ENV_KEY)
    if base:
        return Path(base).expanduser() / revision
    return Path.home() / ".cache" / "oncoref" / "audit-archive" / revision


def raw_url(rel_path: str, manifest: dict[str, Any]) -> str:
    repo = manifest["repo"]
    revision = manifest["revision"]
    return f"https://raw.githubusercontent.com/{repo}/{revision}/{quote(rel_path, safe='/')}"


def blob_url(rel_path: str, manifest: dict[str, Any]) -> str:
    repo = manifest["repo"]
    revision = manifest["revision"]
    return f"https://github.com/{repo}/blob/{revision}/{quote(rel_path, safe='/')}"


def public_url(rel_path: str, manifest: dict[str, Any]) -> str:
    """Immutable URL suitable for web links (GitHub blob for HTML, raw otherwise)."""
    if rel_path.lower().endswith(".html"):
        return blob_url(rel_path, manifest)
    return raw_url(rel_path, manifest)


def _get_http_session() -> requests.Session:
    global _HTTP_SESSION
    with _HTTP_SESSION_LOCK:
        if _HTTP_SESSION is None:
            session = requests.Session()
            adapter = HTTPAdapter(pool_connections=8, pool_maxsize=8)
            session.mount("https://", adapter)
            session.mount("http://", adapter)
            _HTTP_SESSION = session
        return _HTTP_SESSION


def _retry_delay(attempt: int, response: requests.Response | None = None) -> float:
    if response is not None:
        header = response.headers.get("Retry-After")
        if header is not None:
            try:
                return max(0.0, min(float(header), 30.0))
            except ValueError:
                pass
    return _HTTP_BACKOFF_BASE_SECONDS * (2**attempt)


def _fetch_from_git(root: Path, revision: str, rel_path: str) -> bytes | None:
    if not (root / ".git").exists():
        return None
    proc = subprocess.run(
        ["git", "-C", str(root), "cat-file", "-p", f"{revision}:{rel_path}"],
        capture_output=True,
        check=False,
    )
    if proc.returncode == 0:
        return proc.stdout
    return None


def _fetch_from_http(rel_path: str, manifest: dict[str, Any]) -> bytes:
    url = raw_url(rel_path, manifest)
    session = _get_http_session()
    last_error: Exception | None = None
    for attempt in range(_HTTP_MAX_ATTEMPTS):
        try:
            response = session.get(url, timeout=120)
            if response.status_code in _RETRYABLE_STATUS_CODES and attempt + 1 < _HTTP_MAX_ATTEMPTS:
                time.sleep(_retry_delay(attempt, response))
                continue
            response.raise_for_status()
            return response.content
        except requests.RequestException as exc:
            last_error = exc
            resp = getattr(exc, "response", None)
            if (
                resp is not None
                and resp.status_code not in _RETRYABLE_STATUS_CODES
                and 400 <= resp.status_code < 500
            ):
                raise
            if attempt + 1 < _HTTP_MAX_ATTEMPTS:
                time.sleep(_retry_delay(attempt, resp))
                continue
            raise
    assert last_error is not None
    raise last_error


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _is_verified_cached_file(cached: Path, expected_bytes: int, expected_sha: str) -> bool:
    if not cached.is_file():
        return False
    stat = cached.stat()
    if stat.st_size != expected_bytes:
        return False
    key = (stat.st_mtime_ns, stat.st_size, expected_sha)
    with _VERIFIED_CACHE_LOCK:
        if _VERIFIED_CACHE.get(cached) == key:
            return True
    if _sha256_file(cached) != expected_sha:
        return False
    with _VERIFIED_CACHE_LOCK:
        _VERIFIED_CACHE[cached] = key
    return True


def resolve_path(root: Path, rel_or_path: str | os.PathLike[str]) -> Path:
    """Return local file if present, else materialize & cache from the audit archive."""
    root_resolved = Path(root).resolve()
    candidate = Path(rel_or_path)
    if not candidate.is_absolute():
        candidate = root_resolved / candidate
    if candidate.is_file():
        return candidate

    rel = _normalize_rel(rel_or_path, root_resolved)
    manifest = load_manifest(root_resolved)
    entry = manifest.get("files", {}).get(rel)
    if entry is None:
        return candidate

    revision = manifest["revision"]
    expected_sha = entry["sha256"]
    expected_bytes = entry["bytes"]

    cached = cache_root(revision) / rel
    if _is_verified_cached_file(cached, expected_bytes, expected_sha):
        return cached

    cached.parent.mkdir(parents=True, exist_ok=True)
    lock_path = cached.with_name(cached.name + ".lock")
    with FileLock(str(lock_path)):
        if _is_verified_cached_file(cached, expected_bytes, expected_sha):
            return cached
        data = _fetch_from_git(root_resolved, revision, rel)
        if data is None:
            data = _fetch_from_http(rel, manifest)
        actual_sha = hashlib.sha256(data).hexdigest()
        if actual_sha != expected_sha or len(data) != expected_bytes:
            raise ValueError(
                f"Archived audit checksum mismatch for {rel}: "
                f"expected {expected_sha} ({expected_bytes} B), "
                f"got {actual_sha} ({len(data)} B)"
            )
        fd, tmp_name = tempfile.mkstemp(dir=cached.parent, prefix=".tmp-")
        try:
            with os.fdopen(fd, "wb") as handle:
                handle.write(data)
            os.replace(tmp_name, cached)
        finally:
            if os.path.exists(tmp_name):
                os.unlink(tmp_name)
        stat = cached.stat()
        with _VERIFIED_CACHE_LOCK:
            _VERIFIED_CACHE[cached] = (stat.st_mtime_ns, stat.st_size, expected_sha)
    return cached


def is_archived(root: Path, rel_or_path: str | os.PathLike[str]) -> bool:
    root_resolved = Path(root).resolve()
    rel = _normalize_rel(rel_or_path, root_resolved)
    return rel in load_manifest(root_resolved).get("files", {})


class AuditPath(os.PathLike[str]):
    """Path-like view over ``docs/audits/...`` that resolves archived files on demand."""

    def __init__(self, rel: str | os.PathLike[str], root: Path = DEFAULT_REPO_ROOT) -> None:
        self._root = Path(root).resolve()
        rel_str = _normalize_rel(rel, self._root)
        if not rel_str.startswith("docs/audits"):
            rel_str = f"docs/audits/{rel_str}" if rel_str else "docs/audits"
        self._rel = rel_str

    @property
    def _local(self) -> Path:
        return self._root / self._rel

    def resolve_file(self) -> Path:
        return resolve_path(self._root, self._rel)

    def __truediv__(self, other: str | os.PathLike[str]) -> AuditPath:
        part = os.fspath(other).replace("\\", "/").lstrip("/")
        joined = PurePosixPath(self._rel, part).as_posix()
        return AuditPath(joined, self._root)

    def glob(self, pattern: str) -> list[AuditPath]:
        seen: set[str] = set()
        results: list[AuditPath] = []
        if self._local.is_dir():
            for match in sorted(self._local.glob(pattern)):
                rel = match.resolve().relative_to(self._root).as_posix()
                seen.add(rel)
                results.append(AuditPath(rel, self._root))
        prefix = self._rel.rstrip("/") + "/"
        for rel in sorted(load_manifest(self._root).get("files", {})):
            if rel in seen or not rel.startswith(prefix):
                continue
            sub = rel.removeprefix(prefix)
            if "/" not in sub and fnmatch.fnmatch(sub, pattern):
                seen.add(rel)
                results.append(AuditPath(rel, self._root))
        return results

    def rglob(self, pattern: str) -> list[AuditPath]:
        seen: set[str] = set()
        results: list[AuditPath] = []
        if self._local.is_dir():
            for match in sorted(self._local.rglob(pattern)):
                rel = match.resolve().relative_to(self._root).as_posix()
                seen.add(rel)
                results.append(AuditPath(rel, self._root))
        prefix = self._rel.rstrip("/") + "/"
        for rel in sorted(load_manifest(self._root).get("files", {})):
            if rel in seen or not rel.startswith(prefix):
                continue
            sub = rel.removeprefix(prefix)
            if fnmatch.fnmatch(PurePosixPath(sub).name, pattern) or fnmatch.fnmatch(sub, pattern):
                seen.add(rel)
                results.append(AuditPath(rel, self._root))
        return results

    def __fspath__(self) -> str:
        return os.fspath(self.resolve_file())

    def __str__(self) -> str:
        return str(self.resolve_file())

    def __repr__(self) -> str:
        return f"AuditPath({self._rel!r})"

    @property
    def name(self) -> str:
        return self._local.name

    @property
    def suffix(self) -> str:
        return self._local.suffix

    @property
    def stem(self) -> str:
        return self._local.stem

    @property
    def parent(self) -> AuditPath | Path:
        parent_rel = PurePosixPath(self._rel).parent.as_posix()
        if parent_rel.startswith("docs/audits"):
            return AuditPath(parent_rel, self._root)
        return self._local.parent

    def exists(self) -> bool:
        return self.resolve_file().exists()

    def is_file(self) -> bool:
        return self.resolve_file().is_file()

    def is_dir(self) -> bool:
        return self._local.is_dir()

    def stat(self) -> os.stat_result:
        return self.resolve_file().stat()

    def read_bytes(self) -> bytes:
        return self.resolve_file().read_bytes()

    def read_text(self, encoding: str = "utf-8", errors: str = "strict") -> str:
        return self.resolve_file().read_text(encoding=encoding, errors=errors)

    def open(self, *args: Any, **kwargs: Any):
        return self.resolve_file().open(*args, **kwargs)

    def as_posix(self) -> str:
        return self.resolve_file().as_posix()

    def relative_to(self, *other: str | os.PathLike[str]) -> Path:
        return self._local.relative_to(*other)


def audit_dir(rel: str = "", root: Path = DEFAULT_REPO_ROOT) -> AuditPath:
    """Return an ``AuditPath`` rooted at ``docs/audits/<rel>``."""
    return AuditPath(rel, root=root)


def audit_path(rel: str | os.PathLike[str], root: Path = DEFAULT_REPO_ROOT) -> Path:
    """Resolve ``docs/audits/<rel>`` (or full path) to a local or cached file."""
    rel_str = _normalize_rel(rel, Path(root).resolve())
    if not rel_str.startswith("docs/audits"):
        rel_str = f"docs/audits/{rel_str}"
    return resolve_path(root, rel_str)
