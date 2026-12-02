"""Externalize large historical files from ``docs/audits/`` out of ``HEAD``.

Files remain permanently in Git history at the pinned ``--revision`` commit
(which must already be pushed to GitHub) and are indexed with exact sizes and
SHA-256 hashes in ``docs/audits/archive-manifest.json``.
"""

from __future__ import annotations

import argparse
import contextlib
import hashlib
import json
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DOCS_DIR = ROOT / "docs"
AUDITS_DIR = DOCS_DIR / "audits"
MANIFEST_PATH = AUDITS_DIR / "archive-manifest.json"

DEFAULT_MIN_BYTES = 100_000
MAX_KEPT_HTML_BYTES = 500_000
NAV_AUDIT_PREFIXES = (
    "audits/ca-only-functional-review-20261127/",
    "audits/target-selection-20261110/rebuild/normal-rna/",
    "audits/target-selection-20261110/rebuild/summary/",
    "audits/normal-cell-atlas-20261110/rare-cell/",
)
# Hardcoded Pages URL embedded inside an archived immutable PDF.
PINNED_PAGES_URLS = frozenset(
    {
        "audits/cta-unassigned-20261029/protein-diffuseness.csv.gz",
    }
)


def should_archive(path: Path, *, min_bytes: int = DEFAULT_MIN_BYTES) -> bool:
    rel = path.relative_to(DOCS_DIR).as_posix()
    if rel == "audits/archive-manifest.json":
        return False
    if rel in PINNED_PAGES_URLS:
        return False
    suffix = path.suffix.lower()
    size = path.stat().st_size
    if suffix == ".md":
        return False
    if suffix == ".html" and size < MAX_KEPT_HTML_BYTES:
        return False
    if suffix in {".png", ".svg"} and any(rel.startswith(pref) for pref in NAV_AUDIT_PREFIXES):
        return False
    return size >= min_bytes


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _verify_in_revision(revision: str, repo_rel: str, expected_bytes: int) -> None:
    proc = subprocess.run(
        ["git", "-C", str(ROOT), "cat-file", "-s", f"{revision}:{repo_rel}"],
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0 or int(proc.stdout.strip()) != expected_bytes:
        raise ValueError(
            f"{repo_rel} does not match revision {revision} (git cat-file -s failed or size differs)"
        )


def build_manifest(revision: str, *, min_bytes: int = DEFAULT_MIN_BYTES) -> dict:
    files: dict[str, dict[str, int | str]] = {}
    for path in sorted(AUDITS_DIR.rglob("*")):
        if not path.is_file() or not should_archive(path, min_bytes=min_bytes):
            continue
        repo_rel = path.relative_to(ROOT).as_posix()
        size = path.stat().st_size
        _verify_in_revision(revision, repo_rel, size)
        files[repo_rel] = {
            "bytes": size,
            "sha256": _sha256(path),
        }
    return {
        "schema": "oncoref.audit-archive.v1",
        "repo": "pirl-unc/oncoref",
        "revision": revision,
        "files": files,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--revision",
        required=True,
        help="Complete 40-char Git commit SHA already pushed to origin containing the archived files.",
    )
    parser.add_argument(
        "--min-bytes",
        type=int,
        default=DEFAULT_MIN_BYTES,
        help="Archive eligible files at or above this byte size.",
    )
    parser.add_argument(
        "--apply",
        action="store_true",
        help="Write archive-manifest.json and remove archived files from the working tree.",
    )
    args = parser.parse_args(argv)

    manifest = build_manifest(args.revision, min_bytes=args.min_bytes)
    total_bytes = sum(int(entry["bytes"]) for entry in manifest["files"].values())
    print(
        f"Matched {len(manifest['files'])} files "
        f"({total_bytes / 1024 / 1024:.1f} MB) verified in {args.revision}."
    )
    if not args.apply:
        print("Dry run only; pass --apply to write archive-manifest.json and remove files.")
        return 0

    MANIFEST_PATH.write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    for repo_rel in manifest["files"]:
        target = ROOT / repo_rel
        if target.exists():
            target.unlink()
    # Clean up any now-empty directories under docs/audits/.
    for directory in sorted(AUDITS_DIR.rglob("*"), reverse=True):
        if directory.is_dir():
            with contextlib.suppress(OSError):
                directory.rmdir()
    print(f"Wrote {MANIFEST_PATH} and removed {len(manifest['files'])} archived files from HEAD.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
