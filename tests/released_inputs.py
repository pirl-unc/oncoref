"""Exact bytes of files that dated receipts bound, after the live file moved on.

A receipt names a repository path and a hash. If the live file still has that hash
it is used. Otherwise the bytes come from a frozen fixture set that records the same
path with the same hash. Nothing is accepted on the strength of its name alone.
"""

import hashlib
import json
from pathlib import Path

from oncoref import audit_archive

ROOT = Path(__file__).resolve().parents[1]
FIXTURES = [
    ROOT / "tests/fixtures/release-1.68-inputs",
    ROOT / "tests/fixtures/release-1.65-inputs",
    ROOT / "tests/fixtures/release-1.50-inputs",
    ROOT / "tests/fixtures/release-1.49-inputs",
    ROOT / "tests/fixtures/release-1.48-inputs",
    ROOT / "tests/fixtures/release-1.45-inputs",
    ROOT / "tests/fixtures/release-1.40-inputs",
    ROOT / "tests/fixtures/release-1.39-inputs",
    ROOT / "tests/fixtures/release-1.38-inputs",
    ROOT / "tests/fixtures/release-1.37-inputs",
    ROOT / "tests/fixtures/cta-1.31-inputs",
    ROOT / "tests/fixtures/cta-1.21-inputs",
]


def _recorded(folder: Path) -> dict:
    receipt = json.loads((folder / "manifest.json").read_text())
    if "files" in receipt:
        return {name: entry["sha256"] for name, entry in receipt["files"].items()}
    return receipt["sha256"]


def _managed_reference_path(name: str, expected: str) -> Path | None:
    """Resolve a superseded managed reference asset via its pinned version in reference-releases.json."""
    from oncoref import reference_data

    filename = Path(name).name
    for source_name, spec in reference_data.REFERENCE_SOURCES.items():
        if spec.get("filename") != filename:
            continue
        for version, pin in spec.get("pins", {}).items():
            if pin.get("sha256") == expected:
                candidate = reference_data.ensure(source_name, version)
                if hashlib.sha256(candidate.read_bytes()).hexdigest() == expected:
                    return candidate
    return None


def path(name: str, expected: str) -> Path:
    """Live path if it still has the bound hash, else the archived, frozen, or managed copy."""
    current = audit_archive.resolve_path(ROOT, name)
    if current.is_file() and hashlib.sha256(current.read_bytes()).hexdigest() == expected:
        return current
    for folder in FIXTURES:
        if _recorded(folder).get(name) == expected:
            frozen = folder / name
            assert hashlib.sha256(frozen.read_bytes()).hexdigest() == expected, name
            return frozen
    managed = _managed_reference_path(name, expected)
    if managed is not None:
        return managed
    raise AssertionError(f"{name} no longer has the bound hash and no frozen copy records it")


def read(name: str, expected: str) -> bytes:
    return path(name, expected).read_bytes()
