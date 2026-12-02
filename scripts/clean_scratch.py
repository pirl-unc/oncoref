"""Find and remove duplicate MkDocs sites and stale release clones.

Preserves the canonical git-ignored ``site/`` directory and reusable downloaded
data caches under ``tmp/`` (such as ``tmp/normal-atlas`` or ``tmp/cohort-intake``).
Defaults to dry-run; pass ``--apply`` to delete matched paths.
"""

from __future__ import annotations

import argparse
import contextlib
import json
import os
import shutil
import subprocess
import tempfile
from dataclasses import asdict, dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

# Top-level directories under ./tmp/ that hold reusable downloaded inputs or
# isolated tool environments and must never be auto-deleted as scratch outputs.
PRESERVED_TMP_CACHES = frozenset(
    {
        "cohort-intake",
        "cta-literature-20261107",
        "cta-named-evidence-20261108",
        "cta-quantitative",
        "cta-source-consolidation",
        "cta-source-review",
        "cta_threshold_report",
        "normal-atlas",
        "normal-atlas-venv",
        "plac1-brain",
        "target-catalog-cache",
        "target-category-profiles",
        "tumor-restricted-matrices",
    }
)


@dataclass(frozen=True)
class Candidate:
    kind: str
    path: str
    bytes: int


def _dir_size(path: Path) -> int:
    if not path.exists():
        return 0
    if path.is_symlink() or path.is_file():
        return path.lstat().st_size
    total = 0
    for root, _, files in os.walk(path):
        for name in files:
            fp = Path(root) / name
            with contextlib.suppress(OSError):
                total += fp.lstat().st_size
    return total


def _is_mkdocs_site(path: Path) -> bool:
    if not path.is_dir():
        return False
    return (
        (path / "404.html").is_file()
        and (path / "audits").is_dir()
        and ((path / "api").is_dir() or (path / "antigen-explorer.html").is_file())
    )


def _is_repo_clone(path: Path) -> bool:
    if not path.is_dir():
        return False
    return (path / "pyproject.toml").is_file() and (
        (path / ".git").exists() or ((path / "oncoref").is_dir() and (path / "docs").is_dir())
    )


def _is_build_artifact_dir(name: str) -> bool:
    return (
        name == "dist"
        or name.startswith("dist-")
        or name.startswith("wheel-")
        or name in {"releases", "cancer-only-release", "cancer-only-release-final"}
    )


def scan_repo_tmp(tmp_dir: Path) -> list[Candidate]:
    """Scan ``<repo>/tmp`` for duplicate MkDocs builds, repo clones, and dist dirs."""
    if not tmp_dir.is_dir():
        return []
    candidates: list[Candidate] = []
    for root, dirs, _ in os.walk(tmp_dir):
        current = Path(root)
        if current == tmp_dir:
            dirs[:] = sorted(dirs)
            continue
        rel_parts = current.relative_to(tmp_dir).parts
        top = rel_parts[0]
        if _is_mkdocs_site(current):
            candidates.append(Candidate("mkdocs_site", str(current), _dir_size(current)))
            dirs[:] = []
            continue
        if _is_repo_clone(current):
            candidates.append(Candidate("repo_clone", str(current), _dir_size(current)))
            dirs[:] = []
            continue
        if top in PRESERVED_TMP_CACHES:
            # Never prune build subdirs inside known reusable input caches,
            # though rendered MkDocs sites and repo clones above are still caught.
            continue
        if len(rel_parts) <= 2 and _is_build_artifact_dir(current.name):
            candidates.append(Candidate("build_artifact", str(current), _dir_size(current)))
            dirs[:] = []
    return candidates


def scan_system_tmp(system_tmp: Path, prefix: str = "oncoref") -> list[Candidate]:
    """Scan ``/tmp`` for ``oncoref*`` scratch builds, clones, and temp files."""
    if not system_tmp.is_dir():
        return []
    candidates: list[Candidate] = []
    for entry in sorted(system_tmp.iterdir()):
        if not entry.name.startswith(prefix):
            continue
        if _is_mkdocs_site(entry):
            kind = "system_tmp_mkdocs_site"
        elif _is_repo_clone(entry):
            kind = "system_tmp_repo_clone"
        else:
            kind = "system_tmp_scratch"
        candidates.append(Candidate(kind, str(entry), _dir_size(entry)))
    return candidates


def find_candidates(
    repo_root: Path = ROOT,
    *,
    include_system_tmp: bool = True,
    system_tmp: Path | None = None,
) -> list[Candidate]:
    candidates = scan_repo_tmp(repo_root / "tmp")
    if include_system_tmp:
        bases = (
            [system_tmp] if system_tmp is not None else [Path("/tmp"), Path(tempfile.gettempdir())]
        )
        seen: set[Path] = set()
        for base in bases:
            resolved = base.resolve() if base.exists() else base
            if resolved in seen:
                continue
            seen.add(resolved)
            candidates.extend(scan_system_tmp(base))
    return sorted(candidates, key=lambda c: (-c.bytes, c.path))


def _format_bytes(num_bytes: int) -> str:
    value = float(num_bytes)
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if value < 1024 or unit == "TB":
            return f"{value:.1f} {unit}" if unit != "B" else f"{int(value)} B"
        value /= 1024
    return f"{num_bytes} B"


def apply_cleanup(candidates: list[Candidate], *, repo_root: Path = ROOT) -> int:
    removed_bytes = 0
    for item in candidates:
        target = Path(item.path)
        if not target.exists() and not target.is_symlink():
            continue
        if target.is_symlink() or target.is_file():
            target.unlink()
        else:
            shutil.rmtree(target)
        removed_bytes += item.bytes
    if (repo_root / ".git").exists():
        subprocess.run(
            ["git", "-C", str(repo_root), "worktree", "prune"],
            check=False,
            capture_output=True,
        )
    return removed_bytes


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--apply",
        action="store_true",
        help="Delete matched redundant outputs (default is dry-run).",
    )
    parser.add_argument(
        "--no-system-tmp",
        action="store_true",
        help="Skip scanning /tmp/oncoref*.",
    )
    parser.add_argument(
        "--json",
        action="store_true",
        help="Emit JSON output.",
    )
    args = parser.parse_args(argv)

    candidates = find_candidates(ROOT, include_system_tmp=not args.no_system_tmp)
    total_bytes = sum(c.bytes for c in candidates)

    if args.apply:
        removed_bytes = apply_cleanup(candidates, repo_root=ROOT)
    else:
        removed_bytes = 0

    if args.json:
        print(
            json.dumps(
                {
                    "applied": args.apply,
                    "count": len(candidates),
                    "total_bytes": total_bytes,
                    "removed_bytes": removed_bytes,
                    "candidates": [asdict(c) for c in candidates],
                },
                indent=2,
            )
        )
        return 0

    if not candidates:
        print("No redundant MkDocs sites, repo clones, or scratch build directories found.")
        return 0

    for item in candidates:
        print(f"{_format_bytes(item.bytes):>10}  {item.kind:<24}  {item.path}")
    verb = "Removed" if args.apply else "Reclaimable (pass --apply to delete)"
    print(f"\n{verb}: {_format_bytes(total_bytes)} across {len(candidates)} item(s).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
