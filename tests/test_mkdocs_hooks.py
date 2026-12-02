import importlib.util
import shutil
import sys
from pathlib import Path

import pytest


def _load_script(name: str, relative_path: str):
    spec = importlib.util.spec_from_file_location(name, Path(relative_path))
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


hooks = _load_script("mkdocs_hooks", "scripts/mkdocs_hooks.py")
clean_scratch = _load_script("clean_scratch", "scripts/clean_scratch.py")


def test_cow_copy_file_creates_isolated_copy_and_preserves_source(tmp_path):
    src = tmp_path / "docs" / "table.csv.gz"
    src.parent.mkdir(parents=True)
    src.write_bytes(b"original-bytes" * 100)

    dst = tmp_path / "site" / "table.csv.gz"
    hooks.cow_copy_file(str(src), str(dst))
    assert dst.read_bytes() == src.read_bytes()

    # Overwriting or deleting the copied site file must never affect the source.
    dst.write_bytes(b"mutated-site-bytes")
    assert src.read_bytes() == b"original-bytes" * 100

    # Re-copying over an existing destination must replace it cleanly.
    hooks.cow_copy_file(str(src), str(dst))
    assert dst.read_bytes() == b"original-bytes" * 100

    dst.unlink()
    assert src.exists()


def test_cow_copy_file_handles_directory_target_and_same_file(tmp_path):
    src = tmp_path / "report.html"
    src.write_text("<html>ok</html>", encoding="utf-8")

    out_dir = tmp_path / "out"
    out_dir.mkdir()
    hooks.cow_copy_file(str(src), str(out_dir))
    assert (out_dir / "report.html").read_text(encoding="utf-8") == "<html>ok</html>"

    with pytest.raises(shutil.SameFileError):
        hooks.cow_copy_file(str(src), str(src))


def test_mkdocs_hook_restores_copy_file_on_post_build_and_error():
    mkdocs_utils = pytest.importorskip("mkdocs.utils")

    original = mkdocs_utils.copy_file
    hooks.on_pre_build(config=None)
    assert mkdocs_utils.copy_file is hooks.cow_copy_file
    hooks.on_post_build(config=None)
    assert mkdocs_utils.copy_file is original

    hooks.on_pre_build(config=None)
    assert mkdocs_utils.copy_file is hooks.cow_copy_file
    hooks.on_build_error(error=RuntimeError("boom"))
    assert mkdocs_utils.copy_file is original


def test_clean_scratch_finds_duplicate_sites_and_preserves_caches(tmp_path):
    repo_tmp = tmp_path / "tmp"
    # Reusable input cache must be preserved.
    cache_file = repo_tmp / "normal-atlas" / "counts.parquet"
    cache_file.parent.mkdir(parents=True)
    cache_file.write_bytes(b"cached-input")

    # Duplicate rendered MkDocs site inside ./tmp must be flagged.
    dup_site = repo_tmp / "feature-site"
    (dup_site / "api").mkdir(parents=True)
    (dup_site / "audits").mkdir(parents=True)
    (dup_site / "404.html").write_text("404", encoding="utf-8")

    # Nested repo clone inside ./tmp must be flagged.
    clone = repo_tmp / "release-check" / "source-clean"
    (clone / "oncoref").mkdir(parents=True)
    (clone / "docs").mkdir(parents=True)
    (clone / "pyproject.toml").write_text("[project]\nname='oncoref'\n", encoding="utf-8")

    # Stale dist directory inside ./tmp must be flagged.
    dist_dir = repo_tmp / "release-check" / "dist-final"
    dist_dir.mkdir(parents=True)
    (dist_dir / "oncoref.whl").write_bytes(b"wheel")

    # System /tmp/oncoref* scratch must be flagged, unrelated /tmp entries ignored.
    sys_tmp = tmp_path / "sys_tmp"
    sys_site = sys_tmp / "oncoref-pr-site"
    (sys_site / "api").mkdir(parents=True)
    (sys_site / "audits").mkdir(parents=True)
    (sys_site / "404.html").write_text("404", encoding="utf-8")
    unrelated = sys_tmp / "other-project"
    unrelated.mkdir(parents=True)
    (unrelated / "keep.txt").write_text("keep", encoding="utf-8")

    candidates = clean_scratch.find_candidates(
        tmp_path, include_system_tmp=True, system_tmp=sys_tmp
    )
    found_paths = {Path(c.path): c.kind for c in candidates}

    assert found_paths == {
        dup_site: "mkdocs_site",
        clone: "repo_clone",
        dist_dir: "build_artifact",
        sys_site: "system_tmp_mkdocs_site",
    }

    clean_scratch.apply_cleanup(candidates, repo_root=tmp_path)
    assert cache_file.exists()
    assert unrelated.exists()
    assert not dup_site.exists()
    assert not clone.exists()
    assert not dist_dir.exists()
    assert not sys_site.exists()


def test_mkdocs_hook_rewrites_archived_audit_links(tmp_path):
    import json

    docs = tmp_path / "docs"
    (docs / "audits" / "old-run").mkdir(parents=True)
    (docs / "audits" / "old-run" / "kept.csv").write_text("a,b\n1,2\n", encoding="utf-8")
    rev = "a" * 40
    manifest = {
        "schema": "oncoref.audit-archive.v1",
        "repo": "pirl-unc/oncoref",
        "revision": rev,
        "files": {
            "docs/audits/old-run/big.csv.gz": {"bytes": 200_000, "sha256": "0" * 64},
            "docs/audits/old-run/explore.html": {"bytes": 5_000_000, "sha256": "1" * 64},
            "docs/audits/old-run/kept.csv": {"bytes": 8, "sha256": "2" * 64},
        },
    }
    (docs / "audits" / "archive-manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
    hooks._ARCHIVE_CACHE.clear()

    md = (
        "[data](big.csv.gz) "
        "[explore](explore.html#gene) "
        "[kept](kept.csv) "
        '<a href="big.csv.gz?dl=1">html-link</a>'
    )
    out = hooks.rewrite_archived_links(md, "audits/old-run/index.md", docs)
    assert (
        f"https://raw.githubusercontent.com/pirl-unc/oncoref/{rev}/docs/audits/old-run/big.csv.gz"
        in out
    )
    assert (
        f"https://github.com/pirl-unc/oncoref/blob/{rev}/docs/audits/old-run/explore.html#gene"
        in out
    )
    assert "[kept](kept.csv)" in out
    assert (
        f"https://raw.githubusercontent.com/pirl-unc/oncoref/{rev}/docs/audits/old-run/big.csv.gz?dl=1"
        in out
    )


def test_audit_archive_resolves_cached_and_verifies_sha256(tmp_path, monkeypatch):
    import hashlib
    import json

    from oncoref import audit_archive

    body = b"archived-audit-payload"
    sha = hashlib.sha256(body).hexdigest()
    rev = "b" * 40
    manifest = {
        "schema": "oncoref.audit-archive.v1",
        "repo": "pirl-unc/oncoref",
        "revision": rev,
        "files": {
            "docs/audits/sample/table.csv.gz": {"bytes": len(body), "sha256": sha},
        },
    }
    (tmp_path / "docs" / "audits" / "sample").mkdir(parents=True)
    (tmp_path / "docs" / "audits" / "archive-manifest.json").write_text(
        json.dumps(manifest), encoding="utf-8"
    )
    (tmp_path / "docs" / "audits" / "sample" / "local.txt").write_text("local", encoding="utf-8")
    monkeypatch.setenv(audit_archive.CACHE_DIR_ENV_KEY, str(tmp_path / "cache"))
    monkeypatch.setattr(audit_archive, "_fetch_from_git", lambda root, r, rel: None)
    monkeypatch.setattr(audit_archive, "_fetch_from_http", lambda rel, m: body)
    audit_archive.clear_manifest_cache()

    ad = audit_archive.audit_dir("sample", root=tmp_path)
    assert (ad / "local.txt").read_text(encoding="utf-8") == "local"
    resolved = ad / "table.csv.gz"
    assert resolved.read_bytes() == body
    assert str(tmp_path / "cache") in str(resolved)

    # Corrupted payload must fail closed before writing cache.
    bad_rel = "docs/audits/sample/bad.csv.gz"
    manifest["files"][bad_rel] = {"bytes": len(body), "sha256": "f" * 64}
    (tmp_path / "docs" / "audits" / "archive-manifest.json").write_text(
        json.dumps(manifest), encoding="utf-8"
    )
    audit_archive.clear_manifest_cache()
    with pytest.raises(ValueError, match="checksum mismatch"):
        audit_archive.resolve_path(tmp_path, bad_rel)


def test_audit_archive_http_retries_and_repairs_tampered_same_size_cache(tmp_path, monkeypatch):
    import hashlib
    import json

    import requests

    from oncoref import audit_archive

    body = b"expected-archived-data"
    sha = hashlib.sha256(body).hexdigest()
    rev = "c" * 40
    manifest = {
        "schema": "oncoref.audit-archive.v1",
        "repo": "pirl-unc/oncoref",
        "revision": rev,
        "files": {
            "docs/audits/sample/retry.csv.gz": {"bytes": len(body), "sha256": sha},
        },
    }
    (tmp_path / "docs" / "audits" / "sample").mkdir(parents=True)
    (tmp_path / "docs" / "audits" / "archive-manifest.json").write_text(
        json.dumps(manifest), encoding="utf-8"
    )
    monkeypatch.setenv(audit_archive.CACHE_DIR_ENV_KEY, str(tmp_path / "cache"))
    monkeypatch.setattr(audit_archive, "_fetch_from_git", lambda root, r, rel: None)
    monkeypatch.setattr(audit_archive.time, "sleep", lambda _: None)
    audit_archive.clear_manifest_cache()

    calls = []

    class FakeSession:
        def get(self, url, timeout=120):
            calls.append(url)
            resp = requests.Response()
            resp.url = url
            if len(calls) == 1:
                resp.status_code = 503
                resp._content = b"unavailable"
            elif len(calls) == 2:
                resp.status_code = 429
                resp.headers["Retry-After"] = "0"
                resp._content = b"rate limited"
            else:
                resp.status_code = 200
                resp._content = body
            return resp

    monkeypatch.setattr(audit_archive, "_get_http_session", lambda: FakeSession())

    resolved = audit_archive.resolve_path(tmp_path, "docs/audits/sample/retry.csv.gz")
    assert resolved.read_bytes() == body
    assert len(calls) == 3

    # Tamper with cached file keeping exact byte length; clear in-process verification
    # cache to simulate a fresh process and verify self-healing re-fetch.
    resolved.write_bytes(b"X" * len(body))
    audit_archive.clear_manifest_cache()
    healed = audit_archive.resolve_path(tmp_path, "docs/audits/sample/retry.csv.gz")
    assert healed.read_bytes() == body
    assert len(calls) == 4


def test_mkdocs_hook_rewrites_archived_js_fetch_urls(tmp_path):
    import json

    docs = tmp_path / "docs"
    (docs / "audits" / "explorer-run").mkdir(parents=True)
    rev = "d" * 40
    manifest = {
        "schema": "oncoref.audit-archive.v1",
        "repo": "pirl-unc/oncoref",
        "revision": rev,
        "files": {
            "docs/audits/explorer-run/data.json.gz": {"bytes": 500_000, "sha256": "0" * 64},
            "docs/audits/other-run/review.json": {"bytes": 200_000, "sha256": "1" * 64},
        },
    }
    (docs / "audits" / "archive-manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
    hooks._ARCHIVE_CACHE.clear()

    js = (
        'const r=fetch("../other-run/review.json");\n'
        "async function readGzip(path){const response=await fetch(path+'?v=1');return response;}\n"
    )
    out = hooks.rewrite_archived_js(js, "audits/explorer-run/explorer.js", docs)
    assert (
        f'fetch("https://raw.githubusercontent.com/pirl-unc/oncoref/{rev}/docs/audits/other-run/review.json")'
        in out
    )
    assert (
        f'fetch("https://raw.githubusercontent.com/pirl-unc/oncoref/{rev}/docs/audits/explorer-run/"+path+'
        in out
    )
