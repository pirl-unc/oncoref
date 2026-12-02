"""MkDocs build hooks for CoW static copies and archived audit link rewriting.

1. On copy-on-write filesystems (macOS APFS via ``clonefile`` and Linux reflinks
   via ``FICLONE``), copying ``docs/`` static assets into ``site/`` clones file
   extents without allocating duplicate disk blocks while preserving independent
   inodes (so later edits or unlinks in ``site/`` never affect ``docs/``).
2. Links in Markdown pages or kept HTML audit reports that point to historical
   audit files externalized into ``docs/audits/archive-manifest.json`` are
   rewritten to immutable GitHub URLs at the pinned archive commit SHA so
   ``mkdocs build --strict`` and GitHub Pages stay fast, small, and link-valid.
"""

from __future__ import annotations

import contextlib
import ctypes
import html
import json
import os
import posixpath
import re
import shutil
import sys
from collections.abc import Callable
from pathlib import Path
from urllib.parse import quote, urlsplit

_FICLONE = 0x40049409
_ORIGINAL_COPY_FILE: Callable[[str, str], None] | None = None
_MACOS_CLONEFILE = None
_ARCHIVE_CACHE: dict[str, tuple[dict[str, str], Path]] = {}

_MD_LINK_RE = re.compile(r"(\]\()([^)\s]+)((?:\s+\"[^\"]*\")?\))")
_HTML_ATTR_RE = re.compile(r"(\b(?:href|src)\s*=\s*)([\"'])(.*?)(\2)", re.IGNORECASE)
_JS_FETCH_LITERAL_RE = re.compile(r"(\bfetch\s*\(\s*)([\"'])([^\"']+)(\2)")
_JS_READ_GZIP_RE = re.compile(
    r"(function\s+readGzip\s*\(\s*path\s*\)\s*\{\s*const\s+response\s*=\s*await\s+fetch\s*\()(\s*path\b)"
)

if sys.platform == "darwin":
    try:
        _libc = ctypes.CDLL("/usr/lib/libSystem.B.dylib", use_errno=True)
        _clonefile = _libc.clonefile
        _clonefile.argtypes = [ctypes.c_char_p, ctypes.c_char_p, ctypes.c_uint32]
        _clonefile.restype = ctypes.c_int
        _MACOS_CLONEFILE = _clonefile
    except OSError:
        _MACOS_CLONEFILE = None


def _try_cow_clone(source_path: str, output_path: str) -> bool:
    """Attempt a copy-on-write clone from ``source_path`` to ``output_path``."""
    temp_path = f"{output_path}.cow-{os.getpid()}.tmp"
    if _MACOS_CLONEFILE is not None:
        try:
            if os.path.lexists(temp_path):
                os.unlink(temp_path)
            rc = _MACOS_CLONEFILE(os.fsencode(source_path), os.fsencode(temp_path), 0)
            if rc == 0:
                os.replace(temp_path, output_path)
                return True
        except OSError:
            pass
        finally:
            if os.path.lexists(temp_path):
                with contextlib.suppress(OSError):
                    os.unlink(temp_path)
        return False

    if sys.platform.startswith("linux"):
        try:
            import fcntl

            with (
                open(source_path, "rb") as src_fh,
                open(temp_path, "wb") as dst_fh,
            ):
                fcntl.ioctl(dst_fh.fileno(), _FICLONE, src_fh.fileno())
            os.replace(temp_path, output_path)
            return True
        except OSError:
            if os.path.lexists(temp_path):
                with contextlib.suppress(OSError):
                    os.unlink(temp_path)
            return False

    return False


def cow_copy_file(source_path: str, output_path: str) -> None:
    """Drop-in replacement for ``mkdocs.utils.copy_file`` using CoW cloning."""
    output_dir = os.path.dirname(output_path)
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)
    if os.path.isdir(output_path):
        output_path = os.path.join(output_path, os.path.basename(source_path))
    if os.path.exists(output_path) and os.path.samefile(source_path, output_path):
        raise shutil.SameFileError(f"{source_path!r} and {output_path!r} are the same file")
    if _try_cow_clone(source_path, output_path):
        return
    shutil.copyfile(source_path, output_path)


def _archive_urls_for_docs(docs_dir: Path) -> tuple[dict[str, str], Path]:
    key = str(docs_dir.resolve())
    cached = _ARCHIVE_CACHE.get(key)
    if cached is not None:
        return cached
    manifest_path = docs_dir / "audits" / "archive-manifest.json"
    urls: dict[str, str] = {}
    if manifest_path.is_file():
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        repo = manifest.get("repo", "")
        revision = manifest.get("revision", "")
        for repo_rel in manifest.get("files", {}):
            if not repo_rel.startswith("docs/"):
                continue
            docs_rel = repo_rel.removeprefix("docs/")
            if (docs_dir / docs_rel).is_file():
                continue
            quoted = quote(repo_rel, safe="/")
            if repo_rel.lower().endswith(".html"):
                urls[docs_rel] = f"https://github.com/{repo}/blob/{revision}/{quoted}"
            else:
                urls[docs_rel] = f"https://raw.githubusercontent.com/{repo}/{revision}/{quoted}"
    result = (urls, docs_dir)
    _ARCHIVE_CACHE[key] = result
    return result


def _resolve_archived_target(
    raw_target: str, page_dir_posix: str, archive_urls: dict[str, str]
) -> str | None:
    parsed = urlsplit(raw_target)
    if parsed.scheme and parsed.scheme not in {"http", "https"}:
        return None
    if parsed.netloc and parsed.netloc != "pirl-unc.github.io":
        return None
    if not parsed.path:
        return None
    if parsed.path.startswith("/oncoref/"):
        rel = parsed.path.removeprefix("/oncoref/")
    elif parsed.netloc or parsed.path.startswith("/"):
        return None
    else:
        rel = posixpath.normpath(posixpath.join(page_dir_posix, parsed.path))
    url = archive_urls.get(rel)
    if url is None:
        return None
    if parsed.query:
        url += "?" + parsed.query
    if parsed.fragment:
        url += "#" + parsed.fragment
    return url


def rewrite_archived_links(markdown: str, page_src_uri: str, docs_dir: Path) -> str:
    """Rewrite Markdown and inline-HTML links targeting archived audit files."""
    archive_urls, _ = _archive_urls_for_docs(docs_dir)
    if not archive_urls:
        return markdown
    page_dir = posixpath.dirname(page_src_uri)

    def replace_md(match: re.Match[str]) -> str:
        raw = match.group(2)
        rewritten = _resolve_archived_target(raw, page_dir, archive_urls)
        if rewritten is None:
            return match.group(0)
        return match.group(1) + rewritten + match.group(3)

    def replace_html(match: re.Match[str]) -> str:
        raw = html.unescape(match.group(3))
        rewritten = _resolve_archived_target(raw, page_dir, archive_urls)
        if rewritten is None:
            return match.group(0)
        return match.group(1) + match.group(2) + html.escape(rewritten, quote=True) + match.group(4)

    updated = _MD_LINK_RE.sub(replace_md, markdown)
    return _HTML_ATTR_RE.sub(replace_html, updated)


def _rewrite_static_html_reports(site_dir: Path, docs_dir: Path) -> None:
    archive_urls, _ = _archive_urls_for_docs(docs_dir)
    if not archive_urls:
        return
    audits_site = site_dir / "audits"
    if not audits_site.is_dir():
        return
    for page in sorted(audits_site.rglob("*.html")):
        rel = page.relative_to(site_dir).as_posix()
        # Only rewrite copied static HTML files (not MkDocs-rendered index.html pages,
        # whose markdown links were already rewritten in on_page_markdown).
        if not (docs_dir / rel).is_file():
            continue
        page_dir = posixpath.dirname(rel)

        def replace_html(match: re.Match[str], current_dir: str = page_dir) -> str:
            raw = html.unescape(match.group(3))
            rewritten = _resolve_archived_target(raw, current_dir, archive_urls)
            if rewritten is None:
                return match.group(0)
            return (
                match.group(1)
                + match.group(2)
                + html.escape(rewritten, quote=True)
                + match.group(4)
            )

        original = page.read_text(encoding="utf-8")
        rewritten_text = _HTML_ATTR_RE.sub(replace_html, original)
        if rewritten_text != original:
            page.write_text(rewritten_text, encoding="utf-8")


def _archive_manifest_meta(docs_dir: Path) -> tuple[str, str]:
    manifest_path = docs_dir / "audits" / "archive-manifest.json"
    if not manifest_path.is_file():
        return "", ""
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    return manifest.get("repo", ""), manifest.get("revision", "")


def rewrite_archived_js(script_text: str, js_rel: str, docs_dir: Path) -> str:
    """Rewrite relative JS ``fetch()`` calls targeting archived audit files."""
    archive_urls, _ = _archive_urls_for_docs(docs_dir)
    if not archive_urls:
        return script_text
    js_dir = posixpath.dirname(js_rel)

    def replace_fetch(match: re.Match[str]) -> str:
        raw = match.group(3)
        rewritten = _resolve_archived_target(raw, js_dir, archive_urls)
        if rewritten is None:
            return match.group(0)
        return match.group(1) + match.group(2) + rewritten + match.group(4)

    updated = _JS_FETCH_LITERAL_RE.sub(replace_fetch, script_text)

    data_gz_rel = posixpath.normpath(posixpath.join(js_dir, "data.json.gz"))
    if data_gz_rel in archive_urls:
        repo, revision = _archive_manifest_meta(docs_dir)
        if repo and revision:
            base_url = (
                f"https://raw.githubusercontent.com/{repo}/{revision}/"
                f"{quote('docs/' + js_dir.rstrip('/') + '/', safe='/')}"
            )
            updated = _JS_READ_GZIP_RE.sub(
                lambda m: f"{m.group(1)}{json.dumps(base_url)}+{m.group(2)}",
                updated,
            )
    return updated


def _rewrite_static_js_assets(site_dir: Path, docs_dir: Path) -> None:
    archive_urls, _ = _archive_urls_for_docs(docs_dir)
    if not archive_urls:
        return
    audits_site = site_dir / "audits"
    if not audits_site.is_dir():
        return
    for script in sorted(audits_site.rglob("*.js")):
        rel = script.relative_to(site_dir).as_posix()
        if not (docs_dir / rel).is_file():
            continue
        original = script.read_text(encoding="utf-8")
        rewritten_text = rewrite_archived_js(original, rel, docs_dir)
        if rewritten_text != original:
            script.write_text(rewritten_text, encoding="utf-8")


def on_pre_build(config) -> None:
    from mkdocs import utils as mkdocs_utils

    _ARCHIVE_CACHE.clear()
    global _ORIGINAL_COPY_FILE
    if _ORIGINAL_COPY_FILE is None:
        _ORIGINAL_COPY_FILE = mkdocs_utils.copy_file
    mkdocs_utils.copy_file = cow_copy_file


def on_page_markdown(markdown: str, page, config, files) -> str:
    docs_dir = Path(config["docs_dir"])
    return rewrite_archived_links(markdown, page.file.src_uri, docs_dir)


def _restore_copy_file() -> None:
    global _ORIGINAL_COPY_FILE
    if _ORIGINAL_COPY_FILE is not None:
        from mkdocs import utils as mkdocs_utils

        mkdocs_utils.copy_file = _ORIGINAL_COPY_FILE
        _ORIGINAL_COPY_FILE = None


def on_post_build(config) -> None:
    try:
        if config is not None:
            site_dir = Path(config["site_dir"])
            docs_dir = Path(config["docs_dir"])
            _rewrite_static_html_reports(site_dir, docs_dir)
            _rewrite_static_js_assets(site_dir, docs_dir)
    finally:
        _restore_copy_file()


def on_build_error(error) -> None:
    _restore_copy_file()
