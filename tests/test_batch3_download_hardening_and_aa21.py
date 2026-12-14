"""Regression tests for Batch 3: datacache-backed download hardening (#834) and AA21 selenocysteine (#837 Step 1)."""

from __future__ import annotations

import hashlib
import io
import json
import tarfile
import zipfile
from pathlib import Path

import datacache
import datacache.streaming
import pandas as pd
import pytest
import requests

from oncoref import (
    _downloads,
    antigens,
    data_bundle,
    peptide_subtraction,
    reference_data,
    sequence_bundle,
    source_matrices,
)
from oncoref.peptide_subtraction import CodingVariant, MatchPolicy, PeptideIndex, kmers


def _sha256(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def _fake_response(
    url: str,
    payload: bytes,
    *,
    content_length: int | None = None,
    status: int = 200,
) -> requests.Response:
    response = requests.Response()
    response.url = url
    response.status_code = status
    response.raw = io.BytesIO(payload)
    response.headers["Content-Length"] = str(
        len(payload) if content_length is None else content_length
    )
    return response


# --- #834: datacache-backed pinned retries, diagnostics, and URL redaction ---------------


def test_fetch_file_retries_transient_empty_and_truncated_responses_without_leaking_url(
    tmp_path, monkeypatch, capsys
):
    payload = b"verified-pinned-payload-bytes"
    expected_sha = _sha256(payload)
    signed_url = "https://objects.example.test/asset.tsv?X-Amz-Signature=SECRET_TOKEN"
    responses = [
        _fake_response(signed_url, b"", content_length=0),
        _fake_response(signed_url, payload[:4], content_length=len(payload)),
        _fake_response(signed_url, payload, content_length=len(payload)),
    ]
    calls: list[str] = []

    def fake_get(url, **kwargs):
        calls.append(url)
        return responses[len(calls) - 1]

    monkeypatch.setattr(requests, "get", fake_get)
    monkeypatch.setattr(datacache.streaming.time, "sleep", lambda _delay: None)

    dest = tmp_path / "asset.tsv"
    result = _downloads.fetch_file(
        signed_url,
        dest,
        label="pinned asset",
        expected_sha256=expected_sha,
        expected_size=len(payload),
    )
    assert result == dest
    assert dest.read_bytes() == payload
    assert len(calls) == 3
    assert list(tmp_path.iterdir()) == [dest]
    err = capsys.readouterr().err
    assert "SECRET_TOKEN" not in err


def test_fetch_file_mismatch_reports_bytes_and_sha_and_preserves_destination(tmp_path, monkeypatch):
    expected_payload = b"expected-bytes-12345"
    bad_payload = b"wrong-bytes"
    expected_sha = _sha256(expected_payload)
    signed_url = "https://objects.example.test/asset.tsv?X-Amz-Signature=DO_NOT_LEAK"
    dest = tmp_path / "asset.tsv"
    dest.write_bytes(b"existing-good-copy")

    monkeypatch.setattr(
        requests,
        "get",
        lambda url, **kwargs: _fake_response(url, bad_payload),
    )

    with pytest.raises(datacache.FileValidationError) as exc_info:
        _downloads.fetch_file(
            signed_url,
            dest,
            label="pinned asset",
            force=True,
            expected_sha256=expected_sha,
            expected_size=len(expected_payload),
        )
    msg = str(exc_info.value)
    assert "DO_NOT_LEAK" not in msg
    assert f"expected {len(expected_payload)} bytes, found {len(bad_payload)}" in msg
    assert _sha256(bad_payload) in msg
    # Pre-existing valid destination must remain untouched and staging cleaned up.
    assert dest.read_bytes() == b"existing-good-copy"
    assert list(tmp_path.iterdir()) == [dest]


def test_reference_data_download_retries_transient_empty_zip_and_sanitizes_errors(
    tmp_path, monkeypatch
):
    tsv_bytes = b"Gene\tTissue\tTPM\nENSG000001\ttestis\t50.0\n"
    zip_buf = io.BytesIO()
    with zipfile.ZipFile(zip_buf, "w") as zf:
        zf.writestr("sample.tsv", tsv_bytes)
    zip_bytes = zip_buf.getvalue()

    signed_url = "https://objects.example.test/ref.tsv.zip?X-Amz-Signature=REF_SECRET"
    spec = {
        "filename": "sample.tsv",
        "default": "v1",
        "urls": {"v1": signed_url},
        "pins": {
            "v1": {
                "archive_sha256": _sha256(zip_bytes),
                "sha256": _sha256(tsv_bytes),
                "bytes": len(tsv_bytes),
            }
        },
    }
    monkeypatch.setattr(reference_data, "_source", lambda name: spec)
    monkeypatch.setattr(reference_data, "cache_dir", lambda: tmp_path)
    monkeypatch.setattr(datacache.streaming.time, "sleep", lambda _delay: None)

    attempts = [b"", zip_bytes]
    seen = []

    def fake_get(url, **kwargs):
        seen.append(url)
        return _fake_response(url, attempts[len(seen) - 1])

    monkeypatch.setattr(requests, "get", fake_get)

    path = reference_data.download("test_ref", "v1", verbose=False)
    assert path.read_bytes() == tsv_bytes
    assert len(seen) == 2

    # Persistent mismatch reports byte + SHA-256 diagnostics and strips query token.
    monkeypatch.setattr(requests, "get", lambda url, **kwargs: _fake_response(url, b"bad"))
    with pytest.raises(reference_data.ReferenceDataError) as exc_info:
        reference_data.download("test_ref", "v1", force=True, verbose=False)
    err_msg = str(exc_info.value)
    assert "REF_SECRET" not in err_msg
    assert "(3 bytes)" in err_msg
    assert _sha256(b"bad") in err_msg
    assert _sha256(zip_bytes) in err_msg
    # Prior verified file survives the failed forced refresh.
    assert path.read_bytes() == tsv_bytes


def test_overlay_clears_prior_datacache_store_layout_so_active_tree_matches(
    tmp_path, monkeypatch, http_downloads
):
    base = tmp_path / "v5.23.18"
    root = tmp_path / f"v{data_bundle.DATA_VERSION}"
    base.mkdir(parents=True)
    for rel in data_bundle.DOWNLOADABLE_PATHS:
        target = base / rel
        if "." in Path(rel).name:
            target.write_text("base-content\n")
        else:
            target.mkdir(parents=True, exist_ok=True)
            (target / "shard.parquet").write_bytes(b"PAR1base")

    # Seed `root` as a prior datacache store with stale generation files.
    stale_tar = tmp_path / "stale.tar.gz"
    stale_src = tmp_path / "stale-src"
    stale_src.mkdir()
    (stale_src / "pan-cancer-expression.csv").write_text("stale-generation\n")
    with tarfile.open(stale_tar, "w:gz") as tf:
        tf.add(stale_src / "pan-cancer-expression.csv", arcname="pan-cancer-expression.csv")
    http_downloads(lambda _url: stale_tar.read_bytes())
    datacache.install_archive(
        root,
        [{"url": "https://example.test/stale.tar.gz"}],
        force=True,
        verified=False,
    )
    assert (data_bundle._active_bundle_tree(root) / "pan-cancer-expression.csv").read_text() == (
        "stale-generation\n"
    )

    changed = "pan-cancer-expression.csv"
    overlay_src = tmp_path / "overlay-src"
    overlay_src.mkdir()
    (overlay_src / changed).write_text("overlay-replacement\n")
    overlay_tar = tmp_path / "overlay.tar.gz"
    with tarfile.open(overlay_tar, "w:gz") as tf:
        tf.add(overlay_src / changed, arcname=changed)
    overlay_bytes = overlay_tar.read_bytes()

    manifest = {
        "bundle_layout": "overlay",
        "tarball": {
            "filename": "overlay.tar.gz",
            "url": "https://example.test/overlay.tar.gz",
            "bytes": len(overlay_bytes),
            "sha256": _sha256(overlay_bytes),
        },
        "overlay": {
            "paths": [changed],
            "deleted_paths": [],
            "file_count": 1,
        },
    }
    monkeypatch.setenv("CANCERDATA_BUNDLED_DATA", str(root))
    http_downloads(lambda _url: overlay_bytes)

    data_bundle._download_and_apply_overlay(
        "https://example.test/overlay.tar.gz?token=HIDE_ME",
        root,
        base_root=base,
        verbose=False,
        release_manifest=manifest,
    )
    # Active tree must now point directly at `root`, reading the overlay content rather than stale generation.
    active = data_bundle._active_bundle_tree(root)
    assert active == root
    assert (active / changed).read_text() == "overlay-replacement\n"


def test_source_matrix_fetch_sanitizes_signed_url_and_passes_timeout(tmp_path, monkeypatch):
    dest = tmp_path / "LUAD.parquet"
    monkeypatch.setattr(source_matrices, "local_path", lambda code, version=None: dest)
    monkeypatch.setattr(
        source_matrices,
        "release_url",
        lambda code, version=None: "https://objects.example.test/LUAD.parquet?sig=SM_SECRET",
    )
    seen_timeouts: list[object] = []

    def fake_urlopen(url, timeout=None):
        seen_timeouts.append(timeout)
        raise OSError(f"reset while reading {url}")

    monkeypatch.setattr(source_matrices.urllib.request, "urlopen", fake_urlopen)
    with pytest.raises(source_matrices.SourceMatrixError) as exc_info:
        source_matrices.fetch("LUAD", verbose=False)
    assert seen_timeouts == [180]
    assert "SM_SECRET" not in str(exc_info.value)


def test_sequence_bundle_ensure_retries_transient_short_archive_and_reports_diagnostics(
    tmp_path, monkeypatch
):
    coverage_bytes = json.dumps({"missing_translations": ["ENSG00000000001"]}).encode()
    payload_map = {
        "records.jsonl.gz": b"",
        "orfdata-proteome.json.gz": b"{}",
        "decisions.csv.gz": b"",
        "coverage.json": coverage_bytes,
    }
    manifest = {
        "schema": sequence_bundle.SCHEMA,
        "schema_version": 1,
        "bundle_id": "oncoref.sequence-bundle.test:v1",
        "role_policy_id": sequence_bundle.ROLE_POLICY_ID,
        "orfdata_identity": "test-orfdata",
        "payloads": {
            name: {"bytes": len(data), "sha256": _sha256(data)}
            for name, data in payload_map.items()
        },
    }
    manifest_bytes = json.dumps(manifest).encode()
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as zf:
        zf.writestr("manifest.json", manifest_bytes)
        for name, data in payload_map.items():
            zf.writestr(name, data)
    good_zip = buf.getvalue()

    pin = {
        "bundle_id": manifest["bundle_id"],
        "url": "https://objects.example.test/seq.zip?X-Amz-Signature=SEQ_SECRET",
        "archive_bytes": len(good_zip),
        "archive_sha256": _sha256(good_zip),
        "unpacked_bytes": len(manifest_bytes) + sum(len(d) for d in payload_map.values()),
    }
    monkeypatch.setattr(sequence_bundle, "descriptor", lambda: dict(pin))
    monkeypatch.setattr(sequence_bundle, "load", lambda path: object())
    monkeypatch.setattr("time.sleep", lambda _s: None)

    class _StreamResp:
        def __init__(self, payload: bytes):
            self._payload = payload

        def __enter__(self):
            return self

        def __exit__(self, *args):
            pass

        def raise_for_status(self):
            pass

        def iter_content(self, _chunk):
            if self._payload:
                yield self._payload

    # 1. Transient empty download followed by good archive succeeds.
    payloads = [b"", good_zip]
    calls = []

    def fake_get(url, **kwargs):
        calls.append(url)
        return _StreamResp(payloads[len(calls) - 1])

    monkeypatch.setattr(requests, "get", fake_get)
    cache = tmp_path / "cache_ok"
    dest = sequence_bundle.ensure(cache_dir=cache, download=True)
    assert dest.is_dir()
    assert len(calls) == 2

    # 2. Persistent short archive raises with byte/sha diagnostics and sanitized URL.
    monkeypatch.setattr(requests, "get", lambda *a, **k: _StreamResp(b"tiny"))
    with pytest.raises(ValueError) as exc_info:
        sequence_bundle.ensure(cache_dir=tmp_path / "cache_bad", download=True)
    msg = str(exc_info.value)
    assert "SEQ_SECRET" not in msg
    assert "received 4 bytes" in msg
    assert f"expected {len(good_zip)} bytes" in msg
    assert _sha256(b"tiny") in msg
    assert pin["archive_sha256"] in msg


# --- #837 Step 1: AA21 selenocysteine (U) peptide subtraction ---------------------------


def test_peptide_subtraction_supports_selenocysteine_u_while_breaking_at_ambiguities():
    assert "U" in peptide_subtraction.AMINO_ACIDS
    seq = "ACDEFGHIKULMNPQRSTVWY"
    nine_mers = [pep for pep, _, _ in kmers(seq, [9])]
    assert "ACDEFGHIK" in nine_mers
    assert "CDEFGHIKU" in nine_mers
    assert "ULMNPQRST" in nine_mers
    # Ambiguity/stop symbols must still break segments cleanly.
    for bad in ("X", "B", "Z", "J", "O", "*"):
        broken = [pep for pep, _, _ in kmers(f"ACDEF{bad}GHIK", [9])]
        assert broken == []


def test_peptide_index_matches_and_subtracts_selenoproteins_and_coding_variants():
    # Selenoprotein background (e.g., DIO3 / GPX4-like motif containing U).
    background = pd.DataFrame(
        [
            {
                "gene_id": "ENSG_SELENOP",
                "transcript_id": "ENST_SELENOP",
                "sequence": "MGLQACDEFGHUKLMNP",
            }
        ]
    )
    idx = PeptideIndex(background, lengths=[9], policy=MatchPolicy(max_distance=1))
    # Exact match across U
    hits = idx.matches("ACDEFGHUK")
    assert len(hits) == 1
    assert hits.iloc[0]["distance"] == 0.0
    # 1-mismatch match substituting U -> C
    near_hits = idx.matches("ACDEFGHCK")
    assert len(near_hits) == 1
    assert near_hits.iloc[0]["distance"] == 1.0
    # Subtract removes matching U-containing 9-mer while retaining novel flanking 9-mer
    surviving = idx.subtract("ACDEFGHUKWWWWWWWWW", lengths=[9])
    assert "ACDEFGHUK" not in set(surviving["peptide"])
    assert "WWWWWWWWW" in set(surviving["peptide"])

    # CodingVariant accepts U as ref_aa/alt_aa and rejects ambiguity codes.
    var = CodingVariant(
        target_id="ENST_SELENOP",
        position=12,
        ref_aa="U",
        alt_aa="C",
        af=0.05,
        source_id="gnomad",
    )
    assert var.ref_aa == "U"
    with pytest.raises(ValueError, match="canonical AA"):
        CodingVariant("ENST_SELENOP", 12, "X", "C", 0.05, "gnomad")


def test_antigens_subtract_accepts_selenocysteine_query_sequence(monkeypatch):
    # Verify antigens.subtract accepts U in a query protein sequence without ValueError,
    # subtracting matching selenoprotein 9-mers while preserving novel U-containing 9-mers.
    bg = pd.DataFrame(
        [{"gene_id": "ENSG_BG", "transcript_id": "ENST_BG", "sequence": "MGLQACDEFGHUKLMNP"}]
    )
    monkeypatch.setattr(
        antigens,
        "_cached_peptide_index",
        lambda *args, **kwargs: PeptideIndex(bg, lengths=[9], policy=MatchPolicy(max_distance=0.0)),
    )
    df = antigens.subtract("ACDEFGHUKWWWWWWWWU", lengths=[9], max_mismatches=0.0)
    assert not df.empty
    peptides = set(df["peptide"])
    assert "ACDEFGHUK" not in peptides
    assert "WWWWWWWWU" in peptides
