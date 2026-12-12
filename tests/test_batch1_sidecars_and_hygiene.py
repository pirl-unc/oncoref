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

"""Regression tests for #885 sidecar healing, #886/#887 hygiene, and hot-path caches."""

from __future__ import annotations

import gzip
import hashlib
import json
from pathlib import Path

import pandas as pd

from oncoref import (
    developmental,
    host_context,
    load_dataset,
    normal_cell_data,
    species_target_selection,
    version,
)


def test_exonic_union_sidecar_replaces_corrupt_and_mismatched_cache(tmp_path, monkeypatch):
    # Regression for #885: corrupt or digest-mismatched sidecar JSON must be
    # atomically replaced after rebuilding so subsequent processes do not rescan GTF.
    gtf = tmp_path / "tiny.gtf.gz"
    with gzip.open(gtf, "wt", encoding="utf-8") as fh:
        fh.write("# comment-only test GTF\n")
    digest = hashlib.sha256(gtf.read_bytes()).hexdigest()
    sidecar = tmp_path / f"exonic-union-lengths.{digest[:12]}.json"

    # Case 1: malformed JSON ("{").
    sidecar.write_text("{", encoding="utf-8")
    developmental._cached_exonic_union_maps.cache_clear()
    gids, syms = developmental._cached_exonic_union_maps("x", str(gtf), digest)
    assert (gids, syms) == ({}, {})

    repaired = json.loads(sidecar.read_text(encoding="utf-8"))
    assert repaired["gtf_sha256"] == digest
    assert repaired["gene_id_bp"] == {}
    assert repaired["symbol_bp"] == {}

    # Second call after clearing in-memory cache must read repaired sidecar without gzip.open.
    developmental._cached_exonic_union_maps.cache_clear()

    def _fail_gzip(*_args, **_kwargs):
        raise AssertionError("should have read repaired sidecar instead of reopening GTF")

    monkeypatch.setattr(developmental.gzip, "open", _fail_gzip)
    gids2, syms2 = developmental._cached_exonic_union_maps("x", str(gtf), digest)
    assert (gids2, syms2) == ({}, {})
    monkeypatch.undo()

    # Case 2: wrong digest must also be replaced.
    sidecar.write_text(
        json.dumps({"gtf_sha256": "0" * 64, "gene_id_bp": {"G": 10}, "symbol_bp": {}}),
        encoding="utf-8",
    )
    developmental._cached_exonic_union_maps.cache_clear()
    gids3, syms3 = developmental._cached_exonic_union_maps("x", str(gtf), digest)
    assert (gids3, syms3) == ({}, {})
    assert json.loads(sidecar.read_text(encoding="utf-8"))["gtf_sha256"] == digest


def test_corrupt_npz_and_parquet_sidecar_validators_reject_invalid_files(tmp_path):
    bad_npz = tmp_path / "broken.npz"
    bad_npz.write_bytes(b"not a zip archive")
    assert developmental._read_valid_emtab6967_npz(bad_npz) is None

    bad_pq = tmp_path / "broken.parquet"
    bad_pq.write_bytes(b"truncated")
    assert normal_cell_data._is_valid_parquet(bad_pq) is False


def test_host_context_assess_fast_path_matches_schema_and_clear_cache_clears_species():
    tbl = pd.DataFrame({"entity_id": ["PEG:1", "PEG:2"]}, index=[10, 20])
    out = host_context.assess(tbl, None)
    assert list(out.index) == [10, 20]
    assert list(out.columns) == [
        "host_status",
        "host_protected_max_tpm",
        "host_limiting_compartment",
        "host_reasons",
        "host_unknown_compartments",
        "pass_host",
    ]
    assert out["host_status"].tolist() == ["not_applied", "not_applied"]
    assert out["pass_host"].tolist() == [True, True]

    species_target_selection._SPECIES_CATALOG_CACHE["_sentinel"] = pd.DataFrame()
    load_dataset._clear_cache()
    assert "_sentinel" not in species_target_selection._SPECIES_CATALOG_CACHE


def test_docs_no_conversation_references_and_version_constants_preserved():
    root = Path(__file__).resolve().parents[1]
    manageability = (root / "docs/normal-tissue-manageability.md").read_text(encoding="utf-8")
    policy_script = (root / "scripts/build_cta_research_policy.py").read_text(encoding="utf-8")
    assert "The user requested" not in manageability
    assert "The user requested" not in policy_script
    assert "Vital 2/4/6/12" in manageability
    assert "{policy.POLICY_ID}" in policy_script

    assert version.DATA_VERSION == "5.23.32"
    assert version.SOURCE_MATRIX_VERSION == "5.22.16"
    assert (root / "docs/data-bundle-history.md").is_file()
