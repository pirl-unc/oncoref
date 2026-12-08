# Licensed under the Apache License, Version 2.0.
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

"""Managed human, canine, and murine developmental & oocyte reference atlases.

Every external artifact is registered in ``oncoref/data/developmental-sources.json``,
fetched and cached through ``datacache`` (via :mod:`oncoref._downloads` and
:mod:`oncoref.reference_data`), verified by SHA-256 checksum, and exposed through a
reusable species-neutral interface that supports both CTA/developmental screening and
general-purpose gene-expression queries:

- **Provenance & metadata:** :func:`developmental_sources` and :func:`source_metadata`
  expose full study, accession, PMID/DOI, license, developmental window, anatomical
  compartment, assay type, native unit, sample/donor counts, and caveats directly from
  ``developmental-sources.json``.
- **Uniform ``datacache`` acquisition:** :func:`ensure_source` and
  :func:`ensure_yan_2013_cells` materialize and SHA-256-verify pinned raw datasets into
  the managed cache directory (honoring ``CANCERDATA_DATA_DIR``, ``ONCOREF_CACHE_DIR``,
  ``OPENVAX_DATA_CACHE``, and ``ONCOREF_OFFLINE``).
- **Bidirectional gene mapping:** :func:`gene_index` and :func:`resolve_gene_queries`
  map genes cleanly in and out between source-native identifiers, canonical Ensembl
  gene IDs, official symbols/synonyms (via ``ncbi-symbol-synonyms`` and
  :mod:`oncoref.species_synonyms`), and OncoRef protein-equivalence groups
  (``entity_id``).
- **General-purpose full-gene matrix loading:** :func:`load_source_expression` loads
  normalized native-unit matrices across all measured genes (not only CTA subsets) with
  optional gene filtering and identifier projection (``"native"``, ``"ensembl"``,
  ``"symbol"``, or ``"entity_id"``).

Native assay scales are never mixed: full-length ``TPM`` sources and droplet/count
``CPM`` sources are always stored, queried, and reported strictly in their own units.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import os
import re
import tarfile
import tempfile
import time
from collections.abc import Iterable
from functools import cache
from importlib.resources import files
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from filelock import FileLock

from . import _downloads, reference_data
from .species import resolve_species

DEVELOPMENTAL_EVIDENCE_POLICY_ID = "oncoref.developmental-evidence.2026-12-08.3"

DEVELOPMENTAL_SOURCE_ORDER: tuple[str, ...] = (
    "yan_GSE36552",
    "xue_GSE44183",
    "xu_GSE157329",
    "alghadeer_GSE184749",
    "cao_GSE156793",
    "gse200470_dog_oocyte",
    "gse256514_dog_oocyte",
    "gse347336_dog_prenatal_brain",
    "gse200470_mouse_oocyte",
)


def _sha256_bytes(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


@cache
def _load_source_manifest() -> dict[str, Any]:
    return json.loads(
        files("oncoref").joinpath("data/developmental-sources.json").read_text(encoding="utf-8")
    )


def _source_registry_map() -> dict[str, dict[str, Any]]:
    return {str(rec["source_id"]): rec for rec in _load_source_manifest()["sources"]}


def _verify_receipt() -> dict[str, Any]:
    data_root = files("oncoref").joinpath("data")
    gz_bytes = data_root.joinpath("developmental-evidence.csv.gz").read_bytes()
    receipt = json.loads(
        data_root.joinpath("developmental-evidence.json").read_text(encoding="utf-8")
    )
    if _sha256_bytes(gz_bytes) != receipt["sha256"]:
        raise ValueError("developmental-evidence.csv.gz does not match its SHA-256 receipt")
    return receipt


def source_metadata(source_id: str) -> dict[str, Any]:
    """Return a detached provenance & contract dictionary for a registered developmental source."""
    reg = _source_registry_map()
    if source_id not in reg:
        raise ValueError(
            f"Unknown developmental source {source_id!r}; expected one of {tuple(reg.keys())}"
        )
    return json.loads(json.dumps(reg[source_id]))


def ensure_yan_2013_cells(*, download: bool = True, verbose: bool = False) -> Path:
    """Return local ``datacache`` directory containing the 90 SHA-256-pinned Yan 2013 cell files."""
    manifest = _load_source_manifest()["yan_2013_embryo_cells"]
    ver = manifest["version"]
    dest_dir = reference_data.cache_dir() / "yan_2013_preimplantation_cells" / ver
    dest_dir.mkdir(parents=True, exist_ok=True)
    expected: dict[str, dict[str, Any]] = manifest["files"]

    lock = FileLock(str(dest_dir / ".lock"))
    with lock:
        for fn, meta in expected.items():
            dest = dest_dir / fn
            expected_sha = str(meta["sha256"])
            if dest.is_file() and _sha256_file(dest) == expected_sha:
                continue
            if not download:
                raise FileNotFoundError(
                    f"Missing or checksum-mismatched Yan 2013 cell file: {dest}. "
                    "Call ensure_yan_2013_cells(download=True) to fetch via datacache."
                )
            gsm = fn.split("_")[0]
            prefix = gsm[:-3] + "nnn"
            url = f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{prefix}/{gsm}/suppl/{fn}"
            with tempfile.NamedTemporaryFile(
                prefix=f".{fn}.", suffix=".tmp", dir=dest_dir, delete=False
            ) as tmp:
                tmp_path = Path(tmp.name)
            try:
                _downloads.fetch_file(
                    url,
                    tmp_path,
                    label=f"yan_2013_preimplantation_cells/{fn}",
                    force=True,
                    verbose=verbose,
                    display_path=dest,
                )
                actual_sha = _sha256_file(tmp_path)
                if actual_sha != expected_sha:
                    raise ValueError(
                        f"SHA-256 mismatch for {fn} downloaded from {url}: "
                        f"expected {expected_sha}, got {actual_sha}"
                    )
                os.replace(tmp_path, dest)
            finally:
                tmp_path.unlink(missing_ok=True)
            time.sleep(0.05)
    return dest_dir


def ensure_source(
    source_id: str, *, download: bool = True, verbose: bool = False
) -> dict[str, Path]:
    """Materialize and SHA-256-verify all ``datacache`` artifacts for ``source_id``.

    Returns a mapping from artifact key (as registered in ``reference_data.REFERENCE_SOURCES``)
    to its verified local path. When ``download=False``, checks existing cached files offline
    and raises ``FileNotFoundError`` if any pinned artifact is absent.
    """
    meta = source_metadata(source_id)
    resolved: dict[str, Path] = {}
    for art_key in meta.get("artifacts", ()):
        if download:
            resolved[art_key] = reference_data.pinned_path(art_key)
        else:
            p = reference_data.local_path(art_key)
            if not p.is_file():
                raise FileNotFoundError(
                    f"Artifact {art_key!r} for source {source_id!r} is not cached at {p}. "
                    "Pass download=True to fetch via datacache."
                )
            version = reference_data.resolve_version(art_key)
            pin = reference_data.REFERENCE_SOURCES[art_key].get("pins", {}).get(version, {})
            if "sha256" in pin and _sha256_file(p) != pin["sha256"]:
                raise ValueError(f"Checksum mismatch for cached artifact {art_key!r} at {p}")
            resolved[art_key] = p
    if meta.get("tar_or_dir_bundle") == "yan_2013_embryo_cells":
        resolved["yan_2013_embryo_cells"] = ensure_yan_2013_cells(
            download=download, verbose=verbose
        )
    return resolved


def developmental_sources(*, species: str | None = None) -> pd.DataFrame:
    """Return structured provenance metadata for managed developmental reference sources."""
    rows: list[dict[str, Any]] = []
    for rec in _load_source_manifest()["sources"]:
        rows.append(
            {
                "species": str(rec["species"]),
                "taxon_id": int(rec["taxon_id"]),
                "source_id": str(rec["source_id"]),
                "geo_or_ae": str(rec["accession"]),
                "accession": str(rec["accession"]),
                "pmid": str(rec.get("pmid", "")),
                "doi": str(rec.get("doi", "")),
                "study": str(rec["study"]),
                "anatomical_compartment": str(rec["anatomical_compartment"]),
                "window": str(rec["developmental_window"]),
                "developmental_window": str(rec["developmental_window"]),
                "age_convention": str(rec.get("age_convention", "")),
                "assay_type": str(rec.get("assay_type", "")),
                "unit": str(rec["unit"]),
                "normalization_note": str(rec.get("normalization_note", "")),
                "gene_id_namespace": str(rec.get("gene_id_namespace", "")),
                "n_samples_or_cells": int(rec.get("n_samples_or_cells", 0)),
                "n_donors_or_embryos": int(rec.get("n_donors_or_embryos", 0)),
                "status": str(rec["status"]),
                "license": str(rec.get("license", "")),
                "publication_url": str(rec["publication_url"]),
                "caveats": str(rec.get("caveats", "")),
            }
        )
    df = pd.DataFrame(rows)
    if species is not None and str(species).strip().lower() != "all":
        resolved = resolve_species(species)
        df = df[df["species"].eq(resolved.name)].reset_index(drop=True)
    return df


def _expand_compact_symbols(label: str) -> list[str]:
    """Expand compact multi-copy labels (e.g. ``PRR20A/B/C/D/E``) to individual symbols."""
    if "/" not in label:
        return [label]
    parts = label.split("/")
    prefix = parts[0]
    out = [prefix]
    for p in parts[1:]:
        if len(p) <= 2 and len(prefix) > len(p):
            out.append(prefix[: -len(p)] + p)
        else:
            out.append(p)
    return out


@cache
def _cached_gene_index(species_name: str) -> pd.DataFrame:
    from .species_target_selection import packaged_species_results

    resolved = resolve_species(species_name)
    ts = packaged_species_results(resolved)
    rows: list[dict[str, Any]] = []
    for r in ts.itertuples(index=False):
        eid = str(r.entity_id)
        lbl = str(r.protein_group_label)
        cat = str(r.category)
        gids = json.loads(str(r.member_gene_ids))
        expanded = _expand_compact_symbols(lbl)
        primary_sym = expanded[0] if expanded else lbl
        for i, gid in enumerate(gids):
            sym = expanded[i] if i < len(expanded) else primary_sym
            rows.append(
                {
                    "species": resolved.name,
                    "taxon_id": resolved.taxon_id,
                    "ensembl_gene_id": str(gid),
                    "symbol": str(sym),
                    "protein_group_label": lbl,
                    "entity_id": eid,
                    "category": cat,
                }
            )
    return pd.DataFrame(rows)


def gene_index(*, species: str = "human") -> pd.DataFrame:
    """Return the complete species gene-to-PEG mapping table for mapping genes in and out."""
    resolved = resolve_species(species)
    return _cached_gene_index(resolved.name).copy()


@cache
def _human_alias_map() -> dict[str, str]:
    """Unambiguous uppercase alias -> official uppercase HGNC symbol from packaged NCBI table."""
    from .load_dataset import get_data

    syn_df = get_data("ncbi-symbol-synonyms")
    officials = set(syn_df["official_symbol"].astype(str).str.strip().str.upper())
    alias_sets: dict[str, set[str]] = {}
    for r in syn_df.itertuples(index=False):
        a = str(r.alias).strip().upper()
        o = str(r.official_symbol).strip().upper()
        if a and o:
            alias_sets.setdefault(a, set()).add(o)
    return {
        a: next(iter(offs))
        for a, offs in alias_sets.items()
        if len(offs) == 1 and a not in officials
    }


def resolve_gene_queries(genes: Iterable[str], *, species: str = "human") -> pd.DataFrame:
    """Map arbitrary gene IDs, symbols, synonyms, or ``entity_id`` values to canonical IDs.

    Supports Ensembl gene IDs (versioned or unversioned), official symbols, multi-copy
    member symbols (e.g. ``PRR20A``), unambiguous NCBI / sequence-anchored synonyms, and
    OncoRef ``PEG:...`` entity IDs. Unmatched queries are preserved with ``matched=False``
    so callers never lose rows silently.
    """
    resolved = resolve_species(species)
    idx = _cached_gene_index(resolved.name)

    gid_map: dict[str, tuple[str, str, str]] = {}
    sym_map: dict[str, tuple[str, str, str]] = {}
    lbl_map: dict[str, tuple[str, str, str]] = {}
    eid_map: dict[str, tuple[str, str, str]] = {}
    for r in idx.itertuples(index=False):
        tup = (str(r.ensembl_gene_id), str(r.symbol), str(r.protein_group_label), str(r.entity_id))
        gid_map.setdefault(str(r.ensembl_gene_id).upper(), (tup[0], tup[1], tup[3]))
        sym_map.setdefault(str(r.symbol).upper(), (tup[0], tup[1], tup[3]))
        lbl_map.setdefault(str(r.protein_group_label).upper(), (tup[0], tup[1], tup[3]))
        eid_map.setdefault(str(r.entity_id), (tup[0], tup[1], tup[3]))

    eid_to_lbl = dict(zip(idx["entity_id"], idx["protein_group_label"]))
    human_aliases = _human_alias_map() if resolved.name == "human" else {}
    sp_syn = None
    if resolved.name in {"dog", "mouse"}:
        from .species_synonyms import load_species_synonyms

        sp_syn = load_species_synonyms(resolved.name)

    out_rows: list[dict[str, Any]] = []
    for raw in genes:
        q = str(raw).strip()
        q_up = q.upper()
        q_base = q_up.split(".", 1)[0]
        match_type = ""
        hit: tuple[str, str, str] | None = None

        if q in eid_map:
            hit, match_type = eid_map[q], "entity_id"
        elif q_base in gid_map:
            hit, match_type = gid_map[q_base], "ensembl_gene_id"
        elif q_up in sym_map:
            hit, match_type = sym_map[q_up], "symbol"
        elif q_up in lbl_map:
            hit, match_type = lbl_map[q_up], "protein_group_label"
        elif resolved.name == "human" and q_up in human_aliases:
            canon_sym = human_aliases[q_up]
            if canon_sym in sym_map:
                hit, match_type = sym_map[canon_sym], "ncbi_synonym"
            elif canon_sym in lbl_map:
                hit, match_type = lbl_map[canon_sym], "ncbi_synonym"
        elif sp_syn is not None:
            canon_gid, canon_eid, tier = sp_syn.resolve_one(q)
            if canon_gid is not None and canon_gid.upper() in gid_map:
                hit, match_type = gid_map[canon_gid.upper()], tier
            elif canon_eid is not None and canon_eid in eid_map:
                hit, match_type = eid_map[canon_eid], tier

        if hit is not None:
            out_rows.append(
                {
                    "query": q,
                    "matched": True,
                    "match_type": match_type,
                    "ensembl_gene_id": hit[0],
                    "symbol": hit[1],
                    "protein_group_label": eid_to_lbl.get(hit[2], hit[1]),
                    "entity_id": hit[2],
                }
            )
        else:
            out_rows.append(
                {
                    "query": q,
                    "matched": False,
                    "match_type": "",
                    "ensembl_gene_id": "",
                    "symbol": "",
                    "protein_group_label": "",
                    "entity_id": "",
                }
            )
    return pd.DataFrame(out_rows)


def _load_raw_source_matrix(source_id: str, paths: dict[str, Path]) -> pd.DataFrame:
    """Return a native-indexed numeric DataFrame (rows = source feature IDs, cols = contexts)."""
    meta = source_metadata(source_id)
    if source_id == "xue_GSE44183":
        raw = pd.read_csv(paths["xue_2013_preimplantation"], sep="\t", index_col=0)
        raw.index = raw.index.astype(str)
        raw = raw.groupby(level=0).sum()
        return raw.div(raw.sum(axis=0), axis=1) * 1e6

    if source_id == "yan_GSE36552":
        sm_path = paths["yan_2013_preimplantation_series_matrix"]
        cells_dir = paths["yan_2013_embryo_cells"]
        gsms, titles = [], []
        with gzip.open(sm_path, "rt", encoding="utf-8", errors="ignore") as fh:
            for line in fh:
                if line.startswith("!Sample_geo_accession"):
                    gsms = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                elif line.startswith("!Sample_title"):
                    titles = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
        title_by_gsm = dict(zip(gsms, titles))
        cols: dict[str, pd.Series] = {}
        for fp in sorted(cells_dir.glob("GSM*.expression.txt.gz")):
            gsm = fp.name.split("_")[0]
            label = f"{gsm}:{title_by_gsm.get(gsm, gsm)}"
            df = pd.read_csv(
                fp,
                sep="\t",
                skiprows=1,
                header=None,
                names=["gene", "reads", "length", "cov", "rpkm"],
            )
            s = df.groupby("gene")["rpkm"].sum()
            tot = float(s.sum())
            cols[label] = s * (1e6 / tot) if tot > 0 else s
        out = pd.DataFrame(cols).fillna(0.0)
        out.index = out.index.astype(str)
        return out

    if source_id in {"gse200470_dog_oocyte", "gse256514_dog_oocyte", "gse200470_mouse_oocyte"}:
        art_key = meta["artifacts"][0]
        tar_member = str(meta["tar_member"])
        with tarfile.open(paths[art_key]) as tf:
            extracted = tf.extractfile(tar_member)
            if extracted is None:
                raise FileNotFoundError(f"Missing {tar_member!r} inside {paths[art_key]}")
            df = pd.read_csv(extracted, sep="\t")
        gcol = df.columns[0]
        vcols = [c for c in df.columns[1:] if pd.api.types.is_numeric_dtype(df[c])]
        out = df.groupby(gcol)[vcols].sum()
        out.index = out.index.astype(str)
        return out

    if source_id == "gse347336_dog_prenatal_brain":
        br = pd.read_csv(paths["gse347336_canine_prenatal_brain"], sep="\t").set_index("Gene")
        br.index = br.index.astype(str)
        br = br.groupby(level=0).sum()
        return br.div(br.sum(axis=0), axis=1) * 1e6

    if source_id == "cao_GSE156793":
        genes = pd.read_csv(paths["cao_2020_fetal_genes"], sep="\t")
        ct_expr = pd.read_csv(paths["cao_2020_fetal_celltype_expr"], sep="\t")
        ct_expr.index = [str(g).split(".", 1)[0] for g in genes["gene_id"]]
        return ct_expr.groupby(level=0).sum()

    if source_id == "alghadeer_GSE184749":
        from scipy.io import mmread

        cells = pd.read_csv(paths["alghadeer_2023_tooth_cells"])
        genes = pd.read_csv(paths["alghadeer_2023_tooth_genes"])
        mtx = mmread(paths["alghadeer_2023_tooth_counts"]).tocsr()
        cell_totals = np.asarray(mtx.sum(axis=0)).ravel().astype(float)
        clusters = cells["sub_cluster"].astype(str).to_numpy()
        gids = [str(g).split(".", 1)[0] for g in genes["id"]]
        cols_dict: dict[str, np.ndarray] = {}
        for cl in sorted(set(clusters)):
            cmask = clusters == cl
            tot_umi = float(cell_totals[cmask].sum())
            if tot_umi <= 0:
                continue
            counts_sum = np.asarray(mtx[:, cmask].sum(axis=1)).ravel().astype(float)
            cols_dict[cl] = counts_sum * (1e6 / tot_umi)
        out = pd.DataFrame(cols_dict, index=gids)
        return out.groupby(level=0).sum()

    raise NotImplementedError(
        f"Direct full-matrix loading is not implemented for {source_id!r} "
        "(use developmental_evidence(source=...) or materialize raw sparse files via ensure_source())."
    )


def load_source_expression(
    source_id: str,
    *,
    genes: Iterable[str] | None = None,
    map_to: str = "ensembl",
    download: bool = False,
) -> pd.DataFrame:
    """Load a reproducible, full-gene normalized expression table from a ``datacache`` source.

    Parameters
    ----------
    source_id
        Registered source identifier from :func:`developmental_sources` (e.g.
        ``"xue_GSE44183"``, ``"yan_GSE36552"``, ``"gse200470_dog_oocyte"``,
        ``"gse347336_dog_prenatal_brain"``, ``"cao_GSE156793"``, ``"alghadeer_GSE184749"``).
    genes
        Optional gene identifiers (Ensembl IDs, symbols, synonyms, or ``entity_id``) to
        subset. Resolved via :func:`resolve_gene_queries`.
    map_to
        Identifier space for output rows:
        - ``"native"``: preserves all source feature IDs with canonical mapping columns attached.
        - ``"ensembl"`` (default): maps to canonical species Ensembl gene IDs (summing split
          source features that resolve to the same Ensembl gene ID).
        - ``"symbol"``: maps to canonical gene symbols.
        - ``"entity_id"``: maps to OncoRef protein-equivalence group ``entity_id``.
    download
        If ``True``, fetch missing raw artifacts via ``datacache``; if ``False`` (default),
        operate strictly offline against verified cached files.
    """
    valid_maps = {"native", "ensembl", "symbol", "entity_id"}
    if map_to not in valid_maps:
        raise ValueError(f"map_to must be one of {sorted(valid_maps)}; got {map_to!r}")

    meta = source_metadata(source_id)
    species = str(meta["species"])
    unit = str(meta["unit"])
    paths = ensure_source(source_id, download=download)
    mat = _load_raw_source_matrix(source_id, paths)
    value_cols = list(mat.columns)

    resolved_feats = resolve_gene_queries(mat.index.tolist(), species=species)
    feat_meta = pd.DataFrame(
        {
            "source_feature_id": resolved_feats["query"].tolist(),
            "ensembl_gene_id": resolved_feats["ensembl_gene_id"].tolist(),
            "symbol": resolved_feats["symbol"].tolist(),
            "protein_group_label": resolved_feats["protein_group_label"].tolist(),
            "entity_id": resolved_feats["entity_id"].tolist(),
            "unit": unit,
        },
        index=mat.index,
    )
    combined = pd.concat([feat_meta, mat], axis=1).reset_index(drop=True)

    if map_to != "native":
        key_col = {
            "ensembl": "ensembl_gene_id",
            "symbol": "symbol",
            "entity_id": "entity_id",
        }[map_to]
        combined = combined[combined[key_col].ne("")].copy()
        agg_meta = combined.groupby(key_col, sort=True, as_index=False).agg(
            {
                "source_feature_id": lambda s: ";".join(dict.fromkeys(str(x) for x in s if x)),
                "ensembl_gene_id": "first",
                "symbol": "first",
                "protein_group_label": "first",
                "entity_id": "first",
                "unit": "first",
            }
        )
        agg_vals = combined.groupby(key_col, sort=True, as_index=False)[value_cols].sum()
        combined = agg_meta.merge(agg_vals, on=key_col, how="inner")

    if genes is not None:
        qdf = resolve_gene_queries(genes, species=species)
        q_raw = {str(x).strip().upper() for x in genes}
        q_gids = {x for x in qdf["ensembl_gene_id"].tolist() if x}
        q_eids = {x for x in qdf["entity_id"].tolist() if x}
        q_syms = {x.upper() for x in qdf["symbol"].tolist() if x}
        mask = (
            combined["ensembl_gene_id"].isin(q_gids)
            | combined["entity_id"].isin(q_eids)
            | combined["symbol"].str.upper().isin(q_syms)
            | combined["source_feature_id"].str.upper().isin(q_raw)
        )
        combined = combined[mask].reset_index(drop=True)

    return combined


def developmental_evidence_metadata() -> dict[str, Any]:
    """Return SHA-256 receipt and summary counts for the packaged developmental evidence table."""
    return _verify_receipt()


def developmental_evidence(
    protein: str | None = None,
    *,
    species: str | None = "human",
    source: str | None = None,
    category: str | None = None,
    qualifying_only: bool = False,
) -> pd.DataFrame:
    """Return the SHA-256-verified developmental expression evidence table."""
    _verify_receipt()
    path = files("oncoref").joinpath("data/developmental-evidence.csv.gz")
    with path.open("rb") as fh:
        df = pd.read_csv(fh, compression="gzip", low_memory=False)
    for col in (
        "species",
        "anatomical_compartment",
        "top_context",
        "developmental_window",
        "unit",
        "member_gene_ids",
        "source_feature_ids",
        "pmid",
    ):
        if col in df.columns:
            df[col] = ["" if pd.isna(v) else str(v) for v in df[col].tolist()]
    if species is not None and species != "all":
        resolved = resolve_species(species)
        df = df[df["species"].eq(resolved.name)].reset_index(drop=True)
    if source is not None:
        if source not in DEVELOPMENTAL_SOURCE_ORDER:
            raise ValueError(
                f"Unknown developmental source {source!r}; expected one of {DEVELOPMENTAL_SOURCE_ORDER}"
            )
        df = df[df["source_id"].eq(source)].reset_index(drop=True)
    if category is not None:
        df = df[df["baseline_category"].eq(category)].reset_index(drop=True)
    if qualifying_only:
        df = df[df["qualifies_10x_replicated"].astype(bool)].reset_index(drop=True)
    if protein is not None:
        q = str(protein).strip()
        if not q:
            raise ValueError("protein query must be nonempty")
        qf = q.casefold()
        mask = df["entity_id"].astype(str).eq(q) | df["protein_group_label"].astype(
            str
        ).str.casefold().eq(qf)
        if "member_gene_ids" in df.columns:
            mask = mask | df["member_gene_ids"].astype(str).str.contains(
                re.escape(q.split(".", 1)[0]), case=False, na=False
            )
        df = df[mask].reset_index(drop=True)
    return df


def developmental_promotions(
    *, species: str | None = "human", native_tpm_only: bool = False
) -> pd.DataFrame:
    """Return baseline ``CA only`` proteins qualifying at >=10x H0 in the new developmental sources."""
    df = developmental_evidence(
        species=species, category="Cancer Antigen only", qualifying_only=True
    )
    if native_tpm_only:
        df = df[df["unit"].eq("TPM")].reset_index(drop=True)
    return df.sort_values(
        ["species", "protein_group_label", "fold_over_h0"], ascending=[True, True, False]
    ).reset_index(drop=True)


__all__ = [
    "DEVELOPMENTAL_EVIDENCE_POLICY_ID",
    "DEVELOPMENTAL_SOURCE_ORDER",
    "developmental_evidence",
    "developmental_evidence_metadata",
    "developmental_promotions",
    "developmental_sources",
    "ensure_source",
    "ensure_yan_2013_cells",
    "gene_index",
    "load_source_expression",
    "resolve_gene_queries",
    "source_metadata",
]
