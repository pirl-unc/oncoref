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
import io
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

from . import _downloads, reference_data, species_assets
from .species import resolve_species

DEVELOPMENTAL_EVIDENCE_POLICY_ID = "oncoref.developmental-evidence.2026-12-08.7"

DEVELOPMENTAL_SOURCE_ORDER: tuple[str, ...] = (
    "yan_GSE36552",
    "xue_GSE44183",
    "xu_GSE157329",
    "alghadeer_GSE184749",
    "cao_GSE156793",
    "gse247382_human_placenta",
    "gse89497_human_trophoblast",
    "gse106487_human_spermatogenesis",
    "gse86146_human_fetal_pgc",
    "gse142585_human_testis_scrna",
    "gse107746_human_folliculogenesis",
    "gse148963_human_epididymis",
    "gse200470_dog_oocyte",
    "gse256514_dog_oocyte",
    "gse347336_dog_prenatal_brain",
    "gse92283_dog_embryonic_gonad",
    "gse126031_dog_placenta",
    "gse200470_mouse_oocyte",
    "gse152248_mouse_placenta_snrna",
    "gse109033_mouse_testis_scrna",
    "gse66582_mouse_preimplantation",
    "emtab6967_mouse_gastrulation",
)

#: Clinically healthy pedigree: Control canine embryonic gonad libraries in GSE92283 (d34-d44).
#: Strictly excludes all 35 C-pedigree XX Disorder-of-Sex-Development (DSD) libraries.
GSE92283_HEALTHY_CONTROL_GROUPS: dict[str, tuple[str, ...]] = {
    "d34_XX_pool6": ("d34_female_gonad",),
    "d34_XY_pool7": ("d34_male_gonad",),
    "d37_XX": ("A1097", "A1098", "A1101"),
    "d37_XY": ("A1096", "A1099", "A1100"),
    "d39_XX": ("A1086", "A1088", "A1089"),
    "d39_XY": ("A1091", "A1094", "A1095"),
    "d44_XX": ("A1104", "A1107", "A1110"),
    "d44_XY": ("A1106", "A1108", "A1109"),
}

#: Clinically healthy natural-gestation canine placenta samples in GSE126031 (excludes group3 antigestagen).
GSE126031_HEALTHY_PLACENTA_SAMPLES: dict[str, tuple[str, str]] = {
    "GSM3589422_Nescafe_onlyPL.txt.gz": ("mid_gestation", "Nescafe"),
    "GSM3589423_Gold_onlyPL.txt.gz": ("mid_gestation", "Gold"),
    "GSM3589424_Kurtulus_onlyPL.txt.gz": ("mid_gestation", "Kurtulus"),
    "GSM3589425_Amy_onlyPL.txt.gz": ("prepartum", "Amy"),
    "GSM3589426_Kimba_onlyPL.txt.gz": ("prepartum", "Kimba"),
    "GSM3589427_Senta_onlyPL.txt.gz": ("prepartum", "Senta"),
}

#: Embryonic hematopoietic/vascular lineages excluded from E-MTAB-6967 gastrulation RA promotion.
EMTAB6967_EXCLUDED_HAEM_VASCULAR_CELLTYPES: frozenset[str] = frozenset(
    {
        "Blood progenitors 1",
        "Blood progenitors 2",
        "Endothelium",
        "Erythroid1",
        "Erythroid2",
        "Erythroid3",
    }
)

#: Canonical sensory hair-cell markers used to enrich GSE213796 human inner-ear hair-cell pseudobulks.
INNER_EAR_HAIR_CELL_MARKERS: tuple[str, ...] = (
    "MYO7A",
    "ATOH1",
    "POU4F3",
    "OTOF",
    "ESPN",
    "OCM",
)

#: Canonical marker signatures for deterministic Z-scored spermatogenic/FGC stage assignment.
HUMAN_SPERMATOGENESIS_STAGE_MARKERS: dict[str, tuple[str, ...]] = {
    "Immune": ("PTPRC", "CD163", "C1QA"),
    "Endothelial": ("PECAM1", "VWF", "CLDN5"),
    "Sertoli": ("SOX9", "WT1", "FATE1"),
    "Leydig": ("INSL3", "STAR", "DLK1"),
    "Myoid": ("ACTA2", "MYH11"),
    "SSC_UndiffSPG": ("GFRA1", "UTF1", "ID4", "PIWIL4", "FGFR3"),
    "DiffSPG": ("KIT", "STRA8", "DMRT1", "SOHLH1"),
    "Leptotene_Zygotene": ("SPO11", "DMC1", "MEIOB", "HORMAD1"),
    "Pachytene_Diplotene": ("SYCP1", "PIWIL1", "NME8", "SPATA16"),
    "RoundSpermatid": ("ACRV1", "SPACA1", "SUN5"),
    "ElongatingSpermatid": ("PRM1", "PRM2", "TNP1", "TNP2"),
}

HUMAN_FETAL_PGC_STAGE_MARKERS: dict[str, tuple[str, ...]] = {
    "Immune": ("PTPRC", "CD163", "C1QA"),
    "Endothelial": ("PECAM1", "VWF", "CLDN5"),
    "Gonadal_Somatic": ("FOXL2", "AMH", "SOX9", "STAR"),
    "FGC_Mitotic": ("POU5F1", "NANOG", "DPPA3", "KIT"),
    "FGC_RA_Leptotene": ("STRA8", "SPO11", "DMC1"),
    "FGC_Meiotic": ("SYCP3", "SYCP1", "DDX4", "DAZL"),
    "FGC_Oogenic": ("ZP3", "NOBOX", "FIGLA"),
}

MOUSE_SPERMATOGENESIS_STAGE_MARKERS: dict[str, tuple[str, ...]] = {
    "Immune": ("Ptprc", "Cd68", "C1qa"),
    "Endothelial": ("Pecam1", "Cldn5", "Vwf"),
    "Somatic_Sertoli_Leydig": ("Sox9", "Wt1", "Insl3", "Star", "Acta2"),
    "Spermatogonia": ("Gfra1", "Zbtb16", "Uchl1", "Sall4", "Kit", "Stra8"),
    "Spermatocyte": ("Sycp1", "Sycp3", "Dmc1", "Piwil1", "Spo11"),
    "RoundSpermatid": ("Acrv1", "Tex29", "Spaca1", "Sun5"),
    "ElongatingSpermatid": ("Prm1", "Prm2", "Tnp1", "Tnp2"),
}


def _assign_zscore_marker_stages(
    marker_values: dict[str, np.ndarray],
    signature_map: dict[str, tuple[str, ...]],
    n_cells: int,
) -> np.ndarray:
    """Assign each cell to its dominant canonical marker signature via column Z-scoring."""
    zero = np.zeros(n_cells, dtype=np.float64)
    names = list(signature_map.keys())
    scores = np.empty((n_cells, len(names)), dtype=np.float64)
    for j, stage in enumerate(names):
        genes = signature_map[stage]
        vals = np.mean(
            [np.log1p(np.maximum(marker_values.get(g, zero), 0.0)) for g in genes],
            axis=0,
        )
        std = float(np.std(vals, ddof=0))
        scores[:, j] = (vals - float(np.mean(vals))) / std if std > 0 else 0.0
    best_idx = np.argmax(scores, axis=1)
    return np.array([names[int(i)] for i in best_idx], dtype=object)


def _gse106487_donor_id(plate_title: str) -> str:
    """Map a healthy GSE106487 plate title to its GEO donor identifier (9 adult donors)."""
    if plate_title.startswith("N2_"):
        return "D_N2_30y"
    if plate_title.startswith("N3_"):
        return "D_N3_60y"
    if plate_title.startswith(("4_1N", "4_4N", "Gv_2n_4", "4_GV_2N")):
        return "D_4_27y"
    if plate_title.startswith(("5_4N", "1N_5", "5_1N")):
        return "D_5_34y"
    if plate_title.startswith("X10_"):
        return "D_X10_29y"
    if plate_title.startswith(("1N_6", "4N_6", "6_1N", "6_4N")):
        return "D_6_44y"
    if plate_title.startswith(("4N_7", "7_1N", "7_4N")):
        return "D_7_41y"
    if plate_title.startswith(("1_S", "1JC", "1JJ")):
        return "D_1_39y"
    if plate_title.startswith(("2JJ", "2JY")):
        return "D_2_43y"
    if plate_title in ("V_2n_45", "45_V_2N"):
        return "D_45_pool"
    return f"D_other_{plate_title}"


_SPECIES_GTF_ASSET_ID: dict[str, str] = {
    "human": "ensembl115-gtf",
    "mouse": "ensembl115-gtf",
    "dog": "ensembl98-gtf",
}

_GTF_GENE_ID_RE = re.compile(r'gene_id "([^"]+)"')
_GTF_GENE_NAME_RE = re.compile(r'gene_name "([^"]+)"')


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
        version = reference_data.resolve_version(art_key)
        if download:
            resolved[art_key] = reference_data.pinned_path(art_key, version)
        else:
            p = reference_data.local_path(art_key, version)
            if not p.is_file():
                raise FileNotFoundError(
                    f"Artifact {art_key!r} for source {source_id!r} is not cached at {p}. "
                    "Pass download=True to fetch via datacache."
                )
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

    gid_to_canon: dict[str, str] = {}
    if resolved.name == "human":
        from . import gene_ids as _gene_ids

        for gids_raw in ts["member_gene_ids"].tolist():
            for gid in json.loads(str(gids_raw)):
                gid_s = str(gid)
                canon = _gene_ids.canonical_gene_symbol(gid_s)
                if canon:
                    gid_to_canon[gid_s] = str(canon)
    else:
        try:
            from .species_synonyms import load_species_synonyms

            syn = load_species_synonyms(resolved.name)
            for sym, (gid, tier) in syn.symbol_exact_map.items():
                if tier == "canonical_symbol":
                    gid_to_canon.setdefault(str(gid), str(sym))
        except FileNotFoundError:
            pass

    rows: list[dict[str, Any]] = []
    for eid_raw, lbl_raw, cat_raw, gids_raw in zip(
        ts["entity_id"].tolist(),
        ts["protein_group_label"].tolist(),
        ts["category"].tolist(),
        ts["member_gene_ids"].tolist(),
    ):
        eid = str(eid_raw)
        lbl = str(lbl_raw)
        cat = str(cat_raw)
        gids = json.loads(str(gids_raw))
        expanded = _expand_compact_symbols(lbl)
        primary_sym = expanded[0] if expanded else lbl
        n_members = len(gids)
        for i, gid in enumerate(gids):
            gid_s = str(gid)
            sym = gid_to_canon.get(gid_s)
            if not sym:
                if n_members == 1:
                    sym = lbl
                else:
                    sym = expanded[i] if i < len(expanded) else primary_sym
            rows.append(
                {
                    "species": resolved.name,
                    "taxon_id": resolved.taxon_id,
                    "ensembl_gene_id": gid_s,
                    "symbol": str(sym),
                    "protein_group_label": lbl,
                    "entity_id": eid,
                    "member_count": n_members,
                    "category": cat,
                }
            )
    return pd.DataFrame(rows)


def gene_index(*, species: str = "human") -> pd.DataFrame:
    """Return the complete species gene-to-PEG mapping table for mapping genes in and out."""
    resolved = resolve_species(species)
    return _cached_gene_index(resolved.name).copy()


def resolve_gene_queries(genes: Iterable[str], *, species: str = "human") -> pd.DataFrame:
    """Map arbitrary gene IDs, symbols, synonyms, or protein-group IDs via :mod:`oncoref.protein_groups`.

    Delegates directly to OncoRef's centralized ``ProteinGroup`` resolver so Ensembl gene
    IDs (versioned or unversioned), official symbols, multi-copy member symbols
    (e.g. ``PRR20A``, ``CTAG1A``), HGNC/MGI/VGNC synonyms, curated CTA/immunology aliases
    (e.g. ``LAGE-1``, ``MAGE-A4``, ``Survivin``, ``P1A``), and ``PEG:...`` IDs resolve
    uniformly with zero drift. Unmatched queries are preserved with ``matched=False``.
    """
    from . import gene_ids, protein_groups

    resolved = resolve_species(species)
    idx = _cached_gene_index(resolved.name)

    gid_map: dict[str, tuple[str, str, str]] = {}
    sym_map: dict[str, tuple[str, str, str]] = {}
    eid_map: dict[str, tuple[str, str, str]] = {}
    for gid_raw, sym_raw, eid_raw in zip(
        idx["ensembl_gene_id"].tolist(),
        idx["symbol"].tolist(),
        idx["entity_id"].tolist(),
    ):
        gid_s = str(gid_raw)
        sym_s = str(sym_raw)
        eid_s = str(eid_raw)
        val = (gid_s, sym_s, eid_s)
        gid_map.setdefault(gid_s.upper(), val)
        sym_map.setdefault(sym_s.upper(), val)
        eid_map.setdefault(eid_s, val)

    eid_to_lbl = dict(zip(idx["entity_id"], idx["protein_group_label"]))
    pg_index = protein_groups.load_protein_group_index(resolved.name)

    out_rows: list[dict[str, Any]] = []
    for raw in genes:
        if gene_ids._is_missing_identifier(raw):
            q = ""
            res = protein_groups.ResolutionResult(
                query="", species=resolved.name, matches=(), matched_via=""
            )
            q_up = ""
            q_base = ""
        else:
            q = str(raw).strip()
            q_up = q.upper()
            q_base = gene_ids.unversioned(q).upper()
            res = pg_index.resolve(q)
        if res.primary is not None:
            pg = res.primary
            # Preserve exact member locus when the query named a specific member ENSG/symbol
            if q_base in gid_map and gid_map[q_base][2] == pg.id:
                hit_gid, hit_sym, hit_eid = gid_map[q_base]
            elif q_up in sym_map and sym_map[q_up][2] == pg.id:
                hit_gid, hit_sym, hit_eid = sym_map[q_up]
            elif pg.id in eid_map:
                hit_gid, hit_sym, hit_eid = eid_map[pg.id]
            else:
                hit_gid = pg.member_gene_ids[0] if pg.member_gene_ids else ""
                hit_sym = pg.member_symbols[0] if pg.member_symbols else pg.name
                hit_eid = pg.id
            out_rows.append(
                {
                    "query": q,
                    "matched": True,
                    "match_type": res.matched_via,
                    "ensembl_gene_id": hit_gid,
                    "symbol": hit_sym,
                    "protein_group_label": eid_to_lbl.get(hit_eid, pg.name),
                    "entity_id": hit_eid,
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


def _merge_interval_length_bp(intervals: list[tuple[int, int]]) -> float:
    intervals.sort()
    merged_bp = 0
    cur_start, cur_end = intervals[0]
    for start, end in intervals[1:]:
        if start <= cur_end + 1:
            if end > cur_end:
                cur_end = end
        else:
            merged_bp += cur_end - cur_start + 1
            cur_start, cur_end = start, end
    merged_bp += cur_end - cur_start + 1
    return float(merged_bp)


def _read_valid_exonic_union_sidecar(
    sidecar: Path, gtf_sha256: str
) -> tuple[dict[str, float], dict[str, float]] | None:
    """Return validated ``(gene_id_bp, symbol_bp)`` from ``sidecar``, or ``None`` if invalid."""
    if not sidecar.is_file():
        return None
    try:
        payload = json.loads(sidecar.read_text(encoding="utf-8"))
        if not isinstance(payload, dict) or payload.get("gtf_sha256") != gtf_sha256:
            return None
        raw_gids = payload.get("gene_id_bp")
        raw_syms = payload.get("symbol_bp")
        if not isinstance(raw_gids, dict) or not isinstance(raw_syms, dict):
            return None
        return (
            {str(k): float(v) for k, v in raw_gids.items()},
            {str(k): float(v) for k, v in raw_syms.items()},
        )
    except Exception:
        return None


@cache
def _cached_exonic_union_maps(
    species_name: str, gtf_path_str: str, gtf_sha256: str
) -> tuple[dict[str, float], dict[str, float]]:
    gtf_path = Path(gtf_path_str)
    sidecar = gtf_path.parent / f"exonic-union-lengths.{gtf_sha256[:12]}.json"
    cached = _read_valid_exonic_union_sidecar(sidecar, gtf_sha256)
    if cached is not None:
        return cached

    def _scan_gtf() -> tuple[dict[str, float], dict[str, float]]:
        exons: dict[str, list[tuple[int, int]]] = {}
        name_to_gids: dict[str, set[str]] = {}
        with gzip.open(gtf_path, "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                parts = line.split("\t")
                if len(parts) < 9:
                    continue
                feature = parts[2]
                if feature == "exon":
                    m_gid = _GTF_GENE_ID_RE.search(parts[8])
                    if m_gid:
                        gid = m_gid.group(1).split(".", 1)[0]
                        exons.setdefault(gid, []).append((int(parts[3]), int(parts[4])))
                elif feature == "gene":
                    m_gid = _GTF_GENE_ID_RE.search(parts[8])
                    m_name = _GTF_GENE_NAME_RE.search(parts[8])
                    if m_gid and m_name:
                        gid = m_gid.group(1).split(".", 1)[0]
                        name_to_gids.setdefault(m_name.group(1).upper(), set()).add(gid)

        gene_id_bp = {gid: _merge_interval_length_bp(ivs) for gid, ivs in exons.items()}
        symbol_bp = {
            sym: gene_id_bp[next(iter(gids))]
            for sym, gids in name_to_gids.items()
            if len(gids) == 1 and next(iter(gids)) in gene_id_bp
        }
        return gene_id_bp, symbol_bp

    try:
        lock = FileLock(str(sidecar) + ".lock")
        with lock:
            existing = _read_valid_exonic_union_sidecar(sidecar, gtf_sha256)
            if existing is not None:
                return existing
            gene_id_bp, symbol_bp = _scan_gtf()
            fd, tmp_name = tempfile.mkstemp(
                dir=sidecar.parent, prefix=f".{sidecar.name}.", suffix=".tmp"
            )
            os.close(fd)
            tmp = Path(tmp_name)
            try:
                tmp.write_text(
                    json.dumps(
                        {
                            "species": species_name,
                            "gtf_sha256": gtf_sha256,
                            "gene_id_bp": gene_id_bp,
                            "symbol_bp": symbol_bp,
                        }
                    ),
                    encoding="utf-8",
                )
                os.replace(tmp, sidecar)
            finally:
                tmp.unlink(missing_ok=True)
            return gene_id_bp, symbol_bp
    except OSError:
        return _scan_gtf()


def exonic_union_gene_lengths_bp(species: str = "human", *, download: bool = False) -> pd.Series:
    """Return merged exonic-union gene lengths (bp) from the pinned species Ensembl GTF.

    Uses the SHA-256-pinned GTF registered in :mod:`oncoref.species_assets` (Ensembl 115
    for human/mouse; Ensembl 98 CanFam3.1 for dog) cached via ``datacache``.
    """
    resolved = resolve_species(species)
    asset_id = _SPECIES_GTF_ASSET_ID.get(resolved.name)
    if asset_id is None:
        raise ValueError(f"No pinned Ensembl GTF registered for species {resolved.name!r}")
    asset = species_assets.species_asset(asset_id, species=resolved.name)
    gtf_path = species_assets.ensure_asset(asset, offline=not download)
    gene_id_bp, _ = _cached_exonic_union_maps(resolved.name, str(gtf_path), asset.sha256)
    return pd.Series(gene_id_bp, dtype=float, name="exonic_union_bp")


def counts_to_exonic_union_tpm(
    counts: pd.DataFrame,
    *,
    species: str = "human",
    lengths_bp: pd.Series | None = None,
    download: bool = False,
) -> pd.DataFrame:
    """Convert full-length bulk RNA-seq raw gene counts to linear exonic-union TPM.

    Only for **full-length** bulk RNA-seq raw read counts (never 3'-end UMI droplet counts,
    where each mRNA molecule produces one UMI independent of gene length).

    Resolves source row identifiers (Ensembl gene IDs, official symbols, or unambiguous
    synonyms) to merged exonic-union gene lengths (bp) from the species' pinned Ensembl GTF,
    retaining non-coding GTF features in the ``RPK`` denominator so library-wide TPM scaling
    matches OncoRef's species catalog builders.
    """
    resolved = resolve_species(species)
    if lengths_bp is not None:
        len_series = pd.to_numeric(lengths_bp, errors="coerce").reindex(counts.index)
    else:
        asset_id = _SPECIES_GTF_ASSET_ID.get(resolved.name)
        if asset_id is None:
            raise ValueError(f"No pinned Ensembl GTF registered for species {resolved.name!r}")
        asset = species_assets.species_asset(asset_id, species=resolved.name)
        gtf_path = species_assets.ensure_asset(asset, offline=not download)
        gene_id_bp, symbol_bp = _cached_exonic_union_maps(
            resolved.name, str(gtf_path), asset.sha256
        )
        rq = resolve_gene_queries(counts.index.tolist(), species=resolved.name)
        len_map: dict[str, float] = {}
        for raw_q, egid in zip(rq["query"].tolist(), rq["ensembl_gene_id"].tolist()):
            if egid and egid in gene_id_bp:
                len_map[raw_q] = gene_id_bp[egid]
            else:
                q_unver = str(raw_q).split(".", 1)[0]
                if q_unver in gene_id_bp:
                    len_map[raw_q] = gene_id_bp[q_unver]
                elif str(raw_q).upper() in symbol_bp:
                    len_map[raw_q] = symbol_bp[str(raw_q).upper()]
        len_series = pd.Series(len_map, dtype=float).reindex(counts.index)

    keep = len_series.notna() & len_series.gt(0)
    sub = counts.loc[keep].astype(float).clip(lower=0.0)
    kb = len_series.loc[keep].astype(float) / 1000.0
    rpk = sub.div(kb, axis=0)
    denom = rpk.sum(axis=0).replace(0.0, np.nan)
    tpm = rpk.div(denom, axis=1) * 1e6
    total_counts = float(counts.astype(float).clip(lower=0.0).to_numpy().sum())
    covered_counts = float(sub.to_numpy().sum())
    tpm.attrs["unit"] = "TPM"
    tpm.attrs["length_coverage_fraction"] = float(keep.mean()) if len(counts) else 0.0
    tpm.attrs["count_mass_covered_fraction"] = (
        covered_counts / total_counts if total_counts > 0 else 0.0
    )
    return tpm


def _load_raw_source_matrix(
    source_id: str, paths: dict[str, Path], *, download: bool = False
) -> pd.DataFrame:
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
        return counts_to_exonic_union_tpm(br, species="dog", download=download)

    if source_id == "gse247382_human_placenta":
        pl = pd.read_csv(paths["gse247382_human_placenta_tpm"], index_col=0)
        pl.index = [str(x).split("_", 1)[0].split(".", 1)[0] for x in pl.index]
        return pl.groupby(level=0).sum()

    if source_id == "gse89497_human_trophoblast":
        tr = pd.read_csv(paths["gse89497_human_trophoblast_tpm"], sep="\t", index_col=0)
        tr.index = tr.index.astype(str)
        tr = tr.groupby(level=0).sum()
        # Exclude empty zero-sum libraries and HiSeq 4000 sperm-protamine index-hopped plate
        col_sums = tr.sum(axis=0)
        keep_cols = col_sums >= 500_000.0
        if "PRM1" in tr.index and "PRM2" in tr.index:
            keep_cols = keep_cols & ~(tr.loc["PRM1"].ge(10.0) & tr.loc["PRM2"].ge(10.0))
        return tr.loc[:, keep_cols]

    if source_id == "gse152248_mouse_placenta_snrna":
        clusters_df = pd.read_csv(paths["gse152248_mouse_placenta_snrna_clusters"], sep="\t")
        with gzip.open(
            paths["gse152248_mouse_placenta_snrna_matrix"], "rt", encoding="utf-8"
        ) as fh:
            barcodes = [c.strip('"') for c in fh.readline().rstrip("\n").split("\t")]
            cl_arr = clusters_df["cluster"].reindex(barcodes).fillna("Unknown").to_numpy()
            uniq_cl = sorted(set(cl_arr))
            cl_indices = {cl: np.flatnonzero(cl_arr == cl) for cl in uniq_cl}
            gnames: list[str] = []
            col_accum: dict[str, list[float]] = {cl: [] for cl in uniq_cl}
            for line in fh:
                tab = line.find("\t")
                if tab <= 0:
                    continue
                gnames.append(line[:tab].strip('"'))
                vals = np.fromstring(line[tab + 1 :], sep="\t", dtype=np.float64)
                cpm = np.expm1(vals) * 100.0
                for cl, idxs in cl_indices.items():
                    col_accum[cl].append(float(cpm[idxs].mean()))
        out = pd.DataFrame(col_accum, index=gnames)
        return out.groupby(level=0).sum()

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
        cluster_col = "cluster" if "cluster" in cells.columns else "sub_cluster"
        clusters = cells[cluster_col].astype(str).to_numpy()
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

    if source_id == "gse106487_human_spermatogenesis":
        dfs: list[pd.DataFrame] = []
        with tarfile.open(paths["gse106487_human_spermatogenesis_raw"], "r") as tf:
            for member in tf.getmembers():
                if not member.name.endswith(".txt.gz") or "Testis_N4" in member.name:
                    continue
                extracted = tf.extractfile(member)
                if extracted is None:
                    continue
                with gzip.open(extracted, "rt", encoding="utf-8", errors="ignore") as fh:
                    dfs.append(pd.read_csv(fh, sep="\t", index_col=0))
        mat = pd.concat(dfs, axis=1).fillna(0.0)
        mat = mat.loc[:, mat.sum(axis=0) > 0]
        marker_syms = {s for syms in HUMAN_SPERMATOGENESIS_STAGE_MARKERS.values() for s in syms}
        marker_vals = {
            s: mat.loc[s].to_numpy(dtype=np.float64) for s in marker_syms if s in mat.index
        }
        stages = _assign_zscore_marker_stages(
            marker_vals, HUMAN_SPERMATOGENESIS_STAGE_MARKERS, mat.shape[1]
        )
        out = pd.DataFrame(
            {
                st: mat.loc[:, stages == st].mean(axis=1)
                for st in HUMAN_SPERMATOGENESIS_STAGE_MARKERS
                if int((stages == st).sum()) > 0
            },
            index=mat.index,
        )
        return out.groupby(level=0).sum()

    if source_id == "gse86146_human_fetal_pgc":
        dfs = []
        with tarfile.open(paths["gse86146_human_fetal_pgc_raw"], "r") as tf:
            for member in tf.getmembers():
                if not member.name.endswith(".txt.gz"):
                    continue
                extracted = tf.extractfile(member)
                if extracted is None:
                    continue
                with gzip.open(extracted, "rt", encoding="utf-8", errors="ignore") as fh:
                    dfs.append(pd.read_csv(fh, sep="\t", index_col=0))
        mat = pd.concat(dfs, axis=1).fillna(0.0)
        mat = mat.loc[:, mat.sum(axis=0) > 0]
        marker_syms = {s for syms in HUMAN_FETAL_PGC_STAGE_MARKERS.values() for s in syms}
        marker_vals = {
            s: mat.loc[s].to_numpy(dtype=np.float64) for s in marker_syms if s in mat.index
        }
        stages = _assign_zscore_marker_stages(
            marker_vals, HUMAN_FETAL_PGC_STAGE_MARKERS, mat.shape[1]
        )
        out = pd.DataFrame(
            {
                st: mat.loc[:, stages == st].mean(axis=1)
                for st in HUMAN_FETAL_PGC_STAGE_MARKERS
                if int((stages == st).sum()) > 0
            },
            index=mat.index,
        )
        return out.groupby(level=0).sum()

    if source_id == "gse142585_human_testis_scrna":
        meta_df = pd.read_csv(paths["gse142585_human_testis_meta"], sep="\t")
        umi_totals = meta_df["nUMI"].to_numpy(dtype=np.float64)
        ct_arr = meta_df["CellType"].astype(str).to_numpy()
        cts = sorted(set(ct_arr))
        ct_masks = {ct: (ct_arr == ct) for ct in cts}
        ct_umi_sums = {ct: float(umi_totals[m].sum()) for ct, m in ct_masks.items()}
        row_genes: list[str] = []
        row_vals: list[list[float]] = []
        with gzip.open(
            paths["gse142585_human_testis_dge"], "rt", encoding="utf-8", errors="ignore"
        ) as fh:
            _hdr = fh.readline()
            for line in fh:
                tab = line.find("\t")
                if tab <= 0:
                    continue
                gname = line[:tab].strip('"')
                vals = np.fromstring(line[tab + 1 :], sep="\t", dtype=np.float64)
                row_genes.append(gname)
                row_vals.append(
                    [
                        float(vals[ct_masks[ct]].sum()) * (1e6 / ct_umi_sums[ct])
                        if ct_umi_sums[ct] > 0
                        else 0.0
                        for ct in cts
                    ]
                )
        out = pd.DataFrame(row_vals, index=row_genes, columns=cts)
        return out.groupby(level=0).sum()

    if source_id == "gse109033_mouse_testis_scrna":
        from scipy.io import mmread

        with gzip.open(
            paths["gse109033_mouse_testis_barcodes"], "rt", encoding="utf-8", errors="ignore"
        ) as fh:
            bcs = [line.strip() for line in fh if line.strip()]
        with gzip.open(
            paths["gse109033_mouse_testis_genes"], "rt", encoding="utf-8", errors="ignore"
        ) as fh:
            g_pairs = [line.strip().split("\t") for line in fh if line.strip()]
        g_ids = [p[0].split(".", 1)[0] for p in g_pairs]
        g_syms = [p[1] if len(p) > 1 else p[0] for p in g_pairs]
        mtx = mmread(paths["gse109033_mouse_testis_matrix"]).tocsr()
        cell_umi = np.asarray(mtx.sum(axis=0)).ravel().astype(np.float64)
        sym_to_idx: dict[str, list[int]] = {}
        for i, s in enumerate(g_syms):
            sym_to_idx.setdefault(s, []).append(i)
        marker_syms = {s for syms in MOUSE_SPERMATOGENESIS_STAGE_MARKERS.values() for s in syms}
        marker_vals = {}
        for s in marker_syms:
            idxs = sym_to_idx.get(s, [])
            if idxs:
                c = np.asarray(mtx[idxs, :].sum(axis=0)).ravel().astype(np.float64)
                marker_vals[s] = c / np.maximum(cell_umi, 1.0) * 1e4
        stages = _assign_zscore_marker_stages(
            marker_vals, MOUSE_SPERMATOGENESIS_STAGE_MARKERS, len(bcs)
        )
        cols_dict = {}
        for st in MOUSE_SPERMATOGENESIS_STAGE_MARKERS:
            cmask = stages == st
            tot_umi = float(cell_umi[cmask].sum())
            if tot_umi <= 0:
                continue
            counts_sum = np.asarray(mtx[:, cmask].sum(axis=1)).ravel().astype(np.float64)
            cols_dict[st] = counts_sum * (1e6 / tot_umi)
        out = pd.DataFrame(cols_dict, index=g_ids)
        return out.groupby(level=0).sum()

    if source_id == "gse66582_mouse_preimplantation":
        df = pd.read_csv(paths["gse66582_mouse_preimplantation_fpkm"], sep="\t")
        stage_cols = [c for c in df.columns[1:] if "esc" not in str(c).lower()]
        num = (
            df.set_index(df.columns[0])[stage_cols]
            .apply(pd.to_numeric, errors="coerce")
            .fillna(0.0)
        )
        col_sums = num.sum(axis=0).replace(0.0, np.nan)
        tpm = num.div(col_sums, axis=1).fillna(0.0) * 1e6
        return tpm.groupby(level=0).sum()

    if source_id == "emtab6967_mouse_gastrulation":
        pb = _load_emtab6967_pseudobulk(paths["emtab6967_mouse_gastrulation_atlas"])
        ct_umi = np.asarray(pb["ct_umi"], dtype=np.float64)
        ct_tot = np.maximum(ct_umi.sum(axis=0), 1.0)
        ct_cpm = (ct_umi / ct_tot[None, :]) * 1e6
        gids = [str(x).split(".", 1)[0] for x in pb["ensembl_gene_id"].tolist()]
        cts = [str(x) for x in pb["celltypes"].tolist()]
        out = pd.DataFrame(ct_cpm, index=gids, columns=cts)
        return out.groupby(level=0).sum()

    if source_id == "gse92283_dog_embryonic_gonad":
        df = pd.read_csv(paths["gse92283_dog_embryonic_gonad_fpkm"], sep="\t")
        id_col = str(df.columns[0])
        ctrl_cols = [c for cols in GSE92283_HEALTHY_CONTROL_GROUPS.values() for c in cols]
        num = df.set_index(id_col)[ctrl_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
        num.index = num.index.astype(str).str.split(".").str[0]
        col_sums = num.sum(axis=0).replace(0.0, np.nan)
        tpm = num.div(col_sums, axis=1).fillna(0.0) * 1e6
        grouped = pd.DataFrame(
            {
                grp: tpm[list(cols)].mean(axis=1)
                for grp, cols in GSE92283_HEALTHY_CONTROL_GROUPS.items()
            },
            index=tpm.index,
        )
        return grouped.groupby(level=0).sum()

    if source_id == "gse126031_dog_placenta":
        cols_map: dict[str, pd.Series] = {}
        with tarfile.open(paths["gse126031_dog_placenta_raw"], "r") as tf:
            for member_name, (stage, dog_name) in GSE126031_HEALTHY_PLACENTA_SAMPLES.items():
                extracted = tf.extractfile(member_name)
                if extracted is None:
                    continue
                with gzip.open(extracted, "rt", encoding="utf-8", errors="ignore") as fh:
                    sub = pd.read_csv(fh, sep="\t")
                sub["gid"] = sub.iloc[:, 0].astype(str).str.split(".").str[0]
                sub = sub.drop_duplicates("gid").set_index("gid")
                cols_map[f"{stage}:{dog_name}"] = pd.to_numeric(
                    sub.iloc[:, 1], errors="coerce"
                ).fillna(0.0)
        cnt = pd.DataFrame(cols_map).fillna(0.0)
        tpm = counts_to_exonic_union_tpm(cnt, species="dog", download=download)
        return tpm.groupby(level=0).sum()

    if source_id == "gse213796_human_inner_ear":
        from scipy.io import mmread

        cols_out: dict[str, pd.Series] = {}
        with tarfile.open(paths["gse213796_human_inner_ear_raw"], "r") as tf:
            for prefix, label in (
                ("GSM6594421_Fetal_75", "Fetal_W7.5"),
                ("GSM6594422_Fetal_92", "Fetal_W9.2"),
                ("GSM6594423_Adult", "Adult_Vestibular"),
            ):
                ef_feat = tf.extractfile(f"{prefix}_features.tsv.gz")
                ef_mtx = tf.extractfile(f"{prefix}_matrix.mtx.gz")
                if ef_feat is None or ef_mtx is None:
                    continue
                with gzip.open(ef_feat, "rt", encoding="utf-8", errors="ignore") as fh:
                    feats = [line.strip().split("\t") for line in fh if line.strip()]
                gids = [f[0].split(".", 1)[0] for f in feats]
                syms = [f[1] if len(f) > 1 else f[0] for f in feats]
                with gzip.open(ef_mtx, "rb") as fh:
                    mtx = mmread(io.BytesIO(fh.read())).tocsr()
                cell_umi = np.asarray(mtx.sum(axis=0)).ravel().astype(np.float64)
                keep = cell_umi >= 500.0
                mtx = mtx[:, keep]
                cell_umi = cell_umi[keep]
                tot_umi = float(cell_umi.sum())
                if tot_umi > 0:
                    all_counts = np.asarray(mtx.sum(axis=1)).ravel().astype(np.float64)
                    cols_out[f"{label}_all"] = pd.Series(all_counts * (1e6 / tot_umi), index=gids)
                sym2i = {s: i for i, s in enumerate(syms)}
                hc_score = np.zeros(mtx.shape[1], dtype=np.float64)
                for mk in INNER_EAR_HAIR_CELL_MARKERS:
                    if mk in sym2i:
                        hc_score += np.asarray(mtx[sym2i[mk], :].todense()).ravel()
                hc_mask = hc_score >= 3.0
                if int(hc_mask.sum()) >= 10:
                    hc_umi = float(cell_umi[hc_mask].sum())
                    if hc_umi > 0:
                        hc_counts = (
                            np.asarray(mtx[:, hc_mask].sum(axis=1)).ravel().astype(np.float64)
                        )
                        cols_out[f"{label}_hair_cells"] = pd.Series(
                            hc_counts * (1e6 / hc_umi), index=gids
                        )
        out = pd.DataFrame(cols_out).fillna(0.0)
        return out.groupby(level=0).sum()

    if source_id == "gse142653_human_fetal_pituitary":
        info = pd.read_csv(paths["gse142653_human_pituitary_cellinfo"]).rename(
            columns={"Unnamed: 0": "cell"}
        )
        cnt = pd.read_csv(paths["gse142653_human_pituitary_counts"], index_col=0)
        info = info[info["cell"].isin(cnt.columns)].reset_index(drop=True)
        mat = cnt[info["cell"].tolist()].to_numpy(dtype=np.float64)
        cell_umi = mat.sum(axis=0)
        ct_arr = info["cell_type"].astype(str).to_numpy()
        cols_dict = {}
        for ct in sorted(set(ct_arr.tolist())):
            m = ct_arr == ct
            tot = float(cell_umi[m].sum())
            if tot > 0:
                cols_dict[ct] = mat[:, m].sum(axis=1) * (1e6 / tot)
        out = pd.DataFrame(cols_dict, index=cnt.index.astype(str))
        return out.groupby(level=0).sum()

    if source_id == "gse107746_human_folliculogenesis":
        raw = pd.read_csv(paths["gse107746_human_folliculogenesis_fpkm"], sep="\t")
        gcol = str(raw.columns[0])
        scols = list(raw.columns[1:])
        raw[gcol] = raw[gcol].astype(str).str.strip()
        raw = raw[raw[gcol].ne("")].groupby(gcol, sort=False)[scols].max()
        fpkm_mat = np.clip(np.exp2(raw.to_numpy(dtype=np.float64)) - 1.0, 0.0, None)
        col_sums = fpkm_mat.sum(axis=0)
        tpm_mat = (fpkm_mat / np.where(col_sums > 0.0, col_sums, np.nan)) * 1e6
        or_re = re.compile(r"^OR\d+[A-Z]+\d+$")
        or_mask = np.array([bool(or_re.match(sym)) for sym in raw.index], dtype=bool)
        or_shares = (tpm_mat[or_mask, :] >= 5.0).mean(axis=0)
        keep_cols = [c for c, sh in zip(scols, or_shares) if float(sh) <= 0.025]
        out = pd.DataFrame(tpm_mat, index=raw.index.astype(str), columns=scols)[keep_cols]
        return out.groupby(level=0).sum()

    if source_id == "gse148963_human_epididymis":
        from scipy.io import mmread

        cols_out_ep: dict[str, pd.Series] = {}
        pooled_counts_ep: pd.Series | None = None
        pooled_umi_ep = 0.0
        with tarfile.open(paths["gse148963_human_epididymis_raw"], "r") as tf:
            for prefix, label in (
                ("GSM4486714_AXH009", "AXH009"),
                ("GSM4486715_AXH012", "AXH012"),
                ("GSM4486716_AXH014", "AXH014"),
            ):
                ef_feat = tf.extractfile(f"{prefix}_genes.tsv.gz")
                ef_mtx = tf.extractfile(f"{prefix}_matrix.mtx.gz")
                if ef_feat is None or ef_mtx is None:
                    continue
                with gzip.open(ef_feat, "rt", encoding="utf-8", errors="ignore") as fh:
                    feats = [line.strip().split("\t") for line in fh if line.strip()]
                gids = [f[0].split(".", 1)[0] for f in feats]
                with gzip.open(ef_mtx, "rb") as fh:
                    mtx = mmread(io.BytesIO(fh.read())).tocsr()
                cell_umi = np.asarray(mtx.sum(axis=0)).ravel().astype(np.float64)
                keep = cell_umi >= 500.0
                mtx = mtx[:, keep]
                cell_umi = cell_umi[keep]
                tot_umi = float(cell_umi.sum())
                if tot_umi <= 0:
                    continue
                counts = pd.Series(
                    np.asarray(mtx.sum(axis=1)).ravel().astype(np.float64), index=gids
                )
                counts = counts.groupby(level=0).sum()
                cols_out_ep[label] = counts * (1e6 / tot_umi)
                pooled_counts_ep = (
                    counts
                    if pooled_counts_ep is None
                    else pooled_counts_ep.add(counts, fill_value=0.0)
                )
                pooled_umi_ep += tot_umi
        if pooled_counts_ep is not None and pooled_umi_ep > 0:
            cols_out_ep["All_Proximal_Epididymis"] = pooled_counts_ep * (1e6 / pooled_umi_ep)
        out = pd.DataFrame(cols_out_ep).fillna(0.0)
        return out.groupby(level=0).sum()

    if source_id == "gse144870_human_postnatal_thymus":
        from scipy.io import mmread

        cols_out_th: dict[str, pd.Series] = {}
        pooled_counts_th: pd.Series | None = None
        pooled_umi_th = 0.0
        with tarfile.open(paths["gse144870_human_postnatal_thymus_raw"], "r") as tf:
            for prefix, label in (
                ("GSM4299783_CISE10", "CISE10"),
                ("GSM4299784_CISE11", "CISE11"),
                ("GSM4299785_s1_S1", "S1"),
                ("GSM4299786_s2_S2", "S2"),
                ("GSM4299787_s3_S3", "S3"),
                ("GSM4299788_TTA15", "TTA15"),
                ("GSM4299789_TTA16", "TTA16"),
            ):
                ef_feat = tf.extractfile(f"{prefix}_genes.tsv.gz")
                ef_mtx = tf.extractfile(f"{prefix}_matrix.mtx.gz")
                if ef_feat is None or ef_mtx is None:
                    continue
                with gzip.open(ef_feat, "rt", encoding="utf-8", errors="ignore") as fh:
                    feats = [line.strip().split("\t") for line in fh if line.strip()]
                gids = [f[0].split(".", 1)[0] for f in feats]
                with gzip.open(ef_mtx, "rb") as fh:
                    mtx = mmread(io.BytesIO(fh.read())).tocsr()
                cell_umi = np.asarray(mtx.sum(axis=0)).ravel().astype(np.float64)
                keep = cell_umi >= 500.0
                mtx = mtx[:, keep]
                cell_umi = cell_umi[keep]
                tot_umi = float(cell_umi.sum())
                if tot_umi <= 0:
                    continue
                counts = pd.Series(
                    np.asarray(mtx.sum(axis=1)).ravel().astype(np.float64), index=gids
                )
                counts = counts.groupby(level=0).sum()
                cols_out_th[label] = counts * (1e6 / tot_umi)
                pooled_counts_th = (
                    counts
                    if pooled_counts_th is None
                    else pooled_counts_th.add(counts, fill_value=0.0)
                )
                pooled_umi_th += tot_umi
        if pooled_counts_th is not None and pooled_umi_th > 0:
            cols_out_th["All_Postnatal_Thymus"] = pooled_counts_th * (1e6 / pooled_umi_th)
        out = pd.DataFrame(cols_out_th).fillna(0.0)
        return out.groupby(level=0).sum()

    raise NotImplementedError(
        f"Direct full-matrix loading is not implemented for {source_id!r} "
        "(use developmental_evidence(source=...) or materialize raw sparse files via ensure_source())."
    )


_EMTAB6967_REQUIRED_KEYS = frozenset(
    {
        "ensembl_gene_id",
        "symbol",
        "celltypes",
        "ct_cell_counts",
        "ct_umi",
        "ct_pos",
        "pair_ct",
        "pair_sample",
        "pair_umi",
        "pair_tot_umi",
    }
)


def _read_valid_emtab6967_npz(cache_path: Path) -> dict[str, np.ndarray] | None:
    if not cache_path.is_file():
        return None
    try:
        with np.load(cache_path, allow_pickle=False) as npz:
            if not _EMTAB6967_REQUIRED_KEYS.issubset(npz.files):
                return None
            return {k: npz[k] for k in npz.files}
    except Exception:
        return None


def _load_emtab6967_pseudobulk(tar_path: Path) -> dict[str, np.ndarray]:
    """Stream-aggregate E-MTAB-6967 (Pijuan-Sala 2019) counts once and cache SHA-256-keyed npz."""
    digest16 = _load_source_manifest()["artifacts"]["emtab6967_mouse_gastrulation_atlas"]["sha256"][
        :16
    ]
    derived_dir = reference_data.cache_dir().parent / "derived"
    derived_dir.mkdir(parents=True, exist_ok=True)
    cache_path = derived_dir / f"emtab6967_mouse_gastrulation_{digest16}.npz"
    cached = _read_valid_emtab6967_npz(cache_path)
    if cached is not None:
        return cached

    lock_path = cache_path.with_suffix(".npz.lock")
    with FileLock(str(lock_path)):
        existing = _read_valid_emtab6967_npz(cache_path)
        if existing is not None:
            return existing

        genes_df: pd.DataFrame | None = None
        meta_df: pd.DataFrame | None = None
        celltypes: list[str] = []
        pair_keys: list[tuple[int, str]] = []
        ct_cell_counts = np.zeros(0, dtype=np.int64)
        ct_umi_mat = np.zeros((0, 0), dtype=np.float64)
        ct_pos_mat = np.zeros((0, 0), dtype=np.int32)
        pair_umi_mat = np.zeros((0, 0), dtype=np.float32)
        pair_tot_umi = np.zeros(0, dtype=np.float64)

        with tarfile.open(tar_path, "r:gz") as tf:
            for member in tf:
                if member.name == "atlas/genes.tsv":
                    ef = tf.extractfile(member)
                    if ef is not None:
                        genes_df = pd.read_csv(
                            ef, sep="\t", header=None, names=["ensembl_gene_id", "symbol"]
                        )
                elif member.name == "atlas/meta.tab":
                    ef = tf.extractfile(member)
                    if ef is not None:
                        meta_df = pd.read_csv(ef, sep="\t", low_memory=False)
                elif member.name == "atlas/raw_counts.mtx":
                    if genes_df is None or meta_df is None:
                        raise ValueError("E-MTAB-6967 archive missing genes.tsv or meta.tab")
                    n_genes = len(genes_df)
                    n_cells = len(meta_df)
                    clean_mask = (
                        meta_df["doublet"].eq(False)
                        & meta_df["stripped"].eq(False)
                        & meta_df["celltype"].notna()
                    ).to_numpy()
                    celltypes = sorted(
                        meta_df.loc[clean_mask, "celltype"].astype(str).unique().tolist()
                    )
                    ct_to_idx = {ct: i for i, ct in enumerate(celltypes)}
                    ct_arr = np.full(n_cells + 1, -1, dtype=np.int32)
                    pair_to_idx: dict[tuple[int, str], int] = {}
                    pair_arr = np.full(n_cells + 1, -1, dtype=np.int32)
                    for c_idx, (ok, ct, smp) in enumerate(
                        zip(
                            clean_mask,
                            meta_df["celltype"].astype(str),
                            meta_df["sample"].astype(str),
                        ),
                        start=1,
                    ):
                        if ok:
                            cti = ct_to_idx[ct]
                            ct_arr[c_idx] = cti
                            pk = (cti, smp)
                            pi = pair_to_idx.get(pk)
                            if pi is None:
                                pi = len(pair_keys)
                                pair_to_idx[pk] = pi
                                pair_keys.append(pk)
                            pair_arr[c_idx] = pi

                    n_ct = len(celltypes)
                    n_pairs = len(pair_keys)
                    ct_cell_counts = np.bincount(ct_arr[ct_arr >= 0], minlength=n_ct)
                    ct_umi_flat = np.zeros(n_genes * n_ct, dtype=np.float64)
                    ct_pos_flat = np.zeros(n_genes * n_ct, dtype=np.int64)
                    pair_umi_flat = np.zeros(n_genes * n_pairs, dtype=np.float64)
                    pair_tot_umi = np.zeros(n_pairs, dtype=np.float64)

                    fh = tf.extractfile(member)
                    if fh is None:
                        raise ValueError("Unable to read atlas/raw_counts.mtx")
                    line = fh.readline()
                    while line.startswith(b"%"):
                        line = fh.readline()
                    buf_tail = b""
                    while True:
                        chunk = fh.read(32 * 1024 * 1024)
                        if not chunk:
                            if buf_tail:
                                data = buf_tail
                                buf_tail = b""
                            else:
                                break
                        else:
                            nl = chunk.rfind(b"\n")
                            if nl == -1:
                                buf_tail += chunk
                                continue
                            data = buf_tail + chunk[: nl + 1]
                            buf_tail = chunk[nl + 1 :]
                        df_c = pd.read_csv(
                            io.BytesIO(data),
                            sep=" ",
                            header=None,
                            dtype={0: np.int32, 1: np.int32, 2: np.int32},
                            engine="c",
                        )
                        g = df_c[0].to_numpy() - 1
                        c = df_c[1].to_numpy()
                        v = df_c[2].to_numpy()
                        cti_v = ct_arr[c]
                        keep = cti_v >= 0
                        if keep.any():
                            gk = g[keep].astype(np.int64)
                            ctk = cti_v[keep].astype(np.int64)
                            vk = v[keep].astype(np.float64)
                            pk_v = pair_arr[c[keep]].astype(np.int64)
                            idx_ct = gk * n_ct + ctk
                            ct_umi_flat += np.bincount(idx_ct, weights=vk, minlength=n_genes * n_ct)
                            ct_pos_flat += np.bincount(idx_ct, minlength=n_genes * n_ct)
                            idx_p = gk * n_pairs + pk_v
                            pair_umi_flat += np.bincount(
                                idx_p, weights=vk, minlength=n_genes * n_pairs
                            )
                            pair_tot_umi += np.bincount(pk_v, weights=vk, minlength=n_pairs)
                    ct_umi_mat = ct_umi_flat.reshape(n_genes, n_ct)
                    ct_pos_mat = ct_pos_flat.reshape(n_genes, n_ct).astype(np.int32)
                    pair_umi_mat = pair_umi_flat.reshape(n_genes, n_pairs).astype(np.float32)
                    break

        if genes_df is None or ct_umi_mat.size == 0:
            raise ValueError("Failed to aggregate E-MTAB-6967 raw_counts.mtx")
        payload = {
            "ensembl_gene_id": genes_df["ensembl_gene_id"].to_numpy(dtype=str),
            "symbol": genes_df["symbol"].to_numpy(dtype=str),
            "celltypes": np.array(celltypes, dtype=str),
            "ct_cell_counts": ct_cell_counts,
            "ct_umi": ct_umi_mat,
            "ct_pos": ct_pos_mat,
            "pair_ct": np.array([pk[0] for pk in pair_keys], dtype=np.int32),
            "pair_sample": np.array([pk[1] for pk in pair_keys], dtype=str),
            "pair_umi": pair_umi_mat,
            "pair_tot_umi": pair_tot_umi,
        }
        fd, tmp_name = tempfile.mkstemp(
            dir=cache_path.parent, prefix=f".{cache_path.stem}.", suffix=".tmp.npz"
        )
        os.close(fd)
        tmp_path = Path(tmp_name)
        try:
            np.savez_compressed(
                tmp_path,
                allow_pickle=False,
                ensembl_gene_id=payload["ensembl_gene_id"],
                symbol=payload["symbol"],
                celltypes=payload["celltypes"],
                ct_cell_counts=payload["ct_cell_counts"],
                ct_umi=payload["ct_umi"],
                ct_pos=payload["ct_pos"],
                pair_ct=payload["pair_ct"],
                pair_sample=payload["pair_sample"],
                pair_umi=payload["pair_umi"],
                pair_tot_umi=payload["pair_tot_umi"],
            )
            os.replace(tmp_path, cache_path)
        finally:
            tmp_path.unlink(missing_ok=True)
        return payload


def rollup_to_protein_groups(
    matrix: pd.DataFrame,
    *,
    species: str = "human",
    unit: str = "",
    require_complete: bool = False,
) -> pd.DataFrame:
    """Roll a native-indexed expression matrix up to OncoRef Protein Equivalence Groups (PEGs).

    Follows the same canonical rollup invariant as
    :func:`oncoref.species_target_selection._project_complete_group_matrix`:

    1. Maps every source feature ID to canonical ``ensembl_gene_id`` and ``entity_id`` via
       :func:`resolve_gene_queries` (summing split features per canonical gene first).
    2. **Sums** expression across all mapped member genes belonging to each ``entity_id``
       (``min_count=1`` — never takes ``max`` across identical-protein paralogs).
    3. Records explicit member-coverage metadata (``n_members_mapped``,
       ``n_members_expected``, ``peg_complete``) on every PEG row, and optionally filters
       to complete PEGs when ``require_complete=True``.
    """
    resolved = resolve_species(species)
    idx = _cached_gene_index(resolved.name)
    expected_by_eid = dict(zip(idx["entity_id"], idx["member_count"]))
    value_cols = list(matrix.columns)

    resolved_feats = resolve_gene_queries(matrix.index.tolist(), species=resolved.name)
    feat_meta = pd.DataFrame(
        {
            "source_feature_id": resolved_feats["query"].tolist(),
            "ensembl_gene_id": resolved_feats["ensembl_gene_id"].tolist(),
            "symbol": resolved_feats["symbol"].tolist(),
            "protein_group_label": resolved_feats["protein_group_label"].tolist(),
            "entity_id": resolved_feats["entity_id"].tolist(),
        },
        index=matrix.index,
    )
    mapped = pd.concat([feat_meta, matrix], axis=1)
    mapped = mapped[mapped["entity_id"].ne("")].copy()
    if mapped.empty:
        return pd.DataFrame(
            columns=[
                "entity_id",
                "protein_group_label",
                "ensembl_gene_ids",
                "source_feature_ids",
                "n_members_mapped",
                "n_members_expected",
                "peg_complete",
                "unit",
                *value_cols,
            ]
        )

    # First sum any split source features resolving to the same canonical Ensembl gene
    gene_meta = mapped.groupby("ensembl_gene_id", sort=True, as_index=False).agg(
        {
            "entity_id": "first",
            "protein_group_label": "first",
            "source_feature_id": lambda s: ";".join(dict.fromkeys(str(x) for x in s if x)),
        }
    )
    gene_vals = mapped.groupby("ensembl_gene_id", sort=True, as_index=False)[value_cols].sum(
        min_count=1
    )
    per_gene = gene_meta.merge(gene_vals, on="ensembl_gene_id", how="inner")

    # Then sum across canonical member genes into each Protein Equivalence Group (entity_id)
    peg_meta = per_gene.groupby("entity_id", sort=True, as_index=False).agg(
        {
            "protein_group_label": "first",
            "ensembl_gene_id": lambda s: ";".join(sorted({str(x) for x in s if x})),
            "source_feature_id": lambda s: ";".join(dict.fromkeys(str(x) for x in s if x)),
        }
    )
    peg_meta = peg_meta.rename(
        columns={
            "ensembl_gene_id": "ensembl_gene_ids",
            "source_feature_id": "source_feature_ids",
        }
    )
    peg_counts = per_gene.groupby("entity_id", sort=True)["ensembl_gene_id"].nunique()
    peg_meta["n_members_mapped"] = [int(peg_counts[eid]) for eid in peg_meta["entity_id"]]
    peg_meta["n_members_expected"] = [
        int(expected_by_eid.get(eid, 1)) for eid in peg_meta["entity_id"]
    ]
    peg_meta["peg_complete"] = peg_meta["n_members_mapped"].eq(peg_meta["n_members_expected"])
    peg_meta["unit"] = str(unit)

    peg_vals = per_gene.groupby("entity_id", sort=True, as_index=False)[value_cols].sum(min_count=1)
    out = peg_meta.merge(peg_vals, on="entity_id", how="inner")
    if require_complete:
        out = out[out["peg_complete"]].reset_index(drop=True)
    return out


def load_source_expression(
    source_id: str,
    *,
    genes: Iterable[str] | None = None,
    map_to: str = "ensembl",
    require_complete: bool = False,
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
        - ``"entity_id"``: rolls up to OncoRef Protein Equivalence Groups via
          :func:`rollup_to_protein_groups` (summing member genes and reporting
          ``n_members_mapped``, ``n_members_expected``, and ``peg_complete``).
    require_complete
        Only used when ``map_to="entity_id"``: when ``True``, retain only PEGs where every
        canonical member gene is assayed in the source (matching
        ``species_target_selection._project_complete_group_matrix``).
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
    mat = _load_raw_source_matrix(source_id, paths, download=download)
    value_cols = list(mat.columns)

    if map_to == "entity_id":
        combined = rollup_to_protein_groups(
            mat, species=species, unit=unit, require_complete=require_complete
        )
        if genes is not None:
            qdf = resolve_gene_queries(genes, species=species)
            q_eids = {x for x in qdf["entity_id"].tolist() if x}
            combined = combined[combined["entity_id"].isin(q_eids)].reset_index(drop=True)
        return combined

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
        key_col = "ensembl_gene_id" if map_to == "ensembl" else "symbol"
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
        agg_vals = combined.groupby(key_col, sort=True, as_index=False)[value_cols].sum(min_count=1)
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
        df = pd.read_csv(fh, compression="gzip", dtype={"pmid": str}, low_memory=False)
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
        from . import gene_ids, protein_groups

        if gene_ids._is_missing_identifier(protein):
            raise ValueError("protein query must be nonempty")
        q = str(protein).strip()
        if not q:
            raise ValueError("protein query must be nonempty")
        resolved_eids: set[str] = set()
        sp_targets = (resolved.name,) if resolved is not None else ("human", "dog", "mouse")
        for sp_name in sp_targets:
            for pg in protein_groups.resolve(q, species=sp_name):
                resolved_eids.add(pg.id)
        qf = q.casefold()
        mask = df["entity_id"].astype(str).eq(q) | df["protein_group_label"].astype(
            str
        ).str.casefold().eq(qf)
        if resolved_eids:
            mask = mask | df["entity_id"].astype(str).isin(resolved_eids)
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


def placental_sources(*, species: str | None = None) -> pd.DataFrame:
    """Return structured provenance metadata for managed placental reference sources."""
    df = developmental_sources(species=species)
    return df[df["anatomical_compartment"].eq("placenta")].reset_index(drop=True)


def placental_evidence(
    protein: str | None = None,
    *,
    species: str | None = "human",
    category: str | None = None,
    qualifying_only: bool = False,
) -> pd.DataFrame:
    """Return SHA-256-verified placental expression evidence across managed placental atlases."""
    df = developmental_evidence(
        protein=protein, species=species, category=category, qualifying_only=qualifying_only
    )
    return df[df["anatomical_compartment"].eq("placenta")].reset_index(drop=True)


def germline_sources(*, species: str | None = None) -> pd.DataFrame:
    """Return structured provenance metadata for managed spermatogenic, oocyte, and embryonic-gonad/PGC sources."""
    df = developmental_sources(species=species)
    mask = df["anatomical_compartment"].isin(["testis", "ovary"]) | df[
        "developmental_window"
    ].str.contains("pgc|spermatogenesis|oocyte|gonad", case=False, na=False)
    return df[mask].reset_index(drop=True)


def germline_evidence(
    protein: str | None = None,
    *,
    species: str | None = "human",
    category: str | None = None,
    qualifying_only: bool = False,
) -> pd.DataFrame:
    """Return SHA-256-verified spermatogenic, oocyte, and embryonic-gonad/PGC expression evidence."""
    df = developmental_evidence(
        protein=protein, species=species, category=category, qualifying_only=qualifying_only
    )
    mask = df["anatomical_compartment"].isin(["testis", "ovary"]) | df[
        "developmental_window"
    ].str.contains("pgc|spermatogenesis|oocyte|gonad", case=False, na=False)
    return df[mask].reset_index(drop=True)


def safety_niche_sources(*, species: str | None = None) -> pd.DataFrame:
    """Return structured provenance metadata for managed protected safety-niche atlases."""
    df = developmental_sources(species=species)
    return df[df["status"].eq("managed_safety_niche")].reset_index(drop=True)


__all__ = [
    "DEVELOPMENTAL_EVIDENCE_POLICY_ID",
    "DEVELOPMENTAL_SOURCE_ORDER",
    "EMTAB6967_EXCLUDED_HAEM_VASCULAR_CELLTYPES",
    "GSE92283_HEALTHY_CONTROL_GROUPS",
    "GSE126031_HEALTHY_PLACENTA_SAMPLES",
    "HUMAN_FETAL_PGC_STAGE_MARKERS",
    "HUMAN_SPERMATOGENESIS_STAGE_MARKERS",
    "INNER_EAR_HAIR_CELL_MARKERS",
    "MOUSE_SPERMATOGENESIS_STAGE_MARKERS",
    "counts_to_exonic_union_tpm",
    "developmental_evidence",
    "developmental_evidence_metadata",
    "developmental_promotions",
    "developmental_sources",
    "ensure_source",
    "ensure_yan_2013_cells",
    "exonic_union_gene_lengths_bp",
    "gene_index",
    "germline_evidence",
    "germline_sources",
    "load_source_expression",
    "placental_evidence",
    "placental_sources",
    "resolve_gene_queries",
    "rollup_to_protein_groups",
    "safety_niche_sources",
    "source_metadata",
]
