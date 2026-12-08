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

"""Managed human preimplantation ZGA and fetal organogenesis developmental evidence.

Extends OncoRef's baseline Petropoulos (``E-MTAB-3929``) and Tyser (``E-MTAB-9388``)
embryo pillars with five SHA-256-pinned public developmental atlases:

- **Yan et al. 2013 (``GSE36552``)**: 90 human oocyte-to-blastocyst cells across 20
  embryos (full-length ``RPKM -> TPM``; captures the 4-cell and 8-cell ZGA burst).
- **Xue et al. 2013 (``GSE44183``)**: 29 human oocyte-to-morula cells (full-length
  ``RPKM -> TPM``).
- **Xu et al. 2023 (``GSE157329``)**: 185,140 human early-organogenesis cells across
  7 CS12--CS16 embryos (10x UMI ``CPM``).
- **Alghadeer et al. 2023 (``GSE184749``)**: 8,232 human fetal tooth dental epithelium
  cells across 9--22 gestational weeks (sci-RNA ``CPM``).
- **Cao et al. 2020 Descartes (``GSE156793``)**: 4M cells aggregated across 15 human
  mid-gestation (72--129d) fetal organs and 172 cell types (sci-RNA ``CPM``).

Native assay scales are never mixed: full-length ``TPM`` sources (Yan 2013, Xue 2013)
and droplet/combinatorial ``CPM`` sources (Xu 2023, Alghadeer 2023, Cao 2020) are
scored and reported strictly in their own units.
"""

from __future__ import annotations

import hashlib
import json
import time
import urllib.request
from importlib.resources import files
from pathlib import Path

import pandas as pd

from . import reference_data

DEVELOPMENTAL_EVIDENCE_POLICY_ID = "oncoref.developmental-evidence.2026-12-08.1"

DEVELOPMENTAL_SOURCE_ORDER: tuple[str, ...] = (
    "yan_GSE36552",
    "xue_GSE44183",
    "xu_GSE157329",
    "alghadeer_GSE184749",
    "cao_GSE156793",
)


def _sha256_bytes(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _load_source_manifest() -> dict:
    return json.loads(
        files("oncoref").joinpath("data/developmental-sources.json").read_text(encoding="utf-8")
    )


def _verify_receipt() -> dict:
    data_root = files("oncoref").joinpath("data")
    gz_bytes = data_root.joinpath("developmental-evidence.csv.gz").read_bytes()
    receipt = json.loads(
        data_root.joinpath("developmental-evidence.json").read_text(encoding="utf-8")
    )
    if _sha256_bytes(gz_bytes) != receipt["sha256"]:
        raise ValueError("developmental-evidence.csv.gz does not match its SHA-256 receipt")
    return receipt


def ensure_yan_2013_cells(*, download: bool = True) -> Path:
    """Return local cache directory containing the 90 SHA-256-pinned Yan 2013 embryo cell files."""
    manifest = _load_source_manifest()["yan_2013_embryo_cells"]
    ver = manifest["version"]
    dest_dir = reference_data.cache_dir() / "yan_2013_preimplantation_cells" / ver
    dest_dir.mkdir(parents=True, exist_ok=True)
    expected: dict[str, dict] = manifest["files"]

    for fn, meta in expected.items():
        dest = dest_dir / fn
        if dest.is_file() and _sha256_file(dest) == meta["sha256"]:
            continue
        if not download:
            raise FileNotFoundError(
                f"Missing or checksum-mismatched Yan 2013 cell file: {dest}. "
                "Call ensure_yan_2013_cells(download=True) to fetch from NCBI GEO."
            )
        gsm = fn.split("_")[0]
        prefix = gsm[:-3] + "nnn"
        url = f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{prefix}/{gsm}/suppl/{fn}"
        last_err: Exception | None = None
        for attempt in range(4):
            try:
                urllib.request.urlretrieve(url, dest)
                if _sha256_file(dest) != meta["sha256"]:
                    raise ValueError(f"SHA-256 mismatch for {fn} downloaded from {url}")
                last_err = None
                break
            except Exception as exc:
                last_err = exc
                time.sleep(1.5 * (attempt + 1))
        if last_err is not None:
            raise RuntimeError(f"Failed downloading {fn} from {url}: {last_err}") from last_err
        time.sleep(0.08)
    return dest_dir


def developmental_sources() -> pd.DataFrame:
    """Return metadata for all managed human developmental reference sources."""
    manifest = _load_source_manifest()
    rows = [
        {
            "source_id": "petropoulos_E-MTAB-3929",
            "geo_or_ae": "E-MTAB-3929",
            "study": "Petropoulos et al. 2016 Cell",
            "window": "preimplantation_E3_E7",
            "unit": "TPM",
            "status": "baseline_in_policy",
            "publication_url": "https://www.ebi.ac.uk/gxa/sc/experiments/E-MTAB-3929/Results",
        },
        {
            "source_id": "tyser_E-MTAB-9388",
            "geo_or_ae": "E-MTAB-9388",
            "study": "Tyser et al. 2021 Nature",
            "window": "gastrulation_CS7",
            "unit": "TPM",
            "status": "baseline_in_policy",
            "publication_url": "https://doi.org/10.1038/s41586-021-04158-y",
        },
        {
            "source_id": "yan_GSE36552",
            "geo_or_ae": "GSE36552",
            "study": "Yan et al. 2013 Nat Struct Mol Biol",
            "window": manifest["yan_2013_embryo_cells"]["developmental_window"],
            "unit": manifest["yan_2013_embryo_cells"]["unit"],
            "status": "managed_extended_pillar",
            "publication_url": manifest["yan_2013_embryo_cells"]["publication_url"],
        },
        {
            "source_id": "xue_GSE44183",
            "geo_or_ae": "GSE44183",
            "study": "Xue et al. 2013 Nature",
            "window": manifest["artifacts"]["xue_2013_preimplantation"]["developmental_window"],
            "unit": manifest["artifacts"]["xue_2013_preimplantation"]["unit"],
            "status": "managed_extended_pillar",
            "publication_url": manifest["artifacts"]["xue_2013_preimplantation"]["publication_url"],
        },
        {
            "source_id": "xu_GSE157329",
            "geo_or_ae": "GSE157329",
            "study": "Xu et al. 2023 Nat Cell Biol",
            "window": manifest["artifacts"]["xu_2023_organogenesis_counts"]["developmental_window"],
            "unit": manifest["artifacts"]["xu_2023_organogenesis_counts"]["unit"],
            "status": "managed_extended_pillar",
            "publication_url": manifest["artifacts"]["xu_2023_organogenesis_counts"][
                "publication_url"
            ],
        },
        {
            "source_id": "alghadeer_GSE184749",
            "geo_or_ae": "GSE184749",
            "study": "Alghadeer et al. 2023 Dev Cell",
            "window": manifest["artifacts"]["alghadeer_2023_tooth_counts"]["developmental_window"],
            "unit": manifest["artifacts"]["alghadeer_2023_tooth_counts"]["unit"],
            "status": "managed_extended_pillar",
            "publication_url": manifest["artifacts"]["alghadeer_2023_tooth_counts"][
                "publication_url"
            ],
        },
        {
            "source_id": "cao_GSE156793",
            "geo_or_ae": "GSE156793",
            "study": "Cao et al. 2020 Science (Descartes)",
            "window": manifest["artifacts"]["cao_2020_fetal_celltype_expr"]["developmental_window"],
            "unit": manifest["artifacts"]["cao_2020_fetal_celltype_expr"]["unit"],
            "status": "managed_extended_pillar",
            "publication_url": manifest["artifacts"]["cao_2020_fetal_celltype_expr"][
                "publication_url"
            ],
        },
    ]
    return pd.DataFrame(rows)


def developmental_evidence_metadata() -> dict:
    """Return SHA-256 receipt and summary counts for the packaged developmental evidence table."""
    return _verify_receipt()


def developmental_evidence(
    protein: str | None = None,
    *,
    source: str | None = None,
    category: str | None = None,
    qualifying_only: bool = False,
) -> pd.DataFrame:
    """Return the SHA-256-verified developmental expression evidence table across the 5 new sources."""
    _verify_receipt()
    path = files("oncoref").joinpath("data/developmental-evidence.csv.gz")
    with path.open("rb") as fh:
        df = pd.read_csv(fh, compression="gzip", low_memory=False)
    for col in ("top_context", "developmental_window", "unit"):
        if col in df.columns:
            df[col] = ["" if pd.isna(v) else str(v) for v in df[col].tolist()]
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
        df = df[mask].reset_index(drop=True)
    return df


def developmental_promotions(*, native_tpm_only: bool = False) -> pd.DataFrame:
    """Return baseline ``CA only`` proteins qualifying at >=10x H0 in the new developmental sources.

    Parameters
    ----------
    native_tpm_only
        If True, restrict to full-length native ``TPM`` sources (``yan_GSE36552``,
        ``xue_GSE44183``), excluding 10x/sci-RNA ``CPM`` fetal organogenesis sources.
    """
    df = developmental_evidence(category="Cancer Antigen only", qualifying_only=True)
    if native_tpm_only:
        df = df[df["unit"].eq("TPM")].reset_index(drop=True)
    return df.sort_values(
        ["protein_group_label", "fold_over_h0"], ascending=[True, False]
    ).reset_index(drop=True)


__all__ = [
    "DEVELOPMENTAL_EVIDENCE_POLICY_ID",
    "DEVELOPMENTAL_SOURCE_ORDER",
    "developmental_evidence",
    "developmental_evidence_metadata",
    "developmental_promotions",
    "developmental_sources",
    "ensure_yan_2013_cells",
]
