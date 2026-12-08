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

"""Coarse informational CTA/RA biological-origin sub-categories, top-tissue flags, and pediatric cautions.

Keeps OncoRef's unified ``CA ∩ RA`` and ``HostContext`` classification rules unchanged
while adding transparent, report-ready annotations across human, dog, and mouse:

- **Coarse reproductive origin sub-categories (``cta_origin_code`` / ``reproductive_origin_class``):**
  - ``CTA-G`` / ``RA-G`` (``germline``): testis, oocyte, ovary, epididymis.
  - ``CTA-Dev`` / ``RA-Dev`` (``embryo_fetal``): preimplantation ZGA, gastrulation, fetal organogenesis (distinct from legacy ``CTA-E``).
  - ``CTA-Pl`` / ``RA-Pl`` (``placenta``): placenta / trophoblast (distinct from ``CTA-P`` pregnancy-only ``sex_restriction_code``).
  - ``CTA-O`` / ``RA-O`` (``sex_organ``): adult sex-accessory organ differentiation antigens
    (prostate/seminal vesicle/coagulating gland, resting/lactating breast or mammary,
    fallopian tube/uterus/uterine horn/endometrium/cervix/vagina).
- **Top normal & reproductive/sex tissues within 20% of the overall max (``>= 0.80 * max``):**
  - ``top_normal_tissues_within_20pct``
  - ``top_sex_tissues_within_20pct``
- **Pediatric-window safety cautions (``pediatric_caution`` / ``pediatric_caution_reason``):**
  - Flags targets that are adult-silent but remain active in normal developing tissues
    during childhood or adolescence (for example, ``AMELX`` in mineralizing permanent tooth
    enamel ameloblasts under age 16).
"""

from __future__ import annotations

import json
from importlib.resources import files
from typing import Any

import pandas as pd

from .species import resolve_species
from .species_target_selection import packaged_species_host_exposure

WITHIN_MAX_FRACTION = 0.80  # "within 20% of the overall max"

CTA_ORIGIN_CODES: tuple[str, ...] = (
    "CTA-G",
    "CTA-Dev",
    "CTA-Pl",
    "CTA-O",
    "RA-G",
    "RA-Dev",
    "RA-Pl",
    "RA-O",
)

REPRODUCTIVE_ORIGIN_CLASSES: tuple[str, ...] = (
    "germline",
    "embryo_fetal",
    "placenta",
    "sex_organ",
)

#: Coarse compartment grouping across human, dog, and mouse (no prostate vs seminal vesicle split).
COMPARTMENT_TO_ORIGIN_CLASS: dict[str, str] = {
    "testis": "germline",
    "oocyte": "germline",
    "ovary": "germline",
    "epididymis": "germline",
    "embryo": "embryo_fetal",
    "fetus": "embryo_fetal",
    "placenta": "placenta",
    "prostate": "sex_organ",
    "seminal vesicle": "sex_organ",
    "seminal_vesicle": "sex_organ",
    "coagulating_gland": "sex_organ",
    "resting_breast": "sex_organ",
    "lactating_breast": "sex_organ",
    "resting_mammary": "sex_organ",
    "lactating_mammary": "sex_organ",
    "breast": "sex_organ",
    "mammary_gland": "sex_organ",
    "uterus": "sex_organ",
    "uterine_horn": "sex_organ",
    "endometrium": "sex_organ",
    "fallopian tube": "sex_organ",
    "fallopian_tube": "sex_organ",
    "oviduct": "sex_organ",
    "cervix": "sex_organ",
    "vagina": "sex_organ",
}

_ORIGIN_SUFFIX: dict[str, str] = {
    "germline": "G",
    "embryo_fetal": "Dev",
    "placenta": "Pl",
    "sex_organ": "O",
}

_REPRO_TISSUE_NAMES_LOWER = frozenset(
    {
        "testis",
        "ovary",
        "oocyte",
        "epididymis",
        "placenta",
        "embryo",
        "fetus",
        "prostate",
        "seminal vesicle",
        "seminal_vesicle",
        "breast",
        "resting_breast",
        "lactating_breast",
        "mammary gland",
        "uterus",
        "endometrium",
        "fallopian tube",
        "cervix",
        "cervix, uterine",
        "vagina",
    }
)


def pediatric_cautions(*, species: str = "human") -> pd.DataFrame:
    """Return the packaged registry of pediatric-window safety cautions for ``species``."""
    resolved = resolve_species(species)
    doc = json.loads(
        files("oncoref").joinpath("data/pediatric-cautions.json").read_text(encoding="utf-8")
    )
    entries = [e for e in doc.get("entries", []) if int(e.get("taxon_id", 0)) == resolved.taxon_id]
    if not entries:
        return pd.DataFrame(
            columns=[
                "taxon_id",
                "protein_group_label",
                "entity_id",
                "pediatric_niche",
                "age_window",
                "severity_tier",
                "adult_status",
                "reason",
            ]
        )
    return pd.DataFrame(entries)


def _format_within_20pct(
    values: dict[str, float], *, unit: str = "TPM", threshold_fraction: float = WITHIN_MAX_FRACTION
) -> str:
    clean = {
        k: float(v) for k, v in values.items() if v is not None and pd.notna(v) and float(v) > 0
    }
    if not clean:
        return ""
    mx = max(clean.values())
    cutoff = threshold_fraction * mx
    picked = sorted(
        [(k, v) for k, v in clean.items() if v >= cutoff], key=lambda kv: (-kv[1], kv[0])
    )
    return ", ".join(f"{k} ({v:.1f} {unit})" if unit else f"{k} ({v:.1f})" for k, v in picked)


def _reproductive_compartment_values(
    row: Any, host_exposure_entry: dict[str, dict] | None
) -> tuple[dict[str, float], dict[str, float]]:
    """Return ``(all_compartments, qualifying_compartments)`` in native TPM where available."""
    all_vals: dict[str, float] = {}
    qual_vals: dict[str, float] = {}

    # 1. Human packaged JSON dicts when present
    raw_all = getattr(row, "reproductive_compartment_max_tpm", None)
    if raw_all is not None and pd.notna(raw_all) and str(raw_all) not in ("", "{}"):
        try:
            for k, v in json.loads(str(raw_all)).items():
                if v is not None and pd.notna(v):
                    all_vals[str(k)] = float(v)
        except Exception:
            pass

    raw_qual = getattr(row, "reproductive_qualifying_tpm", None)
    if raw_qual is not None and pd.notna(raw_qual) and str(raw_qual) not in ("", "{}"):
        try:
            for k, v in json.loads(str(raw_qual)).items():
                if v is not None and pd.notna(v):
                    qual_vals[str(k)] = float(v)
        except Exception:
            pass

    # 2. Fall back to packaged_species_host_exposure (works across human, dog, and mouse)
    if not all_vals and host_exposure_entry:
        for comp, rec in host_exposure_entry.items():
            v = rec.get("max_tpm")
            if v is None:
                v = rec.get("max_ntpm")
            if v is not None and pd.notna(v):
                all_vals[str(comp)] = float(v)

    if not qual_vals:
        raw_q_str = getattr(row, "reproductive_qualifying_compartments", None)
        if raw_q_str is not None and pd.notna(raw_q_str) and str(raw_q_str).strip():
            q_names = [s.strip() for s in str(raw_q_str).split("|") if s.strip()]
            for qn in q_names:
                if qn in all_vals:
                    qual_vals[qn] = all_vals[qn]
                else:
                    # Fallback value when compartment passed via panel/IHC without max_tpm
                    sup = getattr(row, "reproductive_supported_tpm", None)
                    qual_vals[qn] = float(sup) if (sup is not None and pd.notna(sup)) else 1.0

    # 3. Fallback to reproductive_supported_observations (e.g. CSN2 / DUX4 panel rows)
    if not qual_vals and not all_vals:
        raw_obs = getattr(row, "reproductive_supported_observations", None)
        if raw_obs is not None and pd.notna(raw_obs) and str(raw_obs) not in ("", "[]"):
            try:
                for obs in json.loads(str(raw_obs)):
                    t = str(obs.get("compartment") or obs.get("tissue") or "").strip()
                    v = obs.get("value")
                    if t and v is not None and pd.notna(v):
                        all_vals[t] = max(all_vals.get(t, 0.0), float(v))
                        qual_vals[t] = max(qual_vals.get(t, 0.0), float(v))
            except Exception:
                pass

    return all_vals, qual_vals


def _classify_reproductive_origin(
    all_vals: dict[str, float],
    qual_vals: dict[str, float],
    *,
    is_cta: bool,
    is_ra: bool,
) -> tuple[str, str, str]:
    """Return ``(reproductive_origin_class, cta_origin_code, top_sex_tissues_within_20pct)``."""
    active = qual_vals if qual_vals else all_vals
    top_sex_str = _format_within_20pct(active, unit="TPM")
    if not (is_cta or is_ra) or not active:
        return "", "", top_sex_str

    mx = max(active.values())
    within20 = {k: v for k, v in active.items() if v >= WITHIN_MAX_FRACTION * mx}
    q_classes = {COMPARTMENT_TO_ORIGIN_CLASS.get(k, "") for k in active} - {""}
    top_classes = {COMPARTMENT_TO_ORIGIN_CLASS.get(k, "") for k in within20} - {""}

    # Biological hierarchy avoids comparing diluted whole-testis bulk TPM directly against
    # undiluted single-cell embryo TPM (so canonical germline CTAs like MAGEA4/GAGE2A stay CTA-G,
    # placental/trophoblast CTAs like XAGE3/ERVV-1/ERVV-2/LGALS16/PLAC1 stay CTA-Pl since
    # blastocyst trophectoderm IS early placenta, and sex-organ-dominant differentiation antigens
    # like CSN2/LALBA/TGM4/RLN1/SEMG2/SCGB1D4 are cleanly surfaced as CTA-O):
    if q_classes == {"sex_organ"} or (
        "sex_organ" in top_classes and not (top_classes & {"germline", "embryo_fetal", "placenta"})
    ):
        origin = "sex_organ"
    elif "germline" in q_classes:
        origin = "germline"
    elif "placenta" in q_classes:
        origin = "placenta"
    elif "embryo_fetal" in q_classes:
        origin = "embryo_fetal"
    elif "sex_organ" in q_classes:
        origin = "sex_organ"
    else:
        origin = ""

    if not origin:
        return "", "", top_sex_str
    prefix = "CTA" if is_cta else "RA"
    return origin, f"{prefix}-{_ORIGIN_SUFFIX[origin]}", top_sex_str


def _format_all_qualifying(values: dict[str, float], *, unit: str = "TPM") -> str:
    clean = {
        k: float(v) for k, v in values.items() if v is not None and pd.notna(v) and float(v) > 0
    }
    if not clean:
        return ""
    picked = sorted(clean.items(), key=lambda kv: (-kv[1], kv[0]))
    return ", ".join(f"{k} ({v:.1f} {unit})" if unit else f"{k} ({v:.1f})" for k, v in picked)


def _extract_normal_tissues_from_row(row: Any) -> dict[str, float]:
    """Extract named adult non-reproductive normal tissue peak(s) from packaged row fields."""
    vals: dict[str, float] = {}
    raw_ctx = getattr(row, "normal_reference_contexts", None)
    if raw_ctx is not None and pd.notna(raw_ctx) and str(raw_ctx) not in ("", "[]"):
        try:
            for item in json.loads(str(raw_ctx)):
                t = str(item.get("tissue") or item.get("context_id") or "").strip()
                v = item.get("value")
                if t and v is not None and pd.notna(v) and float(v) > 0:
                    vals[t] = max(vals.get(t, 0.0), float(v))
        except Exception:
            pass
    return vals


def _load_local_human_normal_lookup(labels: set[str]) -> dict[str, dict[str, float]]:
    """Optionally read cached GTEx/HPA bulk normal matrices (zero network; empty if uncached)."""
    from . import reference_data

    out: dict[str, dict[str, float]] = {}
    try:
        gtex_path = reference_data.local_path("rna_tissue_gtex")
    except Exception:
        gtex_path = None
    if gtex_path is not None and gtex_path.is_file():
        df = pd.read_csv(
            gtex_path, sep="\t", usecols=["Gene name", "Tissue", "TPM"], low_memory=False
        )
        df = df[df["Gene name"].isin(labels)]
        for r in df.itertuples(index=False):
            t = str(r.Tissue).strip()
            if t.lower() in _REPRO_TISSUE_NAMES_LOWER:
                continue
            v = float(r.TPM)
            if v > 0:
                bucket = out.setdefault(str(r[0]), {})
                bucket[t] = max(bucket.get(t, 0.0), v)
    return out


def annotate_antigens(
    df: pd.DataFrame,
    *,
    species: str = "human",
    include_local_normal_atlases: bool = False,
    include_extended_developmental: bool = False,
) -> pd.DataFrame:
    """Attach coarse origin sub-categories, within-20% top tissues, and pediatric cautions.

    Parameters
    ----------
    df
        Target-selection or ``antigens.table(...)`` DataFrame.
    species
        ``"human"``, ``"dog"``, or ``"mouse"``.
    include_local_normal_atlases
        When True (and local GTEx cache is present), enrich ``top_normal_tissues_within_20pct``
        with all non-reproductive GTEx tissues within 20% of the gene's normal maximum.
    include_extended_developmental
        When True for human, attach ``extended_developmental_hits`` summarizing qualifying
        hits from the 5 managed developmental sources in :mod:`oncoref.developmental`.
    """
    resolved = resolve_species(species)
    out = df.copy()
    if out.empty:
        for col in (
            "reproductive_origin_class",
            "cta_origin_code",
            "qualifying_sex_tissues",
            "top_normal_tissues_within_20pct",
            "top_sex_tissues_within_20pct",
            "pediatric_caution",
            "pediatric_caution_niche",
            "pediatric_caution_reason",
        ):
            out[col] = pd.Series(dtype=bool if col == "pediatric_caution" else object)
        return out

    host_exp = packaged_species_host_exposure(resolved)
    ped_df = pediatric_cautions(species=resolved.name)
    ped_by_id = {str(r.entity_id): r for r in ped_df.itertuples(index=False)}
    ped_by_lbl = {str(r.protein_group_label): r for r in ped_df.itertuples(index=False)}

    local_norm: dict[str, dict[str, float]] = {}
    if include_local_normal_atlases and resolved.taxon_id == 9606 and "protein_group_label" in out:
        local_norm = _load_local_human_normal_lookup(
            set(out["protein_group_label"].astype(str).tolist())
        )

    dev_lookup: dict[str, str] = {}
    if include_extended_developmental and resolved.taxon_id == 9606:
        from . import developmental

        dev_df = developmental.developmental_evidence(qualifying_only=True)
        for eid, grp in dev_df.groupby("entity_id"):
            parts = [
                f"{r.source_id}: {r.max_value:.1f} {r.unit} ({r.fold_over_h0:.1f}x, {r.top_context})"
                for r in grp.sort_values("fold_over_h0", ascending=False).itertuples(index=False)
            ]
            dev_lookup[str(eid)] = "; ".join(parts)

    origin_classes: list[str] = []
    origin_codes: list[str] = []
    qual_sexes: list[str] = []
    top_normals: list[str] = []
    top_sexes: list[str] = []
    ped_flags: list[bool] = []
    ped_niches: list[str] = []
    ped_reasons: list[str] = []
    dev_hits: list[str] = []

    for r in out.itertuples(index=False):
        eid = str(getattr(r, "entity_id", ""))
        lbl = str(getattr(r, "protein_group_label", ""))
        is_cta = bool(getattr(r, "is_cta", False))
        is_ra = bool(getattr(r, "is_reproductive_antigen", False))

        all_repro, qual_repro = _reproductive_compartment_values(r, host_exp.get(eid))
        o_cls, o_code, top_sex = _classify_reproductive_origin(
            all_repro, qual_repro, is_cta=is_cta, is_ra=is_ra
        )
        origin_classes.append(o_cls)
        origin_codes.append(o_code)
        qual_sexes.append(
            _format_all_qualifying(qual_repro if qual_repro else all_repro, unit="TPM")
        )
        top_sexes.append(top_sex)

        norm_vals = _extract_normal_tissues_from_row(r)
        if lbl in local_norm:
            for tk, tv in local_norm[lbl].items():
                norm_vals[tk] = max(norm_vals.get(tk, 0.0), tv)
        top_normals.append(_format_within_20pct(norm_vals, unit="TPM"))

        ped_rec = ped_by_id.get(eid) or ped_by_lbl.get(lbl)
        if ped_rec is not None:
            ped_flags.append(True)
            ped_niches.append(str(ped_rec.pediatric_niche))
            ped_reasons.append(f"{ped_rec.age_window}: {ped_rec.reason}")
        else:
            ped_flags.append(False)
            ped_niches.append("")
            ped_reasons.append("")

        if include_extended_developmental:
            dev_hits.append(dev_lookup.get(eid, ""))

    out["reproductive_origin_class"] = origin_classes
    out["cta_origin_code"] = origin_codes
    out["qualifying_sex_tissues"] = qual_sexes
    out["top_normal_tissues_within_20pct"] = top_normals
    out["top_sex_tissues_within_20pct"] = top_sexes
    out["pediatric_caution"] = ped_flags
    out["pediatric_caution_niche"] = ped_niches
    out["pediatric_caution_reason"] = ped_reasons
    if include_extended_developmental:
        out["extended_developmental_hits"] = dev_hits
    return out


def origin_summary(*, species: str = "human") -> pd.DataFrame:
    """Summarize released ``CTA`` and ``RA only`` counts by coarse origin sub-category."""
    from .species_target_selection import packaged_species_results

    resolved = resolve_species(species)
    ts = packaged_species_results(resolved)
    sub = ts[ts["is_reproductive_antigen"].astype(bool)].copy()
    ann = annotate_antigens(sub, species=resolved.name)
    rows = []
    for code, grp in ann.groupby("cta_origin_code", dropna=False):
        if not code:
            continue
        rows.append(
            {
                "species": resolved.name,
                "cta_origin_code": str(code),
                "reproductive_origin_class": str(grp["reproductive_origin_class"].iloc[0]),
                "n_proteins": len(grp),
                "examples": ", ".join(
                    grp.sort_values("tumor_max_tpm", ascending=False)["protein_group_label"]
                    .astype(str)
                    .head(6)
                    .tolist()
                ),
            }
        )
    return (
        pd.DataFrame(rows).sort_values(["cta_origin_code"], ascending=[True]).reset_index(drop=True)
    )


__all__ = [
    "COMPARTMENT_TO_ORIGIN_CLASS",
    "CTA_ORIGIN_CODES",
    "REPRODUCTIVE_ORIGIN_CLASSES",
    "WITHIN_MAX_FRACTION",
    "annotate_antigens",
    "origin_summary",
    "pediatric_cautions",
]
