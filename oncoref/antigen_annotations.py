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

- **Non-disjoint composite reproductive origin sub-categories (``cta_origin_code``, ``reproductive_origin_classes``, ``dominant_origin_class``):**
  - ``G`` (``germline``): testis, oocyte, ovary, epididymis.
  - ``Dev`` (``embryo_fetal``): preimplantation ZGA, gastrulation, fetal organogenesis (distinct from legacy ``CTA-E``).
  - ``Pl`` (``placenta``): placenta / trophoblast (distinct from ``CTA-P`` pregnancy-only ``sex_restriction_code``).
  - ``O`` (``sex_organ``): adult sex-accessory organ differentiation antigens
    (prostate/seminal vesicle/coagulating gland, resting/lactating breast or mammary,
    fallopian tube/uterus/uterine horn/endometrium/cervix/vagina).
  - Antigens qualifying in multiple compartments carry composite codes in canonical order
    ``G -> Dev -> Pl -> O`` (for example ``CTA-G+Dev``, ``CTA-Dev+Pl``, ``CTA-G+O``,
    ``CTA-G+Dev+Pl``), while ``dominant_origin_class`` records the single highest-expression
    compartment class.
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
from functools import lru_cache
from importlib.resources import files
from typing import Any

import pandas as pd

from .species import resolve_species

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

_SUFFIX_TO_ORIGIN_CLASS: dict[str, str] = {v: k for k, v in _ORIGIN_SUFFIX.items()}
_ORIGIN_TOKEN_ALIASES: dict[str, str] = {
    **{cls: cls for cls in REPRODUCTIVE_ORIGIN_CLASSES},
    **{sfx.lower(): cls for cls, sfx in _ORIGIN_SUFFIX.items()},
}


_ORIGIN_TOKEN_EXAMPLES: tuple[str, ...] = tuple(
    f"{cls!r}/{_ORIGIN_SUFFIX[cls]!r}" for cls in REPRODUCTIVE_ORIGIN_CLASSES
)


def is_origin_code(code: str) -> bool:
    """Return True if ``code`` is a valid single or composite origin code (e.g. ``CTA-Dev+Pl``).

    Never matches legacy sex-restriction codes (``CTA-M``, ``CTA-F``, ``CTA-P``, ``CTA-MF``,
    ``CTA-E`` / ``RA-E``).
    """
    if not isinstance(code, str):
        return False
    text = code.strip()
    if text.startswith("CTA-"):
        body = text[4:]
    elif text.startswith("RA-"):
        body = text[3:]
    else:
        return False
    parts = body.split("+")
    return (
        bool(parts)
        and all(p in _SUFFIX_TO_ORIGIN_CLASS for p in parts)
        and len(parts) == len(set(parts))
    )


def resolve_origin_component(token: str) -> str | None:
    """Map a single component token (``'placenta'`` or ``'Pl'``) to its canonical origin class."""
    if not isinstance(token, str):
        return None
    return _ORIGIN_TOKEN_ALIASES.get(token.strip().lower())


def parse_origin_query(query: str) -> tuple[str, str]:
    """Validate and parse an origin filter query into ``(kind, canonical_value)``.

    Parameters
    ----------
    query
        Either a single/composite origin code (e.g. ``"CTA-O"``, ``"CTA-Dev+Pl"``,
        ``"RA-G"``) or a reproductive origin component token
        (``"germline"``/``"G"``, ``"embryo_fetal"``/``"Dev"``, ``"placenta"``/``"Pl"``,
        ``"sex_organ"``/``"O"``).

    Returns
    -------
    tuple[str, str]
        ``("code", canonical_code)`` for exact composite codes (canonicalized to
        ``G -> Dev -> Pl -> O`` order), or ``("component", origin_class)`` for
        non-disjoint component tokens.

    Raises
    ------
    ValueError
        If ``query`` is empty, not a string, or neither a valid origin code nor a
        recognized origin component token.
    """
    if not isinstance(query, str):
        raise ValueError(
            f"Invalid origin filter {query!r}: expected a string origin code "
            f"(e.g. 'CTA-O', 'CTA-Dev+Pl', 'RA-G') or component token "
            f"({', '.join(_ORIGIN_TOKEN_EXAMPLES)})"
        )
    q = query.strip()
    if is_origin_code(q):
        prefix, body = q.split("-", 1)
        parts = set(body.split("+"))
        ordered = "+".join(
            _ORIGIN_SUFFIX[cls]
            for cls in REPRODUCTIVE_ORIGIN_CLASSES
            if _ORIGIN_SUFFIX[cls] in parts
        )
        return ("code", f"{prefix}-{ordered}")
    comp = resolve_origin_component(q)
    if comp is not None:
        return ("component", comp)
    raise ValueError(
        f"Unknown origin filter {query!r}; expected an origin code "
        f"(CTA-/RA- combination of G, Dev, Pl, O, e.g. 'CTA-O', 'CTA-Dev+Pl') "
        f"or a component token ({', '.join(_ORIGIN_TOKEN_EXAMPLES)})"
    )


def match_origin_mask(df: pd.DataFrame, query: str) -> pd.Series:
    """Return a boolean mask matching either an exact composite code or a non-disjoint component.

    - Exact code (e.g. ``"CTA-O"``, ``"CTA-Dev+Pl"``, ``"RA-G"``): matches ``cta_origin_code == query``
      (exact composite membership, so ``exclude_origin="CTA-O"`` removes adult sex-organ-only
      antigens while retaining dual germline+organ targets like ``CTA-G+O``).
    - Component / class token (e.g. ``"placenta"``, ``"Pl"``, ``"germline"``, ``"G"``,
      ``"embryo_fetal"``, ``"Dev"``, ``"sex_organ"``, ``"O"``): non-disjoint membership check
      against ``reproductive_origin_classes`` (so ``origin="placenta"`` returns every antigen
      qualifying in placenta, including ``CTA-Pl``, ``CTA-Dev+Pl``, ``CTA-G+Pl``, ``CTA-G+Dev+Pl``).

    Raises
    ------
    ValueError
        If ``query`` is neither a valid origin code nor a recognized component token.
    """
    kind, value = parse_origin_query(query)
    if kind == "code":
        return df["cta_origin_code"].eq(value)
    if "reproductive_origin_classes" in df.columns:
        return (
            df["reproductive_origin_classes"]
            .fillna("")
            .astype(str)
            .map(lambda s: value in str(s).split("+") if s else False)
        )
    return df["reproductive_origin_class"].eq(value)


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


@lru_cache(maxsize=1)
def _pediatric_cautions_entries() -> tuple[dict[str, Any], ...]:
    doc = json.loads(
        files("oncoref").joinpath("data/pediatric-cautions.json").read_text(encoding="utf-8")
    )
    return tuple(doc.get("entries", []))


@lru_cache(maxsize=1)
def _sensory_niche_cautions_entries() -> tuple[dict[str, Any], ...]:
    doc = json.loads(
        files("oncoref").joinpath("data/sensory-niche-cautions.json").read_text(encoding="utf-8")
    )
    return tuple(doc.get("entries", []))


def pediatric_cautions(*, species: str = "human") -> pd.DataFrame:
    """Return the packaged registry of pediatric-window safety cautions for ``species``."""
    resolved = resolve_species(species)
    entries = [
        dict(e)
        for e in _pediatric_cautions_entries()
        if int(e.get("taxon_id", 0)) == resolved.taxon_id
    ]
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


def sensory_niche_cautions(*, species: str = "human") -> pd.DataFrame:
    """Return the packaged registry of protected adult/developing sensory & CNS micro-niche cautions."""
    resolved = resolve_species(species)
    entries = [
        dict(e)
        for e in _sensory_niche_cautions_entries()
        if int(e.get("taxon_id", 0)) == resolved.taxon_id
    ]
    if not entries:
        return pd.DataFrame(
            columns=[
                "taxon_id",
                "protein_group_label",
                "entity_id",
                "niche_compartment",
                "severity_tier",
                "evidence_source",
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

    # 2. Always fold packaged_species_host_exposure (captures updated placental/developmental
    # compartments across human, dog, and mouse without being shadowed by legacy JSON columns)
    if host_exposure_entry:
        for comp, rec in host_exposure_entry.items():
            v = rec.get("max_tpm")
            if v is None:
                v = rec.get("max_ntpm")
            if v is None:
                v = rec.get("max_umi_cpm")
            if v is not None and pd.notna(v):
                ck = str(comp)
                all_vals[ck] = max(all_vals.get(ck, 0.0), float(v))

    # Ensure every active compartment in reproductive_qualifying_compartments is reflected in qual_vals
    raw_q_str = getattr(row, "reproductive_qualifying_compartments", None)
    if raw_q_str is not None and pd.notna(raw_q_str) and str(raw_q_str).strip():
        q_names = [s.strip() for s in str(raw_q_str).split("|") if s.strip()]
        for qn in q_names:
            if qn in all_vals:
                qual_vals[qn] = max(qual_vals.get(qn, 0.0), all_vals[qn])
            elif qn not in qual_vals:
                sup = getattr(row, "reproductive_supported_tpm", None)
                if sup is None or pd.isna(sup):
                    sup = getattr(row, "reproductive_umi_cpm", None)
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
) -> tuple[str, str, str, str]:
    """Return ``(dominant_origin_class, reproductive_origin_classes, cta_origin_code, top_sex_within_20pct)``.

    ``cta_origin_code`` is a non-disjoint composite tag combining every qualifying coarse
    compartment in fixed canonical order ``G -> Dev -> Pl -> O`` (for example ``CTA-G``,
    ``CTA-Dev``, ``CTA-Pl``, ``CTA-O``, ``CTA-G+Dev``, ``CTA-Dev+Pl``, ``CTA-G+Dev+Pl``).
    ``dominant_origin_class`` reports the single highest-expression compartment class.
    """
    active = qual_vals if qual_vals else all_vals
    top_sex_str = _format_within_20pct(active, unit="TPM")
    if not (is_cta or is_ra) or not active:
        return "", "", "", top_sex_str

    ordered_classes = [
        cls
        for cls in REPRODUCTIVE_ORIGIN_CLASSES
        if any(COMPARTMENT_TO_ORIGIN_CLASS.get(k) == cls for k in active)
    ]
    if not ordered_classes:
        return "", "", "", top_sex_str

    # Highest-expression compartment class (breaking ties by canonical order)
    by_class_max: dict[str, float] = {}
    for k, v in active.items():
        cls = COMPARTMENT_TO_ORIGIN_CLASS.get(k, "")
        if cls:
            by_class_max[cls] = max(by_class_max.get(cls, 0.0), float(v))
    dominant = max(
        ordered_classes,
        key=lambda cls: (by_class_max.get(cls, 0.0), -REPRODUCTIVE_ORIGIN_CLASSES.index(cls)),
    )

    prefix = "CTA" if is_cta else "RA"
    composite_suffix = "+".join(_ORIGIN_SUFFIX[cls] for cls in ordered_classes)
    return dominant, "+".join(ordered_classes), f"{prefix}-{composite_suffix}", top_sex_str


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
        When True, attach ``extended_developmental_hits`` summarizing qualifying
        hits from the managed developmental sources in :mod:`oncoref.developmental`
        for ``species``.
    """
    resolved = resolve_species(species)
    out = df.copy()
    if out.empty:
        for col in (
            "dominant_origin_class",
            "reproductive_origin_class",
            "reproductive_origin_classes",
            "cta_origin_code",
            "qualifying_sex_tissues",
            "top_normal_tissues_within_20pct",
            "top_sex_tissues_within_20pct",
            "pediatric_caution",
            "pediatric_caution_niche",
            "pediatric_caution_reason",
            "niche_caution",
            "niche_caution_compartment",
            "niche_caution_reason",
        ):
            out[col] = pd.Series(
                dtype=bool if col in {"pediatric_caution", "niche_caution"} else object
            )
        return out

    from .species_target_selection import _packaged_species_host_exposure_ref

    host_exp = _packaged_species_host_exposure_ref(resolved)
    ped_df = pediatric_cautions(species=resolved.name)
    ped_by_id = {str(r["entity_id"]): r for r in ped_df.to_dict("records")}
    ped_by_lbl = {str(r["protein_group_label"]): r for r in ped_df.to_dict("records")}
    niche_df = sensory_niche_cautions(species=resolved.name)
    niche_by_id = {str(r["entity_id"]): r for r in niche_df.to_dict("records")}
    niche_by_lbl = {str(r["protein_group_label"]): r for r in niche_df.to_dict("records")}

    local_norm: dict[str, dict[str, float]] = {}
    if include_local_normal_atlases and resolved.taxon_id == 9606 and "protein_group_label" in out:
        local_norm = _load_local_human_normal_lookup(
            set(out["protein_group_label"].astype(str).tolist())
        )

    dev_lookup: dict[str, str] = {}
    if include_extended_developmental:
        from . import developmental

        dev_df = developmental.developmental_evidence(species=resolved.name, qualifying_only=True)
        for eid, grp in dev_df.groupby("entity_id"):
            parts = [
                f"{r.source_id}: {r.max_value:.1f} {r.unit} ({r.fold_over_h0:.1f}x, {r.top_context})"
                for r in grp.sort_values("fold_over_h0", ascending=False).itertuples(index=False)
            ]
            dev_lookup[str(eid)] = "; ".join(parts)

    dominant_classes: list[str] = []
    origin_class_sets: list[str] = []
    origin_codes: list[str] = []
    qual_sexes: list[str] = []
    top_normals: list[str] = []
    top_sexes: list[str] = []
    ped_flags: list[bool] = []
    ped_niches: list[str] = []
    ped_reasons: list[str] = []
    niche_flags: list[bool] = []
    niche_comps: list[str] = []
    niche_reasons: list[str] = []
    dev_hits: list[str] = []

    for r in out.itertuples(index=False):
        eid = str(getattr(r, "entity_id", ""))
        lbl = str(getattr(r, "protein_group_label", ""))
        is_cta = bool(getattr(r, "is_cta", False))
        is_ra = bool(getattr(r, "is_reproductive_antigen", False))

        all_repro, qual_repro = _reproductive_compartment_values(r, host_exp.get(eid))
        dom_cls, all_cls, o_code, top_sex = _classify_reproductive_origin(
            all_repro, qual_repro, is_cta=is_cta, is_ra=is_ra
        )
        dominant_classes.append(dom_cls)
        origin_class_sets.append(all_cls)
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
            ped_niches.append(str(ped_rec["pediatric_niche"]))
            ped_reasons.append(f"{ped_rec['age_window']}: {ped_rec['reason']}")
        else:
            ped_flags.append(False)
            ped_niches.append("")
            ped_reasons.append("")

        niche_rec = niche_by_id.get(eid) or niche_by_lbl.get(lbl)
        if niche_rec is not None:
            niche_flags.append(True)
            niche_comps.append(str(niche_rec["niche_compartment"]))
            niche_reasons.append(f"{niche_rec['severity_tier']}: {niche_rec['reason']}")
        else:
            niche_flags.append(False)
            niche_comps.append("")
            niche_reasons.append("")

        if include_extended_developmental:
            dev_hits.append(dev_lookup.get(eid, ""))

    out["dominant_origin_class"] = dominant_classes
    out["reproductive_origin_class"] = dominant_classes
    out["reproductive_origin_classes"] = origin_class_sets
    out["cta_origin_code"] = origin_codes
    out["qualifying_sex_tissues"] = qual_sexes
    out["top_normal_tissues_within_20pct"] = top_normals
    out["top_sex_tissues_within_20pct"] = top_sexes
    out["pediatric_caution"] = ped_flags
    out["pediatric_caution_niche"] = ped_niches
    out["pediatric_caution_reason"] = ped_reasons
    out["niche_caution"] = niche_flags
    out["niche_caution_compartment"] = niche_comps
    out["niche_caution_reason"] = niche_reasons
    if include_extended_developmental:
        out["extended_developmental_hits"] = dev_hits
    return out


def origin_summary(*, species: str = "human") -> pd.DataFrame:
    """Summarize released ``CTA`` and ``RA only`` counts by non-disjoint origin sub-category."""
    from .species_target_selection import packaged_species_results

    resolved = resolve_species(species)
    ts = packaged_species_results(resolved)
    sub = ts[ts["is_reproductive_antigen"].astype(bool)].copy()
    ann = annotate_antigens(sub, species=resolved.name)
    rows = []
    for code, grp in ann.groupby("cta_origin_code", dropna=False):
        if not code:
            continue
        code_str = str(code)
        rows.append(
            {
                "species": resolved.name,
                "cta_origin_code": code_str,
                "reproductive_origin_classes": str(grp["reproductive_origin_classes"].iloc[0]),
                "dominant_origin_class": str(grp["dominant_origin_class"].mode().iloc[0]),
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
        pd.DataFrame(rows)
        .sort_values(
            ["cta_origin_code", "n_proteins"],
            key=lambda s: (
                s.map(lambda c: (0 if str(c).startswith("CTA-") else 1, str(c)))
                if s.name == "cta_origin_code"
                else s
            ),
        )
        .reset_index(drop=True)
    )


__all__ = [
    "COMPARTMENT_TO_ORIGIN_CLASS",
    "CTA_ORIGIN_CODES",
    "REPRODUCTIVE_ORIGIN_CLASSES",
    "WITHIN_MAX_FRACTION",
    "annotate_antigens",
    "is_origin_code",
    "match_origin_mask",
    "origin_summary",
    "parse_origin_query",
    "pediatric_cautions",
    "resolve_origin_component",
    "sensory_niche_cautions",
]
