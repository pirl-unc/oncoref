# Licensed under the Apache License, Version 2.0.
"""Unified, plain-language antigen discovery and filtering API across human, dog, and mouse.

``oncoref.antigens`` is the single front-door entry point for querying biological
antigen sets (``CTA``, ``CA``, ``RA``, ``Unsafe``, ``Other``), physiological sex
restrictions (``CTA-M``, ``CTA-F``, ``CTA-P``, ``CTA-MF``), patient-specific organ
protection (``sex="female" | "male"``, ``pregnant``, ``lactating``, ``protect``,
``accept_loss``, ``absent``), ectopic tumor activation, and self-proteome peptide
subtraction—without needing to instantiate internal filter or host classes.
"""

from __future__ import annotations

import itertools
import json
from collections.abc import Iterable, Mapping
from dataclasses import replace
from functools import lru_cache
from typing import Any

import pandas as pd

from oncoref.cta_nomination_ledger import REVIEW_FIELDS

from . import antigen_sets, host_context, protein_groups, target_filters
from .antigen_annotations import (
    CTA_ORIGIN_CODES,
    annotate_antigens,
    is_origin_code,
    match_origin_mask,
    origin_summary,
    parse_origin_query,
    pediatric_cautions,
    sensory_niche_cautions,
)
from .antigen_criteria import (
    DEFAULT_CRITERIA,
    AntigenCriteria,
    default_criteria,
)
from .host_context import SEX_RESTRICTION_CODES
from .load_dataset import _register_derived_cache
from .protein_groups import ProteinGroup, resolve, resolve_many
from .proteoform_graph import (
    ProteoformGraph,
    build_proteoform_graph,
    contains_selenocysteine,
    filter_aa20_peptides,
    proteoform_graph,
)
from .scalars import clean_text, finite_number
from .species import available_species, resolve_species
from .species_target_selection import (
    SpeciesScreeningResult,
    packaged_species_host_exposure,
    packaged_species_results,
    re_evaluate_packaged_species,
)

_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWYU*")


def _build_host_context(
    *,
    species: str = "human",
    sex: str | None = None,
    pregnant: bool = False,
    lactating: bool = False,
    protect: Iterable[str] = (),
    accept_loss: Iterable[str] = (),
    absent: Iterable[str] = (),
    allow_incomplete_scope: bool = False,
) -> host_context.HostContext | None:
    """Delegate plain-language sex and organ arguments to :func:`host_context.for_host`."""
    return host_context.for_host(
        sex=sex,
        pregnant=pregnant,
        lactating=lactating,
        protect=protect,
        accept_loss=accept_loss,
        absent=absent,
        species=species,
        allow_incomplete_scope=allow_incomplete_scope,
    )


def filter_tumor_activation(
    df: pd.DataFrame, *, ectopic_only: bool = False, replicated_only: bool = False
) -> pd.DataFrame:
    """Keep rows passing the ectopic-activation and/or tumor-replication filters.

    Parameters
    ----------
    df
        Antigen catalog rows (e.g. from :func:`table`).
    ectopic_only
        Keep rows whose ``tumor_activation_mode`` is ectopic (optionally with retained
        lineage expression).
    replicated_only
        Keep rows with ``tumor_support == "replicated"``; catalogs without that column
        fall back to ``>= 2`` independent patients or ``>= 2`` samples at 10x.

    Returns
    -------
    pandas.DataFrame
        Filtered rows with a fresh ``RangeIndex``.
    """
    out = df
    if ectopic_only and "tumor_activation_mode" in out.columns:
        out = out[
            out["tumor_activation_mode"].isin(["ectopic", "ectopic_and_lineage_retained"])
        ].reset_index(drop=True)
    if replicated_only:
        if "tumor_support" in out.columns:
            out = out[out["tumor_support"].eq("replicated")].reset_index(drop=True)
        else:
            p_cnt = out.get(
                "independent_patients_at_tenfold", pd.Series(0, index=out.index)
            ).fillna(0)
            s_cnt = out.get("samples_at_tenfold", pd.Series(0, index=out.index)).fillna(0)
            out = out[(p_cnt >= 2) | (s_cnt >= 2)].reset_index(drop=True)
    return out


def table(
    group: str = "CTA",
    *,
    species: str = "human",
    criteria: AntigenCriteria | None = None,
    sex: str | None = None,
    pregnant: bool = False,
    lactating: bool = False,
    protect: Iterable[str] = (),
    accept_loss: Iterable[str] = (),
    absent: Iterable[str] = (),
    allow_incomplete_scope: bool = False,
    ectopic_only: bool = False,
    replicated_only: bool = False,
    origin: str | None = None,
    exclude_origin: str | None = None,
    include_annotations: bool = True,
    min_fold: float = 10.0,
    min_patients: int = 0,
    mode: str = "all",
) -> pd.DataFrame:
    """Return the requested antigen or proteome table for ``species``.

    Parameters
    ----------
    group
        ``"CTA"``, ``"CA"``, ``"RA"``, ``"CA|RA"``, ``"CTA-M"``, ``"CTA-F"``,
        ``"CTA-P"``, ``"CTA-MF"``, ``"RA-M"``, ``"RA-F"``, ``"RA-P"``, ``"RA-MF"``,
        single or composite origin sub-categories (``"CTA-G"``, ``"CTA-Dev"``, ``"CTA-Pl"``,
        ``"CTA-O"``, ``"CTA-G+Dev"``, ``"CTA-Dev+Pl"``, ``"CTA-G+O"``, ``"CTA-G+Dev+Pl"``,
        or ``"RA-*"``),
        ``"Unsafe"``, ``"Other"``, ``"Unsafe|Other"``, or ``"all"`` (complete proteome).
    species
        ``"human"`` (9606), ``"dog"`` / ``"canine"`` (9615), or ``"mouse"`` (10090).
    sex
        ``"female"`` protects all non-pregnant, non-lactating adult female reproductive
        and resting mammary organs of ``species``; ``"male"`` protects all adult male
        reproductive and resting mammary organs (minus any ``absent`` or ``accept_loss``).
    pregnant
        Protects ``("embryo", "placenta", <lactating_mammary>)``. Fails closed (0 rows)
        by default because ``embryo`` lacks 1st–3rd trimester fetal organogenesis
        coverage (``scope_complete=False``); pass ``allow_incomplete_scope=True`` to
        screen measured early-embryo + placenta + lactating expression, or pass
        ``protect=("placenta", "lactating_breast")`` for the maternal-fetal interface.
    ectopic_only
        Keep only rows with confirmed ectopic tumor activation outside homologous
        source organs (``tumor_activation_mode != "lineage_retained"``).
    replicated_only
        Keep only cancer antigens supported by ``>= 2`` independent patients or tumor samples.
    origin
        Optional coarse biological-origin filter. Exact composite codes (e.g. ``"CTA-O"``,
        ``"CTA-Dev+Pl"``) match ``cta_origin_code`` exactly; component tokens
        (``"germline"``/``"G"``, ``"embryo_fetal"``/``"Dev"``, ``"placenta"``/``"Pl"``,
        ``"sex_organ"``/``"O"``) perform a non-disjoint membership check across
        ``reproductive_origin_classes`` (e.g. ``origin="placenta"`` returns every antigen
        qualifying in placenta, including ``CTA-Pl``, ``CTA-Dev+Pl``, ``CTA-G+Pl``, and
        ``CTA-G+Dev+Pl``).
    exclude_origin
        Optional coarse biological-origin exclusion with the same exact-code vs
        component-membership semantics (e.g. ``exclude_origin="CTA-O"`` excludes adult
        sex-accessory-organ-only differentiation antigens while keeping dual germline+organ
        targets such as ``CTA-G+O``; ``exclude_origin="sex_organ"`` excludes any target
        qualifying in adult sex-accessory organs).
    include_annotations
        When True (default), attach ``dominant_origin_class``, ``reproductive_origin_class``,
        ``reproductive_origin_classes``, ``cta_origin_code``, ``qualifying_sex_tissues``,
        ``top_normal_tissues_within_20pct``, ``top_sex_tissues_within_20pct``, and
        ``pediatric_caution`` columns without altering core ``CA ∩ RA`` membership.
    """
    resolved = resolve_species(species)
    eff_criteria = criteria
    min_fold = finite_number(min_fold, "min_fold", minimum=0.0, strict_minimum=True)
    target_filters.resolve_filter_mode(mode)
    if origin is not None:
        parse_origin_query(origin)
    if exclude_origin is not None:
        parse_origin_query(exclude_origin)
    host = _build_host_context(
        species=resolved.name,
        sex=sex,
        pregnant=pregnant,
        lactating=lactating,
        protect=protect,
        accept_loss=accept_loss,
        absent=absent,
        allow_incomplete_scope=allow_incomplete_scope,
    )
    if min_fold < 10.0:
        if eff_criteria is not None and not eff_criteria.is_default():
            raise ValueError(
                "Do not pass min_fold < 10.0 together with custom criteria; "
                "set criteria=AntigenCriteria(enrichment_fold=...) instead."
            )
        eff_criteria = AntigenCriteria(enrichment_fold=float(min_fold))
    eval_res = (
        evaluate(resolved.name, criteria=eff_criteria)
        if eff_criteria is not None and not eff_criteria.is_default()
        else None
    )
    if group == "all":
        if (
            host is not None
            or ectopic_only
            or replicated_only
            or origin is not None
            or exclude_origin is not None
            or min_fold > 10.0
            or min_patients > 0
            or mode != "all"
        ):
            raise ValueError("Candidate filters do not apply when group='all'")
        df_all = eval_res.catalog if eval_res is not None else packaged_species_results(resolved)
        return annotate_antigens(df_all, species=resolved.name) if include_annotations else df_all

    if group in antigen_sets.EXCLUSION_CATEGORIES:
        if (
            host is not None
            or ectopic_only
            or replicated_only
            or origin is not None
            or exclude_origin is not None
            or min_fold > 10.0
            or min_patients > 0
            or mode != "all"
        ):
            raise ValueError("Candidate filters do not apply to Unsafe/Other backgrounds")
        if eval_res is not None:
            cats = set(group.split("|"))
            df_ex = eval_res.catalog[eval_res.catalog["category"].isin(cats)].reset_index(drop=True)
        else:
            df_ex = antigen_sets.proteins(group, species=resolved.name)
        return annotate_antigens(df_ex, species=resolved.name) if include_annotations else df_ex

    origin_group_filter: str | None = None
    ra_only_sex_filter: str | None = None
    base_group = group
    if group in {"RA-M-only", "RA-F-only", "RA-MF-only", "RA-P-only"}:
        ra_only_sex_filter = str(group)
        base_group = str(group).removesuffix("-only")
    elif is_origin_code(group):
        origin_group_filter = parse_origin_query(group)[1]
        base_group = "CTA" if origin_group_filter.startswith("CTA-") else "RA"

    overrides: dict[str, Any] = {}
    if min_fold > 10.0:
        overrides["min_tumor_fold"] = float(min_fold)
    if min_patients > 0:
        overrides["min_tumor_patients"] = int(min_patients)
    sel_kwargs: dict[str, Any] = {
        "mode": mode,
        "host": host,
        "species": resolved.name,
        **overrides,
    }
    if eval_res is not None:
        sel_kwargs["table"] = eval_res.catalog
        sel_kwargs["host_evidence"] = eval_res.host_exposure
    sel = antigen_sets.select(base_group, **sel_kwargs)
    out = filter_tumor_activation(
        sel.proteins(), ectopic_only=ectopic_only, replicated_only=replicated_only
    )
    if ra_only_sex_filter is not None:
        out = out[out["sex_restriction_code"].eq(ra_only_sex_filter)].reset_index(drop=True)
    need_ann = (
        include_annotations
        or origin_group_filter is not None
        or origin is not None
        or exclude_origin is not None
    )
    if need_ann:
        out = annotate_antigens(out, species=resolved.name)
    if origin_group_filter is not None:
        out = out[out["cta_origin_code"].eq(origin_group_filter)].reset_index(drop=True)
    if origin is not None:
        out = out[match_origin_mask(out, origin)].reset_index(drop=True)
    if exclude_origin is not None:
        out = out[~match_origin_mask(out, exclude_origin)].reset_index(drop=True)
    return out


def gene_ids(group: str = "CTA", **kwargs) -> frozenset[str]:
    """Return member Ensembl gene IDs for ``table(group, **kwargs)``."""
    df = table(group, **kwargs)
    return frozenset(g for raw in df["member_gene_ids"] for g in json.loads(raw))


def explain(
    gene: str,
    *,
    species: str = "human",
    criteria: AntigenCriteria | None = None,
    sex: str | None = None,
    pregnant: bool = False,
    lactating: bool = False,
    protect: Iterable[str] = (),
    accept_loss: Iterable[str] = (),
    absent: Iterable[str] = (),
    allow_incomplete_scope: bool = False,
) -> dict[str, object]:
    """Return a plain-language, structured explanation for a gene ID, alias, or protein group."""
    resolved = resolve_species(species)
    host = _build_host_context(
        species=resolved.name,
        sex=sex,
        pregnant=pregnant,
        lactating=lactating,
        protect=protect,
        accept_loss=accept_loss,
        absent=absent,
        allow_incomplete_scope=allow_incomplete_scope,
    )
    res = protein_groups.resolve_with_provenance(gene, species=resolved.name)
    if not res.matched:
        raise ValueError(f"Unknown gene or protein {gene!r} in species {resolved.name!r}")
    eval_res = (
        evaluate(resolved.name, criteria=criteria)
        if criteria is not None and not criteria.is_default()
        else None
    )
    base_cat = eval_res.catalog if eval_res is not None else packaged_species_results(resolved)
    rows = base_cat.iloc[res.row_indices].reset_index(drop=True)
    if eval_res is not None:
        rows.attrs.update(base_cat.attrs)
    r = rows.iloc[0]
    primary_pg = res.matches[0]
    other_pgs = res.matches[1:]
    host_info: dict[str, object] = {"status": "not_requested", "protected_organs": ()}
    if host is not None:
        from .species_target_selection import _packaged_species_host_exposure_ref

        ev = (
            eval_res.host_exposure
            if eval_res is not None
            else _packaged_species_host_exposure_ref(resolved)
        )
        raw_host = host_context.assess(rows, host, evidence=ev).iloc[0]
        assessed = target_filters.apply(
            replace(target_filters.TargetFilter(), host=host), rows, host_evidence=ev
        ).iloc[0]
        organ_ok = bool(raw_host["pass_host"])
        keep_ok = bool(assessed["keep"])
        eff_fold = (
            round(float(assessed["effective_tumor_fold"]), 2)
            if pd.notna(assessed.get("effective_tumor_fold"))
            else None
        )
        reasons_str = clean_text(assessed.get("host_reasons")).strip(" |")
        host_info = {
            "status": str(assessed["host_status"]),
            "organ_ceiling_pass": organ_ok,
            "pass_host": bool(assessed["pass_host"]),
            "keep": keep_ok,
            "effective_tumor_fold": eff_fold,
            "protected_organs": list(host.protect),
            "limiting_compartment": clean_text(assessed.get("host_limiting_compartment")),
            "reasons": reasons_str,
        }

    reason_val = (
        clean_text(r.get("decision_reason"))
        or clean_text(r.get("Unsafe_reasons"))
        or (
            "Qualifies both in-vivo cancer and reproductive/developmental >=10x routes"
            if bool(r.get("is_cta"))
            else clean_text(r.get("classification"))
        )
    )
    ann_row = annotate_antigens(
        rows.iloc[[0]],
        species=resolved.name,
        include_extended_developmental=True,
    ).iloc[0]
    out: dict[str, object] = {
        "query": str(gene),
        "matched_via": res.matched_via,
        "ambiguous": res.ambiguous,
        "gene": str(r["protein_group_label"]),
        "protein_group": primary_pg.to_dict(),
        "protein_group_id": clean_text(r.get("protein_group_id")) or str(r["protein_group_label"]),
        "entity_id": str(r["entity_id"]),
        "other_matching_entity_ids": [m.id for m in other_pgs],
        "other_matching_protein_groups": [m.to_dict() for m in other_pgs],
        "member_gene_ids": json.loads(str(r["member_gene_ids"])),
        "species": resolved.name,
        "taxon_id": resolved.taxon_id,
        "category": str(r["category"]),
        "classification": str(r["classification"]),
        **{field: clean_text(r.get(field)) for field in REVIEW_FIELDS},
        "sex_subset": clean_text(r.get("sex_restriction_code")),
        "cta_origin_code": clean_text(ann_row.get("cta_origin_code")),
        "dominant_origin_class": clean_text(ann_row.get("dominant_origin_class")),
        "reproductive_origin_class": clean_text(ann_row.get("reproductive_origin_class")),
        "reproductive_origin_classes": clean_text(ann_row.get("reproductive_origin_classes")),
        "qualifying_sex_tissues": clean_text(ann_row.get("qualifying_sex_tissues")),
        "top_normal_tissues_within_20pct": clean_text(
            ann_row.get("top_normal_tissues_within_20pct")
        ),
        "top_sex_tissues_within_20pct": clean_text(ann_row.get("top_sex_tissues_within_20pct")),
        "pediatric_caution": bool(ann_row.get("pediatric_caution", False)),
        "pediatric_caution_niche": clean_text(ann_row.get("pediatric_caution_niche")),
        "pediatric_caution_reason": clean_text(ann_row.get("pediatric_caution_reason")),
        "niche_caution": bool(ann_row.get("niche_caution", False)),
        "niche_caution_compartment": clean_text(ann_row.get("niche_caution_compartment")),
        "niche_caution_reason": clean_text(ann_row.get("niche_caution_reason")),
        "extended_developmental_hits": clean_text(ann_row.get("extended_developmental_hits")),
        "activation_mode": clean_text(r.get("tumor_activation_mode")),
        "tumor_support": clean_text(r.get("tumor_support")),
        "reason": reason_val,
        "normal_baseline_tpm": (
            round(float(r["normal_reference_tpm"]), 4)
            if pd.notna(r.get("normal_reference_tpm"))
            else None
        ),
        "disposable_max_tpm": (
            round(float(r["disposable_max_tpm"]), 4)
            if pd.notna(r.get("disposable_max_tpm"))
            else None
        ),
        "tumor_peak_tpm": (
            round(float(r["tumor_max_tpm"]), 4) if pd.notna(r.get("tumor_max_tpm")) else None
        ),
        "tumor_top_cohort": clean_text(r.get("tumor_top_cancer_code")),
        "tumor_fold": round(float(r["tumor_fold"]), 2) if pd.notna(r.get("tumor_fold")) else None,
        "samples_at_10x": int(r.get("samples_at_tenfold") or 0)
        if pd.notna(r.get("samples_at_tenfold"))
        else 0,
        "patients_at_10x": int(r.get("independent_patients_at_tenfold") or 0)
        if pd.notna(r.get("independent_patients_at_tenfold"))
        else 0,
        "reproductive_peak_tpm": (
            round(float(r["reproductive_supported_tpm"]), 4)
            if pd.notna(r.get("reproductive_supported_tpm"))
            else None
        ),
        "reproductive_organs": clean_text(r.get("reproductive_qualifying_compartments")),
        "reproductive_fold": (
            round(float(r["reproductive_fold"]), 2)
            if pd.notna(r.get("reproductive_fold"))
            else None
        ),
        "cell_line_peak_tpm": (
            round(float(r["cell_line_max_tpm"]), 4)
            if pd.notna(r.get("cell_line_max_tpm"))
            else None
        ),
        "qualifying_cell_lines": clean_text(r.get("qualifying_cell_lines")),
        "host": host_info,
    }
    if resolved.taxon_id == 9606:
        from . import tcr_trials

        gs = tcr_trials.gold_standard()
        raw_members = out["member_gene_ids"]
        mem_set = set(raw_members) if isinstance(raw_members, list) else set()
        cross_match = (
            gs["cross_recognized_gene_ids"]
            .fillna("")
            .astype(str)
            .map(lambda s: bool({g.strip() for g in str(s).split(";") if g.strip()} & mem_set))
        )
        gs = gs[gs["entity_id"].eq(str(r["entity_id"])) | cross_match]
        out["clinical_tcr_benchmarks"] = (
            json.loads(gs.to_json(orient="records")) if not gs.empty else []
        )
    return out


def summary(species: str = "all") -> pd.DataFrame:
    """Return a concise overview table across ``human``, ``dog``, and ``mouse`` (or one species)."""
    from .species import for_species

    targets = (
        [s.name for s in available_species()]
        if str(species).strip().lower() == "all"
        else [resolve_species(species).name]
    )
    rows = []
    for sp_name in targets:
        sp_obj = resolve_species(sp_name)
        df = packaged_species_results(sp_obj)
        ctas = df[df["is_cta"].astype(bool)]
        ect_n = (
            int(
                ctas["tumor_activation_mode"]
                .isin(["ectopic", "ectopic_and_lineage_retained"])
                .sum()
            )
            if "tumor_activation_mode" in ctas.columns
            else len(ctas)
        )
        rep_n = (
            int(ctas["tumor_support"].eq("replicated").sum())
            if "tumor_support" in ctas.columns
            else int(
                (
                    ctas.get("independent_patients_at_tenfold", pd.Series(0, index=ctas.index))
                    .fillna(0)
                    .ge(2)
                    | ctas.get("samples_at_tenfold", pd.Series(0, index=ctas.index)).fillna(0).ge(2)
                ).sum()
            )
        )
        sp_data = for_species(sp_obj)
        try:
            n_cohorts = len(sp_data.antigens.tumor_cohorts())
        except Exception:
            n_cohorts = 0
        try:
            n_lines = len(sp_data.antigens.cell_lines())
        except Exception:
            n_lines = 0
        rows.append(
            {
                "species": sp_obj.name,
                "taxon_id": sp_obj.taxon_id,
                "proteins": len(df),
                "CTA": len(ctas),
                "CTA_ectopic": ect_n,
                "CTA_replicated": rep_n,
                "CTA_M": int(ctas["sex_restriction_code"].eq("CTA-M").sum()),
                "CTA_P": int(ctas["sex_restriction_code"].eq("CTA-P").sum()),
                "CTA_F": int(ctas["sex_restriction_code"].eq("CTA-F").sum()),
                "CTA_MF": int(ctas["sex_restriction_code"].eq("CTA-MF").sum()),
                "CA_only": int(df["classification"].eq("Cancer Antigen only").sum()),
                "RA_only": int(df["classification"].eq("Reproductive Antigen only").sum()),
                "Other": int(df["category"].eq("Other").sum()),
                "Unsafe": int(df["category"].eq("Unsafe").sum()),
                "tumor_cohorts": n_cohorts,
                "cell_lines": n_lines,
            }
        )
    return pd.DataFrame(rows)


def funnel(
    species: str = "human",
    *,
    criteria: AntigenCriteria | None = None,
    mode: str = "all",
    sex: str | None = None,
    pregnant: bool = False,
    lactating: bool = False,
    protect: Iterable[str] = (),
    accept_loss: Iterable[str] = (),
    absent: Iterable[str] = (),
    allow_incomplete_scope: bool = False,
    ectopic_only: bool = False,
    replicated_only: bool = False,
) -> pd.DataFrame:
    """Return the sequential screening and filter attrition table for ``species``."""
    resolved = resolve_species(species)
    filt = target_filters.resolve_filter_mode(mode)
    host = _build_host_context(
        species=resolved.name,
        sex=sex,
        pregnant=pregnant,
        lactating=lactating,
        protect=protect,
        accept_loss=accept_loss,
        absent=absent,
        allow_incomplete_scope=allow_incomplete_scope,
    )
    eval_res = (
        evaluate(resolved.name, criteria=criteria)
        if criteria is not None and not criteria.is_default()
        else None
    )
    cat = eval_res.catalog if eval_res is not None else packaged_species_results(resolved)
    if host is not None:
        from dataclasses import replace

        filt = replace(filt, host=host)
    ev = (
        (
            eval_res.host_exposure
            if eval_res is not None
            else packaged_species_host_exposure(resolved)
        )
        if host is not None
        else None
    )
    steps = [
        {"stage": "All coding protein groups", "remaining": len(cat), "removed": 0},
        {
            "stage": "Pass somatic & immune safety (not Unsafe)",
            "remaining": int((~cat["category"].eq("Unsafe")).sum()),
            "removed": int(cat["category"].eq("Unsafe").sum()),
        },
        {
            "stage": "Pass coverage, sequence & home-niche eligibility",
            "remaining": int(
                (
                    ~cat["category"].eq("Unsafe")
                    & ~cat["classification"].isin(
                        ["Other:Review", "Other:Sequence", "Other:Unscreened tissue"]
                    )
                ).sum()
            ),
            "removed": int(
                cat["classification"]
                .isin(["Other:Review", "Other:Sequence", "Other:Unscreened tissue"])
                .sum()
            ),
        },
        {
            "stage": (
                f"Candidate antigens (CA ∪ RA >= {criteria.enrichment_fold:g}x H0)"
                if criteria is not None and not criteria.is_default()
                else "Candidate antigens (CA ∪ RA >= 10x H0)"
            ),
            "remaining": int(cat["is_target_candidate"].sum()),
            "removed": int(cat["classification"].eq("Other:Expression").sum()),
        },
        {
            "stage": "Cancer-Testis Antigens (CTA = CA ∩ RA)",
            "remaining": int(cat["is_cta"].sum()),
            "removed": int((cat["is_target_candidate"] & ~cat["is_cta"]).sum()),
        },
    ]
    cur = cat[cat["is_cta"].astype(bool)].copy()
    cur.attrs.update(cat.attrs)
    if mode != "all" or host is not None:
        applied = target_filters.apply(filt, cur, host_evidence=ev)
        kept = applied[applied["keep"]].copy()
        steps.append(
            {
                "stage": f"Host / filter mode ({mode})",
                "remaining": len(kept),
                "removed": len(cur) - len(kept),
            }
        )
        cur = kept
    if ectopic_only:
        nxt = filter_tumor_activation(cur, ectopic_only=True)
        steps.append(
            {
                "stage": "Ectopic tumor activation",
                "remaining": len(nxt),
                "removed": len(cur) - len(nxt),
            }
        )
        cur = nxt
    if replicated_only:
        # Same rule as table(replicated_only=True), including the patient/sample-count
        # fallback when a catalog lacks a precomputed tumor_support column.
        nxt = filter_tumor_activation(cur, replicated_only=True)
        steps.append(
            {
                "stage": "Replicated across >=2 patients/samples",
                "remaining": len(nxt),
                "removed": len(cur) - len(nxt),
            }
        )
    return pd.DataFrame(steps)


def sequences(
    group: str = "CTA",
    *,
    species: str = "human",
    criteria: AntigenCriteria | None = None,
    sex: str | None = None,
    pregnant: bool = False,
    lactating: bool = False,
    protect: Iterable[str] = (),
    accept_loss: Iterable[str] = (),
    absent: Iterable[str] = (),
    allow_incomplete_scope: bool = False,
    sequence_source: str = "auto",
) -> pd.DataFrame:
    """Return annotated protein sequences for ``group`` under the requested host & criteria constraints."""
    resolved = resolve_species(species)
    host = _build_host_context(
        species=resolved.name,
        sex=sex,
        pregnant=pregnant,
        lactating=lactating,
        protect=protect,
        accept_loss=accept_loss,
        absent=absent,
        allow_incomplete_scope=allow_incomplete_scope,
    )
    eval_res = (
        evaluate(resolved.name, criteria=criteria)
        if criteria is not None and not criteria.is_default()
        else None
    )
    sel_extra: dict[str, Any] = {}
    if eval_res is not None:
        sel_extra["table"] = eval_res.catalog
        sel_extra["host_evidence"] = eval_res.host_exposure
    if group in antigen_sets.EXCLUSION_CATEGORIES:
        if host is not None or eval_res is not None:
            return antigen_sets.select(
                "CA|RA",
                species=resolved.name,
                host=host,
                sequence_source=sequence_source,
                **sel_extra,
            ).background_sequences(group)
        return antigen_sets.sequences(group, species=resolved.name, sequence_source=sequence_source)
    if is_origin_code(group) or group in {"RA-M-only", "RA-F-only", "RA-MF-only", "RA-P-only"}:
        subset_df = table(
            group,
            species=resolved.name,
            criteria=criteria,
            sex=sex,
            pregnant=pregnant,
            lactating=lactating,
            protect=protect,
            accept_loss=accept_loss,
            absent=absent,
            allow_incomplete_scope=allow_incomplete_scope,
            include_annotations=False,
        )
        base_group = (
            str(group).removesuffix("-only")
            if group.endswith("-only")
            else ("CTA" if str(group).startswith("CTA-") else "RA")
        )
        seq_df = antigen_sets.select(
            base_group,
            species=resolved.name,
            host=host,
            sequence_source=sequence_source,
            **sel_extra,
        ).sequences()
        keep_eids = set(subset_df["entity_id"].astype(str))
        filtered = seq_df[seq_df["entity_id"].astype(str).isin(keep_eids)].reset_index(drop=True)
        filtered.attrs.update(seq_df.attrs)
        return filtered
    return antigen_sets.select(
        group,
        species=resolved.name,
        host=host,
        sequence_source=sequence_source,
        **sel_extra,
    ).sequences()


@lru_cache(maxsize=16)
def _cached_peptide_index(
    species_name: str,
    background: str,
    sex: str | None,
    pregnant: bool,
    lactating: bool,
    protect: tuple[str, ...],
    accept_loss: tuple[str, ...],
    absent: tuple[str, ...],
    allow_incomplete_scope: bool,
    lengths: tuple[int, ...],
    max_mismatches: float,
    sequence_source: str,
    include_somatic_ncorfs: bool,
    ncorf_catalogs: tuple[str, ...] | None,
):
    from .peptide_subtraction import MatchPolicy, PeptideIndex

    host = _build_host_context(
        species=species_name,
        sex=sex,
        pregnant=pregnant,
        lactating=lactating,
        protect=protect,
        accept_loss=accept_loss,
        absent=absent,
        allow_incomplete_scope=allow_incomplete_scope,
    )
    policy = MatchPolicy(max_distance=float(max_mismatches))
    if host is not None:
        bg_records = antigen_sets.select(
            "CA|RA", species=species_name, host=host, sequence_source=sequence_source
        ).background_sequences(background)
    else:
        bg_records = antigen_sets.sequences(
            background, species=species_name, sequence_source=sequence_source
        )
    if bg_records.attrs.get("missing_gene_ids"):
        raise ValueError(
            "Background has missing gene translations; subtraction coverage incomplete"
        )
    idx = PeptideIndex(bg_records, policy=policy, lengths=list(lengths))
    if include_somatic_ncorfs:
        cats_arg: str | list[str] | None = (
            list(ncorf_catalogs) if ncorf_catalogs is not None else None
        )
        idx = idx.with_somatic_ncorfs(species=species_name, catalogs=cats_arg)
    return idx


_register_derived_cache(_cached_peptide_index.cache_clear)


def subtract(
    query: str,
    *,
    species: str = "human",
    sex: str | None = None,
    pregnant: bool = False,
    lactating: bool = False,
    protect: Iterable[str] = (),
    accept_loss: Iterable[str] = (),
    absent: Iterable[str] = (),
    allow_incomplete_scope: bool = False,
    background: str = "Unsafe|Other",
    max_mismatches: float = 0.0,
    lengths: Iterable[int] = range(8, 12),
    sequence_source: str = "auto",
    include_somatic_ncorfs: bool = False,
    ncorf_catalogs: str | list[str] | None = None,
) -> pd.DataFrame:
    """Subtract host self-proteome k-mers from a protein sequence (or gene symbol).

    Pass ``include_somatic_ncorfs=True`` to also subtract empirically translated somatic
    ``Unsafe|Other`` uORFs/dORFs/ncORFs via :mod:`oncoref.ncorf` (requires optional ``orfdata``).
    """
    resolved = resolve_species(species)
    protect_tuple = host_context.coerce_compartment_names(protect, param="protect")
    accept_loss_tuple = host_context.coerce_compartment_names(accept_loss, param="accept_loss")
    absent_tuple = host_context.coerce_compartment_names(absent, param="absent")
    _build_host_context(
        species=resolved.name,
        sex=sex,
        pregnant=pregnant,
        lactating=lactating,
        protect=protect_tuple,
        accept_loss=accept_loss_tuple,
        absent=absent_tuple,
        allow_incomplete_scope=allow_incomplete_scope,
    )
    lengths_list = list(lengths)
    if not lengths_list or min(lengths_list) < 1:
        raise ValueError("lengths must contain positive integers")
    q_str = str(query).strip()
    if not q_str:
        raise ValueError("query must be a non-empty gene identifier or protein sequence")

    query_records: list[tuple[str, str]] = []
    if not (set(q_str.upper()) <= _AMINO_ACIDS and len(q_str) >= 64):
        rows = packaged_species_results(resolved, q_str)
        if not rows.empty:
            seq_df = antigen_sets._sequences(
                rows, "CA|RA", species=resolved.name, sequence_source=sequence_source
            )
            seen_seqs: set[tuple[str, str]] = set()
            for srow in seq_df.itertuples(index=False):
                tid = str(getattr(srow, "transcript_id", "") or q_str)
                sval = str(getattr(srow, "sequence", "")).upper()
                if (tid, sval) not in seen_seqs:
                    seen_seqs.add((tid, sval))
                    query_records.append((tid, sval))

    if not query_records:
        q_up = q_str.upper()
        if not set(q_up) <= _AMINO_ACIDS or len(q_up) < min(lengths_list):
            raise ValueError(
                f"Query {query!r} is neither a known gene in {resolved.name!r} nor a valid "
                f"amino-acid sequence of length >= {min(lengths_list)}"
            )
        query_records.append(("query", q_up))

    if isinstance(ncorf_catalogs, str):
        ncorf_key: tuple[str, ...] | None = (ncorf_catalogs,)
    elif ncorf_catalogs is not None:
        ncorf_key = tuple(str(c) for c in ncorf_catalogs)
    else:
        ncorf_key = None

    idx = _cached_peptide_index(
        resolved.name,
        str(background),
        sex,
        bool(pregnant),
        bool(lactating),
        protect_tuple,
        accept_loss_tuple,
        absent_tuple,
        bool(allow_incomplete_scope),
        tuple(lengths_list),
        float(max_mismatches),
        str(sequence_source),
        bool(include_somatic_ncorfs),
        ncorf_key,
    )
    parts = [
        idx.subtract(seq, lengths=lengths_list).assign(query_id=qid) for qid, seq in query_records
    ]
    return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()


_RARE_CELL_CRITERIA_FIELDS = (
    "rare_cell_detection_pct",
    "rare_cell_min_cells",
    "rare_cell_multi_molecules",
    "rare_cell_replicate_studies",
    "rare_cell_replicate_donors",
    "rare_cell_single_study_pct",
    "rare_cell_protected_factor",
)


def _needs_full_human_rebuild(criteria: AntigenCriteria) -> bool:
    """Return True if ``criteria`` modifies upstream inputs not captured in the packaged summary."""
    if criteria.exempt_tissues or criteria.disposable_tissues is not None:
        return True
    return any(
        getattr(criteria, f) != getattr(DEFAULT_CRITERIA, f) for f in _RARE_CELL_CRITERIA_FIELDS
    )


def evaluate(
    species: str = "human",
    *,
    criteria: AntigenCriteria | None = None,
    full_rebuild: bool = False,
    **overrides: Any,
) -> SpeciesScreeningResult:
    """Evaluate any species with default or user-customized safety, tissue-set, and specificity criteria.

    Parameters
    ----------
    species
        ``"human"`` (9606), ``"dog"`` / ``"canine"`` (9615), or ``"mouse"`` (10090).
    criteria
        Optional :class:`AntigenCriteria` specifying custom safety ceilings
        (``normal_max_tpm``, ``disposable_max_tpm``, ``tissue_max_tpm``), tissue sets
        (``reproductive_tissues``, ``protected_tissues``, ``disposable_tissues``,
        ``exempt_tissues``), enrichment folds, sample/patient counts
        (``min_tumor_samples``, ``min_tumor_patients``), rare-cell thresholds, or
        developmental/germline admission rules. Defaults to :func:`default_criteria`.
    full_rebuild
        If ``True`` (human only), re-runs the full upstream input builder
        (:func:`oncoref.human_screening_inputs.evaluate_human_catalog`). By default
        pure threshold, sample/patient, and tissue-set evaluations run via the fast
        vectorized packaged evaluator (~0.08s/call), automatically falling back to the
        full rebuild whenever layer-ablation kwargs or upstream panel overrides
        (``exempt_tissues``, ``disposable_tissues``, ``rare_cell_*``) are supplied.
    **overrides
        Any :class:`AntigenCriteria` field name passed directly as a keyword argument
        (e.g. ``enrichment_fold=20.0``, ``min_tumor_samples=2``,
        ``min_tumor_patients=2``, ``normal_max_tpm=1.0``,
        ``reproductive_tissues={"testis", "ovary", "embryo", "placenta"}``,
        ``protected_tissues={"fetal_tooth"}``, ``tissue_max_tpm={"adrenal gland": 5.0}``)
        is applied cleanly onto ``criteria``. For ``species="human"``, optional layer
        switches forwarded to :func:`oncoref.human_screening_inputs.evaluate_human_catalog`
        (such as ``include_developmental_and_placental=False``) are also accepted.

    Returns
    -------
    SpeciesScreeningResult
        Evaluated catalog with ``.catalog``, ``.host_exposure``, ``.summary``, and
        ``.select(...)``, stamped with an unambiguous policy ID distinguishing custom
        or ablated runs from the released catalog.
    """
    resolved = resolve_species(species)
    crit = DEFAULT_CRITERIA if criteria is None else criteria
    crit_fields = set(AntigenCriteria.__dataclass_fields__)
    crit_overrides = {k: overrides.pop(k) for k in list(overrides) if k in crit_fields}
    if crit_overrides:
        crit = crit.with_overrides(**crit_overrides)

    if resolved.taxon_id == 9606:
        if full_rebuild or overrides or _needs_full_human_rebuild(crit):
            from . import human_screening_inputs

            return human_screening_inputs.evaluate_human_catalog(criteria=crit, **overrides)
        return re_evaluate_packaged_species(resolved, criteria=crit)

    if overrides:
        raise TypeError(
            f"Unsupported overrides for {resolved.name!r}: {sorted(overrides)}. "
            f"Pass AntigenCriteria fields ({sorted(crit_fields)}) to customize evaluation."
        )
    return re_evaluate_packaged_species(resolved, criteria=crit)


def sweep(
    species: str = "human",
    scenarios: Mapping[str, AntigenCriteria | Mapping[str, Any]]
    | Iterable[tuple[str, AntigenCriteria | Mapping[str, Any]]]
    | None = None,
    *,
    base: AntigenCriteria | None = None,
    full_rebuild: bool = False,
    **axes: Any,
) -> pd.DataFrame:
    """Run a structured sensitivity sweep over :class:`AntigenCriteria` and return summary counts.

    Supports two clean calling styles (which can be combined with ``base``):

    1. **Parameter grid / 1-D sweep** via keyword axes::

           df = antigens.sweep("human", enrichment_fold=[2, 3, 5, 10, 20, 50])
           df = antigens.sweep("mouse", enrichment_fold=[5, 10, 20], min_tumor_samples=[1, 2])

    2. **Named policy / tissue-set scenarios**::

           df = antigens.sweep(
               "human",
               scenarios={
                   "Released (10x)": {},
                   "Core germline/embryo/placenta": {
                       "reproductive_tissues": {"testis", "ovary", "embryo", "placenta"}
                   },
                   "Protect fetal tooth": {"protected_tissues": {"fetal_tooth"}},
                   "Normal <= 1 TPM": {"normal_max_tpm": 1.0},
               },
           )

    Returns a tidy :class:`pandas.DataFrame` with one row per scenario containing
    category counts (``n_cta``, ``n_ca_only``, ``n_ra_only``, ``n_other_expression``,
    ``n_unsafe``), sex-restriction partitions (``n_cta_m``, ``n_cta_f``, ``n_cta_p``,
    ``n_cta_mf``), tumor replication breakdown, and the exact ``policy_id``.
    """
    if scenarios is not None and axes:
        raise ValueError("Pass either 'scenarios' or keyword sweep axes, not both")
    if scenarios is None and not axes:
        raise ValueError("Provide 'scenarios' or at least one keyword sweep axis")

    base_crit = DEFAULT_CRITERIA if base is None else base
    crit_fields = set(AntigenCriteria.__dataclass_fields__)
    resolved = resolve_species(species)

    plan: list[tuple[str, AntigenCriteria, dict[str, Any]]] = []
    if scenarios is not None:
        items = scenarios.items() if isinstance(scenarios, Mapping) else list(scenarios)
        for name, spec_obj in items:
            if isinstance(spec_obj, AntigenCriteria):
                crit = spec_obj
                meta_cols: dict[str, Any] = {}
            elif isinstance(spec_obj, Mapping):
                bad = set(spec_obj) - crit_fields
                if bad:
                    raise TypeError(
                        f"Unknown AntigenCriteria field(s) in scenario {name!r}: {sorted(bad)}"
                    )
                crit = base_crit.with_overrides(**dict(spec_obj)) if spec_obj else base_crit
                meta_cols = {}
            else:
                raise TypeError(
                    f"Scenario {name!r} must be an AntigenCriteria or dict of overrides, got {type(spec_obj).__name__}"
                )
            plan.append((str(name), crit, meta_cols))
    else:
        bad = set(axes) - crit_fields
        if bad:
            raise TypeError(f"Unknown AntigenCriteria sweep axis(es): {sorted(bad)}")
        axis_names = list(axes)
        axis_values: list[list[Any]] = []
        for k in axis_names:
            raw = axes[k]
            if isinstance(raw, (str, bytes, Mapping)) or not isinstance(raw, Iterable):
                axis_values.append([raw])
            else:
                axis_values.append(list(raw))
        for combo in itertools.product(*axis_values):
            ov = dict(zip(axis_names, combo))
            crit = base_crit.with_overrides(**ov)
            label = ", ".join(f"{k}={v}" for k, v in ov.items())
            plan.append((label, crit, ov))

    rows: list[dict[str, Any]] = []
    packaged_cache: dict[str, Any] = {}
    for label, crit, axis_meta in plan:
        if resolved.taxon_id == 9606 and (full_rebuild or _needs_full_human_rebuild(crit)):
            res = evaluate(resolved.name, criteria=crit, full_rebuild=full_rebuild)
        else:
            res = re_evaluate_packaged_species(
                resolved, criteria=crit, _packaged_cache=packaged_cache
            )
        cat = res.catalog
        is_cta = cat["is_cta"].fillna(False).astype(bool)
        is_ca = cat["is_cancer_antigen"].fillna(False).astype(bool)
        is_ra = cat["is_reproductive_antigen"].fillna(False).astype(bool)
        cls_s = cat["classification"].fillna("").astype(str)
        cat_s = cat["category"].fillna("").astype(str)
        sex_s = (
            cat["sex_restriction_code"].fillna("").astype(str)
            if "sex_restriction_code" in cat.columns
            else pd.Series("", index=cat.index)
        )
        samp_s = (
            pd.to_numeric(cat["samples_at_tenfold"], errors="coerce").fillna(0)
            if "samples_at_tenfold" in cat.columns
            else pd.Series(0, index=cat.index)
        )
        pat_s = (
            pd.to_numeric(cat["independent_patients_at_tenfold"], errors="coerce").fillna(0)
            if "independent_patients_at_tenfold" in cat.columns
            else pd.Series(0, index=cat.index)
        )
        replicated_cta = is_cta & (samp_s.ge(2) | pat_s.ge(2))
        row: dict[str, Any] = {
            "scenario": label,
            "species": resolved.name,
            "taxon_id": resolved.taxon_id,
            "policy_id": res.spec.policy_id,
            **axis_meta,
            "n_proteins": len(cat),
            "n_cta": int(is_cta.sum()),
            "n_ca_only": int((is_ca & ~is_ra).sum()),
            "n_ra_only": int((~is_ca & is_ra).sum()),
            "n_ca_total": int(is_ca.sum()),
            "n_ra_total": int(is_ra.sum()),
            "n_other_expression": int(cls_s.eq("Other:Expression").sum()),
            "n_other_total": int(cat_s.eq("Other").sum()),
            "n_unsafe": int(cat_s.eq("Unsafe").sum()),
            "n_cta_replicated": int(replicated_cta.sum()),
            "n_cta_single_sample": int((is_cta & ~replicated_cta).sum()),
            "n_cta_m": int(sex_s.eq("CTA-M").sum()),
            "n_cta_f": int(sex_s.eq("CTA-F").sum()),
            "n_cta_p": int(sex_s.eq("CTA-P").sum()),
            "n_cta_mf": int(sex_s.eq("CTA-MF").sum()),
        }
        rows.append(row)
    return pd.DataFrame(rows)


__all__ = [
    "CTA_ORIGIN_CODES",
    "DEFAULT_CRITERIA",
    "SEX_RESTRICTION_CODES",
    "AntigenCriteria",
    "ProteinGroup",
    "ProteoformGraph",
    "annotate_antigens",
    "build_proteoform_graph",
    "contains_selenocysteine",
    "default_criteria",
    "evaluate",
    "explain",
    "filter_aa20_peptides",
    "filter_tumor_activation",
    "funnel",
    "gene_ids",
    "origin_summary",
    "pediatric_cautions",
    "proteoform_graph",
    "resolve",
    "resolve_many",
    "resolve_species",
    "sensory_niche_cautions",
    "sequences",
    "subtract",
    "summary",
    "sweep",
    "table",
]
