"""Cancer and Reproductive Antigen sets, with a shared eligibility screen.

``results()`` exposes the rebuilt set-based research catalog. The earlier
``cta_selection.results()`` catalog remains a versioned compatibility snapshot.
Evaluator inputs must follow this contract; legacy >0 tumor presence and 5-unit
reproductive flags are not substitutes for the new evidence checks.
"""

from __future__ import annotations

import gzip
import json
import re
from collections.abc import Callable
from copy import deepcopy
from functools import lru_cache
from importlib.resources import files
from typing import overload

import numpy as np
import pandas as pd

from .load_dataset import _register_derived_cache
from .scalars import finite_number, whole_number

POLICY_ID = "oncoref.target-selection.2026-12-08.2"
BASELINE_2026_11_20_POLICY_ID = "oncoref.target-selection.2026-11-20.2"
DETECTION_FLOOR = 1.0
#: Both positive compartments use the same fold over the non-reproductive reference.
ENRICHMENT_FOLD = 10.0
TUMOR_FOLD = ENRICHMENT_FOLD  # Public compatibility name.
REPRODUCTIVE_FOLD = ENRICHMENT_FOLD
#: No histology is excluded wholesale; library-level QC also applies to TGCT.
GERM_CELL_TUMORS = ()
#: Separate nominal caps for native TPM and HPA nTPM; never a unit conversion.
DISPOSABLE_CAP = 32.0
#: Rare normal-cell RNA, per adult donor and named cell population.
RARE_CELL_DETECTION_PCT = 1.0
RARE_CELL_MIN_CELLS = 10
RARE_CELL_MULTI_MOLECULES = 2
RARE_CELL_REPLICATE_STUDIES = 2
#: Two studies replicate a signal when they agree on the cell type, or with this many donors.
RARE_CELL_REPLICATE_DONORS = 3
#: Without replication, only a frequent multi-molecule signal is consequential.
RARE_CELL_SINGLE_STUDY_PCT = 5.0
#: Protected populations need twice the frequency, as their bulk ceiling is twice Vital's.
RARE_CELL_PROTECTED_FACTOR = 2.0
RARE_CELL_STATUSES = (
    "established",
    "unresolved",
    "nuclear_only",
    "dismissed",
    "below_screen",
    "unassessed",
)
EVIDENCE_STATUSES = ("qualifies", "does_not_qualify", "unassessed")
CATEGORIES = ("CTA", "Cancer Antigen only", "Reproductive Antigen only", "Other", "Unsafe")
SHARED_CHECKS = (
    "normal_screen_pass",
    "required_coverage_complete",
    "identity_translation_pass",
    "evidence_resolved",
    "expression_bounds_pass",
    "sequence_pass",
)
#: Failing one of these is Other:Review; bounds and sequence have their own subtypes.
REVIEW_CHECKS = SHARED_CHECKS[:4]
#: Normal tissues that no expression panel resolves. Bulk skin and tongue dilute hair
#: follicle and taste buds; nose, tooth and mineralized bone (adult osteoblasts/osteocytes;
#: bone marrow aspirate is hematopoietic) are absent. A tumor value was never compared
#: with them, so it cannot on its own admit a protein whose recorded home is one of them.
UNMEASURED_HOME_TISSUES = (
    "olfactory epithelium",
    "nasal mucosa",
    "taste bud",
    "hair follicle",
    "dental pulp",
    "bone",
)
#: Germline, gonadal, placental and embryonic compartments defining Core CTAs.
CORE_REPRODUCTIVE_COMPARTMENTS = ("embryo", "placenta", "testis", "ovary")
#: Adult accessory reproductive, tract and mammary compartments (sex- or state-conditional).
MALE_ACCESSORY_COMPARTMENTS = ("epididymis", "prostate", "seminal vesicle")
FEMALE_TRACT_COMPARTMENTS = ("fallopian tube", "uterus", "endometrium", "cervix", "vagina")
MAMMARY_COMPARTMENTS = ("lactating_breast", "resting_breast")
EXTENDED_REPRODUCTIVE_COMPARTMENTS = (
    *MALE_ACCESSORY_COMPARTMENTS,
    *FEMALE_TRACT_COMPARTMENTS,
    *MAMMARY_COMPARTMENTS,
)
REPRODUCTIVE_COMPARTMENTS = (
    *CORE_REPRODUCTIVE_COMPARTMENTS,
    *EXTENDED_REPRODUCTIVE_COMPARTMENTS,
)
CTA_TIERS = ("core", "core_with_extended_exposure", "extended_only")


#: Supported within-tissue normal-reference aggregation methods.
NORMAL_TISSUE_STATISTICS = ("p95", "mean_plus_2std")


@overload
def summarize_normal_tissue_tpm(
    values: pd.DataFrame,
    *,
    method: str = "p95",
    quantile: float = 0.95,
    n_std: float = 2.0,
) -> pd.Series: ...


@overload
def summarize_normal_tissue_tpm(
    values: pd.Series,
    *,
    method: str = "p95",
    quantile: float = 0.95,
    n_std: float = 2.0,
) -> float: ...


def summarize_normal_tissue_tpm(
    values: pd.DataFrame | pd.Series,
    *,
    method: str = "p95",
    quantile: float = 0.95,
    n_std: float = 2.0,
) -> pd.Series | float:
    """Aggregate donor or biopsy TPM within a normal tissue.

    ``values`` has observations (donors/biopsies) on the index and entities on
    columns (or is a 1-D Series of observations). Supported ``method`` values:

    - ``"p95"`` (default): linearly interpolated quantile (default 0.95).
    - ``"mean_plus_2std"``: sample mean plus ``n_std`` sample standard
      deviations (``ddof=1``; single-observation tissues contribute ``std=0``).
    """
    if method == "p95":
        q = values.quantile(quantile, interpolation="linear")
        return q if isinstance(q, pd.Series) else float(q)
    if method == "mean_plus_2std":
        if isinstance(values, pd.DataFrame):
            mean = values.mean()
            std = values.std(ddof=1).fillna(0.0).where(values.count().gt(0))
            return mean + n_std * std
        count = int(values.notna().sum())
        if count == 0:
            return np.nan
        mean_val = float(values.mean())
        std = float(values.std(ddof=1)) if count > 1 else 0.0
        return mean_val + n_std * std
    raise ValueError(
        f"Unknown normal tissue statistic {method!r}; choose from {NORMAL_TISSUE_STATISTICS}"
    )


def definition() -> dict:
    """Return the versioned, machine-readable target-selection contract."""
    return {
        "policy_id": POLICY_ID,
        "status": "research_catalog_rebuilt",
        "species": "human",
        "categories": list(CATEGORIES),
        "shared_checks": list(SHARED_CHECKS),
        "sets": {
            "Cancer Antigens": "eligible AND cancer evidence qualifies AND recorded normal home is covered",
            "Reproductive Antigens": "eligible AND reproductive/developmental evidence qualifies",
            "CTA": "Cancer Antigens INTERSECTION Reproductive Antigens",
            "Candidate antigen proteins": "Cancer Antigens UNION Reproductive Antigens",
        },
        "precedence": [
            "Unsafe",
            "Other:Review",
            "Other:Sequence",
            "Other:Unscreened tissue",
            "set memberships",
        ],
        "other_subtypes": {
            "Review": "Required evidence is missing, unresolved, or fails a shared admission check.",
            "Sequence": (
                "Nested protein without independent support, >=95% Unsafe 9-mer containment, or "
                "a read-through locus whose every coding transcript joins two separate genes."
            ),
            "Expression": (
                "Neither positive expression route qualifies, or the target maximum or "
                "Disposable cap fails."
            ),
            "Unscreened tissue": (
                "The protein's recorded normal home is a tissue no expression panel resolves, "
                "and no reproductive evidence qualifies for RA. Its tumor value was "
                "never compared with that tissue, so cancer evidence alone does not admit it."
            ),
        },
        "home_tissue": {
            "unmeasured_tissues": list(UNMEASURED_HOME_TISSUES),
            "recorded_by": (
                "A family rule (including monogenic chemosensory GPCRs OR*, TAAR*, TAS1R*, TAS2R*, VN1R* diluted below bulk/droplet statistical power), "
                "a recorded literature finding, a scoped adult normal home in the publication registry, or the nose and skin reference."
            ),
            "effect": (
                "Insufficient home-tissue coverage blocks cancer admission. "
                "Reproductive enrichment can independently qualify RA."
            ),
        },
        "published_normal_expression": {
            "source": "oncoref/data/normal-expression-literature.json",
            "scope": "Every Target candidate of the previous catalog and every rare-cell dependent.",
            "exclude": (
                "A gene-specific report in normal adult tissue that the tissue-tier registry or its "
                "updates tier Vital or Protected, with a quote retrieved from the source. Unsafe."
            ),
            "recorded": (
                "Confirmed findings that do not meet the rubric, and family rules by protein "
                "name, keep their tissue and tier on the row. The only category effect is "
                "the home-tissue rule."
            ),
        },
        "expression_bounds": {
            "target_maximum": (
                "max(tumor, adult reproductive, developmental) >= 1 and above every measured "
                "nonreproductive normal and Disposable value on the comparison scale."
            ),
            "disposable_cap_tpm": DISPOSABLE_CAP,
            "disposable_cap_ntpm": DISPOSABLE_CAP,
            "cap_scope": "Each source scale separately; a screening convention, not a tolerance.",
            "failure": "Other:Expression",
        },
        "rare_cell_rna": {
            "unit": "One adult donor x one named Vital or Protected cell population, UMI counts",
            "signal": (
                f">= {RARE_CELL_DETECTION_PCT:g}% of a donor's cells and >= {RARE_CELL_MIN_CELLS} "
                f"cells carry >= {RARE_CELL_MULTI_MOLECULES} molecules."
            ),
            "replication": (
                f"The signal in >= {RARE_CELL_REPLICATE_STUDIES} independent study groups of the same "
                f"organ, which agree on a cell type or include >= {RARE_CELL_REPLICATE_DONORS} "
                "distinct biological donors. Cell-type concordance also requires distinct biological donors. "
                "Shared consortium collections (Baylor/Chen eye, Sanes eye, Allen reference brain, Michigan kidney, "
                "Teichmann heart) and donors embedded in integrated atlases (HLCA, Baylor/Chen eye, SEA-AD) are "
                "attributed to their original study and biological donor ID before counting replication. "
                "Donors of one study share its libraries and reference; one donor in each of two studies, "
                "in different cell types, agrees on nothing but the organ."
            ),
            "single_study": (
                f"Without replication, a signal counts only when >= {RARE_CELL_SINGLE_STUDY_PCT:g}% "
                "of a donor's cells carry multiple molecules."
            ),
            "protected": (
                f"Protected populations need {RARE_CELL_PROTECTED_FACTOR:g} times these frequencies."
            ),
            "single_molecules": (
                "Single-molecule detection alone does not establish expression. Ambient RNA "
                "and read assignment are possible confounders, not demonstrated explanations."
            ),
            "mapping_risk": (
                "Shared transcript sequence with another locus, or an exon inside another "
                "same-strand gene. Attribution needs read-level review; a flag does not prove artifact."
            ),
            "confirmation": (
                f"Bulk RNA >= {DETECTION_FLOOR:g} native TPM in the same organ in both the HPA and "
                "GTEx sample sets, a different assay with its own read assignment."
            ),
            "established": (
                "A replicated signal at a locus without mapping risk, or any signal with bulk "
                "confirmation. Unsafe."
            ),
            "dismissed": (
                "A weak or inconsistent signal below replication and frequency requirements. "
                "Recorded with its reason; no category effect."
            ),
            "unresolved": (
                "A replicated signal with unresolved locus attribution, or a frequent single-study "
                "signal without independent confirmation. Other:Review pending adjudication."
            ),
            "literature": (
                "Where a reviewed publication reports the gene in the same organ by a "
                "gene-specific assay, 1% detection in one donor is established, single "
                "molecules included: two assay types then agree. Published protein in a Vital "
                "or Protected tissue excludes through the knowledge layer without any counts."
            ),
            "consequences": {
                "established": "Unsafe",
                "unresolved": "Other:Review; strong evidence needs attribution or confirmation.",
                "nuclear_only": (
                    "Cleared nuclear/intronic or promoter-spillover snRNA-seq signal (#765); "
                    "recorded with nuclear_rna_caution."
                ),
                "dismissed": "No finding; the reason and counts stay in the record.",
                "below_screen": "No finding. Not a demonstration of absence or safety.",
                "unassessed": "Recorded as unmeasured; never treated as negative.",
            },
            "reported_sensitivity_cutoffs_pct": [1, 2, 5],
            "interpretation": (
                "Detection frequency measures captured RNA, not the fraction of cells producing "
                "protein. No cutoff is a calibrated toxicity threshold."
            ),
        },
        "cancer_rna": {
            "detection_floor": DETECTION_FLOOR,
            "tumor_fold": TUMOR_FOLD,
            "rule": (
                "T >= 10 * max(N, D, 1) in at least one qualified tumor sample of any comparable "
                "TPM cohort. N is the highest non-thymic, non-reproductive normal value, D the highest "
                "non-thymic Disposable value. This is the only cancer route."
            ),
            "normal_reference": (
                "N: maximum QC-passing, identity-resolved measurement in the declared compatible "
                "peripheral panel, excluding thymus, Disposable and reproductive compartments. D is taken "
                "from the non-thymic Disposable tissues. Reproductive and developmental observations only supply the positive route."
            ),
            "descriptive": (
                "Counts at the actual tenfold threshold distinguish samples, known patients, "
                "anonymous samples and cancer types. Above-normal counts are legacy descriptors."
            ),
            "excluded_tumors": {
                "codes": list(GERM_CELL_TUMORS),
                "reason": (
                    "No histology is excluded wholesale. Library-level parenchymal testis "
                    "admixture notes (Note R, testis_tissue_content >= 0.001 in TCGA-TGCT) "
                    "require at least one non-admixed >=10x tumor witness before qualifying "
                    "CA (#713, #768); independent QC exclusions apply everywhere."
                ),
            },
            "comparability": (
                "One documented comparison scale and complete required normal contexts. Equal unit "
                "names alone do not establish comparability. No TPM/nTPM/pTPM/CP10K pooling."
            ),
            "missing_reference": "unassessed, never zero",
            "protein": "Independent annotation; qualitative staining cannot satisfy a numerical RNA fold.",
        },
        "reproductive_evidence": {
            "branches": ["adult reproductive", "placental", "extraembryonic", "embryonic", "fetal"],
            "rna_detection_floor": DETECTION_FLOOR,
            "reproductive_fold": REPRODUCTIVE_FOLD,
            "rule": "R >= 10 * max(N, D, 1), using the identical normal panel and comparison scale as CA.",
            "bulk": "At least one QC-passing, identity-resolved reproductive tissue sample on the declared comparison scale.",
            "cell": "Cell-type nTPM and UMI counts remain separate annotations and normal checks; no unit pooling.",
            "developmental": (
                "Mean native TPM within one embryo and lineage. One well-sampled population: "
                ">=20 cells, >=5 cells and >=10% cells at >=1 TPM. Smaller populations: "
                ">=5 measured cells, >=50% at >=1 TPM, and >=2 independent embryos at the same "
                "age and lineage reaching the fold. The mean must reach the tenfold threshold; "
                "higher fold filters retain replication. "
                "Embryos are biological donors; cells are not independent witnesses."
            ),
            "protein": "Reliable reproductive IHC and reviewed protein findings annotate association; they cannot bypass the RNA fold.",
            "concentration": "The same tenfold enrichment requirement as CA, assessed independently.",
            "compartments": {
                "core": list(CORE_REPRODUCTIVE_COMPARTMENTS),
                "male_accessory": list(MALE_ACCESSORY_COMPARTMENTS),
                "female_tract": list(FEMALE_TRACT_COMPARTMENTS),
                "mammary": list(MAMMARY_COMPARTMENTS),
                "lactating_breast_rule": (
                    "Individual breast biopsy samples with coordinated milk-protein RNA "
                    "(>= 3 of LALBA, CSN1S1, CSN2, CSN3 at >= 100 native TPM) are assigned to "
                    "lactating_breast (inferred secretory signature). Complete panels without that signature "
                    "retain the legacy resting_breast label; incomplete marker coverage stays unknown. "
                    "These are not provider-confirmed physiological states."
                ),
                "cta_tier_interpretation": "Legacy origin/exposure annotation retained for compatibility, not a toxicity tier or host eligibility rule. Use reproductive_qualifying_compartments for origins and HostContext for host choices.",
                "cta_tiers": {
                    "core": (
                        "Qualifies in embryo, placenta, testis or ovary, with all extended "
                        "adult compartments <= 32 TPM and <= tumor_max_tpm / 10."
                    ),
                    "core_with_extended_exposure": (
                        "Qualifies in embryo, placenta, testis or ovary, and also exceeds 32 TPM "
                        "or lacks a 10x tumor margin in an extended adult compartment."
                    ),
                    "extended_only": (
                        "Qualifies only via epididymis, prostate, seminal vesicle, fallopian tube, "
                        "uterus, endometrium, cervix, vagina, lactating_breast or resting_breast."
                    ),
                },
            },
        },
        "shared_normal_policy": {
            "policy_id": "oncoref.cta-selection.2026-11-08.1",
            "scope": "Normal assessment only; legacy cancer, reproductive and concentration gates excluded.",
            "allowances": (
                "Same resolved reproductive and Disposable compartment allowances for both sets. "
                "Immune, endothelial and other protected cells do not inherit an organ's allowance."
            ),
            "threshold_interpretation": (
                "RNA/IHC cutoffs are screening conventions, not measured injury thresholds. "
                "Negative IHC does not establish a calibrated safety margin."
            ),
        },
        "translation": (
            "Qualifying coding reference or supported noncanonical ORF plus complete approved "
            "MANE-first/canonical representative; resolve conflicting coding evidence. "
            "Experimental protein detection is retained separately."
        ),
        "published_target_support": (
            "Positive evidence annotation for a curated, exact-scope target nomination. Preserve "
            "every protein-paper link and its attested claim; biology or background-table coverage "
            "alone is not a target nomination. Publication cannot override an exclusion or hold."
        ),
        "only_meaning": "Membership in one qualified set, not proven absence from the other context.",
        "integrated_adjudications": {
            "rare_cell_attribution_711": "oncoref/data/rare-cell-attribution-reviews.json",
            "normal_library_qc_712": "oncoref/data/normal-library-peak-adjudications.csv",
            "unmeasured_home_panels_735": "oncoref/data/unmeasured-home-protein-adjudications.csv",
            "upgraded_tumor_cohorts_737": "oncoref/data/human-737-tumor-observations.csv.gz",
            "multiplex_bleed_qc_764": "oncoref/data/normal-multiplex-bleed-gene-deltas.csv",
            "nuclear_spillover_qc_765": "oncoref/data/nuclear-spillover-adjudications.csv",
            "clinical_organ_clearance_766": "oncoref/data/clinical-organ-clearances.json",
            "closed_repeat_family_equivalence_767": "oncoref/data/repeat-family-adjudications.csv",
            "assay_boundary_adjudications_768": "oncoref/data/assay-boundary-adjudications.csv",
            "near_self_1mm_and_ms_audit_769": "oncoref/data/candidate-near-self-1mm.csv",
            "tumor_gdna_background_qc_785": "oncoref/data/tumor-gdna-background-deltas.csv",
            "ca_only_functional_review_20261127": "oncoref/data/ca-only-functional-review.csv",
        },
    }


def _require_columns(frame: pd.DataFrame, columns: set[str]) -> None:
    if missing := columns - set(frame):
        raise ValueError(f"Missing fields: {sorted(missing)}")


def metadata() -> dict:
    """Counts, comparison scope and the hash of the packaged rebuilt catalog."""
    return json.loads(files("oncoref").joinpath("data/target-selection.json").read_text())


@lru_cache(maxsize=1)
def _cached_results_bundle() -> tuple[pd.DataFrame, dict[str, list[int]]]:
    with files("oncoref").joinpath("data/target-selection.csv.gz").open("rb") as handle:
        base = pd.read_csv(handle, compression="gzip", low_memory=False)
    for _str_col in (
        "reproductive_qualifying_compartments",
        "sex_restriction_class",
        "sex_restriction_code",
        "tumor_activation_mode",
        "tumor_support",
        "tumor_top_cancer_code",
        "qualifying_cancer_codes",
        "cell_line_top_model",
        "qualifying_cell_lines",
        "clinical_clearance_scope",
        "clinical_cleared_organs",
        "clinical_cleared_epitopes",
        "clinical_hla_alleles",
        "clinical_cleared_transcripts",
        "clinical_unverified_isoforms",
        "clinical_trial_source_ids",
        "closed_homolog_family_id",
        "co_silenced_coding_sibling_ids",
        "closed_self_paralog_ids",
        "ca_only_review_disposition",
        "ca_only_functional_class",
    ):
        if _str_col in base.columns:
            base[_str_col] = base[_str_col].astype("object").fillna("").astype(str)
    if "clinical_clearance_scope" not in base.columns:
        from . import (
            assay_boundary_adjudications,
            clinical_organ_clearance,
            repeat_family_equivalence,
        )

        base = clinical_organ_clearance.annotate_catalog(base, enabled=True)
        base = repeat_family_equivalence.annotate_catalog(base, enabled=True)
        base = assay_boundary_adjudications.annotate_catalog(base, enabled=True, integrated=True)
    if "protein_group_id" not in base.columns:
        from .protein_equivalence import readable_group_ids

        insert_pos = (
            list(base.columns).index("protein_group_label") + 1
            if "protein_group_label" in base.columns
            else 1
        )
        base.insert(
            insert_pos,
            "protein_group_id",
            readable_group_ids(base["protein_group_label"], base["member_gene_ids"]),
        )
    if "classification" in base.columns:
        base["assessment_status"] = np.where(
            base["classification"].eq("Other:Review"), "review_required", "screened"
        )
    gene_index: dict[str, list[int]] = {}
    for idx, (eid, lbl, pgid, raw_ids) in enumerate(
        zip(
            base["entity_id"],
            base["protein_group_label"],
            base["protein_group_id"],
            base["member_gene_ids"],
        )
    ):
        gene_index.setdefault(str(eid), []).append(idx)
        gene_index.setdefault(str(lbl), []).append(idx)
        if str(pgid) != str(lbl):
            gene_index.setdefault(str(pgid), []).append(idx)
        for gid in json.loads(raw_ids):
            if gid != lbl and gid != pgid:
                gene_index.setdefault(str(gid), []).append(idx)
    from .cta_nomination_ledger import annotate_release

    return annotate_release(base, "human"), gene_index


@lru_cache(maxsize=1)
def _load_baseline_2026_11_20_deltas() -> dict | None:
    delta_gz = files("oncoref").joinpath("data/baseline-2026-11-20-deltas.json.gz")
    if delta_gz.is_file():
        return json.loads(gzip.decompress(delta_gz.read_bytes()).decode("utf-8"))
    delta_res = files("oncoref").joinpath("data/baseline-2026-11-20-deltas.json")
    if delta_res.is_file():
        return json.loads(delta_res.read_text(encoding="utf-8"))
    return None


@lru_cache(maxsize=1)
def _baseline_2026_11_20_frame_cached() -> pd.DataFrame:
    with files("oncoref").joinpath("data/target-selection.csv.gz").open("rb") as handle:
        df = pd.read_csv(handle, compression="gzip", low_memory=False)
    doc = _load_baseline_2026_11_20_deltas()
    if doc is None:
        return df
    drop_cols = [c for c in doc.get("added_columns", []) if c in df.columns]
    if drop_cols:
        df = df.drop(columns=drop_cols)
    df["policy"] = doc.get("baseline_policy_id", BASELINE_2026_11_20_POLICY_ID)
    eid_to_idx = {str(eid): i for i, eid in enumerate(df["entity_id"])}
    for eid, changes in doc.get("rows", {}).items():
        idx = eid_to_idx.get(eid)
        if idx is None:
            continue
        for col, val in changes.items():
            if col not in df.columns:
                continue
            if (
                val is not None
                and isinstance(val, str)
                and df[col].dtype.kind in ("f", "i", "u", "b")
            ):
                df[col] = df[col].astype(object)
            df.at[idx, col] = np.nan if val is None else val
    return df


def _baseline_2026_11_20_frame() -> pd.DataFrame:
    """Reconstruct the exact 129-column ``oncoref.target-selection.2026-11-20.2`` baseline."""
    return _baseline_2026_11_20_frame_cached().copy(deep=True)


@lru_cache(maxsize=1)
def _baseline_2026_11_20_host_exposures_cached() -> dict[str, dict]:
    from .species_target_selection import packaged_species_host_exposure

    full = packaged_species_host_exposure("human")
    doc = _load_baseline_2026_11_20_deltas()
    if doc is None:
        return full
    allowed = set(doc.get("baseline_host_exposure_entity_ids", []))
    out = {k: deepcopy(v) for k, v in full.items() if k in allowed} if allowed else deepcopy(full)
    for eid, comp_deltas in doc.get("baseline_host_exposure_deltas", {}).items():
        if eid not in out:
            continue
        for comp, orig_comp_dict in comp_deltas.items():
            if "__patch__" in orig_comp_dict or "__drop__" in orig_comp_dict:
                cur_c = out[eid].setdefault(comp, {})
                for dk in orig_comp_dict.get("__drop__", ()):
                    cur_c.pop(dk, None)
                for pk, pv in orig_comp_dict.get("__patch__", {}).items():
                    cur_c[pk] = deepcopy(pv)
            else:
                out[eid][comp] = deepcopy(orig_comp_dict)
    return out


def _baseline_2026_11_20_host_exposures() -> dict[str, dict]:
    """Return exact ``2026-11-20.2`` ``host-exposure`` dict across all 921 baseline entities."""
    return deepcopy(_baseline_2026_11_20_host_exposures_cached())


_register_derived_cache(_cached_results_bundle.cache_clear)
_register_derived_cache(_baseline_2026_11_20_frame_cached.cache_clear)
_register_derived_cache(_baseline_2026_11_20_host_exposures_cached.cache_clear)


def results(
    gene: str | None = None, *, category: str | None = None, changed_only: bool = False
) -> pd.DataFrame:
    """Rebuilt human protein decisions, exact transcripts, values and paper links.

    ``gene`` may be a protein group label, ``PEG:`` entity ID, Ensembl gene ID
    (versioned or unversioned), or HGNC/immunology alias resolved via
    :mod:`oncoref.protein_groups`. Category uses
    the exclusive display labels in ``CATEGORIES``. ``is_cancer_antigen`` and
    ``is_reproductive_antigen`` include their intersection, CTA. Missing values
    remain missing; the released-category columns retain the migration baseline.
    """
    if category is not None and category not in CATEGORIES:
        raise ValueError(f"Unknown category {category!r}; expected one of {CATEGORIES}")
    base, gene_index = _cached_results_bundle()
    if gene is not None:
        from . import protein_groups

        res = protein_groups.resolve_with_provenance(gene, species="human")
        if res.matched:
            idxs: list[int] = []
            for eid in res.entity_ids:
                for i in gene_index.get(eid, ()):
                    if i not in idxs:
                        idxs.append(i)
        else:
            idxs = gene_index.get(gene, [])
        result = base.iloc[idxs].copy()
    else:
        result = base.copy()
    if category is not None:
        result = result[result.category.eq(category)]
    if changed_only:
        result = result[result.category.ne(result.released_category)]
    return result.reset_index(drop=True)


def _require_booleans(frame: pd.DataFrame, columns) -> None:
    for column in columns:
        if not frame[column].map(lambda v: isinstance(v, (bool, np.bool_))).all():
            raise ValueError(f"{column} requires explicit booleans, without missing values")


def classify(facts: pd.DataFrame) -> pd.DataFrame:
    """Assign sets to assessed proteins, retaining every input evidence column.

    Required columns are ``unsafe``, the six ``SHARED_CHECKS``, and
    ``cancer_evidence``/``reproductive_evidence`` (``EVIDENCE_STATUSES``).
    Protein IDs, source links, findings and publication annotations pass through.
    An unassessed positive association does not erase the other set's membership;
    missing required *normal* coverage blocks both sets.

    Optional ``home_tissue_unmeasured`` marks a protein whose recorded normal home no
    panel resolves. Cancer admission requires adequate home-tissue coverage.
    Reproductive enrichment can still establish RA.
    """
    flags = ("unsafe", *SHARED_CHECKS)
    _require_columns(facts, {*flags, "cancer_evidence", "reproductive_evidence"})
    _require_booleans(facts, flags)
    for field in ("cancer_evidence", "reproductive_evidence"):
        if not facts[field].isin(EVIDENCE_STATUSES).all():
            raise ValueError(f"{field} must be one of {EVIDENCE_STATUSES}")
    d = facts.copy(deep=True)
    eligible = ~d.unsafe & d[list(SHARED_CHECKS)].all(axis=1)
    reproductive = eligible & d.reproductive_evidence.eq("qualifies")
    if "home_tissue_unmeasured" in d:
        _require_booleans(d, ["home_tissue_unmeasured"])
        home = d.home_tissue_unmeasured.astype(bool)
    else:
        home = pd.Series(False, index=d.index)
    uncompared = eligible & d.cancer_evidence.eq("qualifies") & home
    cancer = eligible & d.cancer_evidence.eq("qualifies") & ~uncompared
    d["eligible"] = eligible
    d["is_cancer_antigen"] = cancer
    d["is_reproductive_antigen"] = reproductive
    d["is_cta"] = cancer & reproductive
    d["is_target_candidate"] = cancer | reproductive
    d["category"] = "Other"
    d.loc[cancer, "category"] = "Cancer Antigen only"
    d.loc[reproductive, "category"] = "Reproductive Antigen only"
    d.loc[cancer & reproductive, "category"] = "CTA"
    d.loc[d.unsafe, "category"] = "Unsafe"
    d["subtype"] = ""
    other = d.category.eq("Other")
    d.loc[other, "subtype"] = "Expression"
    d.loc[other & uncompared, "subtype"] = "Unscreened tissue"
    d.loc[other & ~d.sequence_pass, "subtype"] = "Sequence"
    review = ~d[list(REVIEW_CHECKS)].all(axis=1) | (
        eligible & d[["cancer_evidence", "reproductive_evidence"]].eq("unassessed").any(axis=1)
    )
    d.loc[other & review, "subtype"] = "Review"
    d["classification"] = d.category
    d.loc[other, "classification"] = "Other:" + d.loc[other, "subtype"]
    d["assessment_status"] = np.where(
        d["classification"].eq("Other:Review"), "review_required", "screened"
    )
    d["target_policy_id"] = POLICY_ID
    return d


def _assess_enrichment_rna(
    tumors: pd.DataFrame,
    normals: pd.DataFrame,
    *,
    required_normal_contexts: set[str],
    comparison_id: str,
    comparability_reference: str,
    unit: str,
    compartment: str,
    enrichment_fold: float = ENRICHMENT_FOLD,
    detection_floor: float = DETECTION_FLOOR,
    min_samples: int = 1,
    min_patients: int = 0,
    policy_id: str = POLICY_ID,
) -> dict:
    """Evaluate one protein in one reviewed tumor/normal comparison panel.

    Both frames require ``entity_id, source_id, comparison_id, unit, value,
    qc_pass, identity_resolved``. Tumors also require ``sample_id, participant_id``;
    normals require ``context_id, scope``. Scope is ``normal``, ``thymic``, ``disposable`` or
    ``reproductive`` and must come from reviewed compartment mappings, never from
    the organ name alone. Required contexts are the nonexempt normal contexts.

    Cancer evidence qualifies when one tumor sample reaches ``TUMOR_FOLD`` times the
    highest peripheral non-reproductive value: max(normal, Disposable, ``DETECTION_FLOOR``).
    The receipt retains observed maxima, supporting samples, and missing coverage.
    Missing/failed normal observations cannot lower the comparison to zero. Counts of
    independent patients above the normal maximum are descriptive.
    """
    enrichment_fold = finite_number(
        enrichment_fold, "enrichment_fold", minimum=0.0, strict_minimum=True
    )
    detection_floor = finite_number(
        detection_floor, "detection_floor", minimum=0.0, strict_minimum=True
    )
    min_samples = whole_number(min_samples, "min_samples", minimum=1)
    min_patients = whole_number(min_patients, "min_patients", minimum=0)
    common = {
        "entity_id",
        "source_id",
        "comparison_id",
        "unit",
        "value",
        "qc_pass",
        "identity_resolved",
    }
    _require_columns(tumors, common | {"sample_id", "participant_id"})
    _require_columns(normals, common | {"context_id", "scope"})
    if unit not in {"TPM", "nTPM", "pTPM", "TMM-CPM"}:
        raise ValueError(
            "This rule requires a declared TPM/nTPM/pTPM/TMM-CPM comparison, not CP10K or counts"
        )
    if not comparison_id.strip() or not comparability_reference.strip():
        raise ValueError("A comparison ID and documented comparability reference are required")
    if not required_normal_contexts or any(
        not isinstance(c, str) or not c.strip() for c in required_normal_contexts
    ):
        raise ValueError("Declare the nonempty required nonexempt normal context panel")
    if len(tumors) == 0 and len(normals) == 0:
        raise ValueError("Assess one resolved protein identity at a time")

    def _is_nonempty_str(v: object) -> bool:
        return isinstance(v, str) and bool(v.strip())

    def _same_obs_val(a: object, b: object) -> bool:
        if a is b:
            return True
        if pd.isna(a) and pd.isna(b):
            return True
        return bool(a == b)

    def _parse_numeric_array(series: pd.Series) -> np.ndarray:
        vals = pd.to_numeric(series, errors="raise").to_numpy(dtype=float, copy=False)
        if np.any((vals < 0.0) | (~np.isfinite(vals) & ~np.isnan(vals))):
            raise ValueError("Expression must be finite and nonnegative, or missing")
        return vals

    entity_ids: set[str] = set()
    t_vals = _parse_numeric_array(tumors["value"])
    n_vals = _parse_numeric_array(normals["value"])
    for frame in (tumors, normals):
        _require_booleans(frame, ["qc_pass", "identity_resolved"])
        if len(frame):
            u_arr = frame["unit"].to_numpy()
            c_arr = frame["comparison_id"].to_numpy()
            if not all(v == unit for v in u_arr) or not all(v == comparison_id for v in c_arr):
                raise ValueError("Do not combine different units or comparison panels")
            e_arr = frame["entity_id"].to_numpy()
            s_arr = frame["source_id"].to_numpy()
            if not all(_is_nonempty_str(v) for v in e_arr):
                raise ValueError("Every observation requires entity_id")
            if not all(_is_nonempty_str(v) for v in s_arr):
                raise ValueError("Every observation requires source_id")
            entity_ids.update(e_arr)
    if len(entity_ids) != 1:
        raise ValueError("Assess one resolved protein identity at a time")

    n_scopes = normals["scope"].to_numpy()
    n_ctxs = normals["context_id"].to_numpy()
    n_qc = normals["qc_pass"].to_numpy()
    n_idres = normals["identity_resolved"].to_numpy()
    valid_scopes = {"normal", "disposable", "reproductive", "thymic"}
    if "thymus" in required_normal_contexts:
        raise ValueError("Thymus cannot be a required peripheral comparison context")
    ctx_scope_seen: dict[str, str] = {}
    ref_indices: list[int] = []
    ref_ctxs: set[str] = set()
    normal_maximum: float | None = None
    disposable_maximum = 0.0
    for idx in range(len(n_scopes)):
        sc = n_scopes[idx]
        if sc not in valid_scopes:
            raise ValueError("Unknown normal compartment scope")
        ctx = n_ctxs[idx]
        if not _is_nonempty_str(ctx):
            raise ValueError("Every normal observation requires a context ID")
        if (ctx == "thymus") != (sc == "thymic"):
            raise ValueError("Thymus observations require a separate thymic scope")
        prev_sc = ctx_scope_seen.get(ctx)
        if prev_sc is None:
            ctx_scope_seen[ctx] = sc
        elif prev_sc != sc:
            raise ValueError("A normal context has conflicting compartment allowances")
        v = float(n_vals[idx])
        if n_qc[idx] and n_idres[idx] and not np.isnan(v):
            if sc == "normal":
                ref_indices.append(idx)
                ref_ctxs.add(ctx)
                if normal_maximum is None or v > normal_maximum:
                    normal_maximum = v
            elif sc == "disposable" and v > disposable_maximum:
                disposable_maximum = v

    t_sources = tumors["source_id"].to_numpy()
    t_samples = tumors["sample_id"].to_numpy()
    t_parts = tumors["participant_id"].to_numpy()
    t_qc = tumors["qc_pass"].to_numpy()
    t_idres = tumors["identity_resolved"].to_numpy()
    obs_seen: dict[tuple[str, str], tuple[object, float]] = {}
    for idx in range(len(t_samples)):
        sid = t_samples[idx]
        if not _is_nonempty_str(sid):
            raise ValueError("Every tumor observation requires a sample ID")
        key = (t_sources[idx], sid)
        p_val = t_parts[idx]
        v_val = float(t_vals[idx])
        prev = obs_seen.get(key)
        if prev is None:
            obs_seen[key] = (p_val, v_val)
        else:
            if not _same_obs_val(prev[0], p_val):
                raise ValueError("Conflicting participant_id for the same tumor observation")
            if not _same_obs_val(prev[1], v_val):
                raise ValueError("Conflicting value for the same tumor observation")

    missing = sorted(required_normal_contexts - ref_ctxs)

    norm_max_obs: list[dict] = []
    if normal_maximum is not None and ref_indices:
        max_idx = [i for i in ref_indices if float(n_vals[i]) == normal_maximum]
        if max_idx:
            sub_n = normals.iloc[max_idx].copy()
            sub_n["value"] = n_vals[max_idx]
            norm_max_obs = sub_n.to_dict("records")

    receipt = {
        "policy_id": policy_id,
        "entity_id": next(iter(entity_ids)),
        "comparison_id": comparison_id,
        "comparability_reference": comparability_reference,
        "unit": unit,
        "enrichment_fold": float(enrichment_fold),
        "detection_floor": float(detection_floor),
        "min_samples": int(min_samples),
        "min_patients": int(min_patients),
        "positive_compartment": compartment,
        "required_normal_contexts": sorted(required_normal_contexts),
        "missing_normal_contexts": missing,
        "normal_maximum": normal_maximum,
        "normal_maximum_observations": norm_max_obs,
        "disposable_maximum": disposable_maximum,
        "single_sample_threshold": None,
        "independent_participants_above_normal": 0,
        "samples_above_normal": 0,
        "unresolved_participant_samples_above_normal": 0,
        "samples_at_tenfold": 0,
        "independent_participants_at_tenfold": 0,
        "anonymous_samples_at_tenfold": 0,
        "participant_or_sample_witnesses_at_tenfold": 0,
        "independent_participant_folds": [],
        "supported_maximum": None,
        "supported_maximum_observations": [],
        "supporting_tumors": [],
        "routes": [],
        "status": "unassessed",
    }
    if missing or normal_maximum is None:
        receipt["reason"] = "Required normal comparison is incomplete"
        return receipt
    denom = max(normal_maximum, disposable_maximum, float(detection_floor))
    threshold = float(enrichment_fold) * denom
    receipt["single_sample_threshold"] = threshold

    dedup_indices: list[int] = []
    seen_valid_keys: set[tuple[str, str]] = set()
    for idx in range(len(t_samples)):
        if t_qc[idx] and t_idres[idx] and not np.isnan(t_vals[idx]):
            key = (t_sources[idx], t_samples[idx])
            if key not in seen_valid_keys:
                seen_valid_keys.add(key)
                dedup_indices.append(idx)
    if not dedup_indices:
        receipt["reason"] = f"No qualified {compartment} observations"
        return receipt

    has_support_col = compartment == "reproductive"
    supp_arr = (
        pd.to_numeric(tumors["support_ceiling"], errors="coerce").to_numpy(dtype=float, copy=False)
        if has_support_col
        else t_vals
    )
    floor_f = float(detection_floor)
    above_flags: list[bool] = []
    pass_flags: list[bool] = []
    supp_max: float | None = None
    parts_above: set[str] = set()
    samples_above = 0
    unres_above = 0
    parts_qual_max: dict[str, float] = {}
    samples_qual = 0
    anon_qual = 0
    supporting_pos: list[int] = []

    for pos, idx in enumerate(dedup_indices):
        val = float(t_vals[idx])
        sup = float(supp_arr[idx])
        is_above = val >= floor_f and val > normal_maximum
        is_pass = val >= threshold and (not np.isnan(sup)) and sup >= threshold
        above_flags.append(is_above)
        pass_flags.append(is_pass)
        if not np.isnan(sup) and (supp_max is None or sup > supp_max):
            supp_max = sup
        part = t_parts[idx]
        known_p = _is_nonempty_str(part)
        if is_above:
            samples_above += 1
            if known_p:
                parts_above.add(part)
            else:
                unres_above += 1
        if is_pass:
            samples_qual += 1
            if known_p:
                prev_m = parts_qual_max.get(part)
                if prev_m is None or val > prev_m:
                    parts_qual_max[part] = val
            else:
                anon_qual += 1
        if is_above or is_pass:
            supporting_pos.append(pos)

    receipt["supported_maximum"] = supp_max
    t_cols = list(tumors.columns)
    t_col_arrays = {col: tumors[col].to_numpy() for col in t_cols}

    def _build_tumor_records(positions: list[int]) -> list[dict]:
        out_recs: list[dict] = []
        for pos in positions:
            idx = dedup_indices[pos]
            rec = {col: t_col_arrays[col][idx] for col in t_cols}
            rec["value"] = float(t_vals[idx])
            rec["above_normal"] = above_flags[pos]
            rec["single_sample_pass"] = pass_flags[pos]
            out_recs.append(rec)
        return out_recs

    if supp_max is not None:
        close_pos = [
            pos
            for pos, idx in enumerate(dedup_indices)
            if not np.isnan(supp_arr[idx])
            and np.isclose(float(supp_arr[idx]), supp_max, rtol=1e-9, atol=1e-9)
        ]
        receipt["supported_maximum_observations"] = _build_tumor_records(close_pos)
    else:
        receipt["supported_maximum_observations"] = []

    receipt["independent_participants_above_normal"] = len(parts_above)
    receipt["samples_above_normal"] = samples_above
    receipt["unresolved_participant_samples_above_normal"] = unres_above
    receipt["independent_participant_folds"] = sorted(
        (v / denom for v in parts_qual_max.values()), reverse=True
    )
    receipt["samples_at_tenfold"] = samples_qual
    receipt["independent_participants_at_tenfold"] = len(parts_qual_max)
    receipt["anonymous_samples_at_tenfold"] = anon_qual
    receipt["participant_or_sample_witnesses_at_tenfold"] = len(parts_qual_max) + anon_qual
    receipt["supporting_tumors"] = _build_tumor_records(supporting_pos)
    fold_label = f"{enrichment_fold:g}"
    if (
        samples_qual > 0
        and samples_qual >= int(min_samples)
        and len(parts_qual_max) >= int(min_patients)
    ):
        route_tag = (
            f"{compartment}_tenfold_above_nonreproductive_normal"
            if float(enrichment_fold) == ENRICHMENT_FOLD
            else f"{compartment}_{fold_label}x_above_nonreproductive_normal"
        )
        receipt["routes"].append(route_tag)
    receipt["status"] = "qualifies" if receipt["routes"] else "does_not_qualify"
    receipt["reason"] = (
        f"A {compartment} sample is at least {fold_label} x every non-reproductive normal value"
        if receipt["routes"]
        else f"No {compartment} sample reaches {fold_label} x the non-reproductive normal maximum"
    )
    return deepcopy(receipt)


def assess_cancer_rna(tumors: pd.DataFrame, normals: pd.DataFrame, **comparison) -> dict:
    """Assess cancer samples using the shared tenfold RNA comparison contract.

    See :func:`assess_reproductive_rna` for the symmetric positive compartment.
    Tumors require source, sample and participant IDs (empty participant ID means
    unknown), value, unit, comparison ID, QC and identity flags. Normal observations
    require context IDs and reviewed normal/disposable/reproductive scopes.
    """
    return _assess_enrichment_rna(tumors, normals, compartment="tumor", **comparison)


def developmental_donor_requirement(cells: int, positive_cells: int) -> int:
    """Donors required for a native-TPM cell mean; zero means inadequate cell support."""
    if (
        any(
            isinstance(v, (bool, np.bool_)) or not np.isfinite(v) or v < 0 or int(v) != v
            for v in (cells, positive_cells)
        )
        or positive_cells > cells
    ):
        raise ValueError("Require integer counts with 0 <= positive_cells <= cells")
    if cells >= 20 and positive_cells >= 5 and positive_cells / cells >= 0.1:
        return 1
    if cells >= 5 and positive_cells / cells >= 0.5:
        return 2
    return 0


def assess_reproductive_rna(
    reproductive: pd.DataFrame, normals: pd.DataFrame, **comparison
) -> dict:
    """Assess reproductive/developmental samples against the same normal reference.

    In addition to the cancer observation schema, every positive row requires a
    reviewed ``scope`` of reproductive or developmental. nTPM, UMI counts and
    qualitative protein findings cannot be mixed into a native-TPM comparison.
    Receipt counts distinguish observed samples, known donors and anonymous samples.
    """
    _require_columns(reproductive, {"scope"})
    if not reproductive.scope.isin(["reproductive", "developmental"]).all():
        raise ValueError("RA witnesses must be reproductive or developmental observations")
    reproductive = reproductive.reset_index(drop=True).copy()
    _require_booleans(reproductive, ["qc_pass", "identity_resolved"])
    reproductive["support_ceiling"] = reproductive.value.where(
        reproductive.qc_pass & reproductive.identity_resolved
    )
    developmental = reproductive.scope.eq("developmental")
    if developmental.any():
        pregraded = (
            reproductive["pregraded_summary"].fillna(False).astype(bool)
            if "pregraded_summary" in reproductive.columns
            else pd.Series(False, index=reproductive.index)
        )
        dev_pregraded = developmental & pregraded
        dev_raw = developmental & ~pregraded
        _require_columns(reproductive, {"source_context", "developmental_stage"})
        for field in ("source_context", "developmental_stage"):
            if (
                not reproductive.loc[developmental, field]
                .map(lambda v: isinstance(v, str) and bool(v.strip()))
                .all()
            ):
                raise ValueError(
                    "Developmental observations require a known stage and lineage context"
                )
        if dev_pregraded.any():
            _require_columns(
                reproductive,
                {"detection_pct", "n_replicates_at_10x", "qualifies_replicated"},
            )
            p_det = pd.to_numeric(
                reproductive.loc[dev_pregraded, "detection_pct"], errors="coerce"
            ).fillna(0.0)
            p_rep = pd.to_numeric(
                reproductive.loc[dev_pregraded, "n_replicates_at_10x"], errors="coerce"
            ).fillna(0)
            p_ok = (
                reproductive.loc[dev_pregraded, "qualifies_replicated"].fillna(False).astype(bool)
            )
            p_supported = p_ok & p_det.ge(10.0) & p_rep.ge(1)
            reproductive.loc[p_supported.index[~p_supported], "support_ceiling"] = np.nan
        if dev_raw.any():
            _require_columns(reproductive, {"cells", "positive_cells"})
            required = pd.Series(0, index=reproductive.index)
            required.loc[dev_raw] = pd.Series(
                [
                    developmental_donor_requirement(row.cells, row.positive_cells)
                    for row in reproductive[dev_raw].itertuples()
                ],
                index=reproductive.index[dev_raw],
                dtype=int,
            )
            supported = reproductive.participant_id.map(
                lambda v: isinstance(v, str) and bool(v.strip())
            )
            supported &= required.gt(0)
            reproductive.loc[dev_raw & ~supported, "support_ceiling"] = np.nan
            for _, group in reproductive[dev_raw].groupby(
                ["source_id", "developmental_stage", "source_context"]
            ):
                known = group.participant_id.map(lambda v: isinstance(v, str) and bool(v.strip()))
                donors = group[known].groupby("participant_id").support_ceiling.max().dropna()
                ceiling = donors.nlargest(2).iloc[-1] if len(donors) >= 2 else np.nan
                small = group[required.loc[group.index].eq(2)]
                reproductive.loc[small.index, "support_ceiling"] = (
                    small.support_ceiling.clip(upper=ceiling) if pd.notna(ceiling) else np.nan
                )
    receipt = _assess_enrichment_rna(
        reproductive, normals, compartment="reproductive", **comparison
    )
    receipt["supporting_reproductive_samples"] = receipt.pop("supporting_tumors")
    return receipt


#: Verified consortium groupings and integrated-atlas donor provenance rules for
#: CELLxGENE Census rare-cell replication (#715). Separate collections from the
#: same consortium or integrated atlases embedding primary-study donors cannot
#: fabricate independent multi-study replication.
_BAYLOR_EYE_COLLECTIONS = frozenset(
    {
        "05e3d0fc-c9dd-4f14-9163-2b242b3bb5c2",
        "0cbf8ef8-87bd-4b51-8521-ec3f68183e11",
        "0f7d022a-46c7-4e64-be4c-e34adbb78089",
        "48c15b0c-6039-4e0f-9668-b6b3c0b830ad",
        "4c6eaf5c-6d57-4c76-b1e9-60df8c655f1e",
    }
)
_SANES_EYE_COLLECTIONS = frozenset(
    {
        "63d03351-06be-478e-a0db-f7a653b6b19b",
        "7855daa4-3f34-4aae-b65a-87720c02e7cd",
    }
)
_ALLEN_REFERENCE_COLLECTIONS = frozenset(
    {
        "283d65eb-dd53-496d-adb7-7570c7caa443",
        "d17249d2-0e6e-4500-abb8-e6c93fa1ac6f",
    }
)
_ALLEN_LINKED_DONOR_COLLECTIONS = _ALLEN_REFERENCE_COLLECTIONS | {
    "1ca90a2d-2943-483d-b678-b809bf464c30"
}
_MICHIGAN_KIDNEY_COLLECTIONS = frozenset(
    {
        "4cbb929b-b03b-4aa8-a943-00f61dc22641",
        "a98b828a-622a-483a-80e0-15703678befd",
    }
)
_TEICHMANN_HEART_COLLECTIONS = frozenset(
    {
        "3116d060-0a8e-4767-99bb-e866badea1ed",
        "b52eb423-5d0d-4645-b217-e1c6d38b2e72",
    }
)
_HLCA_COLLECTION = "6f6d381a-7701-4781-935c-db10d30de293"
_ILD_LUNG_COLLECTION = "07e12576-b41b-4350-adfc-059bfc4328ea"
_MADISSOON_LUNG_COLLECTION = "4d74781b-8186-4c9a-b659-ff4dc4601d91"
_MADISSOON_DONORS = frozenset(
    {"296C", "325C", "328C", "343B", "356C", "362C", "367C", "368C", "390C"}
)
_SANES_DONOR_RE = re.compile(r"^(?:Hu\d{1,4}|Pt\d+)$")
_ALLEN_DONOR_RE = re.compile(r"^(?:H\d{2}\.\d{2}\.\d{3}|H200\.\d{4})$")
_ILD_DONOR_RE = re.compile(r"^(?:THD|VUHD)\d+")


def resolve_rare_cell_provenance(source_id: str, donor_id: str) -> tuple[str, str]:
    """Map a Census (collection_id, donor_id) pair to (study_group, linked_donor).

    Collections from the same consortium share one ``study_group``. Donors embedded
    in integrated atlases (such as Sanes eye donors in Chen's retinal atlas or ILD
    and Madissoon donors in HLCA) are attributed back to their original study group
    and biological donor identity so they cannot count as independent replication.
    """
    stripped_sanes = re.sub(r"^sanes(?:2022)?_", "", donor_id)
    if source_id in _SANES_EYE_COLLECTIONS or (
        source_id in _BAYLOR_EYE_COLLECTIONS and _SANES_DONOR_RE.fullmatch(stripped_sanes)
    ):
        return "sanes_eye_atlas", f"sanes_eye_atlas:{stripped_sanes}"
    if source_id in _BAYLOR_EYE_COLLECTIONS:
        norm = (
            "Atlanta_" + donor_id[: -len("_Atlanta")] if donor_id.endswith("_Atlanta") else donor_id
        )
        return "baylor_eye_atlas", f"baylor_eye_atlas:{norm}"
    if source_id in _ALLEN_LINKED_DONOR_COLLECTIONS:
        group = "allen_reference_brain" if source_id in _ALLEN_REFERENCE_COLLECTIONS else source_id
        if _ALLEN_DONOR_RE.fullmatch(donor_id):
            return group, f"Allen:{donor_id}"
        return group, f"{group}:{donor_id}"
    if source_id == _HLCA_COLLECTION and "483747" in donor_id:
        suffix = donor_id.split("483747", 1)[1]
        if _ILD_DONOR_RE.match(suffix):
            return _ILD_LUNG_COLLECTION, f"{_ILD_LUNG_COLLECTION}:{suffix}"
        if suffix in _MADISSOON_DONORS:
            return _MADISSOON_LUNG_COLLECTION, f"{_MADISSOON_LUNG_COLLECTION}:{suffix}"
    if source_id in _MICHIGAN_KIDNEY_COLLECTIONS:
        return "michigan_kidney", f"michigan_kidney:{donor_id}"
    if source_id in _TEICHMANN_HEART_COLLECTIONS:
        return "teichmann_heart", f"teichmann_heart:{donor_id}"
    return source_id, f"{source_id}:{donor_id}"


def assess_rare_cell_rna(
    observations: pd.DataFrame,
    *,
    mapping_risk: bool,
    confirmed_tissues: set[str],
    literature_tissues: frozenset[str] | set[str] = frozenset(),
    provenance_resolver: Callable[[str, str], tuple[str, str]] | None = None,
    detection_pct: float = RARE_CELL_DETECTION_PCT,
    min_cells: int = RARE_CELL_MIN_CELLS,
    replicate_studies: int = RARE_CELL_REPLICATE_STUDIES,
    replicate_donors: int = RARE_CELL_REPLICATE_DONORS,
    single_study_pct: float = RARE_CELL_SINGLE_STUDY_PCT,
    protected_factor: float = RARE_CELL_PROTECTED_FACTOR,
    policy_id: str = POLICY_ID,
) -> dict:
    """Grade sparse normal-cell RNA for one gene from donor-resolved molecule counts.

    Each row is one adult donor in one named cell population of primary normal
    tissue: ``gene_id, source_id, donor_id, tissue, cell_type, tier, n_cells,
    n_positive, n_multi``. ``source_id`` identifies an independent study and
    ``tissue`` the organ. ``n_multi`` counts cells with at least
    ``RARE_CELL_MULTI_MOLECULES`` deduplicated molecules; supply UMI counts only.

    A signal needs multi-molecule cells in at least 1% of a donor population.
    Single-molecule detection is
    reported and never graded: one mis-assigned read per cell is what a paralog
    or overlapping gene produces. ``mapping_risk`` says the reference makes such
    mis-assignment possible for this gene; ``confirmed_tissues`` lists organs with
    orthogonal bulk-RNA support. A signal is a multi-molecule frequency seen in
    two independent studies of the organ, or in at least 5% of one donor's cells.
    Two studies replicate it when both find it in the same cell type, or when at
    least ``RARE_CELL_REPLICATE_DONORS`` donors carry it.
    It is ``established`` when replicated at a locus without mapping risk, or
    when bulk RNA confirms it. Strong unresolved signals require review; weak or
    inconsistent signals are dismissed with their reason.
    ``literature_tissues`` lists organs where a reviewed publication reports the
    gene by a gene-specific assay. There, a second assay already vouches for the
    locus, so 1% detection in one donor is enough, single molecules included.
    A reference mapping flag is not evidence that the observed reads are artifacts.
    """
    columns = {
        "gene_id",
        "source_id",
        "donor_id",
        "tissue",
        "cell_type",
        "tier",
        "n_cells",
        "n_positive",
        "n_multi",
    }
    _require_columns(observations, columns)
    if not isinstance(mapping_risk, (bool, np.bool_)):
        raise ValueError("mapping_risk requires an explicit boolean")
    detection_pct = finite_number(
        detection_pct, "detection_pct", minimum=0.0, maximum=100.0, strict_minimum=True
    )
    single_study_pct = finite_number(
        single_study_pct, "single_study_pct", minimum=0.0, maximum=100.0, strict_minimum=True
    )
    protected_factor = finite_number(
        protected_factor, "protected_factor", minimum=0.0, strict_minimum=True
    )
    min_cells = whole_number(min_cells, "min_cells", minimum=1)
    replicate_studies = whole_number(replicate_studies, "replicate_studies", minimum=1)
    replicate_donors = whole_number(replicate_donors, "replicate_donors", minimum=1)
    d = observations.copy()
    # A missing gene_id must not let rows from different genes pool as one identity.
    if d.gene_id.isna().any() or d.gene_id.nunique(dropna=False) > 1:
        raise ValueError("Assess one gene at a time; never add frequencies across paralogs")
    if not d.tier.isin(["vital", "protected"]).all():
        raise ValueError("Rare-cell tiers must be vital or protected")
    for field in ("source_id", "donor_id", "tissue", "cell_type"):
        if not d[field].map(lambda v: isinstance(v, str) and bool(v.strip())).all():
            raise ValueError(f"Every observation requires {field}")
    if d.duplicated(["source_id", "donor_id", "tissue", "cell_type"]).any():
        raise ValueError("One row per donor and cell population")
    counts = d[["n_cells", "n_positive", "n_multi"]].apply(pd.to_numeric, errors="raise")
    count_values = counts.to_numpy(dtype=float)
    if (
        counts.isna().any().any()
        or not np.isfinite(count_values).all()
        or (count_values != np.floor(count_values)).any()
        or (counts < 0).any().any()
        or (counts.n_multi > counts.n_positive).any()
        or (counts.n_positive > counts.n_cells).any()
    ):
        raise ValueError(
            "Counts must be whole numbers satisfying 0 <= n_multi <= n_positive <= n_cells"
        )
    d[["n_cells", "n_positive", "n_multi"]] = counts
    receipt = {
        "policy_id": policy_id,
        "gene_id": d.gene_id.iloc[0] if len(d) else None,
        "status": "unassessed",
        "tier": "",
        "action": "none",
        "mapping_risk": bool(mapping_risk),
        "assessable_donor_populations": 0,
        "max_detection_pct": None,
        "max_multi_molecule_pct": None,
        "findings": [],
    }
    # A donor population too small to reach min_cells at detection_pct cannot be assessed.
    floor = float(min_cells) * 100.0 / float(detection_pct)
    d = d[d.n_cells.ge(floor)].copy()
    if d.empty:
        return receipt
    d["detection_pct"] = 100 * d.n_positive / d.n_cells
    d["multi_molecule_pct"] = 100 * d.n_multi / d.n_cells
    d["detected"] = d.n_positive.ge(min_cells) & d.detection_pct.ge(detection_pct)
    factor = d.tier.map({"vital": 1.0, "protected": float(protected_factor)})
    enough = d.n_multi.ge(min_cells)
    d["multi_molecule"] = enough & d.multi_molecule_pct.ge(float(detection_pct) * factor)
    d["frequent"] = enough & d.multi_molecule_pct.ge(float(single_study_pct) * factor)
    resolver = resolve_rare_cell_provenance if provenance_resolver is None else provenance_resolver
    resolved = [resolver(s, did) for s, did in zip(d.source_id, d.donor_id)]
    d["study_group"] = [r[0] for r in resolved]
    d["donor"] = [r[1] for r in resolved]
    findings = []
    for (tier, tissue), group in d.groupby(["tier", "tissue"], sort=True):
        multi = group[group.multi_molecule]
        two_studies = multi.study_group.nunique() >= replicate_studies
        # Two lone donors in different cell types share only the organ label.
        concordance = multi.groupby("cell_type")[["study_group", "donor"]].nunique()
        same_cell = concordance.study_group.ge(replicate_studies) & concordance.donor.ge(2)
        replicated = two_studies and (multi.donor.nunique() >= replicate_donors or same_cell.any())
        published = tissue in literature_tissues and group.detected.any()
        if not two_studies and not group.frequent.any() and not published:
            continue
        confirmed = tissue in confirmed_tissues
        if published:
            status, basis = "established", "detection confirmed by a published gene-specific assay"
        elif replicated and not mapping_risk:
            status, basis = "established", "replicated signal at a locus without mapping risk"
        elif confirmed:
            status, basis = "established", "signal confirmed by bulk RNA"
        elif replicated or group.frequent.any():
            status = "unresolved"
            basis = (
                (
                    "replicated normal-cell signal with unresolved locus attribution"
                    if replicated
                    else "frequent single-study normal-cell signal with unresolved locus attribution"
                )
                if mapping_risk
                else "frequent single-study normal-cell signal needs independent confirmation"
            )
        elif mapping_risk:
            status, basis = (
                "dismissed",
                "insufficient concordant signal; locus attribution uncertain",
            )
        elif two_studies:
            status, basis = (
                "dismissed",
                "insufficient independent donor and cell-type concordance; no bulk RNA",
            )
        else:
            status, basis = "dismissed", "one study only; no bulk RNA"
        ranked = multi if len(multi) else group[group.detected]
        top = ranked.sort_values(["multi_molecule_pct", "detection_pct"], ascending=False).iloc[0]
        findings.append(
            {
                "status": status,
                "basis": basis,
                "tier": tier,
                "tissue": tissue,
                "replicated": replicated,
                "orthogonal_confirmation": confirmed,
                "published_confirmation": published,
                "studies_multi_molecule": int(multi.study_group.nunique()),
                "collections_multi_molecule": int(multi.source_id.nunique()),
                "donors_multi_molecule": int(multi.donor.nunique()),
                "studies_detected": int(group.loc[group.detected, "study_group"].nunique()),
                "donors_detected": int(group.loc[group.detected, "donor"].nunique()),
                "donors_assessed": int(group.donor.nunique()),
                "cell_types_multi_molecule": int(multi.cell_type.nunique()),
                "top_cell_type": top.cell_type,
                "top_donor": top.donor,
                "top_n_cells": int(top.n_cells),
                "top_n_positive": int(top.n_positive),
                "top_n_multi": int(top.n_multi),
                "top_detection_pct": float(top.detection_pct),
                "top_multi_molecule_pct": float(top.multi_molecule_pct),
            }
        )
    rank = {"established": 0, "unresolved": 1, "dismissed": 2}
    findings.sort(
        key=lambda f: (
            rank[str(f["status"])],
            not bool(f["replicated"]),
            -float(f["top_multi_molecule_pct"]),
        )
    )
    receipt["assessable_donor_populations"] = len(d)
    receipt["max_detection_pct"] = float(d.detection_pct.max())
    receipt["max_multi_molecule_pct"] = float(d.multi_molecule_pct.max())
    receipt["findings"] = findings
    receipt["status"] = findings[0]["status"] if findings else "below_screen"
    receipt["tier"] = findings[0]["tier"] if findings else ""
    receipt["action"] = {"established": "unsafe", "unresolved": "review"}.get(
        receipt["status"], "none"
    )
    return deepcopy(receipt)
