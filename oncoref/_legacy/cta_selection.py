"""Released CTA/oncofetal candidate decisions with explicit species coverage.

This API retains the 1.36.0 catalog's selection policy. The rebuilt set-based
research catalog is exposed by :mod:`oncoref.target_selection`.

``results``, ``coverage`` and ``sources`` use the same contract for human, dog
and mouse. ``audit`` adds source-list accounting and measured decision contexts.
Human rows describe proteins: identical selected reference sequences collapsed. Native
nonhuman nominations remain unassigned/unassessed until their reference identities,
measurement scales and required panels support a species-specific policy.
Human expression, antibody grades and clinical outcomes never transfer through
orthology. The historical nomination/evidence APIs remain separately accessible.

Safety and CTA identity are separate assessments. Only normal-tissue or applicable
clinical safety evidence supplies Unsafe; failing cancer/reproductive admission
does not. Cancer presence requires positive (>0) native TPM/pTPM in one measured tumor sample or reviewed reliable tumor protein.
Reproductive is the umbrella for reproductive, placental, extraembryonic, embryonic
and fetal contexts; its measured branches have positive-expression rules. Required
coverage requires the combined bulk panel for every member locus; the separate
GTEx core and cell panels disclose their own coverage.
Neither presence check imposes a normal-expression ratio. Whole-profile
diffuseness is an active adult/placental identity gate. A qualifying reproductive
profile that fails concentration can establish Other:Diffuse, never Unsafe; developmental concentration remains
explicitly unassessed without compatible measurements.

Reviewed TCR-T evidence can raise a protein-profile RNA ceiling by one ladder
step, capped at Enhanced-negative. The IHC grade is unchanged. This inference
retains exact peptide/HLA/product limitations and does not override protein or
clinical-injury exclusions. See :mod:`oncoref.tcr_trials` for cohorts and events.
"""

from __future__ import annotations

import hashlib
import json
import sys as _sys
import warnings
from importlib.resources import files
from typing import Literal

import pandas as pd

from .. import cta_decision_flow
from ..species import Species, resolve_species
from .cta_contract import gates as gates
from .cta_selection_audit import audit as audit

_sys.modules["oncoref.cta_selection"] = _sys.modules[__name__]


Category = Literal["CTA", "Unsafe", "Other", "Neither"]
OtherSubtype = Literal[
    "Nonreproductive",
    "Reproductive",
    "Diffuse",
    "Held",
    "Contained",
    "Nested",
    "Translation",
    "Review",
    "Expression",
    "Sequence",
]
SpeciesLike = Species | str | int
CATEGORIES = ("CTA", "Unsafe", "Other")
OTHER_SUBTYPES = (
    "Nonreproductive",
    "Reproductive",
    "Diffuse",
    "Held",
    "Contained",
    "Nested",
    "Translation",
)
CANDIDATE_CATEGORIES = ("CTA",)
EVIDENCE_CATEGORIES = (
    "nomination",
    "reproductive_expression",
    "developmental_expression",
    "tumor_expression",
    "normal_bulk_rna",
    "normal_cell_rna",
    "immune_rna",
    "normal_protein",
    "clinical_safety",
    "translation_evidence",
)
RESULT_COLUMNS = (
    "taxon_id",
    "species",
    "entity_id",
    "entity_kind",
    "label",
    "gene_ids",
    "gene_identities",
    "identity_status",
    "reference_id",
    "category",
    "subtype",
    "classification",
    "assessment_status",
    "policy_id",
    "reasons",
    "evidence_flags",
    "clinical_product_ids",
    "source_snapshot_id",
)
JSON_COLUMNS = ("gene_ids", "gene_identities", "reasons", "evidence_flags", "clinical_product_ids")
EVIDENCE_FLAG_DESCRIPTIONS: dict[str, str] = {
    "antibody_concern": "HPA normal-tissue IHC antibody validation or reliability concern flagged for review.",
    "external_review_flag": "External normal-tissue protein or pathology review record exists for this protein group.",
    "low_normal_protein_flag": "Low normal-tissue protein detection observed (tolerated flag rather than exclusion).",
    "limited_protein_review_flag": "Normal-tissue protein coverage is partial or limited to selected organs.",
    "stem_progenitor_expression_flag": "Expression detected in normal stem or progenitor populations.",
    "reproductive_protein_association": "HPA reproductive-tissue protein support detected for member loci.",
    "reproductive_cell_association": "Direct reproductive germline or trophoblast cell-type RNA association.",
    "reproductive_cell_indirect_association": "Indirect sample-site reproductive-cell RNA association (does not override tissue-specificity gates).",
    "normal_induction_evidence": "Counterevidence of inducible expression in stimulated normal somatic cells.",
    "knowledge_normal_exclusion": "Reviewed literature normal-tissue production triggers safety exclusion.",
    "knowledge_normal_hold": "Reviewed literature normal-tissue finding triggers a review hold.",
    "knowledge_reproductive_support": "Reviewed literature reproductive-tissue support.",
    "tumor_restricted_rna_support": "Replicated tumor-restricted RNA expression support.",
    "reliable_tumor_protein": "Reliable tumor-tissue protein detection in HPA pathology.",
    "clinical_safety_data_available": (
        "Reviewed human TCR-T clinical safety experience exists (see clinical_product_ids). "
        "Clinical safety evidence belongs to the tested peptide, HLA allele, receptor, and regimen; "
        "tested-epitope limits apply and do not generalize automatically to untested epitopes or isoforms."
    ),
    "clinical_safety_rna_ceiling_relaxed": (
        "Normal-tissue RNA safety ceiling was relaxed by one IHC step based on reviewed clinical "
        "TCR-T safety data (see clinical_product_ids) and was needed to clear the unrelaxed baseline "
        "ceiling; tested peptide, HLA, and receptor scope limits apply."
    ),
    "adult_specificity_unassessed": (
        "Adult/placental tissue specificity (HPA diffuseness N/(N+R)) could not be computed "
        "because the matched HPA reference value was zero or missing."
    ),
    "developmental_specificity_unassessed": (
        "Protein group relied on embryonic/fetal developmental association without a concentrated "
        "adult reproductive profile; developmental tissue specificity (N/(N+R)) is unassessed "
        "because no matched-scale HPA developmental panel exists."
    ),
}


def _metadata() -> dict:
    """Read the packaged release receipt without network or mutable defaults."""
    metadata = json.loads(files("oncoref").joinpath("data/cta-selection.json").read_text())
    if metadata.get("schema") != "oncoref.cta-selection" or metadata.get("schema_version") != 1:
        raise ValueError("Unsupported CTA selection metadata schema")
    return metadata


def _checked_table(name: str) -> pd.DataFrame:
    from pathlib import Path

    from .. import data_manifest, reference_data

    stem = data_manifest._stem_for_data_file(name)
    if stem in data_manifest.EXTERNALIZED_ORIGINATED:
        path = reference_data.bundled_or_managed_path(stem)
    else:
        path = Path(__file__).resolve().parents[1] / "data" / name
    expected = _metadata()["data_sha256"][name]
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError(f"CTA selection artifact checksum mismatch: {name}")
    with path.open("rb") as handle:
        return pd.read_csv(
            handle,
            compression="gzip" if name.endswith(".gz") else None,
            keep_default_na=False,
            low_memory=False,
        )


def _native_nominations(species: Species) -> pd.DataFrame:
    """Expose native candidates and unknowns without synthesizing protein groups."""
    from ..species_antigens import cta_snapshot

    rows = []
    for candidate in cta_snapshot(species).candidates():
        mapping = candidate["mapping"]
        identities = tuple(
            {
                "gene_id": target["id"],
                "symbol": target["symbol"],
                "namespace": mapping["gene_namespace"],
                "historical_gene_ids": None,
                "alternate_gene_ids": None,
                "synonyms": None,
                "identity_status": mapping["status"],
                "history_status": "not_curated",
            }
            for target in mapping["targets"]
        )
        rows.append(
            {
                "taxon_id": species.taxon_id,
                "species": species.name,
                "entity_id": f"nomination:{species.taxon_id}:{candidate['id']}",
                "entity_kind": "native_nomination",
                "label": candidate["label"],
                "gene_ids": tuple(candidate["gene_ids"]),
                "gene_identities": identities,
                "identity_status": "resolved"
                if mapping["status"] == "unique" and mapping["complete"]
                else mapping["status"],
                "reference_id": mapping["reference_id"],
                "category": None,
                "subtype": None,
                "classification": "Unassessed",
                "assessment_status": "unassessed",
                "policy_id": None,
                "reasons": (
                    "species_selection_policy_unavailable",
                    *candidate["evidence_coverage"]["missing"],
                ),
                "evidence_flags": (f"native_evidence_{candidate['evidence_status']}",),
                "clinical_product_ids": (),
                "source_snapshot_id": candidate["snapshot_id"],
            }
        )
    return pd.DataFrame(rows, columns=RESULT_COLUMNS)


def results(
    *,
    species: SpeciesLike = "human",
    category: Category | None = None,
    subtype: OtherSubtype | None = None,
    _warn: bool = True,
) -> pd.DataFrame:
    """Return detached current decisions in the common species-scoped schema.

    CTA means every gate of the named research policy passes. Unsafe denotes
    exclusion evidence under that policy, not demonstrated toxicity. Other
    contains assessed noncandidates and held/incomplete cases. Inspect
    ``assessment_status`` independently of subtype; even a Nonreproductive
    record can have incomplete normal evidence. Abundance, tumor support and adult Disposable expression are
    independent attributes in ``profiles()``. A null
    category denotes unassigned evidence; ``assessment_status`` explains why.
    ``entity_kind`` prevents comparing human protein groups with unresolved
    nonhuman assay/family nominations. Tuple-valued identity fields retain every
    supported alternative. No download, orthology inference or zero filling occurs.

    Cancer presence and reproductive/developmental association are separate from
    safety. All must pass for CTA admission. Neither presence check compares with
    a normal-tissue maximum. The complete HPA adult/placental concentration gate
    blocks that route above 10%; supported lineage cells and localized indirect
    cells provide positive association without overriding it. Normal induction
    counterevidence can invalidate indirect-only support. Reviewed normal production separately supplies safety exclusion or a hold. Reviewed reproductive protein supplies presence only. Supported developmental evidence remains an
    independent route with concentration explicitly unassessed.
    """
    if _warn:
        from ..legacy import warn_legacy_api_access

        warn_legacy_api_access(
            "oncoref.cta_selection.results",
            replacement="oncoref.antigens.table(..., species=...)",
            stacklevel=2,
        )
    selected = resolve_species(species)
    if category == "Neither":
        warnings.warn(
            "category='Neither' is deprecated; use 'Other'. Returned rows use Other.",
            DeprecationWarning,
            stacklevel=2,
        )
        category = "Other"
    if category is not None and category not in CATEGORIES:
        raise ValueError(f"Unknown category {category!r}; choose from {CATEGORIES}")
    known_subtypes = (*OTHER_SUBTYPES, *cta_decision_flow.OTHER_SUBTYPES)
    if subtype is not None and (subtype not in known_subtypes or category not in {None, "Other"}):
        raise ValueError(f"Unknown or incompatible Other subtype {subtype!r}")
    if selected.taxon_id == 9606:
        frame = _checked_table("cta-selection-human.csv.gz")
        frame["category"] = frame.category.replace("", pd.NA)
        frame["subtype"] = frame.subtype.replace("", pd.NA)
        for column in JSON_COLUMNS:
            frame[column] = frame[column].map(lambda value: tuple(json.loads(value)))
    else:
        frame = _native_nominations(selected)
    if tuple(frame.columns) != RESULT_COLUMNS or not frame.taxon_id.eq(selected.taxon_id).all():
        raise ValueError("CTA result schema or species mismatch")
    if not (frame.category.isna() | frame.category.isin(CATEGORIES)).all():
        raise ValueError("Unknown packaged CTA decision")
    other = frame.category.eq("Other").fillna(False)
    if (
        not frame.loc[other, "subtype"].isin(known_subtypes).all()
        or frame.loc[~other, "subtype"].notna().any()
    ):
        raise ValueError("Other requires a known subtype; other categories cannot have one")
    expected = frame.category.fillna("Unassessed").astype(str)
    expected.loc[other] = "Other:" + frame.loc[other, "subtype"]
    if not frame.classification.eq(expected).all():
        raise ValueError("Categorical classification does not match category and subtype")
    frame["taxon_id"] = frame.taxon_id.astype("int64")
    for column in RESULT_COLUMNS:
        if column not in (*JSON_COLUMNS, "taxon_id"):
            frame[column] = frame[column].astype("string")
    if category is not None:
        frame = frame.loc[frame.category.eq(category)]
    if subtype is not None:
        frame = frame.loc[frame.category.eq("Other") & frame.subtype.eq(subtype)]
    return frame.reset_index(drop=True)


def candidates(*, species: SpeciesLike = "human") -> pd.DataFrame:
    """Return CTA candidates; replicated tumor evidence alone is a profile attribute.

    This is a research screening set, not a clinical safety assertion or an
    exact-peptide clearance. Existing ``results(category='CTA')`` keeps its scope.
    """
    frame = results(species=species)
    return frame.loc[frame.category.isin(CANDIDATE_CATEGORIES)].reset_index(drop=True)


def decisions(*, category: Category | None = None, subtype: str | None = None) -> pd.DataFrame:
    """All assessed human proteins under the uniform CTA / Other / Unsafe flow.

    Other has exactly three subcategories: Review, Expression and Sequence.
    Every detailed reason and member gene is retained. ``source_classification``
    preserves the released label; ``results()`` remains the raw release accessor.
    Experimental protein detection and paper coverage are annotations, not extra
    classes. This view does not apply pending curation or alter the release.
    """
    if category is not None and category not in cta_decision_flow.CATEGORIES:
        raise ValueError("Choose CTA, Other or Unsafe")
    if subtype is not None and (
        subtype not in cta_decision_flow.OTHER_SUBTYPES or category not in {None, "Other"}
    ):
        raise ValueError("Other subcategories are Review, Expression and Sequence")
    frame = cta_decision_flow.apply(results(species="human"))
    if category is not None:
        frame = frame[frame.category.eq(category)]
    if subtype is not None:
        frame = frame[frame.subtype.eq(subtype)]
    return frame.reset_index(drop=True)


def profiles(*, species: SpeciesLike = "human") -> pd.DataFrame:
    """Return current decisions with separate native-unit evidence attributes.

    Tumor support, adult normal abundance, reproductive evidence and Disposable
    expression are independent columns, not mutually exclusive classes. Adult
    Disposable-only means positive permitted adult expression with other measured
    adult contexts below the descriptive floor and no detected protein there.
    Fetal/placental expression is reported independently and never changes this
    adult pattern. Tissue permission itself is defined by ``normal_tissues``.

    Normal maxima cover the screened Vital/Protected/Manageable compartments;
    permitted expression is a separate attribute. These are source-specific
    supported summaries, not necessarily the highest raw donor. TPM, nTPM and
    CP10K are never pooled. Developmental maximum
    is a reported lineage mean, not an individual-cell maximum. Missing numerical
    and nonhuman evidence remains missing. No profile flag overrides a decision.

    ``rare_cell_*`` columns report the existing brain/spinal-cord/heart/lung
    rare-cell panel. ``rare_cell_flag`` marks at least 1% detection in a Vital
    population; ``rare_cell_hold`` marks qualifying Protected expression.
    ``rare_cell_max_pct`` and ``rare_cell_type`` describe the highest Vital
    observation. Detection frequency is not abundance. Missing panel coverage
    is not tolerability evidence. See ``rare_cell_screen()`` for supporting rows.
    ``unsafe_sequence_overlap_pct`` is the percentage of a protein's 9-mers that also
    occur in an Unsafe protein; at 95% or more a would-be CTA is ``Other:Contained``.
    It is missing for Unsafe proteins, which lie inside the Unsafe set by definition.
    ``translation_qualified`` checks the selected primary-locus reference sequence;
    its reasons, policy and sequence hashes remain separate from normal evidence.
    Qualification is annotation-based admission, not experimental translation proof.
    All candidate records enter classification. ``translation_support_eligible``
    records the former coding/established-ncORF entry rule; its reasons remain
    visible even when normal evidence independently establishes Unsafe.
    ``preliminary_tumor_restriction_profile`` describes a numerical RNA/protein
    screen only. ``tumor_restriction_status`` applies the independent exclusions,
    evidence holds and translation review before any restriction claim. A low
    routine-panel maximum cannot negate localized normal protein production.
    ``adult_normal_protein_detected`` covers the profile's measurement inputs;
    separate curated normal-cell findings can establish production even when
    that flag is false. Consult findings and the final classification together.
    """
    selected = resolve_species(species)
    result = results(species=selected)
    columns = [
        "entity_id",
        "tumor_max_tpm",
        "tumor_max_ptpm",
        "tumor_samples_ge10",
        "replicated_tumor_rna",
        "reliable_tumor_protein",
        "cancer_evidence",
        "preliminary_tumor_restriction_profile",
        "tumor_restriction_status",
        "normal_max_ntpm",
        "normal_max_tpm",
        "normal_max_cp10k",
        "adult_rna_below_floor",
        "unconfirmed_normal_signal",
        "adult_normal_protein_detected",
        "adult_disposable_expression",
        "adult_disposable_only",
        "reproductive_max_ntpm",
        "reproductive_evidence",
        "developmental_lineage_max_tpm",
        "developmental_measured",
        "rare_cell_screened",
        "rare_cell_flag",
        "rare_cell_hold",
        "rare_cell_max_pct",
        "rare_cell_type",
        "unsafe_sequence_overlap_pct",
        "translation_qualified",
        "translation_support_eligible",
        "translation_support_reasons",
        "translation_qualification_reasons",
        "translation_qualification_policy",
        "representative_sequence_sha256s",
        "representative_selection_policy",
        "representative_selection_approved",
        "representative_selection_reasons",
        "representative_candidate_sha256s",
        "representative_evidence_ids",
        "representative_transcripts",
    ]
    if selected.taxon_id == 9606:
        evidence = _checked_table("cta-selection-profiles-human.csv.gz")
        if list(evidence) != columns or not evidence.entity_id.is_unique:
            raise ValueError("Invalid protein evidence profile schema")
        if set(evidence.entity_id) != set(result.entity_id):
            raise ValueError("Protein profiles do not cover the current selection")
        for column in columns[1:]:
            if column in {
                "representative_sequence_sha256s",
                "representative_candidate_sha256s",
                "representative_evidence_ids",
                "representative_transcripts",
            }:
                evidence[column] = evidence[column].map(lambda value: tuple(json.loads(value)))
            elif column in {
                "rare_cell_type",
                "translation_qualification_reasons",
                "translation_qualification_policy",
                "translation_support_reasons",
                "tumor_restriction_status",
                "representative_selection_policy",
                "representative_selection_reasons",
            }:
                series = evidence[column].astype("string")
                evidence[column] = series.mask(series.eq(""), pd.NA)
            elif (
                column.endswith(("_tpm", "_ntpm", "_ptpm", "_cp10k", "_pct"))
                or column == "tumor_samples_ge10"
            ):
                evidence[column] = pd.to_numeric(evidence[column], errors="coerce")
            else:
                if not evidence[column].isin([True, False]).all():
                    raise ValueError("Protein evidence flags require explicit booleans")
                evidence[column] = evidence[column].astype("boolean")
    else:
        evidence = pd.DataFrame({"entity_id": result.entity_id})
        for column in columns[1:]:
            evidence[column] = pd.NA
    return result.merge(evidence, on="entity_id", validate="one_to_one")


def rare_cell_screen() -> pd.DataFrame:
    """Return the checksummed rare vital-tissue cell screen for every gene.

    Up to three rows per gene: the brain, spinal cord, heart or lung alveolar, endothelial and airway basal cell
    types (at least 3,000 cells and 10 expressing) with the highest fraction of
    expressing cells. ``flagged`` is True at 1% or more, which makes the protein
    Unsafe. Values are detection frequencies, not abundance, and can include ambient
    RNA, doublets and paralog multimapping; samples cannot be restricted to adults,
    so developmental cell types are removed by name. ``review_status`` stays
    ``screen_unreviewed`` for this automated screen.
    """
    frame = _checked_table("cta-rare-cell-screen.csv.gz")
    for column in ("n_expressing", "n_cells", "pct_expressing", "mean_expr_log"):
        frame[column] = pd.to_numeric(frame[column], errors="raise")
    if frame.flagged.dtype != bool:
        raise ValueError("Rare-cell screen flags require explicit booleans")
    return frame


def sequence_dispositions(*, species: SpeciesLike = "human") -> pd.DataFrame:
    """Return current screening roles for direct targets and sequence overlap.

    Assessed, identity-resolved CTA is a direct-target candidate. Unsafe
    contributes to an exclusion background. Incomplete or held assessments
    require review, including Other rows with a non-Held subtype. Only assessed,
    identity-resolved Other contributes no exclusion under this screening policy.
    These are protein-level research roles, not epitope/HLA clearance. They do
    not modify the independently versioned legacy exact-protein backgrounds or
    cover every alternative isoform. IDs, reasons and the policy receipt remain
    attached so downstream code can choose an explicit review policy.
    """
    from .cta_contract import sequence_roles

    return sequence_roles(results(species=species))


def _species_policy(selected: Species) -> dict:
    policy = dict(_metadata()["species"][selected.name])
    if selected.taxon_id != 9606:
        from ..species_antigens import cta_snapshot

        policy["reference"] = cta_snapshot(selected).as_dict()["references"][0]["identity"]
    return policy


def contract(*, species: SpeciesLike = "human") -> dict:
    """Describe decisions and consumer roles with explicit policy/reference identity."""
    from .cta_contract import contract as definitions

    selected = resolve_species(species)
    policy = _species_policy(selected)
    return definitions() | {
        "taxon_id": selected.taxon_id,
        "species": selected.name,
        "selection_policy_id": policy["policy_id"],
        "selection_status": policy["selection_status"],
        "reference_id": policy["reference"]["reference_id"],
    }


def sources(*, species: SpeciesLike = "human", category: str | None = None) -> pd.DataFrame:
    """Common evidence categories with native units and actual integration status.

    A source may support multiple categories. ``used_in_selection`` differs from
    available matrices, metadata-only sources and literature-identified resources.
    Listing an atlas never establishes that its measurements have been ingested.
    """
    selected = resolve_species(species)
    if category is not None and category not in EVIDENCE_CATEGORIES:
        raise ValueError(f"Unknown evidence category {category!r}")
    frame = _checked_table("cta-selection-sources.csv")
    frame = frame.loc[frame.taxon_id.eq(selected.taxon_id)]
    if category is not None:
        frame = frame.loc[frame.evidence_category.eq(category)]
    return frame.reset_index(drop=True)


def coverage(*, species: SpeciesLike = "human", _warn: bool = True) -> dict:
    """Report the selection denominator, source categories and missing capabilities.

    Dog and mouse counts describe curated nominations only, not their genomes.
    Unavailable selection means no quantitative species policy. Source
    counts deduplicate source IDs within each evidence category, not donors.
    """
    if _warn:
        from ..legacy import warn_legacy_api_access

        warn_legacy_api_access(
            "oncoref.cta_selection.coverage",
            replacement="oncoref.antigens.summary(species=...)",
            stacklevel=2,
        )
    selected = resolve_species(species)
    policy = _species_policy(selected)
    frame = results(species=selected, _warn=False)
    inventory = sources(species=selected)
    categories = {}
    for name in EVIDENCE_CATEGORIES:
        part = inventory[inventory.evidence_category.eq(name)]
        categories[name] = {
            "used_sources": int(
                part.loc[part.status.eq("used_in_selection"), "source_id"].nunique()
            ),
            "available_sources": int(
                part.loc[
                    part.status.isin(
                        ["used_in_selection", "native_observations", "native_matrix", "annotation"]
                    ),
                    "source_id",
                ].nunique()
            ),
            "identified_sources": int(part.source_id.nunique()),
        }
    return {
        "taxon_id": selected.taxon_id,
        "species": selected.name,
        **policy,
        "entities": len(frame),
        "counts": {
            **{category: int(frame.category.eq(category).sum()) for category in CATEGORIES},
            "Unassigned": int(frame.category.isna().sum()),
        },
        "other_subtypes": frame.loc[frame.category.eq("Other"), "subtype"].value_counts().to_dict(),
        "evidence_categories": categories,
    }
