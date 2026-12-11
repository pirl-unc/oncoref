# Licensed under the Apache License, Version 2.0.
"""Parameterizable target-selection and tissue-safety criteria for OncoRef.

``AntigenCriteria`` gathers every numerical threshold, tissue-set rule, and
route-admission heuristic used by :func:`oncoref.antigens.evaluate` and
:func:`oncoref.species_target_selection.evaluate_species_catalog` into one immutable,
serializable dataclass.

- The default criteria reproduce the released OncoRef policy identically.
- Any non-default threshold or tissue-set override produces a deterministic
  ``fingerprint()`` and custom ``policy_id_for(...)`` so altered evaluations never
  masquerade as the released catalog.
"""

from __future__ import annotations

import hashlib
import json
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, replace
from typing import Any

from . import target_selection


def normalize_tissue_name(name: str) -> str:
    """Normalize a tissue/compartment label for case- and separator-insensitive matching."""
    return " ".join(str(name or "").strip().casefold().replace("_", " ").replace("-", " ").split())


def _freeze_tissue_set(values: Iterable[str] | None) -> frozenset[str] | None:
    if values is None:
        return None
    if isinstance(values, str):
        values = (values,)
    cleaned = frozenset(n for v in values if (n := normalize_tissue_name(v)))
    return cleaned


def _freeze_tissue_limits(
    values: Mapping[str, float] | Iterable[tuple[str, float]] | None,
) -> tuple[tuple[str, float], ...]:
    if values is None:
        return ()
    pairs: list[tuple[str, float]] = (
        [(str(k), float(v)) for k, v in values.items()]
        if isinstance(values, Mapping)
        else [(str(k), float(v)) for k, v in values]
    )
    normalized: dict[str, float] = {}
    for raw_k, val in pairs:
        key = normalize_tissue_name(raw_k)
        if not key:
            raise ValueError(f"tissue_max_tpm contains an empty tissue name: {raw_k!r}")
        if val < 0:
            raise ValueError(f"tissue_max_tpm[{raw_k!r}] must be >= 0, got {val!r}")
        normalized[key] = val
    return tuple(sorted(normalized.items()))


@dataclass(frozen=True)
class AntigenCriteria:
    """Immutable model of tissue-safety, tissue-set, and specificity criteria.

    Parameters
    ----------
    enrichment_fold
        Symmetric fold-enrichment multiplier over ``H0 = max(N, D, detection_floor)``
        applied to both cancer (CA) and reproductive/developmental (RA) routes unless
        overridden by ``cancer_enrichment_fold`` or ``reproductive_enrichment_fold``.
    cancer_enrichment_fold
        Optional cancer-only fold multiplier. Defaults to ``enrichment_fold``.
    reproductive_enrichment_fold
        Optional reproductive/developmental-only fold multiplier. Defaults to
        ``enrichment_fold``.
    detection_floor
        Minimum denominator floor ``H0`` in the comparison panel's native linear unit.
    min_tumor_samples
        Minimum number of qualifying *in vivo* tumor samples required for ``CA``.
    min_tumor_patients
        Minimum number of independent identified tumor patients required for ``CA``.
        Default ``0`` (sample-level qualification); set to ``2`` to require >= 2
        distinct identified patients.
    normal_max_tpm
        Optional global hard ceiling on peak non-disposable bulk somatic normal
        expression (native TPM). ``None`` (default) relies on the tiered somatic
        safety gates; setting e.g. ``1.0`` or ``0.5`` marks any protein exceeding
        that bulk somatic ceiling as ``Unsafe``.
    disposable_max_tpm
        Upper expression limit for Disposable tissues (hair follicle, cutaneous
        melanocyte, gallbladder, tonsil, appendix) on both native TPM and HPA nTPM scales.
    sequence_overlap_unsafe_pct
        Minimum percentage of a candidate's 9-mers contained in ``Unsafe`` proteins
        that triggers ``Other:Sequence``.
    reproductive_tissues
        Optional set of reproductive/developmental compartments allowed to qualify
        ``RA`` / ``CTA`` (e.g. ``{"testis", "ovary", "embryo", "placenta"}`` to
        restrict strictly to core germline/embryo/placenta and exclude adult
        accessory organs). ``None`` uses all species reproductive/developmental
        compartments.
    protected_tissues
        Additional tissues or compartments strictly guarded against expression
        (e.g. ``{"placenta", "fetal_tooth"}`` or ``{"ovary", "uterus"}``). Proteins
        expressed in a protected tissue above its threshold are marked ``Unsafe``.
    disposable_tissues
        Optional set of tissues treated as Disposable (allowed up to
        ``disposable_max_tpm`` rather than strict somatic exclusion) when evaluating
        multi-tissue normal panels. ``None`` uses the species' default Disposable tier.
    exempt_tissues
        Tissues exempted from somatic safety gating when evaluating multi-tissue
        normal panels or tissue-scoped gates (useful for lineage-restricted non-CTA
        target exploration).
    tissue_max_tpm
        Optional per-tissue bulk TPM limits (mapping tissue name -> max TPM, e.g.
        ``{"heart": 0.5, "brain": 0.5, "prostate": 2.0}``). Checked against both
        normal tissue contexts and host-exposure compartments.
    rare_cell_detection_pct
        Minimum % of ``>= rare_cell_multi_molecules`` cells per donor/cell-type
        cluster for Vital rare-cell detection.
    rare_cell_min_cells
        Minimum measured cells in a donor × cell-type cluster to grade rare-cell RNA.
    rare_cell_multi_molecules
        Minimum UMIs per cell required for a positive multi-molecule cell.
    rare_cell_replicate_studies
        Minimum independent studies required for multi-study rare-cell replication.
    rare_cell_replicate_donors
        Minimum independent donors required for multi-donor replication.
    rare_cell_single_study_pct
        Single-study Vital rare-cell detection % threshold when un-replicated.
    rare_cell_protected_factor
        Multiplier applied to rare-cell detection % thresholds for Protected organs.
    allow_developmental_umi_cpm
        Whether explicitly cell-supported developmental 3'-UMI CPM observations may
        qualify ``RA`` on a separate unit-segregated track.
    dev_umi_min_detection_pct
        Minimum percentage of positive cells required for developmental UMI-CPM
        admission.
    dev_umi_min_replicates
        Minimum independent qualifying embryos/replicates (``n_replicates_at_10x``)
        required for developmental UMI-CPM admission.
    allow_protamine_diluted_germline_tf
        Whether documented protamine-diluted germline transcription factors may
        qualify ``RA`` below ``reproductive_enrichment_fold``.
    protamine_diluted_max_normal_tpm
        Maximum non-disposable somatic bulk TPM allowed for the protamine-diluted
        germline TF route.
    protamine_diluted_min_reproductive_tpm
        Minimum whole-testis native TPM required for the protamine-diluted germline
        TF route.
    """

    # Specificity & enrichment thresholds
    enrichment_fold: float = target_selection.ENRICHMENT_FOLD
    cancer_enrichment_fold: float | None = None
    reproductive_enrichment_fold: float | None = None
    detection_floor: float = target_selection.DETECTION_FLOOR
    min_tumor_samples: int = 1
    min_tumor_patients: int = 0

    # Normal-tissue safety limits
    normal_max_tpm: float | None = None
    disposable_max_tpm: float = target_selection.DISPOSABLE_CAP
    sequence_overlap_unsafe_pct: float = 95.0

    # Tissue-set configuration
    reproductive_tissues: frozenset[str] | None = None
    protected_tissues: frozenset[str] = frozenset()
    disposable_tissues: frozenset[str] | None = None
    exempt_tissues: frozenset[str] = frozenset()
    tissue_max_tpm: tuple[tuple[str, float], ...] = ()

    # Rare normal-cell safety heuristics
    rare_cell_detection_pct: float = target_selection.RARE_CELL_DETECTION_PCT
    rare_cell_min_cells: int = target_selection.RARE_CELL_MIN_CELLS
    rare_cell_multi_molecules: int = target_selection.RARE_CELL_MULTI_MOLECULES
    rare_cell_replicate_studies: int = target_selection.RARE_CELL_REPLICATE_STUDIES
    rare_cell_replicate_donors: int = target_selection.RARE_CELL_REPLICATE_DONORS
    rare_cell_single_study_pct: float = target_selection.RARE_CELL_SINGLE_STUDY_PCT
    rare_cell_protected_factor: float = target_selection.RARE_CELL_PROTECTED_FACTOR

    # Developmental UMI-CPM & protamine-diluted germline admission heuristics
    allow_developmental_umi_cpm: bool = True
    dev_umi_min_detection_pct: float = 10.0
    dev_umi_min_replicates: int = 1
    allow_protamine_diluted_germline_tf: bool = True
    protamine_diluted_max_normal_tpm: float = 0.10
    protamine_diluted_min_reproductive_tpm: float = 5.0

    def __post_init__(self) -> None:
        # Normalize tissue sets & per-tissue limits into immutable canonical forms
        object.__setattr__(
            self, "reproductive_tissues", _freeze_tissue_set(self.reproductive_tissues)
        )
        object.__setattr__(
            self, "protected_tissues", _freeze_tissue_set(self.protected_tissues) or frozenset()
        )
        object.__setattr__(self, "disposable_tissues", _freeze_tissue_set(self.disposable_tissues))
        object.__setattr__(
            self, "exempt_tissues", _freeze_tissue_set(self.exempt_tissues) or frozenset()
        )
        object.__setattr__(self, "tissue_max_tpm", _freeze_tissue_limits(self.tissue_max_tpm))

        if self.enrichment_fold <= 0:
            raise ValueError(f"enrichment_fold must be > 0, got {self.enrichment_fold!r}")
        if self.cancer_enrichment_fold is not None and self.cancer_enrichment_fold <= 0:
            raise ValueError(
                f"cancer_enrichment_fold must be > 0, got {self.cancer_enrichment_fold!r}"
            )
        if self.reproductive_enrichment_fold is not None and self.reproductive_enrichment_fold <= 0:
            raise ValueError(
                f"reproductive_enrichment_fold must be > 0, got {self.reproductive_enrichment_fold!r}"
            )
        if self.detection_floor <= 0:
            raise ValueError(f"detection_floor must be > 0, got {self.detection_floor!r}")
        if self.min_tumor_samples < 1:
            raise ValueError(f"min_tumor_samples must be >= 1, got {self.min_tumor_samples!r}")
        if self.min_tumor_patients < 0:
            raise ValueError(f"min_tumor_patients must be >= 0, got {self.min_tumor_patients!r}")
        if self.normal_max_tpm is not None and self.normal_max_tpm < 0:
            raise ValueError(f"normal_max_tpm must be >= 0, got {self.normal_max_tpm!r}")
        if self.disposable_max_tpm < 0:
            raise ValueError(f"disposable_max_tpm must be >= 0, got {self.disposable_max_tpm!r}")
        if not (0.0 < self.sequence_overlap_unsafe_pct <= 100.0):
            raise ValueError(
                f"sequence_overlap_unsafe_pct must be in (0, 100], got {self.sequence_overlap_unsafe_pct!r}"
            )
        if self.protected_tissues & self.exempt_tissues:
            overlap = sorted(self.protected_tissues & self.exempt_tissues)
            raise ValueError(f"Tissues cannot be both protected and exempt: {overlap}")
        if self.dev_umi_min_detection_pct <= 0 or self.dev_umi_min_detection_pct > 100.0:
            raise ValueError(
                f"dev_umi_min_detection_pct must be in (0, 100], got {self.dev_umi_min_detection_pct!r}"
            )
        if self.dev_umi_min_replicates < 1:
            raise ValueError(
                f"dev_umi_min_replicates must be >= 1, got {self.dev_umi_min_replicates!r}"
            )
        if self.rare_cell_min_cells < 1 or self.rare_cell_multi_molecules < 1:
            raise ValueError("rare_cell_min_cells and rare_cell_multi_molecules must be >= 1")
        if self.rare_cell_detection_pct <= 0 or self.rare_cell_single_study_pct <= 0:
            raise ValueError("rare_cell_detection_pct and rare_cell_single_study_pct must be > 0")
        if self.rare_cell_protected_factor <= 0:
            raise ValueError("rare_cell_protected_factor must be > 0")

    @property
    def effective_cancer_fold(self) -> float:
        return (
            float(self.cancer_enrichment_fold)
            if self.cancer_enrichment_fold is not None
            else float(self.enrichment_fold)
        )

    @property
    def effective_reproductive_fold(self) -> float:
        return (
            float(self.reproductive_enrichment_fold)
            if self.reproductive_enrichment_fold is not None
            else float(self.enrichment_fold)
        )

    @property
    def tissue_limits(self) -> dict[str, float]:
        """Return normalized ``tissue -> max_tpm`` dictionary."""
        return dict(self.tissue_max_tpm)

    def allows_reproductive_tissue(self, *names: str) -> bool:
        """Return True if any provided compartment/anatomical name is permitted for RA."""
        if self.reproductive_tissues is None:
            return True
        return any(
            normalize_tissue_name(n) in self.reproductive_tissues
            for n in names
            if n and str(n).strip()
        )

    def to_dict(self) -> dict[str, Any]:
        return {
            "enrichment_fold": float(self.enrichment_fold),
            "cancer_enrichment_fold": self.cancer_enrichment_fold,
            "reproductive_enrichment_fold": self.reproductive_enrichment_fold,
            "detection_floor": float(self.detection_floor),
            "min_tumor_samples": int(self.min_tumor_samples),
            "min_tumor_patients": int(self.min_tumor_patients),
            "normal_max_tpm": self.normal_max_tpm,
            "disposable_max_tpm": float(self.disposable_max_tpm),
            "sequence_overlap_unsafe_pct": float(self.sequence_overlap_unsafe_pct),
            "reproductive_tissues": (
                sorted(self.reproductive_tissues) if self.reproductive_tissues is not None else None
            ),
            "protected_tissues": sorted(self.protected_tissues),
            "disposable_tissues": (
                sorted(self.disposable_tissues) if self.disposable_tissues is not None else None
            ),
            "exempt_tissues": sorted(self.exempt_tissues),
            "tissue_max_tpm": dict(self.tissue_max_tpm),
            "rare_cell_detection_pct": float(self.rare_cell_detection_pct),
            "rare_cell_min_cells": int(self.rare_cell_min_cells),
            "rare_cell_multi_molecules": int(self.rare_cell_multi_molecules),
            "rare_cell_replicate_studies": int(self.rare_cell_replicate_studies),
            "rare_cell_replicate_donors": int(self.rare_cell_replicate_donors),
            "rare_cell_single_study_pct": float(self.rare_cell_single_study_pct),
            "rare_cell_protected_factor": float(self.rare_cell_protected_factor),
            "allow_developmental_umi_cpm": bool(self.allow_developmental_umi_cpm),
            "dev_umi_min_detection_pct": float(self.dev_umi_min_detection_pct),
            "dev_umi_min_replicates": int(self.dev_umi_min_replicates),
            "allow_protamine_diluted_germline_tf": bool(self.allow_protamine_diluted_germline_tf),
            "protamine_diluted_max_normal_tpm": float(self.protamine_diluted_max_normal_tpm),
            "protamine_diluted_min_reproductive_tpm": float(
                self.protamine_diluted_min_reproductive_tpm
            ),
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> AntigenCriteria:
        return cls(**dict(data))

    def with_overrides(self, **kwargs: Any) -> AntigenCriteria:
        return replace(self, **kwargs)

    def diff_from_default(self) -> dict[str, Any]:
        default_vals = DEFAULT_CRITERIA.to_dict()
        current_vals = self.to_dict()
        return {k: v for k, v in current_vals.items() if v != default_vals[k]}

    def is_default(self) -> bool:
        return not self.diff_from_default()

    def fingerprint(self) -> str:
        """Deterministic short SHA-256 fingerprint of non-default criteria overrides."""
        diff = self.diff_from_default()
        if not diff:
            return "default"
        payload = json.dumps(diff, sort_keys=True, separators=(",", ":")).encode("utf-8")
        return hashlib.sha256(payload).hexdigest()[:10]

    def policy_id_for(self, base_policy_id: str) -> str:
        """Return ``base_policy_id`` if default, else stamp a deterministic custom suffix."""
        if self.is_default():
            return base_policy_id
        return f"{base_policy_id}+custom.{self.fingerprint()}"


DEFAULT_CRITERIA = AntigenCriteria()


def default_criteria() -> AntigenCriteria:
    """Return the released default OncoRef :class:`AntigenCriteria`."""
    return DEFAULT_CRITERIA
