# Licensed under the Apache License, Version 2.0.
"""Parameterizable screening and safety-heuristic configuration for OncoRef.

``ScreeningConfig`` collects every numerical threshold and route-admission rule used by
:func:`oncoref.species_target_selection.evaluate_species_catalog` and
:func:`oncoref.antigens.screen` into one immutable, serializable dataclass.

- The default configuration reproduces the released OncoRef policy identically.
- Any non-default parameter produces a deterministic ``fingerprint()`` and custom
  ``policy_id_for(...)`` so altered evaluations never masquerade as the released catalog.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import asdict, dataclass, replace
from typing import Any

from . import target_selection


@dataclass(frozen=True)
class ScreeningConfig:
    """Immutable model of tissue-safety, specificity, and route-admission heuristics.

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
    disposable_cap
        Upper expression cap for Disposable tissues (skin/hair/adipose) on both native
        TPM and HPA nTPM scales.
    min_tumor_witnesses
        Minimum number of qualifying *in vivo* tumor witnesses (samples/patients) needed
        for ``CA`` qualification. Default ``1``; set to ``2`` to require replicated
        tumors at screening time.
    normal_max_tpm_cap
        Optional hard ceiling on peak non-disposable bulk somatic normal expression
        (native TPM). ``None`` (default) uses the tiered somatic safety gates as-is;
        setting e.g. ``1.0`` or ``0.5`` marks any protein exceeding that bulk somatic
        ceiling as ``Unsafe``.
    sequence_overlap_unsafe_pct
        Minimum percentage of a candidate's 9-mers contained in ``Unsafe`` proteins
        that triggers ``Other:Sequence``.
    rare_cell_detection_pct
        Minimum % of ``>= rare_cell_multi_molecules`` cells per donor/cell-type cluster
        for Vital rare-cell detection (Protected compartments scale by
        ``rare_cell_protected_factor``).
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
        Whether documented protamine-diluted germline transcription factors may qualify
        ``RA`` below ``reproductive_enrichment_fold`` when bulk somatic normal RNA is
        at or below ``protamine_diluted_max_normal_tpm``.
    protamine_diluted_max_normal_tpm
        Maximum non-disposable somatic bulk TPM allowed for the protamine-diluted
        germline TF route.
    protamine_diluted_min_reproductive_tpm
        Minimum whole-testis native TPM required for the protamine-diluted germline TF
        route.
    """

    # Specificity & enrichment thresholds
    enrichment_fold: float = target_selection.ENRICHMENT_FOLD
    cancer_enrichment_fold: float | None = None
    reproductive_enrichment_fold: float | None = None
    detection_floor: float = target_selection.DETECTION_FLOOR
    disposable_cap: float = target_selection.DISPOSABLE_CAP
    min_tumor_witnesses: int = 1
    normal_max_tpm_cap: float | None = None
    sequence_overlap_unsafe_pct: float = 95.0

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
        if self.disposable_cap < 0:
            raise ValueError(f"disposable_cap must be >= 0, got {self.disposable_cap!r}")
        if self.min_tumor_witnesses < 1:
            raise ValueError(f"min_tumor_witnesses must be >= 1, got {self.min_tumor_witnesses!r}")
        if self.normal_max_tpm_cap is not None and self.normal_max_tpm_cap < 0:
            raise ValueError(f"normal_max_tpm_cap must be >= 0, got {self.normal_max_tpm_cap!r}")
        if not (0.0 < self.sequence_overlap_unsafe_pct <= 100.0):
            raise ValueError(
                f"sequence_overlap_unsafe_pct must be in (0, 100], got {self.sequence_overlap_unsafe_pct!r}"
            )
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

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> ScreeningConfig:
        return cls(**data)

    def with_overrides(self, **kwargs: Any) -> ScreeningConfig:
        return replace(self, **kwargs)

    def diff_from_default(self) -> dict[str, Any]:
        default_vals = DEFAULT_SCREENING_CONFIG.to_dict()
        current_vals = self.to_dict()
        return {k: v for k, v in current_vals.items() if v != default_vals[k]}

    def is_default(self) -> bool:
        return not self.diff_from_default()

    def fingerprint(self) -> str:
        """Deterministic short SHA-256 fingerprint of non-default configuration overrides."""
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


DEFAULT_SCREENING_CONFIG = ScreeningConfig()


def default_screening_config() -> ScreeningConfig:
    """Return the released default OncoRef :class:`ScreeningConfig`."""
    return DEFAULT_SCREENING_CONFIG
