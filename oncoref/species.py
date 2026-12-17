# Licensed under the Apache License, Version 2.0.
"""Species is the top-level data boundary; reference identity is a finer boundary."""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    import pandas as pd

    from .cta_selection import Category, OtherSubtype
    from .cta_selection_audit import SelectionAudit


@dataclass(frozen=True)
class Species:
    taxon_id: int
    name: str
    scientific_name: str
    aliases: tuple[str, ...] = ()


_SPECIES = (
    Species(9606, "human", "Homo sapiens", ("homo_sapiens",)),
    Species(
        9615,
        "dog",
        "Canis lupus familiaris",
        ("canine", "canis_familiaris", "canis_lupus_familiaris", "canis familiaris"),
    ),
    Species(10090, "mouse", "Mus musculus", ("mus_musculus", "murine")),
)
DATA_GROUPS = (
    "references",
    "expression",
    "cancer",
    "antigens",
    "normalization",
    "governance",
    "legacy",
)


def available_species() -> tuple[Species, ...]:
    """Known species, including those with incomplete or unavailable data."""
    return _SPECIES


def resolve_species(value: Species | str | int) -> Species:
    """Resolve an explicit taxon/name; unknown species never fall back to human.

    Accepts canonical names (``human``, ``dog``, ``mouse``), NCBI taxonomy IDs
    (``9606``, ``9615``, ``10090``), scientific names, common aliases (``canine``,
    ``murine``), and ``pyensembl`` normalized species names (``homo_sapiens``,
    ``canis_familiaris``, ``mus_musculus``) with space, underscore, or hyphen
    separators.

    Parameters
    ----------
    value : Species | str | int
        Species object, species name/alias, or NCBI taxonomy ID.

    Returns
    -------
    Species
        Resolved canonical ``Species`` record.
    """
    if isinstance(value, Species):
        if value in _SPECIES:
            return value
    elif type(value) is int:
        for species in _SPECIES:
            if value == species.taxon_id:
                return species
    elif type(value) is str:
        key = re.sub(r"[\s_-]+", "_", value.strip().lower())
        if key:
            for species in _SPECIES:
                if key in {
                    species.name,
                    re.sub(r"[\s_-]+", "_", species.scientific_name.lower()),
                    str(species.taxon_id),
                    *(re.sub(r"[\s_-]+", "_", alias.lower()) for alias in species.aliases),
                }:
                    return species
    raise ValueError(f"Unknown species {value!r}; choose human, dog, mouse or their taxonomy IDs")


def _human_data_group(row):
    category = row["category"]
    if category == "gene-id":
        return "references"
    if category in {"expression", "hpa", "protein-calibration"}:
        return "expression"
    if category == "cta":
        return "antigens"
    if category == "normalization":
        return "normalization"
    if category == "legacy-compat":
        return "legacy"
    if category == "governance":
        return "governance"
    return "cancer"


@dataclass(frozen=True)
class SpeciesDataGroup:
    species: Species
    name: str

    def __post_init__(self):
        object.__setattr__(self, "species", resolve_species(self.species))
        if self.name not in DATA_GROUPS:
            raise ValueError(f"Unknown data group {self.name!r}; choose from {DATA_GROUPS}")

    def datasets(self) -> tuple[dict, ...]:
        """Inspect this species/group without downloading or substituting human data."""
        from . import catalog

        return tuple(
            row for row in catalog.inventory(species=self.species) if row["group"] == self.name
        )

    def sources(self, *, context: str | None = None):
        """Expression sources in native measurement space; optional normal/tumor scope."""
        if self.name != "expression":
            raise ValueError("sources() is available on the expression group")
        from .expression_registry import expression_sources

        return expression_sources(species=self.species, context=context)

    def read(self, source_id, **options):
        if self.name != "expression":
            raise ValueError("read() requires the expression group")
        from .species_expression import read_species_expression

        return read_species_expression(source_id, species=self.species, **options)

    def lineage_overlaps(self):
        if self.name != "expression":
            raise ValueError("lineage_overlaps() requires the expression group")
        from .species_expression import expression_lineage_overlaps

        return expression_lineage_overlaps(self.species)

    def cta_snapshot(self, *, path=None, expected_snapshot_id=None):
        """Frozen species CTA evidence; no downloads or implicit human fallback."""
        if self.name != "antigens":
            raise ValueError("cta_snapshot() requires the antigens group")
        from .species_antigens import cta_snapshot

        return cta_snapshot(self.species, path=path, expected_snapshot_id=expected_snapshot_id)

    def cta_candidates(self, *, reference=None):
        """All CTA nominations, including counterevidence and unresolved mappings."""
        return self.cta_snapshot().candidates(reference=reference)

    def cta_selection(
        self, *, category: Category | None = None, subtype: OtherSubtype | None = None
    ) -> pd.DataFrame:
        """Deprecated frozen v1.35.0 CTA selection table (removed in 2.0.0); use oncoref.antigens."""
        if self.name != "antigens":
            raise ValueError("cta_selection() requires the antigens group")
        from ._legacy.cta_selection import results
        from .legacy import warn_legacy_api_access

        warn_legacy_api_access(
            f"{self.species.name}.cta_selection",
            replacement=f"oncoref.antigens.table(..., species={self.species.name!r})",
            stacklevel=2,
        )
        return results(species=self.species, category=category, subtype=subtype, _warn=False)

    def cta_selection_coverage(self) -> dict:
        """Deprecated frozen v1.35.0 CTA selection coverage (removed in 2.0.0); use oncoref.antigens."""
        if self.name != "antigens":
            raise ValueError("cta_selection_coverage() requires the antigens group")
        from ._legacy.cta_selection import coverage
        from .legacy import warn_legacy_api_access

        warn_legacy_api_access(
            f"{self.species.name}.cta_selection_coverage",
            replacement=f"oncoref.antigens.summary(species={self.species.name!r})",
            stacklevel=2,
        )
        return coverage(species=self.species, _warn=False)

    def cta_sources(self, *, category: str | None = None) -> pd.DataFrame:
        """Deprecated frozen v1.35.0 CTA evidence sources (removed in 2.0.0); use oncoref.antigens."""
        if self.name != "antigens":
            raise ValueError("cta_sources() requires the antigens group")
        from ._legacy.cta_selection import sources
        from .legacy import warn_legacy_api_access

        warn_legacy_api_access(
            f"{self.species.name}.cta_sources",
            replacement=f"{self.species.name}.screening_sources()",
            stacklevel=2,
        )
        return sources(species=self.species, category=category)

    def cta_selection_audit(self) -> SelectionAudit:
        """Deprecated frozen v1.35.0 CTA selection audit (removed in 2.0.0); use oncoref.antigens."""
        if self.name != "antigens":
            raise ValueError("cta_selection_audit() requires the antigens group")
        from ._legacy.cta_selection_audit import audit
        from .legacy import warn_legacy_api_access

        warn_legacy_api_access(
            f"{self.species.name}.cta_selection_audit",
            replacement=f"oncoref.antigens.summary(species={self.species.name!r})",
            stacklevel=2,
        )
        return audit(species=self.species)

    def cta_evidence(self, *, reference=None, candidate_id=None):
        """Native study observations, optionally for one returned candidate ID."""
        return self.cta_snapshot().evidence(reference=reference, candidate_id=candidate_id)

    def cta_tissue_annotations(self, *, candidate_id=None):
        """Current cited tissue scopes alongside the frozen CTA evidence."""
        return self.cta_snapshot().tissue_annotations(candidate_id=candidate_id)

    def normal_tissue_scopes(self):
        """Anatomical scope unions applicable to this species, independent of data coverage."""
        from .normal_tissues import normal_tissue_scopes

        return normal_tissue_scopes(species=self.species)

    def resolve_normal_tissue(self, tissue=None, **options):
        """Map a normal source context under this explicit species."""
        from .normal_tissues import resolve_normal_tissue

        return resolve_normal_tissue(tissue, species=self.species, **options)

    def normal_tissue_inventory(self):
        """All canonical concepts, with species applicability and five-way categories."""
        from .normal_tissues import normal_tissue_inventory

        return normal_tissue_inventory(species=self.species)

    def normal_tissue_mapping_inventory(self, *, source_id=None, source_version=None):
        """Bundled native mappings; an empty result never implies absent expression."""
        from .normal_tissues import normal_tissue_mapping_inventory

        return normal_tissue_mapping_inventory(
            species=self.species, source_id=source_id, source_version=source_version
        )

    def cta_gene_ids(self, *, reference):
        """Unambiguously mapped candidate IDs for an explicit annotation; not admission."""
        return self.cta_snapshot().gene_ids(reference=reference)

    def target_selection(
        self,
        gene: str | None = None,
        *,
        category: str | None = None,
        allow_download: bool = True,
    ) -> pd.DataFrame:
        """Evaluated set-based target catalog (CTA / CA / RA / Other / Unsafe) for this species."""
        if self.name != "antigens":
            raise ValueError("target_selection() requires the antigens group")
        from .species_target_selection import packaged_species_results

        return packaged_species_results(
            self.species, gene, category=category, allow_download=allow_download
        )

    def target_selection_coverage(self, *, allow_download: bool = True) -> dict:
        """Target-selection readiness, comparative anatomy and category counts."""
        if self.name != "antigens":
            raise ValueError("target_selection_coverage() requires the antigens group")
        from .species_target_selection import packaged_species_coverage

        return packaged_species_coverage(self.species, allow_download=allow_download)

    def host_compartments(self) -> tuple[str, ...]:
        """Reproductive and mammary compartments applicable to this species' HostContext."""
        if self.name != "antigens":
            raise ValueError("host_compartments() requires the antigens group")
        from .species_target_selection import anatomy_for_species

        return anatomy_for_species(self.species).reproductive_compartments

    def screening_policy(self):
        """Declarative multi-species thresholds, anatomy and dataset bindings."""
        if self.name != "antigens":
            raise ValueError("screening_policy() requires the antigens group")
        from .species_policies import species_policy

        return species_policy(self.species)

    def screening_datasets(
        self, *, role: str | None = None, status: str | None = None
    ) -> pd.DataFrame:
        """Species-native datasets bound to the eight canonical screening roles."""
        return self.screening_policy().dataset_table(role=role, status=status)

    def sex_restricted_antigens(self) -> pd.DataFrame:
        """Sex-restricted RA and CTA subsets (RA-M/F/P/MF, CTA-M/F/P/MF; legacy MRA/FRA/ERA/SRA) for this species."""
        if self.name != "antigens":
            raise ValueError("sex_restricted_antigens() requires the antigens group")
        from .species_target_selection import classify_sex_restriction

        return classify_sex_restriction(species=self.species)

    def host_exposure(self, *, allow_download: bool = True) -> dict:
        """Per-compartment reproductive and mammary RNA exposure observations for HostContext."""
        if self.name != "antigens":
            raise ValueError("host_exposure() requires the antigens group")
        from .species_target_selection import packaged_species_host_exposure

        return packaged_species_host_exposure(self.species, allow_download=allow_download)

    def screening_sources(self) -> pd.DataFrame:
        """SHA-256-pinned primary input manifest for evaluated non-human target catalogs."""
        if self.name != "antigens":
            raise ValueError("screening_sources() requires the antigens group")
        from .species_target_selection import packaged_species_screening_sources

        return packaged_species_screening_sources(self.species)

    def tumor_cohorts(self) -> pd.DataFrame:
        """Strain-explicit in-vivo tumor cohort registry for evaluated non-human target catalogs."""
        if self.name not in {"antigens", "cancer"}:
            raise ValueError("tumor_cohorts() requires the antigens or cancer group")
        from .species_target_selection import packaged_species_tumor_cohorts

        return packaged_species_tumor_cohorts(self.species)

    def cell_lines(self) -> pd.DataFrame:
        """Pure in-vitro cancer cell-line registry for model selection and cancer-intrinsic purity."""
        if self.name not in {"antigens", "cancer"}:
            raise ValueError("cell_lines() requires the antigens or cancer group")
        from .species_target_selection import packaged_species_cell_lines

        return packaged_species_cell_lines(self.species)

    def evaluate_target_catalog(self, spec, proteins: pd.DataFrame, **inputs):
        """Run the source-pluggable 3-stage target-selection pipeline for this species."""
        if self.name != "antigens":
            raise ValueError("evaluate_target_catalog() requires the antigens group")
        from .species_target_selection import evaluate_species_catalog

        if spec.species != self.species:
            raise ValueError("SpeciesScreeningSpec species disagrees with SpeciesDataGroup")
        return evaluate_species_catalog(spec, proteins, **inputs)

    def assets(self):
        from .species_assets import species_assets

        return species_assets(self.species, group=self.name)

    def registered_references(self):
        if self.name != "references":
            raise ValueError("registered_references() requires the references group")
        from .species_assets import registered_references

        return registered_references(self.species)

    def registered_crosswalks(self):
        """Provenance-bearing directed annotation crosswalks registered for this species."""
        if self.name != "references":
            raise ValueError("registered_crosswalks() requires the references group")
        from .species_assets import registered_crosswalks

        return registered_crosswalks(self.species)

    def crosswalk(self, source_id: str, target_id: str, *, feature_level: str = "gene"):
        """Return a directed ReferenceCrosswalk between two registered references."""
        if self.name != "references":
            raise ValueError("crosswalk() requires the references group")
        from .species_assets import reference_crosswalk

        return reference_crosswalk(
            source_id, target_id, species=self.species, feature_level=feature_level
        )

    def sequence_synonyms(self):
        """Return the shipped sequence-anchored protein/gene synonym index for this species."""
        if self.name != "references":
            raise ValueError("sequence_synonyms() requires the references group")
        from .species_synonyms import load_species_synonyms

        return load_species_synonyms(self.species.name)

    def ensure_reference(self, reference_id, **options):
        if self.name != "references":
            raise ValueError("ensure_reference() requires the references group")
        from .species_assets import ensure_reference

        return ensure_reference(reference_id, species=self.species, **options)

    def ensure(self, asset_id, **options):
        from .species_assets import ensure_asset, species_asset

        asset = species_asset(asset_id, species=self.species)
        if asset.group != self.name:
            raise ValueError(f"{asset_id} belongs to {asset.group}, not {self.name}")
        return ensure_asset(asset, **options)

    def coverage(self) -> dict:
        """Inventory availability is not a claim of complete biological coverage."""
        rows = self.datasets()
        return {
            "taxon_id": self.species.taxon_id,
            "species": self.species.name,
            "group": self.name,
            "registered_datasets": len(rows),
            "available_datasets": sum(bool(row["available"]) for row in rows),
            "coverage": "partial" if rows else "unavailable",
        }


@dataclass(frozen=True)
class SpeciesData:
    species: Species

    def __post_init__(self):
        object.__setattr__(self, "species", resolve_species(self.species))

    def group(self, name: str) -> SpeciesDataGroup:
        return SpeciesDataGroup(self.species, name)

    @property
    def groups(self) -> tuple[SpeciesDataGroup, ...]:
        return tuple(self.group(name) for name in DATA_GROUPS)

    @property
    def references(self):
        return self.group("references")

    @property
    def expression(self):
        return self.group("expression")

    @property
    def cancer(self):
        return self.group("cancer")

    @property
    def antigens(self):
        return self.group("antigens")

    @property
    def normalization(self):
        return self.group("normalization")

    def inventory(self):
        from .catalog import inventory

        return inventory(species=self.species)


def for_species(species: Species | str | int) -> SpeciesData:
    """Enter a species explicitly, then select references/expression/cancer/etc."""
    return SpeciesData(resolve_species(species))
