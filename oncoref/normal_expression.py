# Licensed under the Apache License, Version 2.0.
"""Gene-level bulk RNA queries over versioned normal-tissue panels."""

from __future__ import annotations

import math
from collections.abc import Iterable
from functools import cache
from numbers import Real

import numpy as np
import pandas as pd

from . import hpa, normal_tissues, reference_data, species_expression, tissue_tiers
from .gene_ids import is_ensembl_gene_id, unversioned
from .load_dataset import _register_derived_cache
from .species import Species, resolve_species
from .species_synonyms import load_species_synonyms

# The 50 HPA v23 tissue labels define the panel independently of the
# measurement release. v25.1 adds blood vessel, available by explicit request.
HPA_PANEL_VERSION = "v23"
HPA_SOURCE = "hpa_rna_consensus"
BGEE_SOURCES = {"mouse": "bgee-gse41637", "dog": "bgee-srp181218"}


def normal_expression_tissues(
    species: Species | str | int = "human",
    *,
    tiers: Iterable[str] = ("vital",),
    tissue_groups: Iterable[str] | None = None,
    additional_tissues: Iterable[str] = (),
    excluded_tissues: Iterable[str] = (),
) -> dict[str, str]:
    """Resolve the measured tissue labels for a normal RNA query without downloading RNA.

    Parameters
    ----------
    species : Species, str or int
        Human, mouse or dog, including aliases and taxonomy IDs.
    tiers : iterable of str
        Adult human bulk injury tiers or nonhuman anatomical screening tiers.
    tissue_groups : iterable of str, optional
        Override tiers with HPA safety groups. Brain includes only the ten
        measured regions. Animal panels use their own tissue names.
    additional_tissues, excluded_tissues : iterable of str
        Source labels to add or remove, ignoring case. Exclusions take precedence.
        Use empty tiers and additions to specify an exact panel.

    Returns
    -------
    dict
        Sorted tissue labels mapped to their assessment, group or "additional".
    """
    selected = resolve_species(species)

    def labels(names):
        if isinstance(names, str):
            names = (names,)
        return {name.strip().casefold() for name in names}

    requested = labels(tiers)
    if unknown := requested.difference(tissue_tiers.TIERS):
        raise ValueError(f"Unknown tissue tiers: {sorted(unknown)}")
    if selected.name == "human":
        mappings = normal_tissues.normal_tissue_mappings(
            species=selected, source_id=HPA_SOURCE, source_version=HPA_PANEL_VERSION
        )
        available = {row["source_tissue"] for row in mappings}
        if tissue_groups is None:
            panel = {}
            for tissue in available:
                assessment = tissue_tiers.assess(tissue)
                if assessment["tier"] in requested:
                    panel[tissue] = assessment["assessment_id"]
        else:
            panel = {
                tissue: group
                for group in sorted(labels(tissue_groups))
                for tissue in hpa.resolve_safety_tissue_group(
                    group,
                    source_name=HPA_SOURCE,
                    source_version=HPA_PANEL_VERSION,
                    require_complete=False,
                ).source_tissues
            }
        available.add("blood vessel")
    else:
        if tissue_groups is not None:
            raise ValueError("HPA tissue groups apply only to human RNA")
        rows = normal_tissues.normal_tissue_mapping_inventory(
            species=selected, source_id=BGEE_SOURCES[selected.name], source_version="Bgee 15.2"
        )
        available = {row["source_tissue"] for row in rows}
        panel = {
            row["source_tissue"]: row["concept_id"]
            for row in rows
            if row["tissue_category"] in requested
        }
    additions, exclusions = labels(additional_tissues), labels(excluded_tissues)
    if unknown := (additions | exclusions) - available:
        raise ValueError(f"Unknown {selected.name} tissue labels: {sorted(unknown)}")
    for tissue in additions:
        panel.setdefault(tissue, "additional")
    remaining = sorted(panel.keys() - exclusions)
    if not remaining:
        raise ValueError("No tissues remain in the selected normal RNA panel")
    return {tissue: panel[tissue] for tissue in remaining}


@cache
def _normal_rna(species: Species, version: str):
    """Cache a gene-by-tissue matrix and its source identity, never query results."""
    if species.name == "human":
        frame = hpa.hpa_rna_consensus(version)
        provenance = reference_data.provenance(HPA_SOURCE, version, verify_content=True)
        if not provenance["checksum_matches"] or frame.attrs.get("sha256") != provenance["sha256"]:
            raise ValueError(f"Unverified HPA RNA consensus content for {version}")
        values = frame.pivot(index="Gene", columns="Tissue", values="nTPM")
        names = frame[["Gene", "Gene name"]].drop_duplicates().set_index("Gene")["Gene name"]
        if not names.index.is_unique:
            raise ValueError("Conflicting HPA names for the same gene")
        metadata = {
            "source_id": HPA_SOURCE,
            "source_version": version,
            "source_sha256": provenance["sha256"],
            "unit": "nTPM",
            "statistic": "consensus",
            "tissue_mapping_version": HPA_PANEL_VERSION,
        }
    else:
        source = BGEE_SOURCES[species.name]
        dataset = species_expression.read_species_expression(source, species=species)
        contract = dataset.contract
        if contract.source_version != version or contract.measurement.unit != "TPM":
            raise ValueError(f"Expected {source} gene TPM from {version}")
        summary = dataset.tissue_summary()
        values = summary.pivot(index="feature_id", columns="tissue", values="native_mean")
        synonyms = load_species_synonyms(species.name)
        # Never label a native gene with another member's symbol or choose
        # between conflicting registry identities (e.g. canine ALB/AFP, #980).
        names = pd.Series(
            {
                row["member_gene_ids"][0]: row["canonical_symbols"][0]
                for row in synonyms.entity_records.values()
                if len(row["member_gene_ids"]) == len(row["canonical_symbols"]) == 1
                and not row.get("identity_conflict")
                and row["canonical_symbols"][0].upper() not in synonyms.ambiguous_symbols_ci
                and len(row["entrez_gene_ids"]) <= 1
            }
        )
        metadata = {
            "source_id": source,
            "source_version": version,
            "source_sha256": contract.content_provenance["matrix"],
            "unit": "TPM",
            "statistic": "native_mean",
            "tissue_mapping_version": version,
            "expression_contract_id": contract.contract_id,
            "symbol_reference_id": synonyms.canonical_reference_id,
        }
    if not all(is_ensembl_gene_id(gene, species=species) for gene in values.index):
        raise ValueError(f"Expected {species.name} Ensembl gene IDs")
    values.index = values.index.map(unversioned)
    names.index = names.index.map(unversioned)
    if not values.index.is_unique:
        raise ValueError("Duplicate genes after removing Ensembl version suffixes")
    if values.columns.hasnans or values.isna().all().any():
        raise ValueError("Missing tissue label or unmeasured tissue in normal RNA panel")
    array = values.to_numpy(dtype=float)
    if np.isinf(array).any() or (array < 0).any():
        raise ValueError("Normal RNA values must be finite and nonnegative when measured")
    return values, names, metadata


_register_derived_cache(_normal_rna.cache_clear)


def highly_expressed_genes(
    species: Species | str | int = "human",
    *,
    threshold: float | None = None,
    tiers: Iterable[str] = ("vital",),
    tissue_groups: Iterable[str] | None = None,
    additional_tissues: Iterable[str] = (),
    excluded_tissues: Iterable[str] = (),
    source_version: str | None = None,
) -> pd.DataFrame:
    """Find genes meeting an inclusive RNA threshold in any selected normal tissue.

    Parameters
    ----------
    species : Species, str or int
        Human, mouse or dog. Animal tiers describe anatomy only.
    threshold : float, optional
        Minimum consensus nTPM (human, default 50). For mouse and dog supply
        an explicit minimum mean library TPM. Missing observations never qualify.
    tiers, tissue_groups, additional_tissues, excluded_tissues : iterable of str
        See :func:`normal_expression_tissues`. Default to vital tissues.
    source_version : str, optional
        Human HPA RNA v25.1 (default) or v23, both on the v23 tissue panel.
        Mouse and dog use Bgee 15.2.

    Returns
    -------
    pandas.DataFrame
        One row per unversioned source gene ID. Qualifying tissue-expression
        pairs are ordered by descending value then tissue name. Animal symbols
        require an unambiguous canonical record for the exact native ID.
        Source provenance and the full tissue panel survive empty results in
        the frame attributes. No antigen classification enters this query.
    """
    selected = resolve_species(species)
    human = selected.name == "human"
    if threshold is None:
        if not human:
            raise ValueError(f"Supply an explicit TPM threshold for {selected.name}")
        threshold = 50.0
    if (
        isinstance(threshold, bool)
        or not isinstance(threshold, Real)
        or not math.isfinite(threshold)
        or threshold < 0
    ):
        raise ValueError("threshold must be a finite nonnegative number")
    versions = ("v25.1", "v23") if human else ("Bgee 15.2",)
    version = versions[0] if source_version is None else source_version
    if version not in versions:
        raise ValueError(f"Unknown {selected.name} source version {version!r}, expected {versions}")
    panel = normal_expression_tissues(
        selected,
        tiers=tiers,
        tissue_groups=tissue_groups,
        additional_tissues=additional_tissues,
        excluded_tissues=excluded_tissues,
    )
    values, names, source = _normal_rna(selected, version)
    if missing := panel.keys() - set(values.columns):
        raise ValueError(f"Missing tissues in {version}: {sorted(missing)}")
    matrix = values.loc[:, list(panel)]
    rows = []
    for gene, *levels in matrix.loc[matrix.ge(threshold).any(axis=1)].itertuples(name=None):
        pairs = tuple(
            sorted(
                (
                    (tissue, value)
                    for tissue, value in zip(panel, levels, strict=True)
                    if value >= threshold
                ),
                key=lambda pair: (-pair[1], pair[0]),
            )
        )
        groups = tuple(sorted({panel[tissue] for tissue, _ in pairs}))
        rows.append((gene, pairs[0][1], pairs[0][0], pairs, groups))
    result = pd.DataFrame(
        rows,
        columns=["gene_id", "max_expression", "max_tissue", "tissue_expression", "tissue_groups"],
    )
    result.insert(1, "gene_name", result.gene_id.map(names).astype("string"))
    provenance = dict(
        species=selected.name,
        taxon_id=selected.taxon_id,
        threshold=float(threshold),
        tier_registry_id=tissue_tiers.policy_id(),
        **source,
    )
    result = result.assign(**provenance)
    result.attrs.update(provenance, tissue_group_by_tissue=panel)
    return result
