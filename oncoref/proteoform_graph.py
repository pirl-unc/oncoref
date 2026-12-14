# Licensed under the Apache License, Version 2.0.
"""Asymmetric bipartite ``Gene <-> ProteinSequence`` proteoform graph across species (#837).

Separates two explicit biological layers over AA21 (20 canonical amino acids plus
genetically encoded selenocysteine ``U``):

1. **Primary-isoform layer** (``gene -> designated primary sequence``): drives
   gene-level bulk RNA-seq screening and ``ProteinGroup`` (PEG) collapse while keeping
   ``alternative_isoform_count``, ``has_selenocysteine``, and ``has_non_aug_start``
   explicit.
2. **All-isoform layer** (``gene <-> all qualified AA21 protein sequences``): drives
   full-isoform ``Unsafe`` 9-mer/peptide blacklisting across human, mouse, and dog,
   exact sequence-to-gene and sequence-to-``ProteinGroup`` lookup (explicitly surfacing
   multi-PEG shared alternate splice proteoforms such as ``SPAG11A``/``SPAG11B`` and
   ``TSPY10/3``/``TSPY4``), and pMHC AA20 boundary filtering for selenocysteine-bearing
   peptides.
"""

from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from collections.abc import Iterable
from functools import lru_cache

import pandas as pd

from . import cta_sequence_overlap, protein_groups, sequence_groups
from .load_dataset import _register_derived_cache
from .protein_groups import ProteinGroup
from .species import Species, resolve_species

__all__ = [
    "ProteoformGraph",
    "build_proteoform_graph",
    "contains_selenocysteine",
    "filter_aa20_peptides",
    "proteoform_graph",
]


def contains_selenocysteine(peptide: str) -> bool:
    """Return ``True`` if ``peptide`` spans at least one selenocysteine (``U``) residue."""
    return sequence_groups.has_selenocysteine(peptide)


def filter_aa20_peptides(peptides: Iterable[str]) -> tuple[list[str], list[str]]:
    """Split peptides at the pMHC predictor boundary into ``(aa20, selenocysteine)``.

    AA20-only MHC binding predictors (e.g., MHCflurry / NetMHCpan) cannot score
    individual peptides spanning ``U``; splitting only those peptides preserves the
    remaining ~99% of AA20 9-mers from selenoproteins for both targeting and
    ``Unsafe`` blacklisting.

    Parameters
    ----------
    peptides
        Iterable of peptide strings.

    Returns
    -------
    tuple[list[str], list[str]]
        ``(aa20_peptides, selenocysteine_peptides)`` preserving input order.
    """
    aa20: list[str] = []
    seleno: list[str] = []
    for pep in peptides:
        text = str(pep).strip().upper()
        if not text:
            continue
        if "U" in text:
            seleno.append(text)
        else:
            aa20.append(text)
    return aa20, seleno


def _normalize_seq_lookup_key(sequence_or_sha256: str) -> str:
    """Accept a raw AA21 sequence, a 64-hex SHA-256, or an ``openvax:protein-sequence:...`` ID."""
    text = str(sequence_or_sha256 or "").strip()
    if not text:
        raise ValueError("Provide a non-empty protein sequence, SHA-256 hex digest, or sequence ID")
    if text.startswith("openvax:protein-sequence:"):
        digest = text.rsplit(":", 1)[-1].lower()
        if len(digest) == 64 and all(c in "0123456789abcdef" for c in digest):
            return digest
        raise ValueError(f"Invalid protein_sequence_id: {sequence_or_sha256!r}")
    if len(text) == 64 and all(c in "0123456789abcdefABCDEF" for c in text):
        return text.lower()
    norm = sequence_groups.normalize_protein_sequence(text, allow_selenocysteine=True)
    return hashlib.sha256(norm.encode("ascii")).hexdigest()


class ProteoformGraph:
    """Two-layer bipartite ``Gene <-> ProteinSequence`` graph for one species catalog.

    Parameters
    ----------
    species
        Species name or taxon ID.
    edges
        DataFrame with at least ``gene_id``, ``entity_id``, ``sequence_sha256``,
        and ``is_primary`` (plus optional ``sequence``, ``transcript_id``,
        ``protein_id``, ``has_selenocysteine``, ``non_aug_start``).
    catalog
        Species catalog DataFrame with ``entity_id``, ``protein_group_label``,
        ``category``, ``classification``, ``member_gene_ids``.
    """

    def __init__(self, species: str, edges: pd.DataFrame, catalog: pd.DataFrame) -> None:
        self.species = resolve_species(species).name
        self._edges = edges.copy()
        self._catalog = catalog.copy()

        self._gene_to_shas: dict[str, frozenset[str]] = {}
        self._gene_to_primary: dict[str, frozenset[str]] = {}
        self._sha_to_genes: dict[str, tuple[str, ...]] = {}
        self._sha_to_entities: dict[str, tuple[str, ...]] = {}
        self._entity_to_shas: dict[str, frozenset[str]] = {}
        self._sha_to_seq: dict[str, str] = {}
        self._sha_has_u: dict[str, bool] = {}

        g2s: dict[str, set[str]] = defaultdict(set)
        g2p: dict[str, set[str]] = defaultdict(set)
        s2g: dict[str, set[str]] = defaultdict(set)
        s2e: dict[str, set[str]] = defaultdict(set)
        e2s: dict[str, set[str]] = defaultdict(set)

        has_seq = "sequence" in self._edges.columns
        has_u_col = "has_selenocysteine" in self._edges.columns
        for row in self._edges.itertuples(index=False):
            gid = str(row.gene_id)
            eid = str(row.entity_id)
            sha = str(row.sequence_sha256).lower()
            if not sha:
                continue
            g2s[gid].add(sha)
            if bool(row.is_primary):
                g2p[gid].add(sha)
            s2g[sha].add(gid)
            if eid:
                s2e[sha].add(eid)
                e2s[eid].add(sha)
            if has_seq and sha not in self._sha_to_seq:
                seq = str(row.sequence or "")
                if seq:
                    self._sha_to_seq[sha] = seq
            if has_u_col:
                self._sha_has_u[sha] = self._sha_has_u.get(sha, False) or bool(
                    row.has_selenocysteine
                )
            elif sha in self._sha_to_seq:
                self._sha_has_u[sha] = "U" in self._sha_to_seq[sha]

        self._gene_to_shas = {k: frozenset(v) for k, v in g2s.items()}
        self._gene_to_primary = {k: frozenset(v) for k, v in g2p.items()}
        self._sha_to_genes = {k: tuple(sorted(v)) for k, v in s2g.items()}
        self._sha_to_entities = {k: tuple(sorted(v)) for k, v in s2e.items()}
        self._entity_to_shas = {k: frozenset(v) for k, v in e2s.items()}
        self._entity_meta: dict[str, dict] = {
            str(r.entity_id): {
                "entity_id": str(r.entity_id),
                "protein_group_label": str(r.protein_group_label),
                "category": str(r.category),
                "classification": str(r.classification),
                "member_gene_ids": tuple(json.loads(str(r.member_gene_ids))),
            }
            for r in self._catalog.itertuples(index=False)
        }

    def edges(self) -> pd.DataFrame:
        """Return a defensive copy of all qualified ``Gene <-> ProteinSequence`` edges."""
        return self._edges.copy()

    def gene_sequences(self, gene_id: str, *, primary_only: bool = False) -> frozenset[str]:
        """Return all qualified AA21 sequence SHA-256s (or primary-only) for ``gene_id``."""
        gid = str(gene_id).strip().split(".", 1)[0]
        lookup = self._gene_to_primary if primary_only else self._gene_to_shas
        return lookup.get(gid, frozenset())

    def entity_sequences(self, entity_id: str) -> frozenset[str]:
        """Return all qualified AA21 sequence SHA-256s encoded by any locus in ``entity_id``."""
        return self._entity_to_shas.get(str(entity_id).strip(), frozenset())

    def sequence_genes(self, sequence_or_sha256: str) -> tuple[str, ...]:
        """Return every gene ID encoding the exact AA21 sequence or SHA-256."""
        sha = _normalize_seq_lookup_key(sequence_or_sha256)
        return self._sha_to_genes.get(sha, ())

    def sequence_entity_ids(self, sequence_or_sha256: str) -> tuple[str, ...]:
        """Return every catalog ``entity_id`` sharing the exact AA21 proteoform."""
        sha = _normalize_seq_lookup_key(sequence_or_sha256)
        return self._sha_to_entities.get(sha, ())

    def sequence_protein_groups(self, sequence_or_sha256: str) -> tuple[ProteinGroup, ...]:
        """Resolve an exact AA21 protein sequence or SHA-256 to all matching ``ProteinGroup``s.

        Explicitly returns every distinct ``ProteinGroup`` that shares an alternate splice
        isoform with ``sequence_or_sha256`` (e.g. ``SPAG11A`` and ``SPAG11B``).
        """
        eids = self.sequence_entity_ids(sequence_or_sha256)
        groups: list[ProteinGroup] = []
        for eid in eids:
            matches = protein_groups.resolve(eid, species=self.species)
            if matches:
                groups.append(matches[0])
        return tuple(groups)

    def primary_layer(self) -> pd.DataFrame:
        """Primary-isoform summary per ``entity_id`` with explicit alternative-isoform counts."""
        rows = []
        primary_shas_by_entity: dict[str, set[str]] = defaultdict(set)
        non_aug_by_entity: dict[str, bool] = {}
        has_non_aug_col = "non_aug_start" in self._edges.columns
        for row in self._edges.itertuples(index=False):
            eid = str(row.entity_id)
            if not eid:
                continue
            if bool(row.is_primary):
                primary_shas_by_entity[eid].add(str(row.sequence_sha256).lower())
            if has_non_aug_col and bool(row.non_aug_start):
                non_aug_by_entity[eid] = True
        for eid, meta in sorted(self._entity_meta.items()):
            all_shas = self._entity_to_shas.get(eid, frozenset())
            prim_shas = frozenset(primary_shas_by_entity.get(eid, ()))
            alt_count = len(all_shas - prim_shas)
            has_u = any(self._sha_has_u.get(s, False) for s in all_shas)
            rows.append(
                {
                    "entity_id": eid,
                    "protein_group_label": meta["protein_group_label"],
                    "category": meta["category"],
                    "classification": meta["classification"],
                    "primary_isoform_count": len(prim_shas),
                    "alternative_isoform_count": alt_count,
                    "total_isoform_count": len(all_shas),
                    "has_selenocysteine": has_u,
                    "has_non_aug_start": non_aug_by_entity.get(eid, False),
                }
            )
        return pd.DataFrame(rows)

    def shared_alternate_isoforms(self) -> pd.DataFrame:
        """Enumerate every exact qualified AA21 proteoform shared across >=2 distinct PEGs."""
        rows = []
        for sha, eids in sorted(self._sha_to_entities.items()):
            if len(eids) < 2:
                continue
            metas = [self._entity_meta[e] for e in eids if e in self._entity_meta]
            labels = [m["protein_group_label"] for m in metas]
            cats = [m["category"] for m in metas]
            rows.append(
                {
                    "protein_sequence_id": (
                        f"openvax:protein-sequence:v{sequence_groups.PROTEIN_SEQUENCE_IDENTITY_VERSION}:sha256:{sha}"
                    ),
                    "sequence_sha256": sha,
                    "entity_ids": list(eids),
                    "protein_group_labels": labels,
                    "categories": cats,
                    "gene_ids": list(self._sha_to_genes.get(sha, ())),
                    "n_protein_groups": len(eids),
                    "has_unsafe_sharing": "Unsafe" in cats,
                    "has_selenocysteine": self._sha_has_u.get(sha, False),
                }
            )
        return pd.DataFrame(
            rows,
            columns=[
                "protein_sequence_id",
                "sequence_sha256",
                "entity_ids",
                "protein_group_labels",
                "categories",
                "gene_ids",
                "n_protein_groups",
                "has_unsafe_sharing",
                "has_selenocysteine",
            ],
        )

    def unsafe_ninemers(
        self,
        *,
        k: int = cta_sequence_overlap.K,
        aa20_only: bool = False,
        unsafe_entity_ids: Iterable[str] | None = None,
    ) -> frozenset[str]:
        """Full-isoform k-mer blacklist union over all qualified isoforms of ``Unsafe`` PEGs.

        Requires sequence strings to be populated on ``edges`` (available whenever built
        from species sequence tables or Ensembl proteomes).
        """
        if not self._sha_to_seq:
            raise ValueError(
                f"ProteoformGraph for {self.species!r} was built without amino-acid sequences; "
                "build with sequences populated to extract k-mers"
            )
        if unsafe_entity_ids is None:
            target_eids = {
                eid for eid, meta in self._entity_meta.items() if meta["category"] == "Unsafe"
            }
        else:
            target_eids = {str(e) for e in unsafe_entity_ids}
        seqs = {
            self._sha_to_seq[sha]
            for eid in target_eids
            for sha in self._entity_to_shas.get(eid, ())
            if sha in self._sha_to_seq
        }
        return cta_sequence_overlap.sequence_ninemers(seqs, k=k, aa20_only=aa20_only)

    def summary(self) -> dict[str, object]:
        """Compact summary metrics across both primary and all-isoform layers."""
        prim = self.primary_layer()
        shared = self.shared_alternate_isoforms()
        return {
            "species": self.species,
            "n_protein_groups": len(prim),
            "n_genes_with_qualified_isoforms": len(self._gene_to_shas),
            "n_unique_qualified_sequences": len(self._sha_to_genes),
            "n_multi_isoform_protein_groups": int((prim["total_isoform_count"] >= 2).sum())
            if not prim.empty
            else 0,
            "n_selenocysteine_protein_groups": int(prim["has_selenocysteine"].sum())
            if not prim.empty
            else 0,
            "n_non_aug_start_protein_groups": int(prim["has_non_aug_start"].sum())
            if not prim.empty
            else 0,
            "n_shared_alternate_isoforms": len(shared),
            "n_shared_with_unsafe": int(shared["has_unsafe_sharing"].sum())
            if not shared.empty
            else 0,
        }


def build_proteoform_graph(
    species: Species | str | int = "human",
    *,
    edges: pd.DataFrame | None = None,
    catalog: pd.DataFrame | None = None,
) -> ProteoformGraph:
    """Build the two-layer ``Gene <-> ProteinSequence`` graph for ``species``.

    For human, reads all qualified primary-locus AA21 isoforms from
    :func:`oncoref.translation_qualification.records` joined against
    :func:`oncoref.species_target_selection.packaged_species_results`. For dog and mouse,
    reads all protein-coding isoforms from
    :func:`oncoref.species_target_selection.packaged_species_sequences`.
    """
    from . import species_target_selection as sts
    from . import translation_qualification as tq

    resolved = resolve_species(species)
    cat = catalog.copy() if catalog is not None else sts.packaged_species_results(resolved)
    if edges is not None:
        return ProteoformGraph(resolved.name, edges, cat)

    gene_to_entity: dict[str, str] = {}
    rep_shas_by_entity: dict[str, set[str]] = {}
    for row in cat.itertuples(index=False):
        eid = str(row.entity_id)
        for gid in json.loads(str(row.member_gene_ids)):
            gene_to_entity[str(gid)] = eid
        raw_reps = getattr(row, "representative_sequence_sha256s", "[]")
        reps = json.loads(str(raw_reps)) if raw_reps and str(raw_reps).strip() else []
        rep_shas_by_entity[eid] = {str(s).lower() for s in reps}

    if resolved.taxon_id == 9606:
        recs = tq.records()
        qual = recs[recs["target_qualified"].astype(bool)].copy()
        qual["entity_id"] = qual["gene_id"].map(gene_to_entity).fillna("")
        qual = qual[qual["entity_id"].ne("")]
        shas = qual["sequence_sha256"].astype(str).str.lower()
        is_primary = [
            sha in rep_shas_by_entity.get(eid, set())
            for eid, sha in zip(qual["entity_id"].tolist(), shas.tolist())
        ]
        edge_df = pd.DataFrame(
            {
                "gene_id": qual["gene_id"].astype(str).to_numpy(),
                "entity_id": qual["entity_id"].astype(str).to_numpy(),
                "transcript_id": qual["transcript_id"].astype(str).to_numpy(),
                "protein_id": qual["protein_id"].astype(str).to_numpy(),
                "sequence_sha256": shas.to_numpy(),
                "is_primary": is_primary,
                "has_selenocysteine": (
                    qual["has_selenocysteine"].astype(bool).to_numpy()
                    if "has_selenocysteine" in qual.columns
                    else [False] * len(qual)
                ),
                "non_aug_start": (
                    qual["non_aug_start"].astype(bool).to_numpy()
                    if "non_aug_start" in qual.columns
                    else [False] * len(qual)
                ),
            }
        )
        return ProteoformGraph(resolved.name, edge_df, cat)

    seq_df = sts.packaged_species_sequences(resolved)
    if seq_df.empty:
        edge_df = pd.DataFrame(
            columns=[
                "gene_id",
                "entity_id",
                "transcript_id",
                "protein_id",
                "sequence",
                "sequence_sha256",
                "is_primary",
                "has_selenocysteine",
                "non_aug_start",
            ]
        )
        return ProteoformGraph(resolved.name, edge_df, cat)
    seqs = seq_df["sequence"].fillna("").astype(str)
    shas = seq_df["sequence_sha256"].fillna("").astype(str).str.lower()
    is_prim = (
        seq_df["matches_representative_sequence"].fillna(False).astype(bool)
        if "matches_representative_sequence" in seq_df.columns
        else pd.Series(False, index=seq_df.index)
    )
    edge_df = pd.DataFrame(
        {
            "gene_id": seq_df["gene_id"].astype(str).to_numpy(),
            "entity_id": seq_df["entity_id"].astype(str).to_numpy(),
            "transcript_id": seq_df["transcript_id"].astype(str).to_numpy(),
            "protein_id": seq_df["protein_id"].astype(str).to_numpy(),
            "sequence": seqs.to_numpy(),
            "sequence_sha256": shas.to_numpy(),
            "is_primary": is_prim.to_numpy(),
            "has_selenocysteine": seqs.str.contains("U", regex=False).to_numpy(),
            "non_aug_start": [False] * len(seq_df),
        }
    )
    return ProteoformGraph(resolved.name, edge_df, cat)


@lru_cache(maxsize=4)
def _cached_proteoform_graph(species_name: str) -> ProteoformGraph:
    return build_proteoform_graph(species_name)


_register_derived_cache(_cached_proteoform_graph.cache_clear)


def proteoform_graph(species: Species | str | int = "human") -> ProteoformGraph:
    """Return the cached bipartite ``Gene <-> ProteinSequence`` graph for ``species``."""
    return _cached_proteoform_graph(resolve_species(species).name)
