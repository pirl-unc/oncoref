# Licensed under the Apache License, Version 2.0.
"""Centralized ``ProteinGroup`` and gene/alias resolution across human, dog, and mouse.

OncoRef collapses identical-sequence translations within a species reference into one
``ProteinGroup`` (stored internally under an immutable ``PEG:...`` hash ``entity_id``).
Every public lookup surface—:func:`oncoref.antigens.resolve`,
:func:`oncoref.antigens.explain`, :func:`oncoref.antigens.subtract`,
:func:`oncoref.species_target_selection.packaged_species_results`,
:func:`oncoref.target_selection.results`, :func:`oncoref.developmental.resolve_gene_queries`,
and :func:`oncoref.cta_literature.current_attestations`—delegates to this single module
so gene IDs, canonical symbols, HGNC/MGI/VGNC synonyms, curated immunology aliases,
and OncoRef protein-group display names never drift across APIs.

Resolution follows a strict, deterministic precedence ladder (higher tiers always win;
ambiguous multi-group labels return every matching ``ProteinGroup`` rather than silently
truncating):

1. ``entity_id`` — exact ``PEG:...`` or ``UNTRANSLATED:...`` ID.
2. ``ensembl_gene_id`` — exact, version-stripped (``ENSG00000184033.10``), or
   alt-haplotype / exact-protein-sequence migrated Ensembl gene ID.
3. ``entrez_id`` — pure numeric NCBI GeneID (never falls through into symbol maps).
4. ``protein_group_name`` — exact then case-insensitive match on OncoRef's
   ``protein_group_label`` or ``protein_group_id`` (e.g. ``NY-ESO-1``, ``MAGEA2/B``).
5. ``member_symbol`` — exact then case-insensitive canonical symbol of any locus inside
   the protein group (e.g. ``CTAG1A``, ``CTAG1B``, ``SSX2B``, ``CT47A10``, ``LOC100856762``).
6. ``curated_alias`` — curated CTA/immunology protein names (``LAGE-1``, ``LAGE-2``,
   ``ESO1``, ``KK-LC-1``, ``Brachyury``, ``Survivin``, ``ESP-1``, ``MART-1``, ``gp100``,
   ``P1A``) and species nomination aliases.
7. ``registry_synonym`` — official HGNC / NCBI / MGI / VGNC withdrawn symbols & synonyms
   (e.g. ``CXorf61`` → ``CT83``, ``T`` → ``TBXT``, ``Rhox2`` → ``Rhox2a/Rhox2e``).
8. ``normalized_alias`` — unambiguous hyphen/punctuation-stripped match (length ≥ 3),
   e.g. ``MAGE-A4`` → ``MAGEA4``, ``MAGE-A3`` → ``MAGEA3``, ``LAGE1`` → ``CTAG2``.
"""

from __future__ import annotations

import json
import re
from collections.abc import Iterable
from dataclasses import dataclass
from functools import lru_cache
from typing import Any

import pandas as pd

from . import gene_ids
from .load_dataset import _register_derived_cache, get_data
from .species import Species, resolve_species

# Curated, unambiguous immunology / CTA / protein display aliases keyed by
# normalize_alias_key(alias) -> canonical target label or symbol per species.
CURATED_ALIASES_BY_SPECIES: dict[str, dict[str, str]] = {
    "human": {
        "NYESO1": "NY-ESO-1",
        "LAGE2": "NY-ESO-1",
        "LAGE2A": "NY-ESO-1",
        "LAGE2B": "NY-ESO-1",
        "ESO1": "NY-ESO-1",
        "CT61": "NY-ESO-1",
        "LAGE1": "CTAG2",
        "LAGE1A": "CTAG2",
        "LAGE1B": "CTAG2",
        "ESO2": "CTAG2",
        "CT62": "CTAG2",
        "KKLC1": "CT83",
        "CXORF61": "CT83",
        "BRACHYURY": "TBXT",
        "SURVIVIN": "BIRC5",
        "API4": "BIRC5",
        "EPR1": "BIRC5",
        "ESP1": "PRSS21",
        "TESTISIN": "PRSS21",
        "MART1": "MLANA",
        "MELANA": "MLANA",
        "GP100": "PMEL",
        "PMEL17": "PMEL",
        "SILV": "PMEL",
        "WT1": "WT1",
        "HER2": "ERBB2",
        "TROP2": "TACSTD2",
        "PDL1": "CD274",
        "B7H1": "CD274",
        "PD1": "PDCD1",
        "HOMTES14": "SYCP1",
        "SCP1": "SYCP1",
        "HOMTES85": "LUZP4",
        "MAPE": "PRAME",
        "OIP4": "PRAME",
    },
    "mouse": {
        "P1A": "Trap1a",
        "P1A1": "Trap1a",
    },
    "dog": {},
}


_NON_ALNUM_ASCII_RE = re.compile(r"[^A-Za-z0-9]+")


def normalize_alias_key(text: object) -> str:
    """Case- and punctuation-insensitive alphanumeric key (e.g. ``'MAGE-A4'`` -> ``'MAGEA4'``)."""
    if text is None:
        return ""
    if type(text) is str:
        if not text:
            return ""
        if text.isascii():
            return text.upper() if text.isalnum() else _NON_ALNUM_ASCII_RE.sub("", text).upper()
        return "".join(ch for ch in text.upper() if ch.isalnum())
    if gene_ids._is_missing_identifier(text):
        return ""
    s = str(text)
    if s.isascii():
        return s.upper() if s.isalnum() else _NON_ALNUM_ASCII_RE.sub("", s).upper()
    return "".join(ch for ch in s.upper() if ch.isalnum())


@dataclass(frozen=True)
class ProteinGroup:
    """One identical-sequence protein group in a species catalog.

    Provides plain-language access to a species protein group (stored internally under
    an immutable ``PEG:...`` ``entity_id`` hash).
    """

    id: str
    name: str
    species: str
    taxon_id: int
    category: str
    classification: str
    member_gene_ids: tuple[str, ...]
    member_symbols: tuple[str, ...]
    matched_via: str = ""
    row_index: int = -1

    @property
    def entity_id(self) -> str:
        """Backward-compatible alias for ``id`` (the immutable ``PEG:...`` key)."""
        return self.id

    @property
    def member_count(self) -> int:
        return len(self.member_gene_ids)

    def with_match_source(self, matched_via: str) -> ProteinGroup:
        return ProteinGroup(
            id=self.id,
            name=self.name,
            species=self.species,
            taxon_id=self.taxon_id,
            category=self.category,
            classification=self.classification,
            member_gene_ids=self.member_gene_ids,
            member_symbols=self.member_symbols,
            matched_via=matched_via,
            row_index=self.row_index,
        )

    def to_dict(self) -> dict[str, Any]:
        return {
            "id": self.id,
            "name": self.name,
            "species": self.species,
            "taxon_id": self.taxon_id,
            "category": self.category,
            "classification": self.classification,
            "member_gene_ids": list(self.member_gene_ids),
            "member_symbols": list(self.member_symbols),
            "member_count": self.member_count,
            "matched_via": self.matched_via,
        }


@dataclass(frozen=True)
class ResolutionResult:
    """Structured outcome of resolving a single identifier against a species catalog."""

    query: str
    species: str
    matches: tuple[ProteinGroup, ...]
    matched_via: str

    @property
    def matched(self) -> bool:
        return bool(self.matches)

    @property
    def ambiguous(self) -> bool:
        return len(self.matches) > 1

    @property
    def primary(self) -> ProteinGroup | None:
        return self.matches[0] if self.matches else None

    @property
    def row_indices(self) -> list[int]:
        return [m.row_index for m in self.matches if m.row_index >= 0]

    @property
    def entity_ids(self) -> tuple[str, ...]:
        return tuple(m.id for m in self.matches)


def _append_unique(mapping: dict[str, list[int]], key: str, idx: int) -> None:
    if not key:
        return
    bucket = mapping.get(key)
    if bucket is None:
        mapping[key] = [idx]
    elif idx not in bucket:
        bucket.append(idx)


def _freeze_index_map(raw: dict[str, list[int]]) -> dict[str, tuple[int, ...]]:
    return {k: tuple(v) for k, v in raw.items()}


class ProteinGroupIndex:
    """O(1) cached lookup index for one species' packaged protein-group catalog."""

    def __init__(
        self,
        *,
        species: str,
        taxon_id: int,
        groups: tuple[ProteinGroup, ...],
        by_entity_id: dict[str, tuple[int, ...]],
        by_gene_id: dict[str, tuple[int, ...]],
        by_entrez: dict[str, tuple[int, ...]],
        by_group_name_exact: dict[str, tuple[int, ...]],
        by_group_name_ci: dict[str, tuple[int, ...]],
        by_member_symbol_exact: dict[str, tuple[int, ...]],
        by_member_symbol_ci: dict[str, tuple[int, ...]],
        by_curated_alias_norm: dict[str, tuple[int, ...]],
        by_registry_synonym_exact: dict[str, tuple[int, ...]],
        by_registry_synonym_ci: dict[str, tuple[int, ...]],
        by_normalized_alias: dict[str, tuple[int, ...]],
    ) -> None:
        self.species = species
        self.taxon_id = taxon_id
        self.groups = groups
        self.by_entity_id = by_entity_id
        self.by_gene_id = by_gene_id
        self.by_entrez = by_entrez
        self.by_group_name_exact = by_group_name_exact
        self.by_group_name_ci = by_group_name_ci
        self.by_member_symbol_exact = by_member_symbol_exact
        self.by_member_symbol_ci = by_member_symbol_ci
        self.by_curated_alias_norm = by_curated_alias_norm
        self.by_registry_synonym_exact = by_registry_synonym_exact
        self.by_registry_synonym_ci = by_registry_synonym_ci
        self.by_normalized_alias = by_normalized_alias

    def _pack(self, query: str, idxs: tuple[int, ...], via: str) -> ResolutionResult:
        return ResolutionResult(
            query=query,
            species=self.species,
            matches=tuple(self.groups[i].with_match_source(via) for i in idxs),
            matched_via=via,
        )

    def resolve(self, raw_query: str) -> ResolutionResult:
        """Resolve one gene ID, symbol, alias, or protein-group name in O(1) time."""
        if gene_ids._is_missing_identifier(raw_query):
            return ResolutionResult(query="", species=self.species, matches=(), matched_via="")
        q = str(raw_query).strip()
        if not q:
            return ResolutionResult(query=q, species=self.species, matches=(), matched_via="")

        # 1. Exact entity_id (PEG:... / UNTRANSLATED:...)
        if q in self.by_entity_id:
            return self._pack(q, self.by_entity_id[q], "entity_id")

        # 2. Ensembl gene ID (exact, version-stripped .N preserving _PAR_Y, or migrated/exact-seq alias)
        q_unver = gene_ids.unversioned(q).upper()
        if q_unver in self.by_gene_id:
            return self._pack(q, self.by_gene_id[q_unver], "ensembl_gene_id")

        # 3. Pure numeric Entrez GeneID (never fall through to symbol tables)
        if q.isdigit():
            if q in self.by_entrez:
                return self._pack(q, self.by_entrez[q], "entrez_id")
            return ResolutionResult(query=q, species=self.species, matches=(), matched_via="")

        # 4. Exact then case-insensitive OncoRef protein-group label / ID
        if q in self.by_group_name_exact:
            return self._pack(q, self.by_group_name_exact[q], "protein_group_name")
        q_up = q.upper()
        if q_up in self.by_group_name_ci:
            return self._pack(q, self.by_group_name_ci[q_up], "protein_group_name")

        # 5. Canonical member gene symbol (exact then case-insensitive)
        if q in self.by_member_symbol_exact:
            return self._pack(q, self.by_member_symbol_exact[q], "member_symbol")
        if q_up in self.by_member_symbol_ci:
            return self._pack(q, self.by_member_symbol_ci[q_up], "member_symbol")

        # 6. Curated immunology / CTA / nomination aliases
        q_norm = normalize_alias_key(q)
        if q_norm and q_norm in self.by_curated_alias_norm:
            return self._pack(q, self.by_curated_alias_norm[q_norm], "curated_alias")

        # 7. Official registry synonyms & withdrawn symbols (HGNC / NCBI / MGI / VGNC)
        if q in self.by_registry_synonym_exact:
            return self._pack(q, self.by_registry_synonym_exact[q], "registry_synonym")
        if q_up in self.by_registry_synonym_ci:
            return self._pack(q, self.by_registry_synonym_ci[q_up], "registry_synonym")

        # 8. Unambiguous punctuation/hyphen-normalized match (length >= 3)
        if len(q_norm) >= 3 and q_norm in self.by_normalized_alias:
            return self._pack(q, self.by_normalized_alias[q_norm], "normalized_alias")

        return ResolutionResult(query=q, species=self.species, matches=(), matched_via="")


@lru_cache(maxsize=4)
def load_protein_group_index(species_name: str) -> ProteinGroupIndex:
    """Build and cache the centralized ``ProteinGroupIndex`` for ``human``, ``dog``, or ``mouse``."""
    from . import species_antigens, species_synonyms, species_target_selection

    resolved = resolve_species(species_name)
    df = species_target_selection.packaged_species_results(resolved, copy=False)
    meta = species_target_selection.packaged_species_metadata(resolved) or {}

    try:
        syn_idx = species_synonyms.load_species_synonyms(resolved.name)
    except FileNotFoundError:
        syn_idx = None

    by_entity_id: dict[str, list[int]] = {}
    by_gene_id: dict[str, list[int]] = {}
    by_entrez: dict[str, list[int]] = {}
    by_group_name_exact: dict[str, list[int]] = {}
    by_group_name_ci: dict[str, list[int]] = {}
    by_member_symbol_exact: dict[str, list[int]] = {}
    by_member_symbol_ci: dict[str, list[int]] = {}
    by_curated_alias_norm: dict[str, list[int]] = {}
    by_registry_synonym_exact: dict[str, list[int]] = {}
    by_registry_synonym_ci: dict[str, list[int]] = {}

    groups_list: list[ProteinGroup] = []
    eid_to_idx: dict[str, int] = {}

    n_rows = len(df)
    eids_col = df["entity_id"].tolist()
    lbls_col = df["protein_group_label"].tolist()
    pgids_col = (
        df["protein_group_id"].tolist() if "protein_group_id" in df.columns else [None] * n_rows
    )
    cats_col = df["category"].tolist() if "category" in df.columns else [None] * n_rows
    clss_col = df["classification"].tolist() if "classification" in df.columns else [None] * n_rows
    members_col = df["member_gene_ids"].tolist()
    entity_records = syn_idx.entity_records if syn_idx is not None else None
    canon_gene_idx = gene_ids._canonical_gene_index() if resolved.taxon_id == 9606 else None
    ens_aliases = gene_ids.ensembl_id_aliases() if resolved.taxon_id == 9606 else None

    for row_idx, (eid_raw, lbl_raw, pgid_raw, cat_raw, cls_raw, members_raw) in enumerate(
        zip(eids_col, lbls_col, pgids_col, cats_col, clss_col, members_col)
    ):
        eid = "" if eid_raw is None else str(eid_raw)
        lbl = "" if lbl_raw is None else str(lbl_raw)
        pgid = "" if pgid_raw is None else str(pgid_raw)
        cat = "" if cat_raw is None else str(cat_raw)
        cls = "" if cls_raw is None else str(cls_raw)
        rec = entity_records.get(eid) if entity_records is not None else None
        if rec is not None:
            members = rec["member_gene_ids"]
            member_syms_t = rec["canonical_symbols"]
        else:
            raw_m = "[]" if members_raw is None else str(members_raw)
            if (
                raw_m.startswith('["')
                and raw_m.endswith('"]')
                and '","' not in raw_m
                and "\\" not in raw_m
            ):
                members = (raw_m[2:-2],)
            else:
                members = tuple(str(g) for g in json.loads(raw_m))
            member_syms_t = ()

        if not member_syms_t:
            member_syms: list[str] = []
            if canon_gene_idx is not None and ens_aliases is not None:
                for gid in members:
                    hit = canon_gene_idx.get(ens_aliases.get(gid, gid))
                    if hit is None and ("." in gid or not gid.startswith("ENSG")):
                        sym = gene_ids.canonical_gene_symbol(gid)
                    else:
                        sym = hit[0] if hit is not None else None
                    if sym:
                        member_syms.append(sym)
            if not member_syms and lbl and not gene_ids.is_ensembl_gene_id(lbl):
                member_syms.append(lbl)
            member_syms_t = tuple(dict.fromkeys(member_syms))

        pg = ProteinGroup(
            id=eid,
            name=lbl,
            species=resolved.name,
            taxon_id=resolved.taxon_id,
            category=cat,
            classification=cls,
            member_gene_ids=members,
            member_symbols=member_syms_t,
            row_index=row_idx,
        )
        groups_list.append(pg)
        eid_to_idx[eid] = row_idx

        _append_unique(by_entity_id, eid, row_idx)
        for gid in members:
            _append_unique(by_gene_id, gene_ids.unversioned(gid).upper(), row_idx)

        is_identity_conflict = bool(rec is not None and rec.get("identity_conflict"))
        quarantined_syms = syn_idx.ambiguous_symbols_ci if syn_idx is not None else frozenset()

        if not (is_identity_conflict and lbl.upper() in quarantined_syms):
            _append_unique(by_group_name_exact, lbl, row_idx)
            _append_unique(by_group_name_ci, lbl.upper(), row_idx)
        if pgid and pgid != lbl and not (is_identity_conflict and pgid.upper() in quarantined_syms):
            _append_unique(by_group_name_exact, pgid, row_idx)
            _append_unique(by_group_name_ci, pgid.upper(), row_idx)

        for sym in member_syms_t:
            if is_identity_conflict and sym.upper() in quarantined_syms:
                continue
            _append_unique(by_member_symbol_exact, sym, row_idx)
            _append_unique(by_member_symbol_ci, sym.upper(), row_idx)
        # Also allow slash-delimited full symbol components (e.g. "Rhox2a/Rhox2e" -> "Rhox2a", "Rhox2e")
        # skipping contracted suffix fragments like "-CORT" (from "CENPS/-CORT") or "NB-GUCA1A".
        member_syms_upper = {s.upper() for s in member_syms_t}
        for part in lbl.split("/"):
            p = part.strip()
            if (
                len(p) >= 3
                and not p.startswith("-")
                and (not member_syms_upper or p.upper() in member_syms_upper or "-" not in p)
                and not (is_identity_conflict and p.upper() in quarantined_syms)
            ):
                _append_unique(by_member_symbol_exact, p, row_idx)
                _append_unique(by_member_symbol_ci, p.upper(), row_idx)

    # Fold in packaged species symbol_index (e.g. dog symbol-index.csv.gz)
    if sym_ds := meta.get("symbol_index"):
        raw_sym_idx = species_target_selection._symbol_index_for_species(resolved.name, sym_ds)
        quarantined_syms = syn_idx.ambiguous_symbols_ci if syn_idx is not None else frozenset()
        for sym, gids in raw_sym_idx.items():
            for gid in gids:
                for row_idx in by_gene_id.get(gene_ids.unversioned(gid).upper(), ()):
                    rec_r = (
                        entity_records.get(groups_list[row_idx].id)
                        if entity_records is not None
                        else None
                    )
                    if (
                        rec_r is not None
                        and rec_r.get("identity_conflict")
                        and sym.upper() in quarantined_syms
                    ):
                        continue
                    _append_unique(by_member_symbol_exact, sym, row_idx)
                    _append_unique(by_member_symbol_ci, sym.upper(), row_idx)

    # Fold in unified SpeciesSynonymIndex (works for human, dog, and mouse!)
    if syn_idx is not None:
        for alt_gid, (canon_gid, _tier) in syn_idx.gene_id_map.items():
            eid = syn_idx.gene_to_entity.get(canon_gid)
            if eid is not None and eid in eid_to_idx:
                _append_unique(by_gene_id, gene_ids.unversioned(alt_gid).upper(), eid_to_idx[eid])
        for alt_gid, (eid, _tier) in syn_idx.peg_paralog_gene_id_map.items():
            if eid in eid_to_idx:
                _append_unique(by_gene_id, gene_ids.unversioned(alt_gid).upper(), eid_to_idx[eid])
        for ez, (canon_gid, _tier) in syn_idx.entrez_map.items():
            eid = syn_idx.gene_to_entity.get(canon_gid)
            if eid is not None and eid in eid_to_idx:
                _append_unique(by_entrez, str(ez), eid_to_idx[eid])

        for sym, (canon_gid, tier) in syn_idx.symbol_exact_map.items():
            eid = syn_idx.gene_to_entity.get(canon_gid)
            if eid is None or eid not in eid_to_idx:
                continue
            ridx = eid_to_idx[eid]
            if tier == "canonical_symbol":
                _append_unique(by_member_symbol_exact, sym, ridx)
                _append_unique(by_member_symbol_ci, sym.upper(), ridx)
            else:
                _append_unique(by_registry_synonym_exact, sym, ridx)

        for sym_up, (canon_gid, tier) in syn_idx.symbol_ci_map.items():
            eid = syn_idx.gene_to_entity.get(canon_gid)
            if eid is None or eid not in eid_to_idx:
                continue
            ridx = eid_to_idx[eid]
            if tier == "canonical_symbol":
                _append_unique(by_member_symbol_ci, sym_up, ridx)
            else:
                _append_unique(by_registry_synonym_ci, sym_up, ridx)

        for sym_up, (eid, _tier) in syn_idx.peg_paralog_symbol_ci_map.items():
            if eid in eid_to_idx:
                _append_unique(by_registry_synonym_ci, sym_up, eid_to_idx[eid])

    # Fold in human Ensembl alt-haplotype & NCBI synonyms directly (belt-and-suspenders),
    # preserving exact-case vs safe case-insensitive synonym distinctions.
    if resolved.taxon_id == 9606:
        for alt_gid, primary_gid in gene_ids.ensembl_id_aliases().items():
            for ridx in by_gene_id.get(primary_gid.upper(), ()):
                _append_unique(by_gene_id, alt_gid.upper(), ridx)
        exact_syns, ci_syns = gene_ids._symbol_synonym_indexes()
        for alias, official in exact_syns.items():
            target_idxs = by_member_symbol_ci.get(official.upper()) or by_group_name_ci.get(
                official.upper()
            )
            if target_idxs:
                for ridx in target_idxs:
                    _append_unique(by_registry_synonym_exact, alias, ridx)
        for alias_up, official in ci_syns.items():
            target_idxs = by_member_symbol_ci.get(official.upper()) or by_group_name_ci.get(
                official.upper()
            )
            if target_idxs:
                for ridx in target_idxs:
                    _append_unique(by_registry_synonym_ci, alias_up, ridx)

    # Curated species snapshot nomination aliases (lightweight direct read; avoids
    # constructing and double-validating the full v2 CTAEvidenceSnapshot on cold start).
    try:
        for cand_id, cand_label, cand_gids in species_antigens.nomination_aliases(resolved):
            cand_idxs: list[int] = []
            for gid in cand_gids:
                hits = (
                    by_gene_id.get(gene_ids.unversioned(gid).upper())
                    or by_entrez.get(gid)
                    or by_member_symbol_exact.get(gid)
                    or ()
                )
                for ridx in hits:
                    if ridx not in cand_idxs:
                        cand_idxs.append(ridx)
            if not cand_idxs:
                continue
            for tok in (
                cand_id,
                cand_label,
                f"nomination:{resolved.taxon_id}:{cand_id}",
            ):
                t_str = tok.strip()
                if not t_str:
                    continue
                if t_str.startswith("nomination:"):
                    for ridx in cand_idxs:
                        _append_unique(by_entity_id, t_str, ridx)
                else:
                    norm_k = normalize_alias_key(t_str)
                    if norm_k:
                        for ridx in cand_idxs:
                            _append_unique(by_curated_alias_norm, norm_k, ridx)
    except Exception:
        pass

    # Unambiguous legacy CTA aliases anchored strictly by canonical Ensembl gene ID
    if resolved.taxon_id == 9606:
        try:
            cta_legacy = get_data("cancer-testis-antigens", copy=False)
            if {"Ensembl_Gene_ID", "Aliases"} <= set(cta_legacy.columns):
                legacy_alias_hits: dict[str, set[int]] = {}
                for gid_raw, aliases_raw in zip(
                    cta_legacy["Ensembl_Gene_ID"].tolist(),
                    cta_legacy["Aliases"].tolist(),
                ):
                    if not isinstance(aliases_raw, str) or not aliases_raw.strip():
                        continue
                    g_key = gene_ids.resolve_ensembl_id(str(gid_raw)).upper()
                    ridxs = by_gene_id.get(g_key)
                    if not ridxs:
                        continue
                    for alias in aliases_raw.split(";"):
                        ak = normalize_alias_key(alias)
                        if len(ak) >= 3:
                            legacy_alias_hits.setdefault(ak, set()).update(ridxs)
                for ak, rset in legacy_alias_hits.items():
                    if len(rset) == 1:
                        _append_unique(by_curated_alias_norm, ak, next(iter(rset)))
        except Exception:
            pass

    # Explicit curated immunology / CTA aliases take highest precedence inside Tier 6
    for norm_alias, target_name in CURATED_ALIASES_BY_SPECIES.get(resolved.name, {}).items():
        t_up = target_name.upper()
        t_idxs = by_group_name_ci.get(t_up) or by_member_symbol_ci.get(t_up)
        if t_idxs:
            by_curated_alias_norm[norm_alias] = list(t_idxs)

    # Tier 8: unambiguous punctuation/hyphen-normalized index (length >= 3),
    # respecting species_synonyms.ambiguous_symbols_ci quarantine so ambiguous
    # cross-locus symbols (e.g. mouse ABETA, dog COX1) are never bypassed.
    quarantined_norm: set[str] = set()
    if syn_idx is not None:
        for amb in syn_idx.ambiguous_symbols_ci:
            nk = normalize_alias_key(amb)
            if nk:
                quarantined_norm.add(nk)
    norm_owner: dict[str, int] = {}
    for source_map in (
        by_group_name_exact,
        by_member_symbol_exact,
        by_registry_synonym_exact,
    ):
        for sym, idxs in source_map.items():
            nk = normalize_alias_key(sym)
            if len(nk) < 3 or nk in quarantined_norm:
                continue
            prev = norm_owner.get(nk)
            if prev == -1:
                continue
            if len(idxs) > 1:
                norm_owner[nk] = -1
            else:
                idx0 = idxs[0]
                if prev is None:
                    norm_owner[nk] = idx0
                elif prev != idx0:
                    norm_owner[nk] = -1
    by_normalized_alias: dict[str, tuple[int, ...]] = {
        nk: (owner,) for nk, owner in norm_owner.items() if owner != -1
    }

    return ProteinGroupIndex(
        species=resolved.name,
        taxon_id=resolved.taxon_id,
        groups=tuple(groups_list),
        by_entity_id=_freeze_index_map(by_entity_id),
        by_gene_id=_freeze_index_map(by_gene_id),
        by_entrez=_freeze_index_map(by_entrez),
        by_group_name_exact=_freeze_index_map(by_group_name_exact),
        by_group_name_ci=_freeze_index_map(by_group_name_ci),
        by_member_symbol_exact=_freeze_index_map(by_member_symbol_exact),
        by_member_symbol_ci=_freeze_index_map(by_member_symbol_ci),
        by_curated_alias_norm=_freeze_index_map(by_curated_alias_norm),
        by_registry_synonym_exact=_freeze_index_map(by_registry_synonym_exact),
        by_registry_synonym_ci=_freeze_index_map(by_registry_synonym_ci),
        by_normalized_alias=by_normalized_alias,
    )


_register_derived_cache(load_protein_group_index.cache_clear)


def resolve_with_provenance(
    query: str, *, species: Species | str | int = "human"
) -> ResolutionResult:
    """Resolve one identifier to its ``ResolutionResult`` (matches + ``matched_via``)."""
    resolved = resolve_species(species)
    return load_protein_group_index(resolved.name).resolve(query)


def resolve(query: str, *, species: Species | str | int = "human") -> list[ProteinGroup]:
    """Resolve a gene ID, symbol, alias, or protein-group name to matching :class:`ProteinGroup` objects.

    Returns an empty list if unknown, a 1-element list for unambiguous matches, or
    multiple :class:`ProteinGroup` items when a symbol maps to distinct protein sequences
    (e.g. ``DUSP13B`` in human, ``Fam90a1b`` in mouse).
    """
    return list(resolve_with_provenance(query, species=species).matches)


def resolve_row_indices(species: Species | str | int, query: str) -> list[int]:
    """Return O(1) packaged-catalog row indices matching ``query`` in ``species``."""
    return resolve_with_provenance(query, species=species).row_indices


def resolve_many(queries: Iterable[str], *, species: Species | str | int = "human") -> pd.DataFrame:
    """Batch-resolve identifiers into a tidy ``DataFrame`` preserving unmatched rows."""
    resolved = resolve_species(species)
    idx = load_protein_group_index(resolved.name)
    rows: list[dict[str, Any]] = []
    for raw in queries:
        res = idx.resolve(str(raw))
        if not res.matches:
            rows.append(
                {
                    "query": str(raw),
                    "matched": False,
                    "ambiguous": False,
                    "matched_via": "",
                    "entity_id": "",
                    "protein_group_id": "",
                    "protein_group_name": "",
                    "category": "",
                    "classification": "",
                    "member_gene_ids": "",
                    "member_symbols": "",
                    "species": resolved.name,
                }
            )
            continue
        for pg in res.matches:
            rows.append(
                {
                    "query": str(raw),
                    "matched": True,
                    "ambiguous": res.ambiguous,
                    "matched_via": res.matched_via,
                    "entity_id": pg.id,
                    "protein_group_id": pg.id,
                    "protein_group_name": pg.name,
                    "category": pg.category,
                    "classification": pg.classification,
                    "member_gene_ids": ";".join(pg.member_gene_ids),
                    "member_symbols": ";".join(pg.member_symbols),
                    "species": resolved.name,
                }
            )
    return pd.DataFrame(rows)


__all__ = [
    "CURATED_ALIASES_BY_SPECIES",
    "ProteinGroup",
    "ProteinGroupIndex",
    "ResolutionResult",
    "load_protein_group_index",
    "normalize_alias_key",
    "resolve",
    "resolve_many",
    "resolve_row_indices",
    "resolve_with_provenance",
]
