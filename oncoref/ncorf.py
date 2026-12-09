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

"""Translated non-canonical ORF (uORF / uoORF / dORF / intORF / lncORF) integration via ``orfdata``.

Implements OncoRef's non-canonical ORF screening contract
(:data:`oncoref.sequence_bundle.NCORF_TE_CONTRACT_ID`) without ever mixing non-canonical ORFs
into canonical Ensembl protein-equivalence group counts:

- **Catalog provenance & availability:** :func:`ncorf_catalog_status` reports every installed
  and available ``orfdata`` Ribo-seq / mass-spectrometry ORF catalog across OncoRef's
  supported species (human ``9606``, mouse ``10090``, and explicit absence-of-catalog reporting
  for dog ``9615``).
- **Host-gene safety & CTA cross-referencing:** :func:`load_translated_orfs`, :func:`uorfs`,
  and :func:`cta_host_ncorfs` map empirically translated ORFs onto canonical OncoRef genes and
  Protein Equivalence Groups (``entity_id``), attaching each host locus's OncoRef safety
  classification (``CTA``, ``Cancer Antigen only``, ``Reproductive Antigen only``,
  ``Unsafe``, ``Other``) and empirical translation proof (Ribo-seq studies and MS peptides).
- **Somatic ncORF self-proteome peptide screen:** :func:`screen_peptides_against_somatic_ncorfs`
  indexes exact ``k``-mers from empirically translated uORFs/dORFs/ncORFs hosted on somatic
  ``Unsafe`` or ``Other`` genes so canonical CTA targets and user peptide lists can be screened
  for hidden non-canonical self-proteome cross-reactivity (e.g. ``BTN1A1`` vs ``BTN3A2`` dORF,
  ``ZNF479``/``ZNF560``/``ZNF679`` vs ``ZNF117``/``ZNF678``/``ZNF83`` uORFs).

``orfdata`` is imported lazily so minimal core installations of ``oncoref`` continue to import
without optional genome/ORF dependencies.
"""

from __future__ import annotations

from collections.abc import Iterable
from typing import Any

import pandas as pd

from . import developmental, sequence_bundle
from .species import resolve_species
from .species_target_selection import packaged_species_results

#: Canonical upstream ORF biotypes across GENCODE Phase 1, Chang 2025, and RibORF 2.0.
UORF_BIOTYPES: frozenset[str] = frozenset({"uORF", "uoORF"})

#: Normalization map harmonizing ORF biotype labels across ``orfdata`` catalogs.
BIOTYPE_ALIASES: dict[str, str] = {
    "uorf": "uORF",
    "uoorf": "uoORF",
    "dorf": "dORF",
    "doorf": "doORF",
    "intorf": "intORF",
    "iorf": "intORF",
    "lncrna": "lncORF",
    "lncorf": "lncORF",
    "processed_transcript": "processed_transcript",
}

_SPECIES_TO_ORFDATA: dict[str, str] = {
    "human": "homo_sapiens",
    "mouse": "mus_musculus",
    "dog": "canis_familiaris",
}

_SOMATIC_RISK_CLASSIFICATIONS: frozenset[str] = frozenset(
    {
        "Unsafe",
        "Other:Expression",
        "Other:Review",
        "Other:Unscreened tissue",
    }
)


def _require_orfdata() -> Any:
    try:
        import orfdata
    except ImportError as exc:
        raise ImportError(
            "oncoref.ncorf requires the optional `orfdata` package (`pip install orfdata`)."
        ) from exc
    return orfdata


def _normalize_biotype(raw: str | None) -> str:
    text = str(raw or "").strip()
    if not text:
        return "unknown"
    return BIOTYPE_ALIASES.get(text.lower(), text)


def _extract_start_codon(record: Any) -> str:
    direct = getattr(record, "start_codon", None)
    if direct:
        return str(direct)
    ctx = getattr(record, "initiation_context", None)
    if ctx is not None and getattr(ctx, "start_codon", None):
        return str(ctx.start_codon)
    return ""


def _resolve_species_catalog_names(species_name: str, catalogs: str | list[str] | None) -> Any:
    if catalogs is not None:
        return catalogs
    if species_name == "human":
        return "bundled"
    return None


def ncorf_catalog_status(*, species: str | None = "all") -> pd.DataFrame:
    """Return provenance and local availability of ``orfdata`` translated ncORF/uORF catalogs."""
    orfdata = _require_orfdata()
    if species is None or species == "all":
        wanted = ("human", "dog", "mouse")
    else:
        wanted = (resolve_species(species).name,)

    wanted_orfdata = {_SPECIES_TO_ORFDATA[s]: s for s in wanted}
    rows: list[dict[str, Any]] = []
    seen_species: set[str] = set()
    for item in orfdata.list_data():
        if getattr(item, "kind", None) != "catalog":
            continue
        item_species = tuple(getattr(item, "species", ()) or ())
        matched_sp = next((wanted_orfdata[s] for s in item_species if s in wanted_orfdata), None)
        if matched_sp is None:
            continue
        seen_species.add(matched_sp)
        rows.append(
            {
                "species": matched_sp,
                "taxon_id": resolve_species(matched_sp).taxon_id,
                "catalog_name": str(item.name),
                "version": str(item.version),
                "title": str(item.title),
                "status": str(item.status),
                "origin": str(item.origin or ""),
                "acquire": str(item.acquire or ""),
                "install_command": str(item.command or ""),
                "path": str(item.path or ""),
            }
        )

    for sp in wanted:
        if sp not in seen_species:
            rows.append(
                {
                    "species": sp,
                    "taxon_id": resolve_species(sp).taxon_id,
                    "catalog_name": "",
                    "version": "",
                    "title": f"No translated ncORF/uORF catalog currently available in orfdata for {sp}",
                    "status": "unavailable_for_species",
                    "origin": "",
                    "acquire": "",
                    "install_command": "",
                    "path": "",
                }
            )
    return pd.DataFrame(rows)


def load_translated_orfs(
    *,
    species: str = "human",
    catalogs: str | list[str] | None = None,
    orf_types: Iterable[str] | None = None,
    ms_only: bool = False,
) -> pd.DataFrame:
    """Load empirically translated ncORFs/uORFs from ``orfdata`` annotated with OncoRef host-gene safety.

    Parameters
    ----------
    species
        ``"human"`` (default) or ``"mouse"`` (other species raise if no ``orfdata`` catalog exists).
    catalogs
        Passed directly to ``orfdata.load_catalog(...)``. Defaults to ``"bundled"`` for human
        (the offline GENCODE Phase 1 7,264-ORF Ribo-seq + MS catalog shipped inside ``orfdata``)
        and the species default catalog set for mouse. Pass ``"all"`` or explicit names such as
        ``["bundled", "ncorf-mammals-human"]`` to include additional installed catalogs.
    orf_types
        Optional ORF biotype filter (e.g. ``["uORF", "uoORF"]``, ``["dORF"]``, ``["intORF"]``).
        Case-insensitive and alias-normalized.
    ms_only
        If ``True``, retain only ORFs with empirical mass-spectrometry peptide confirmation.
    """
    orfdata = _require_orfdata()
    resolved = resolve_species(species)
    cat_arg = _resolve_species_catalog_names(resolved.name, catalogs)
    cat = orfdata.load_catalog(species=_SPECIES_TO_ORFDATA[resolved.name], catalogs=cat_arg)

    gidx = developmental.gene_index(species=resolved.name)
    gid_to_eid = dict(zip(gidx["ensembl_gene_id"], gidx["entity_id"]))
    gid_to_sym = dict(zip(gidx["ensembl_gene_id"], gidx["symbol"]))

    ts = packaged_species_results(resolved)
    ts_by_eid = {str(r["entity_id"]): r for r in ts.to_dict("records")}

    wanted_types = {_normalize_biotype(t) for t in orf_types} if orf_types is not None else None
    rows: list[dict[str, Any]] = []
    for rec in cat.records:
        raw_biotype = str(getattr(rec, "biotype", "") or "")
        norm_biotype = _normalize_biotype(raw_biotype)
        if wanted_types is not None and norm_biotype not in wanted_types:
            continue

        peptides = tuple(getattr(rec, "peptides", ()) or ())
        ribo_studies = tuple(getattr(rec, "ribosome_studies", ()) or ())
        has_ms = len(peptides) > 0
        # All orfdata Ribo-seq catalogs (including Chang 2025 where study metadata lives in source)
        # require empirical ribosome-profiling periodicity or MS confirmation.
        source_name = str(getattr(rec, "source", "") or getattr(cat, "source", "") or "")
        has_ribo = len(ribo_studies) > 0 or any(
            tok in source_name.lower() for tok in ("gencode", "ribo", "ncorf", "chang", "yang")
        )
        if ms_only and not has_ms:
            continue

        gid = str(getattr(rec, "gene_id", "") or "").split(".", 1)[0]
        eid = gid_to_eid.get(gid, "")
        host_rec = ts_by_eid.get(eid) if eid else None
        seq = str(getattr(rec, "protein_sequence", "") or "")

        rows.append(
            {
                "species": resolved.name,
                "taxon_id": resolved.taxon_id,
                "orf_id": str(getattr(rec, "orf_id", "") or ""),
                "orf_type": norm_biotype,
                "raw_biotype": raw_biotype,
                "host_ensembl_gene_id": gid,
                "host_symbol": gid_to_sym.get(gid, str(getattr(rec, "gene_name", "") or "")),
                "host_entity_id": eid,
                "host_protein_group_label": str(host_rec["protein_group_label"])
                if host_rec is not None
                else "",
                "host_category": str(host_rec["category"])
                if host_rec is not None
                else "Non-coding / Unmapped",
                "host_classification": str(host_rec["classification"])
                if host_rec is not None
                else "Non-coding / Unmapped",
                "host_is_cta": bool(host_rec["is_cta"]) if host_rec is not None else False,
                "host_is_cancer_antigen": bool(host_rec["is_cancer_antigen"])
                if host_rec is not None
                else False,
                "host_is_reproductive_antigen": bool(host_rec["is_reproductive_antigen"])
                if host_rec is not None
                else False,
                "host_normal_reference_tpm": float(host_rec["normal_reference_tpm"])
                if host_rec is not None and pd.notna(host_rec.get("normal_reference_tpm"))
                else float("nan"),
                "host_tumor_max_tpm": float(host_rec["tumor_max_tpm"])
                if host_rec is not None and pd.notna(host_rec.get("tumor_max_tpm"))
                else float("nan"),
                "transcript_id": str(getattr(rec, "transcript_id", "") or ""),
                "contig": str(getattr(rec, "contig", "") or ""),
                "strand": str(getattr(rec, "strand", "") or ""),
                "start_codon": _extract_start_codon(rec),
                "aa_length": len(seq),
                "protein_sequence": seq,
                "n_riboseq_studies": len(ribo_studies),
                "n_ms_peptides": len(peptides),
                "has_riboseq": has_ribo,
                "has_ms_peptide": has_ms,
                "passes_translation_gate": bool(has_ribo or has_ms),
                "catalog_source": source_name,
                "genome_build": str(getattr(rec, "genome_build", "") or ""),
                "contract_id": sequence_bundle.NCORF_TE_CONTRACT_ID,
            }
        )

    out = pd.DataFrame(rows)
    out.attrs["contract_id"] = sequence_bundle.NCORF_TE_CONTRACT_ID
    out.attrs["species"] = resolved.name
    return out


def uorfs(
    gene: str | Iterable[str] | None = None,
    *,
    species: str = "human",
    host_category: str | None = None,
    ms_only: bool = False,
    catalogs: str | list[str] | None = None,
) -> pd.DataFrame:
    """Return empirically translated upstream ORFs (``uORF`` and ``uoORF``) from ``orfdata``.

    Filter optionally by host gene identifier(s) (Ensembl gene ID, symbol, synonym, or
    ``entity_id``) and/or OncoRef host category (e.g. ``"CTA"``, ``"Cancer Antigen only"``,
    ``"Unsafe"``).
    """
    df = load_translated_orfs(
        species=species,
        catalogs=catalogs,
        orf_types=UORF_BIOTYPES,
        ms_only=ms_only,
    )
    if df.empty:
        return df
    if host_category is not None:
        df = df[
            df["host_category"].eq(host_category) | df["host_classification"].eq(host_category)
        ].reset_index(drop=True)
    if gene is not None:
        queries = [gene] if isinstance(gene, str) else list(gene)
        qdf = developmental.resolve_gene_queries(queries, species=species)
        q_raw = {str(x).strip().upper() for x in queries}
        q_gids = {x for x in qdf["ensembl_gene_id"].tolist() if x}
        q_eids = {x for x in qdf["entity_id"].tolist() if x}
        q_syms = {x.upper() for x in qdf["symbol"].tolist() if x}
        mask = (
            df["host_ensembl_gene_id"].isin(q_gids)
            | df["host_entity_id"].isin(q_eids)
            | df["host_symbol"].str.upper().isin(q_syms)
            | df["host_protein_group_label"].str.upper().isin(q_raw)
        )
        df = df[mask].reset_index(drop=True)
    return df


def cta_host_ncorfs(
    *,
    species: str = "human",
    orf_types: Iterable[str] | None = None,
    include_ca_and_ra: bool = False,
    catalogs: str | list[str] | None = None,
) -> pd.DataFrame:
    """Return empirically translated uORFs/ncORFs hosted on OncoRef ``CTA`` (or CA/RA) genes."""
    df = load_translated_orfs(species=species, catalogs=catalogs, orf_types=orf_types)
    if df.empty:
        return df
    if include_ca_and_ra:
        mask = df["host_is_cancer_antigen"].astype(bool) | df[
            "host_is_reproductive_antigen"
        ].astype(bool)
    else:
        mask = df["host_is_cta"].astype(bool)
    return (
        df[mask]
        .sort_values(
            ["host_is_cta", "host_protein_group_label", "orf_type", "aa_length"],
            ascending=[False, True, True, False],
        )
        .reset_index(drop=True)
    )


def screen_peptides_against_somatic_ncorfs(
    targets_or_peptides: Iterable[str] | None = None,
    *,
    species: str = "human",
    k: int = 9,
    catalogs: str | list[str] | None = None,
    download: bool = False,
) -> pd.DataFrame:
    """Screen canonical CTA/CA-only proteins or user peptides against somatic ``Unsafe|Other`` ncORFs.

    Checks exact ``k``-mer matches against empirically translated uORFs, dORFs, intORFs, and
    processed-transcript ORFs hosted on somatic ``Unsafe`` or ``Other`` normal genes to catch
    non-canonical self-proteome cross-reactivity invisible to canonical CDS subtraction.
    """
    if k < 6:
        raise ValueError(f"k must be >= 6; got {k}")
    resolved = resolve_species(species)
    orfs = load_translated_orfs(species=resolved.name, catalogs=catalogs)
    somatic = orfs[orfs["host_classification"].isin(_SOMATIC_RISK_CLASSIFICATIONS)]

    somatic_index: dict[str, list[dict[str, Any]]] = {}
    for rec in somatic.to_dict("records"):
        seq = str(rec.get("protein_sequence") or "")
        if len(seq) < k:
            continue
        seen_in_orf: set[str] = set()
        for i in range(len(seq) - k + 1):
            kmer = seq[i : i + k]
            if kmer in seen_in_orf:
                continue
            seen_in_orf.add(kmer)
            somatic_index.setdefault(kmer, []).append(rec)

    queries: list[tuple[str, str, str]] = []
    if targets_or_peptides is None:
        if resolved.taxon_id != 9606:
            raise ValueError(
                "Default canonical CTA/CA-only sequence scanning currently supports species='human'; "
                "pass explicit peptide/protein sequences via targets_or_peptides for other species."
            )
        ts = packaged_species_results(resolved)
        gidx = developmental.gene_index(species="human")
        gid_to_eid = dict(zip(gidx["ensembl_gene_id"], gidx["entity_id"]))
        eid_to_cls = dict(zip(ts["entity_id"], ts["classification"]))
        eid_to_lbl = dict(zip(ts["entity_id"], ts["protein_group_label"]))
        ca_eids = set(ts.loc[ts["is_cancer_antigen"].astype(bool), "entity_id"])
        sb_df = sequence_bundle.sequences_table(download=download)
        sb_df = sb_df.assign(
            _eid=sb_df["gene_id"].astype(str).str.split(".").str[0].map(gid_to_eid)
        )
        cands = sb_df[sb_df["_eid"].isin(ca_eids)].drop_duplicates(subset=["_eid", "sequence"])
        for row in cands.to_dict("records"):
            eid = str(row["_eid"])
            queries.append(
                (
                    eid_to_lbl.get(eid, eid),
                    eid_to_cls.get(eid, ""),
                    str(row.get("sequence") or ""),
                )
            )
    else:
        for i, seq in enumerate(targets_or_peptides, start=1):
            clean = str(seq).strip().upper()
            if clean:
                queries.append((f"query_{i}", "user_peptide", clean))

    hits: list[dict[str, Any]] = []
    for label, target_cls, seq in queries:
        if len(seq) < k:
            continue
        seen_pairs: set[tuple[str, str]] = set()
        for i in range(len(seq) - k + 1):
            kmer = seq[i : i + k]
            matched_orfs = somatic_index.get(kmer)
            if not matched_orfs:
                continue
            for mrec in matched_orfs:
                key = (kmer, str(mrec["orf_id"]))
                if key in seen_pairs:
                    continue
                seen_pairs.add(key)
                hits.append(
                    {
                        "target_label": label,
                        "target_classification": target_cls,
                        "matched_kmer": kmer,
                        "k": k,
                        "somatic_orf_id": str(mrec["orf_id"]),
                        "somatic_orf_type": str(mrec["orf_type"]),
                        "somatic_host_symbol": str(mrec["host_symbol"]),
                        "somatic_host_entity_id": str(mrec["host_entity_id"]),
                        "somatic_host_classification": str(mrec["host_classification"]),
                        "somatic_orf_has_ms": bool(mrec["has_ms_peptide"]),
                        "somatic_orf_catalog": str(mrec["catalog_source"]),
                        "contract_id": sequence_bundle.NCORF_TE_CONTRACT_ID,
                    }
                )

    cols = [
        "target_label",
        "target_classification",
        "matched_kmer",
        "k",
        "somatic_orf_id",
        "somatic_orf_type",
        "somatic_host_symbol",
        "somatic_host_entity_id",
        "somatic_host_classification",
        "somatic_orf_has_ms",
        "somatic_orf_catalog",
        "contract_id",
    ]
    return pd.DataFrame(hits, columns=cols)


def somatic_ncorf_background_records(
    *,
    species: str = "human",
    catalogs: str | list[str] | None = None,
    orf_types: Iterable[str] | None = None,
    ms_only: bool = False,
) -> pd.DataFrame:
    """Return somatic ``Unsafe|Other`` translated ncORFs formatted as peptide-subtraction records.

    Intended for :func:`oncoref.peptide_subtraction.apply_somatic_ncorfs` and
    :meth:`oncoref.peptide_subtraction.PeptideIndex.with_somatic_ncorfs` so downstream
    TCR/pMHC pipelines can optionally subtract empirically translated somatic uORFs/dORFs/ncORFs
    alongside the canonical self-proteome without ever conflating ncORFs with canonical PEGs.
    """
    resolved = resolve_species(species)
    orfs = load_translated_orfs(
        species=resolved.name,
        catalogs=catalogs,
        orf_types=orf_types,
        ms_only=ms_only,
    )
    cols = [
        "entity_id",
        "gene_id",
        "transcript_id",
        "protein_group_label",
        "classification",
        "orf_id",
        "orf_type",
        "catalog_source",
        "sequence",
        "is_somatic_ncorf",
    ]
    if orfs.empty:
        out = pd.DataFrame(columns=cols)
        out.attrs["species"] = resolved.name
        out.attrs["contract_id"] = sequence_bundle.NCORF_TE_CONTRACT_ID
        return out
    somatic = orfs[
        orfs["host_classification"].isin(_SOMATIC_RISK_CLASSIFICATIONS)
        & orfs["protein_sequence"].astype(str).str.len().gt(0)
    ].copy()
    out = pd.DataFrame(
        {
            "entity_id": somatic["host_entity_id"].astype(str).to_numpy(),
            "gene_id": somatic["host_ensembl_gene_id"].astype(str).to_numpy(),
            "transcript_id": somatic["transcript_id"].astype(str).to_numpy(),
            "protein_group_label": somatic["host_protein_group_label"].astype(str).to_numpy(),
            "classification": somatic["host_classification"].astype(str).to_numpy(),
            "orf_id": somatic["orf_id"].astype(str).to_numpy(),
            "orf_type": somatic["orf_type"].astype(str).to_numpy(),
            "catalog_source": somatic["catalog_source"].astype(str).to_numpy(),
            "sequence": somatic["protein_sequence"].astype(str).str.upper().to_numpy(),
            "is_somatic_ncorf": True,
        },
        columns=cols,
    )
    out.attrs["species"] = resolved.name
    out.attrs["contract_id"] = sequence_bundle.NCORF_TE_CONTRACT_ID
    return out


def score_ncorf_candidates(
    *,
    species: str = "human",
    orf_types: Iterable[str] | None = None,
    host_categories: Iterable[str] = (
        "CTA",
        "Cancer Antigen only",
        "Reproductive Antigen only",
    ),
    catalogs: str | list[str] | None = None,
    k: int = 9,
    ms_only: bool = False,
) -> pd.DataFrame:
    """Score empirically translated uORFs/ncORFs hosted on clean OncoRef target genes.

    Combines ``orfdata`` translation proof (Ribo-seq studies and MS peptides), OncoRef host-gene
    tumor/normal/reproductive expression, exact ``k``-mer uniqueness against somatic
    ``Unsafe|Other`` translated ncORFs, and an explicit :data:`NCORF_TE_CONTRACT_ID` gate audit
    (recording that tumor-vs-normal ribosome-profiling translational efficiency ``TE`` remains a
    required downstream experimental/cohort gate).
    """
    if k < 6:
        raise ValueError(f"k must be >= 6; got {k}")
    resolved = resolve_species(species)
    all_orfs = load_translated_orfs(
        species=resolved.name,
        catalogs=catalogs,
        orf_types=None,
        ms_only=False,
    )
    cols = [
        "species",
        "taxon_id",
        "orf_id",
        "orf_type",
        "host_entity_id",
        "host_ensembl_gene_id",
        "host_symbol",
        "host_protein_group_label",
        "host_category",
        "host_classification",
        "host_sex_restriction_code",
        "host_normal_reference_tpm",
        "host_tumor_max_tpm",
        "host_tumor_fold",
        "host_reproductive_fold",
        "start_codon",
        "aa_length",
        "n_riboseq_studies",
        "n_ms_peptides",
        "has_riboseq",
        "has_ms_peptide",
        "passes_translation_gate",
        "total_kmers",
        "somatic_ncorf_matched_kmers",
        "unique_vs_somatic_ncorf_kmers",
        "somatic_ncorf_clean_pct",
        "te_gate_status",
        "catalog_source",
        "protein_sequence",
        "contract_id",
    ]
    if all_orfs.empty:
        return pd.DataFrame(columns=cols)

    # Index somatic Unsafe|Other ncORF k-mers from the same catalog universe
    somatic_kmers: set[str] = set()
    somatic_rows = all_orfs[all_orfs["host_classification"].isin(_SOMATIC_RISK_CLASSIFICATIONS)]
    for seq_raw in somatic_rows["protein_sequence"].astype(str):
        seq = seq_raw.upper()
        if len(seq) >= k:
            for i in range(len(seq) - k + 1):
                somatic_kmers.add(seq[i : i + k])

    wanted_cats = {str(c) for c in host_categories}
    cand = all_orfs[all_orfs["host_category"].isin(wanted_cats)].copy()
    if orf_types is not None:
        wanted_types = {_normalize_biotype(t) for t in orf_types}
        cand = cand[cand["orf_type"].isin(wanted_types)]
    if ms_only:
        cand = cand[cand["has_ms_peptide"].astype(bool)]
    if cand.empty:
        return pd.DataFrame(columns=cols)

    ts = packaged_species_results(resolved)
    ts_by_eid = {str(r["entity_id"]): r for r in ts.to_dict("records")}

    out_rows: list[dict[str, Any]] = []
    for rec in cand.to_dict("records"):
        eid = str(rec["host_entity_id"])
        host_rec = ts_by_eid.get(eid, {})
        seq = str(rec.get("protein_sequence") or "").upper()
        if len(seq) >= k:
            uniq_kmers = {seq[i : i + k] for i in range(len(seq) - k + 1)}
            tot_k = len(uniq_kmers)
            hit_k = sum(1 for km in uniq_kmers if km in somatic_kmers)
            clean_k = tot_k - hit_k
            clean_pct = round(100.0 * clean_k / tot_k, 2) if tot_k else 0.0
        else:
            tot_k, hit_k, clean_k, clean_pct = 0, 0, 0, 0.0

        t_fold_raw = host_rec.get("tumor_fold")
        r_fold_raw = host_rec.get("reproductive_fold")
        out_rows.append(
            {
                "species": resolved.name,
                "taxon_id": resolved.taxon_id,
                "orf_id": str(rec["orf_id"]),
                "orf_type": str(rec["orf_type"]),
                "host_entity_id": eid,
                "host_ensembl_gene_id": str(rec["host_ensembl_gene_id"]),
                "host_symbol": str(rec["host_symbol"]),
                "host_protein_group_label": str(rec["host_protein_group_label"]),
                "host_category": str(rec["host_category"]),
                "host_classification": str(rec["host_classification"]),
                "host_sex_restriction_code": str(host_rec.get("sex_restriction_code") or ""),
                "host_normal_reference_tpm": float(rec["host_normal_reference_tpm"]),
                "host_tumor_max_tpm": float(rec["host_tumor_max_tpm"]),
                "host_tumor_fold": (
                    float(t_fold_raw)
                    if t_fold_raw is not None and pd.notna(t_fold_raw)
                    else float("nan")
                ),
                "host_reproductive_fold": (
                    float(r_fold_raw)
                    if r_fold_raw is not None and pd.notna(r_fold_raw)
                    else float("nan")
                ),
                "start_codon": str(rec["start_codon"]),
                "aa_length": int(rec["aa_length"]),
                "n_riboseq_studies": int(rec["n_riboseq_studies"]),
                "n_ms_peptides": int(rec["n_ms_peptides"]),
                "has_riboseq": bool(rec["has_riboseq"]),
                "has_ms_peptide": bool(rec["has_ms_peptide"]),
                "passes_translation_gate": bool(rec["passes_translation_gate"]),
                "total_kmers": tot_k,
                "somatic_ncorf_matched_kmers": hit_k,
                "unique_vs_somatic_ncorf_kmers": clean_k,
                "somatic_ncorf_clean_pct": clean_pct,
                "te_gate_status": (
                    "host_clean_ribo_or_ms_supported_pending_tumor_te"
                    if bool(rec["passes_translation_gate"])
                    else "unverified_translation"
                ),
                "catalog_source": str(rec["catalog_source"]),
                "protein_sequence": seq,
                "contract_id": sequence_bundle.NCORF_TE_CONTRACT_ID,
            }
        )

    out = pd.DataFrame(out_rows, columns=cols)
    out = out.sort_values(
        ["has_ms_peptide", "host_tumor_fold", "aa_length", "host_protein_group_label"],
        ascending=[False, False, False, True],
        na_position="last",
    ).reset_index(drop=True)
    out.attrs["contract_id"] = sequence_bundle.NCORF_TE_CONTRACT_ID
    out.attrs["species"] = resolved.name
    return out


__all__ = [
    "BIOTYPE_ALIASES",
    "UORF_BIOTYPES",
    "cta_host_ncorfs",
    "load_translated_orfs",
    "ncorf_catalog_status",
    "score_ncorf_candidates",
    "screen_peptides_against_somatic_ncorfs",
    "somatic_ncorf_background_records",
    "uorfs",
]
