"""Regression tests for #837: AA21 selenocysteine, validated non-AUG starts, and ProteoformGraph."""

from __future__ import annotations

import json

import pandas as pd
import pytest

from oncoref import (
    antigens,
    cta_sequence_overlap,
    sequence_groups,
    target_selection,
    transcript_selection,
    translation_qualification,
)
from oncoref.proteoform_graph import (
    ProteoformGraph,
    contains_selenocysteine,
    filter_aa20_peptides,
)


def _base_annotation(**overrides):
    return {
        "contig": "1",
        "gene_biotype": "protein_coding",
        "transcript_biotype": "protein_coding",
        "cds_bases": 300,
        "start_codon_bases": 3,
        "stop_codon_bases": 3,
        "tags": ["MANE_Select"],
        **overrides,
    }


# --- AA21 selenocysteine & validated non-AUG start qualification ------------------------


def test_translation_qualification_admits_aa21_u_and_rejects_ambiguities():
    seleno = translation_qualification.qualify("MACDEFGHUKLMNP*", _base_annotation())
    assert seleno["target_qualified"] is True
    assert seleno["has_selenocysteine"] is True
    assert seleno["non_aug_start"] is False
    assert seleno["qualification_reasons"] == []

    # X, B, Z, J, O, and internal * remain rejected.
    for bad in ("X", "B", "Z", "J", "O", "*"):
        res = translation_qualification.qualify(f"MACDEF{bad}GHIK", _base_annotation())
        assert res["target_qualified"] is False
        assert "ambiguous_or_interrupted_sequence" in res["qualification_reasons"]

    # valid_segments defaults to strict AA20 runs and admits U when opted in.
    aa20 = translation_qualification.valid_segments("MARTXACD*EFGUHIK")
    assert [s["sequence"] for s in aa20] == ["MART", "ACD", "EFG", "HIK"]
    aa21 = translation_qualification.valid_segments("MARTXACD*EFGUHIK", allow_selenocysteine=True)
    assert [s["sequence"] for s in aa21] == ["MART", "ACD", "EFGUHIK"]


def test_translation_qualification_admits_mane_non_aug_starts_but_rejects_truncated():
    # Validated MANE_Select non-AUG start (e.g. EIF4G2 GUG / TEAD3 AUU) has no start_codon row
    # and no cds_start_NF tag, with complete in-frame CDS.
    non_aug = translation_qualification.qualify(
        "VACDEFGHIKLMNP*",
        _base_annotation(start_codon_bases=0, tags=["MANE_Select"]),
    )
    assert non_aug["target_qualified"] is True
    assert non_aug["non_aug_start"] is True

    # Genuine 5'-truncated transcript (cds_start_NF) or unvalidated non-MANE missing start_codon
    # must still fail qualification.
    truncated = translation_qualification.qualify(
        "VACDEFGHIKLMNP*",
        _base_annotation(start_codon_bases=0, tags=["MANE_Select", "cds_start_NF"]),
    )
    assert truncated["target_qualified"] is False
    assert "incomplete_start" in truncated["qualification_reasons"]
    assert "incomplete_annotation_tag" in truncated["qualification_reasons"]

    unvalidated = translation_qualification.qualify(
        "VACDEFGHIKLMNP*",
        _base_annotation(start_codon_bases=0, tags=["gencode_basic"]),
    )
    assert unvalidated["target_qualified"] is False
    assert "incomplete_start" in unvalidated["qualification_reasons"]


def test_human_selenoproteins_and_non_aug_starts_are_selected_in_shipped_tables():
    recs = translation_qualification.records()
    assert int(recs["has_selenocysteine"].sum()) >= 85
    assert int(recs["non_aug_start"].sum()) >= 9

    selected = transcript_selection.records().set_index("gene_id")
    ts = target_selection.results().set_index("protein_group_label")
    for sym in ("DIO1", "DIO2", "DIO3", "GPX4", "SELENOP", "SELENOV", "EIF4G2", "TEAD3", "PRPS1L1"):
        row = ts.loc[sym]
        assert bool(row["identity_translation_pass"]) is True, sym
        rep_shas = json.loads(str(row["representative_sequence_sha256s"]))
        assert len(rep_shas) == 1, sym
        gids = json.loads(str(row["member_gene_ids"]))
        assert selected.loc[gids[0], "selection_status"] == "selected", sym


# --- Peptide boundary AA20/AA21 filtering & k-mer overlap -------------------------------


def test_filter_aa20_peptides_and_sequence_ninemers():
    aa20, seleno = filter_aa20_peptides(["ACDEFGHIK", "ACDEFGHUK", "LMNPQRSTV", "ULMNPQRST"])
    assert aa20 == ["ACDEFGHIK", "LMNPQRSTV"]
    assert seleno == ["ACDEFGHUK", "ULMNPQRST"]
    assert contains_selenocysteine("ACDEFGHUK") is True
    assert contains_selenocysteine("ACDEFGHIK") is False

    # sequence_ninemers preserves U by default and breaks at X/O/*; aa20_only=True breaks at U too.
    seq = "ACDEFGHIKULMNPQRSTVWY"
    all_9 = cta_sequence_overlap.sequence_ninemers([seq])
    aa20_9 = cta_sequence_overlap.sequence_ninemers([seq], aa20_only=True)
    assert "CDEFGHIKU" in all_9
    assert "CDEFGHIKU" not in aa20_9
    assert "ACDEFGHIK" in aa20_9
    assert "LMNPQRSTV" in aa20_9
    assert cta_sequence_overlap.sequence_ninemers(["ACDEFXGHIK"]) == frozenset()


# --- Bipartite Gene <-> ProteinSequence ProteoformGraph across human, mouse, dog --------


def test_human_proteoform_graph_exposes_primary_and_all_isoform_layers():
    graph = antigens.proteoform_graph("human")
    summary = graph.summary()
    assert summary["species"] == "human"
    assert summary["n_protein_groups"] == 19893
    assert summary["n_multi_isoform_protein_groups"] >= 14000
    assert summary["n_selenocysteine_protein_groups"] >= 24
    assert summary["n_non_aug_start_protein_groups"] >= 9
    assert summary["n_shared_alternate_isoforms"] >= 20

    # Explicitly surfaces multi-PEG shared alternate isoforms (e.g., SPAG11A / SPAG11B).
    shared = graph.shared_alternate_isoforms()
    label_sets = [set(labels) for labels in shared["protein_group_labels"]]
    assert any({"SPAG11A", "SPAG11B"} <= s for s in label_sets)

    # Sequence-to-ProteinGroup lookup returns every sharing PEG for that alternate isoform.
    spag_row = shared[
        shared["protein_group_labels"].map(lambda ls: {"SPAG11A", "SPAG11B"} <= set(ls))
    ].iloc[0]
    pgs = graph.sequence_protein_groups(spag_row["protein_sequence_id"])
    assert {"SPAG11A", "SPAG11B"} <= {pg.name for pg in pgs}


@pytest.mark.parametrize("species", ["mouse", "dog"])
def test_nonhuman_proteoform_graph_builds_with_all_isoform_unsafe_ninemers(species):
    graph = antigens.proteoform_graph(species)
    summary = graph.summary()
    assert summary["species"] == species
    assert summary["n_protein_groups"] > 10000
    assert summary["n_unique_qualified_sequences"] > 10000


def test_synthetic_proteoform_graph_all_isoform_unsafe_blacklisting():
    catalog = pd.DataFrame(
        [
            {
                "entity_id": "PEG:unsafe1",
                "protein_group_label": "UNSAFE_A",
                "category": "Unsafe",
                "classification": "Unsafe",
                "member_gene_ids": '["G_UNSAFE"]',
            },
            {
                "entity_id": "PEG:cta1",
                "protein_group_label": "CTA_B",
                "category": "CTA",
                "classification": "CTA",
                "member_gene_ids": '["G_CTA"]',
            },
        ]
    )
    # Primary isoform of UNSAFE_A differs from its alternate splice isoform, which shares an
    # exact selenocysteine-containing 9-mer with CTA_B.
    edges = pd.DataFrame(
        [
            {
                "gene_id": "G_UNSAFE",
                "entity_id": "PEG:unsafe1",
                "transcript_id": "T1",
                "protein_id": "P1",
                "sequence": "MAAAAAAAAAA",
                "sequence_sha256": sequence_groups.protein_sequence_id("MAAAAAAAAAA").rsplit(
                    ":", 1
                )[-1],
                "is_primary": True,
                "has_selenocysteine": False,
                "non_aug_start": False,
            },
            {
                "gene_id": "G_UNSAFE",
                "entity_id": "PEG:unsafe1",
                "transcript_id": "T2",
                "protein_id": "P2",
                "sequence": "MACDEFGHUKLM",
                "sequence_sha256": sequence_groups.protein_sequence_id("MACDEFGHUKLM").rsplit(
                    ":", 1
                )[-1],
                "is_primary": False,
                "has_selenocysteine": True,
                "non_aug_start": False,
            },
            {
                "gene_id": "G_CTA",
                "entity_id": "PEG:cta1",
                "transcript_id": "T3",
                "protein_id": "P3",
                "sequence": "MACDEFGHUKLM",
                "sequence_sha256": sequence_groups.protein_sequence_id("MACDEFGHUKLM").rsplit(
                    ":", 1
                )[-1],
                "is_primary": True,
                "has_selenocysteine": True,
                "non_aug_start": False,
            },
        ]
    )
    graph = ProteoformGraph("human", edges, catalog)
    # All-isoform Unsafe 9-mer blacklist catches the alternate splice isoform's U-bearing 9-mer.
    blacklist = graph.unsafe_ninemers()
    assert "ACDEFGHUK" in blacklist
    assert "ACDEFGHUK" not in graph.unsafe_ninemers(aa20_only=True)
    # Primary layer reports explicit alternative isoform count & selenocysteine flag.
    prim = graph.primary_layer().set_index("entity_id")
    assert int(prim.loc["PEG:unsafe1", "alternative_isoform_count"]) == 1
    assert bool(prim.loc["PEG:unsafe1", "has_selenocysteine"]) is True
    # Shared alternate isoform table flags Unsafe sharing explicitly.
    shared = graph.shared_alternate_isoforms()
    assert len(shared) == 1
    assert bool(shared.iloc[0]["has_unsafe_sharing"]) is True
    assert bool(shared.iloc[0]["has_selenocysteine"]) is True
