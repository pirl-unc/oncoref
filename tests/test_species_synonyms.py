"""Tests for sequence-anchored mouse and dog protein/gene synonym indexes."""

from __future__ import annotations

import oncoref
from oncoref.species_synonyms import load_species_synonyms


def test_mouse_sequence_synonyms_resolve_olfr_by_exact_protein_sequence():
    idx = oncoref.for_species("mouse").references.sequence_synonyms()
    assert idx.species == "mouse"
    assert idx.taxon_id == 10090
    assert idx.summary["canonical_pegs"] == 21433
    assert idx.summary["exact_sequence_symbol_aliases"] >= 1500
    assert idx.summary["or_gene_ids"] >= 1100

    # mm9/mm10 legacy Olfr1507 resolves to GRCm39 Or4e5 via exact amino-acid sequence identity
    gid, eid, tier = idx.resolve_one("Olfr1507")
    assert gid == "ENSMUSG00000059887"
    assert eid == "PEG:fe7536350e4b455bd89e"
    assert tier == "exact_protein_sequence_symbol"
    assert gid in idx.or_gene_ids

    # Lookup by PEG ID, canonical symbol, historical symbol, and protein sequence SHA-256 all agree
    rec = idx.synonyms_for("Olfr1507")
    assert rec is not None
    assert rec["protein_group_label"] == "Or4e5"
    assert "Olfr1507" in rec["exact_sequence_symbols"]
    sha = rec["representative_sequence_sha256s"][0]
    assert idx.synonyms_for(sha) == rec
    assert idx.synonyms_for(eid) == rec
    assert idx.synonyms_for("Or4e5") == rec


def test_mouse_official_withdrawn_mgi_renames_have_distinct_tier():
    idx = load_species_synonyms("mouse")
    for old_sym, expected_label in (
        ("Zcchc5", "Rtl3"),
        ("Gm14409", "Zfp1010"),
        ("A630095E13Rik", "Pate14"),
    ):
        gid, eid, tier = idx.resolve_one(old_sym)
        assert gid is not None
        assert eid is not None
        assert tier == "registry_withdrawn_symbol"
        assert idx.entity_records[eid]["protein_group_label"] == expected_label


def test_noncoding_and_other_official_loci_are_never_hijacked():
    m_idx = load_species_synonyms("mouse")
    for blocked in ("H19", "Trac", "Rnu1a1", "Vmn1r186", "Phf11", "Dbhos"):
        gid, eid, tier = m_idx.resolve_one(blocked)
        assert gid is None, (
            f"Mouse non-target official symbol {blocked!r} hijacked -> {gid} ({tier})"
        )
        assert eid is None

    d_idx = load_species_synonyms("dog")
    for blocked in ("BOP1", "PHF19"):
        gid, eid, tier = d_idx.resolve_one(blocked)
        assert gid is None, f"Dog non-target official symbol {blocked!r} hijacked -> {gid} ({tier})"
        assert eid is None


def test_numeric_and_short_registry_noise_excluded_from_symbol_maps():
    for sp in ("mouse", "dog"):
        idx = load_species_synonyms(sp)
        for sym_up, (_gid, tier) in idx.symbol_ci_map.items():
            assert not sym_up.isdigit(), f"Pure-digit token {sym_up!r} leaked into {sp} symbol map"
            if tier == "registry_synonym":
                assert len(sym_up) > 2, (
                    f"Short nickname {sym_up!r} leaked into {sp} registry_synonym"
                )
        # Pure-digit non-Entrez tokens must never fall through to symbols
        gid, _eid, tier = idx.resolve_one("100042724")
        if gid is not None:
            assert tier == "entrez_gene_id"


def test_same_peg_paralogs_preserved_at_peg_level_without_guessing_locus():
    for sp in ("mouse", "dog"):
        idx = load_species_synonyms(sp)
        assert len(idx.peg_paralog_symbol_ci_map) > 10
        sym_up, (expected_eid, expected_tier) = next(iter(idx.peg_paralog_symbol_ci_map.items()))
        gid, eid, tier = idx.resolve_one(sym_up)
        assert gid is None
        assert eid == expected_eid
        assert tier == expected_tier == "exact_protein_sequence_peg_paralog"
        assert idx.synonyms_for(sym_up) == idx.entity_records[expected_eid]


def test_dog_sequence_synonyms_cover_cross_assembly_ids_and_or_panel():
    idx = oncoref.for_species("dog").references.sequence_synonyms()
    assert idx.species == "dog"
    assert idx.taxon_id == 9615
    assert idx.summary["canonical_pegs"] == 20082
    assert idx.summary["exact_sequence_gene_id_aliases"] >= 10000
    assert idx.summary["exact_sequence_symbol_aliases"] >= 1000
    assert idx.summary["or_gene_ids"] >= 550

    gid, eid, tier = idx.resolve_one("ENSCAFG00000005292.3")
    assert gid == "ENSCAFG00000005292"
    assert eid is not None
    assert tier == "canonical_gene_id"


def test_ambiguous_symbols_are_quarantined_for_both_species():
    for sp in ("mouse", "dog"):
        idx = load_species_synonyms(sp)
        assert len(idx.ambiguous_symbols_ci) > 50
        # No cross-PEG ambiguous symbol may appear in gene-level symbol maps
        assert not (idx.ambiguous_symbols_ci & set(idx.symbol_ci_map))
        pure_ambig = sorted(idx.ambiguous_symbols_ci - set(idx.peg_paralog_symbol_ci_map))[0]
        gid, eid, tier = idx.resolve_one(pure_ambig)
        assert gid is None
        assert eid is None
        assert tier == "ambiguous_quarantined"


def test_all_isoform_and_selenoprotein_aa21_sequence_lookup():
    m_idx = load_species_synonyms("mouse")
    assert m_idx.summary["alternate_isoform_aa21_hashes"] > 25000

    # Mouse Dio3 contains selenocysteine (U); its AA21 isoform hash is indexed on the PEG
    dio3 = m_idx.synonyms_for("Dio3")
    assert dio3 is not None
    all_hashes = dio3["representative_sequence_sha256s"] + dio3["alternate_isoform_sha256_prefixes"]
    assert len(all_hashes) >= 1
    hits = m_idx.synonyms_for_sequence(all_hashes[0])
    assert any(h["entity_id"] == dio3["entity_id"] for h in hits)

    # Non-representative splice isoform 20-hex lookup resolves to its encoding PEG(s)
    d_idx = load_species_synonyms("dog")
    assert d_idx.summary["alternate_isoform_aa21_hashes"] > 10000
    alt_sha20, expected_eids = next(iter(d_idx.alt_isoform_sha20_to_entities.items()))
    seq_hits = d_idx.synonyms_for_sequence(alt_sha20)
    assert {h["entity_id"] for h in seq_hits} >= set(expected_eids)

    # Returned records are defensive copies (mutations must not corrupt the cached index)
    rec1 = m_idx.synonyms_for("Olfr1507")
    assert rec1 is not None
    rec1["mutated"] = True
    rec2 = m_idx.synonyms_for("Olfr1507")
    assert rec2 is not None and "mutated" not in rec2

    # 20-char prefix of representative SHA-256 resolves in O(1) via rep_sha20_to_entities
    rep_sha = rec2["representative_sequence_sha256s"][0]
    assert m_idx.synonyms_for_sequence(rep_sha[:20])[0]["entity_id"] == rec2["entity_id"]

    # Repeated trailing stops (**) are rejected cleanly
    assert m_idx.synonyms_for_sequence("MACDEF**") == ()


def test_canine_alb_afp_multi_locus_conflict_is_quarantined_without_conflating_identifiers():
    # CanFam3.1 Ensembl 98 ENSCAFG00000003020 is a chimeric multi-locus gene model
    # spanning ALB/AFP/AFM with GTF gene_name AFP while NCBI Gene 403550 (ALB, current VGNC)
    # links to ENSCAFG00000003020 and NCBI Gene 403551 (AFP) links to ENSCAFG00000053620 (#980).
    d_idx = load_species_synonyms("dog")

    # Historic Ensembl 98 reference identity remains directly resolvable by canonical gene ID
    gid, eid, tier = d_idx.resolve_one("ENSCAFG00000003020")
    assert gid == "ENSCAFG00000003020"
    assert eid == "PEG:e0fe9c618bb211c0ff11"
    assert tier == "canonical_gene_id"

    rec = d_idx.synonyms_for("ENSCAFG00000003020")
    assert rec is not None
    assert rec["identity_conflict"] is True
    assert rec["canonical_symbols"] == ("AFP",)
    assert rec["entrez_gene_ids"] == ()
    assert rec["registry_official_symbols"] == ()
    assert rec["registry_withdrawn_symbols"] == ()
    assert rec["registry_synonyms"] == ()
    assert rec["exact_sequence_gene_ids"] == ()

    # AFP, ALB, CSA, Entrez 403550/403551, and ROS_Cfam_1.0 AFP (ENSCAFG00845005947)
    # must never be treated as interchangeable aliases for ENSCAFG00000003020.
    for sym in ("AFP", "ALB"):
        assert d_idx.resolve_one(sym) == (None, None, "ambiguous_quarantined")
    for ident in ("CSA", "403550", "403551", "ENSCAFG00845005947"):
        assert d_idx.resolve_one(ident) == (None, None, "unmapped")

    # Exact protein-sequence isoform lookup still finds the encoding PEG directly
    seq_hits = d_idx.synonyms_for_sequence("b926053a1731c818d908")
    assert any(h["entity_id"] == "PEG:e0fe9c618bb211c0ff11" for h in seq_hits)

    # ProteinGroup resolver keeps exact Ensembl 98 ID lookup while refusing conflicted aliases
    assert oncoref.antigens.resolve("ENSCAFG00000003020", species="dog")[0].id == eid
    for blocked in ("AFP", "ALB", "CSA", "403550", "403551"):
        assert oncoref.antigens.resolve(blocked, species="dog") == []

    # Other chimeric multi-locus CanFam3.1 models (e.g. PNLIP/PNLIPRP1, NT5C1B/RDH14) are
    # also quarantined in the synonym index rather than merging distinct NCBI/VGNC genes.
    for chimeric_gid, conflicted_syms in (
        ("ENSCAFG00000003760", ("NT5C1B", "RDH14")),
        ("ENSCAFG00000011815", ("PNLIP", "PNLIPRP1")),
    ):
        c_rec = d_idx.synonyms_for(chimeric_gid)
        assert c_rec is not None and c_rec["identity_conflict"] is True
        assert c_rec["entrez_gene_ids"] == ()
        for sym in conflicted_syms:
            assert d_idx.resolve_one(sym) == (None, None, "ambiguous_quarantined")
    for blocked in ("RDH14", "PNLIP", "PNLIPRP1"):
        assert oncoref.antigens.resolve(blocked, species="dog") == []
    # Published canine CTA nomination NT5C1B still resolves strictly via its audited
    # nomination crosswalk to the readthrough_locus=True Unsafe record ENSCAFG00000003760.
    nt5_res = oncoref.protein_groups.resolve_with_provenance("NT5C1B", species="dog")
    assert nt5_res.matched_via == "curated_alias"
    assert [g.member_gene_ids for g in nt5_res.matches] == [("ENSCAFG00000003760",)]

    # Current VGNC/NCBI official symbols on clean 1:1 genes use registry_official_symbol
    # (never misclassified as registry_withdrawn_symbol)
    assert d_idx.summary["registry_withdrawn_symbol_aliases"] == 0
    assert d_idx.summary["registry_official_symbol_aliases"] >= 500
    g_gid, g_eid, g_tier = d_idx.resolve_one("GARIN1A")
    assert g_gid == "ENSCAFG00000001645"
    assert g_eid is not None
    assert g_tier == "registry_official_symbol"

    # No single canonical gene in dog or mouse carries >1 Entrez ID
    for sp in ("dog", "mouse"):
        idx = load_species_synonyms(sp)
        for record in idx.entity_records.values():
            if len(record["member_gene_ids"]) == 1:
                assert len(record["entrez_gene_ids"]) <= 1, (sp, record["entity_id"])
