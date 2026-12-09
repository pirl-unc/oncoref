# Licensed under the Apache License, Version 2.0.
"""Tests for orfdata-backed translated uORF/ncORF integration (oncoref.ncorf)."""

from __future__ import annotations

import pytest

from oncoref import human, ncorf, sequence_bundle


def test_ncorf_catalog_status_reports_species_coverage_and_dog_gap():
    pytest.importorskip("orfdata")
    status = ncorf.ncorf_catalog_status(species="all")
    assert not status.empty
    assert set(status["species"]) == {"human", "dog", "mouse"}

    h_bundled = status[status["species"].eq("human") & status["catalog_name"].eq("bundled")]
    assert len(h_bundled) == 1
    assert h_bundled.iloc[0]["status"] in {"available", "bundled"}

    dog_rows = status[status["species"].eq("dog")]
    assert len(dog_rows) == 1
    assert dog_rows.iloc[0]["status"] == "unavailable_for_species"


def test_load_translated_orfs_and_uorfs_cross_reference_oncoref_hosts():
    pytest.importorskip("orfdata")
    assert human.ncorf is ncorf

    all_orfs = ncorf.load_translated_orfs(species="human", catalogs="bundled")
    assert len(all_orfs) == 7264
    assert all_orfs.attrs["contract_id"] == sequence_bundle.NCORF_TE_CONTRACT_ID
    assert (all_orfs["passes_translation_gate"]).all()
    assert {"uORF", "uoORF", "dORF", "intORF", "lncORF"} <= set(all_orfs["orf_type"])
    assert int(all_orfs["has_ms_peptide"].sum()) >= 2000

    # Query upstream ORFs (uORF + uoORF) globally and by OncoRef CTA host category
    u_all = ncorf.uorfs(species="human", catalogs="bundled")
    assert len(u_all) == 3771
    assert set(u_all["orf_type"]) == {"uORF", "uoORF"}

    u_cta = ncorf.uorfs(host_category="CTA", species="human", catalogs="bundled")
    assert {"MAGEA2/B", "VRTN"} <= set(u_cta["host_protein_group_label"])

    u_mage = ncorf.uorfs("MAGEA2/B", species="human", catalogs="bundled")
    assert len(u_mage) == 1
    assert u_mage.iloc[0]["orf_id"] == "cXnorep103"
    assert u_mage.iloc[0]["orf_type"] == "uORF"

    # CTA-hosted translated ncORFs include uORF, uoORF, and intORF
    cta_nc = ncorf.cta_host_ncorfs(species="human", catalogs="bundled")
    assert {"MAGEA2/B", "VRTN", "CER1"} <= set(cta_nc["host_protein_group_label"])


def test_screen_peptides_against_somatic_ncorfs_catches_real_collisions():
    pytest.importorskip("orfdata")

    # Fast user-peptide screen catches BTN1A1 9-mer shared with BTN3A2 dORF (c6norep53)
    user_hits = ncorf.screen_peptides_against_somatic_ncorfs(
        ["RHYWEVEVG", "IEFSLEEWQ", "MWMWMWMWM"],
        species="human",
        k=9,
        catalogs="bundled",
    )
    assert set(user_hits["matched_kmer"]) == {"RHYWEVEVG", "IEFSLEEWQ"}
    btn = user_hits[user_hits["matched_kmer"].eq("RHYWEVEVG")].iloc[0]
    assert btn["somatic_orf_id"] == "c6norep53"
    assert btn["somatic_orf_type"] == "dORF"
    assert btn["somatic_host_symbol"] == "BTN3A2"
    assert btn["somatic_host_classification"] == "Unsafe"

    # Full canonical CTA/CA-only screen catches BTN1A1 and KRAB-ZNF somatic ncORF collisions
    # when the optional pinned sequence bundle is locally cached.
    try:
        full_hits = ncorf.screen_peptides_against_somatic_ncorfs(
            species="human", k=9, catalogs="bundled", download=False
        )
    except FileNotFoundError:
        return
    assert len(full_hits) >= 80
    assert {"BTN1A1", "ZNF479", "ZNF560", "ZNF679"} <= set(full_hits["target_label"])
    assert (full_hits["contract_id"] == sequence_bundle.NCORF_TE_CONTRACT_ID).all()


def test_peptide_index_with_somatic_ncorfs_and_score_candidates(monkeypatch):
    import pandas as pd

    from oncoref import antigens, peptide_subtraction

    # Synthetic unit test (runs even without orfdata installed) verifying apply_somatic_ncorfs
    # and PeptideIndex.with_somatic_ncorfs filter shared 9-mers while preserving unique ones.
    base_df = pd.DataFrame(
        [
            {
                "entity_id": "PEG:UNSAFE",
                "protein_id": "ENSP_UNSAFE",
                "symbol": "UNSAFE1",
                "classification": "Unsafe",
                "sequence": "MCCCCCCCCCCCCCCCCCCC",
            }
        ]
    )
    synth_ncorf_df = pd.DataFrame(
        [
            {
                "entity_id": "NCORF:c6norep53",
                "protein_id": "c6norep53",
                "symbol": "BTN3A2",
                "classification": "Unsafe",
                "sequence": "XXRHYWEVEVGYY",
                "is_somatic_ncorf": True,
                "orf_id": "c6norep53",
                "orf_type": "dORF",
                "catalog_source": "synthetic",
            }
        ]
    )
    query_seq = "MAAAAARHYWEVEVGKKKKK"
    idx = peptide_subtraction.PeptideIndex(base_df, lengths=(9,))
    assert "RHYWEVEVG" in set(idx.subtract(query_seq, lengths=[9])["peptide"])

    with monkeypatch.context() as mp:
        mp.setattr(ncorf, "somatic_ncorf_background_records", lambda **kw: synth_ncorf_df)
        idx_nc = idx.with_somatic_ncorfs(species="human")
        assert idx_nc.metadata["somatic_ncorf_count"] == 1
        assert idx_nc.metadata["ncorf_contract_id"] == sequence_bundle.NCORF_TE_CONTRACT_ID
        after = idx_nc.subtract(query_seq, lengths=[9])
        assert "RHYWEVEVG" not in set(after["peptide"])
        assert "MAAAAARHY" in set(after["peptide"])

    # Contract explicitly documents somatic ncORF opt-in support
    contract = peptide_subtraction.near_self_contract()
    assert "with_somatic_ncorfs" in contract["somatic_ncorf_support"]["helper"]
    assert "include_somatic_ncorfs=True" in contract["somatic_ncorf_support"]["opt_in_flag"]
    assert contract["somatic_ncorf_support"]["contract_id"] == sequence_bundle.NCORF_TE_CONTRACT_ID

    # Real orfdata integration tests (skip cleanly if optional orfdata is not installed)
    pytest.importorskip("orfdata")
    bg_recs = ncorf.somatic_ncorf_background_records(species="human", catalogs="bundled")
    assert len(bg_recs) >= 4000
    assert (bg_recs["is_somatic_ncorf"]).all()
    assert bg_recs["orf_id"].ne("").all()
    assert (
        bg_recs["classification"].eq("Unsafe") | bg_recs["classification"].str.startswith("Other:")
    ).all()

    scored = ncorf.score_ncorf_candidates(species="human", catalogs="bundled")
    assert not scored.empty
    assert {"MAGEA2/B", "VRTN", "CER1"} <= set(scored["host_protein_group_label"])
    assert (scored["contract_id"] == sequence_bundle.NCORF_TE_CONTRACT_ID).all()
    assert (scored["te_gate_status"] == "host_clean_ribo_or_ms_supported_pending_tumor_te").all()
    assert (scored["unique_vs_somatic_ncorf_kmers"] > 0).all()

    # End-to-end antigens.subtract(..., include_somatic_ncorfs=True) removes BTN3A2-dORF
    # 9-mer (RHYWEVEVG) using real orfdata bundled somatic ncORFs (fast, bundle-independent).
    from oncoref import antigen_sets

    with monkeypatch.context() as mp:
        mp.setattr(antigen_sets, "sequences", lambda *a, **kw: base_df)
        canon_res = antigens.subtract(query_seq, species="human", lengths=[9])
        nc_res = antigens.subtract(
            query_seq,
            species="human",
            lengths=[9],
            include_somatic_ncorfs=True,
            ncorf_catalogs="bundled",
        )
    assert "RHYWEVEVG" in set(canon_res["peptide"])
    assert "RHYWEVEVG" not in set(nc_res["peptide"])
    assert "MAAAAARHY" in set(nc_res["peptide"])
