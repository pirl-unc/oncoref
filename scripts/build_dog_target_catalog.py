#!/usr/bin/env python3
# Licensed under the Apache License, Version 2.0.
"""Build the quantitative Ensembl 98 CanFam3.1 canine antigen catalog.

Evaluates all protein-coding loci in Canis lupus familiaris (taxon 9615,
Ensembl 98 CanFam3.1 / GCA_000002285.2, cross-referenced to NCBI RefSeq 106
UU_Cfam_GSD_1.0) through the unified 3-stage OncoRef target-selection architecture:

1. Reference proteome & PEG grouping: 43,727 Ensembl 98 CanFam3.1 peptide
   translations across 20,199 protein-coding genes collapsed into identical-sequence
   PEG:<sha256[:20]> groups, plus CanFam3.1 exon geometry, 31-mer cDNA paralog
   mapping-risk flags, and complete symbol/GeneID reconciliation for all 14 curated
   canine CTA literature nominations (hindriks2025, nemec2019).
2. Multi-modal normal safety gates:
   - Adult somatic bulk & leukocyte RNA (25 healthy Bgee 15.2 experiments with
     SRA run deduplication + GSE219045 300-sample sex-stratified multi-organ atlas
     in linear TPM; Vital <= 4, Protected <= 8, Manageable <= 16 hold / > 128
     Unsafe, canine Disposable <= 32 TPM across gallbladder, tonsil, and hair
     follicle; uniform <= 2.5% ectopic OR gDNA QC; zero negative-IHC multipliers).
   - 38-tissue quantitative mass-spectrometry proteomics (Pfizer MSV000099744,
     9,929 protein groups mapped to CanFam3.1 PEGs, converted to within-channel
     molar ppm with 10% same-plex reproductive TMT co-isolation bleed subtraction;
     Vital > 25 ppm Unsafe / 10-25 ppm hold; Protected > 50 ppm Unsafe / 20-50 ppm
     hold).
   - Healthy companion-dog circulating leukocyte 10x scRNA-seq (GSE225599, 7
     healthy donors H_1..H_7 across T/NK, monocyte, neutrophil, and platelet
     lineages), alveolar macrophages (GSE283373), activated-TIL checkpoint/cytokine
     gates, and somatic RT-PCR counterevidence holds (nemec2019 / hindriks2025).
3. Symmetric 10 x max(N, D, 1 TPM) Cancer Antigen (CA), Reproductive Antigen
   (RA), and CTA = CA & RA enrichment across 19 spontaneous canine patient tumor
   cohorts (935 primary tumors; 12 pure canine cancer cell lines segregated in a
   non-promoting purity/model-selection sidecar) and comparative canine reproductive,
   bicornuate-tract, mammary, placental, and d33-d44 embryonic compartments.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import re
import sys
import tarfile
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from oncoref import bulk_qc, canine, developmental, reference_data, target_selection  # noqa: E402
from oncoref.reference_identity import ReferenceIdentity  # noqa: E402
from oncoref.species_policies import POLICY_SCHEMA_ID  # noqa: E402
from oncoref.species_target_selection import (  # noqa: E402
    SpeciesScreeningSpec,
    anatomy_for_species,
    classify_sex_restriction,
    evaluate_species_catalog,
    group_reference_proteins,
)

DEFAULT_SCRATCH_DIR = Path(
    os.environ.get("ONCOREF_DOG_INPUTS_DIR", str(ROOT / "tmp" / "dog_catalog_inputs"))
)
DEFAULT_EXTRA_DIR = Path(
    os.environ.get("ONCOREF_DOG_EXTRA_DIR", str(DEFAULT_SCRATCH_DIR.parent / "dog_153_extra"))
)
DEFAULT_DOG_SC_DIR = Path(
    os.environ.get("ONCOREF_DOG_SC_DIR", str(ROOT / "tmp" / "normal-atlas" / "dog-sc"))
)
COMPARISON_ID = "oncoref.dog-canfam31-tpm.2026-12-05.1"

# 22 adult somatic contexts measured across both Bgee 15.2 & GSE219045 on CanFam3.1
REQUIRED_DOG_NORMAL_CONTEXTS = frozenset(
    {
        "adipose tissue",
        "adrenal gland",
        "blood",
        "bone",
        "bone marrow",
        "brain",
        "colon",
        "eye",
        "heart",
        "kidney",
        "liver",
        "lung",
        "lymph node",
        "olfactory epithelium",
        "pancreas",
        "pituitary gland",
        "salivary gland",
        "skeletal muscle",
        "skin",
        "small intestine",
        "spleen",
        "stomach",
        "thyroid gland",
        "urinary bladder",
    }
)

SOMATIC_CONTEXT_TIER: dict[str, str] = {
    # Vital (ceiling <= 4 TPM)
    "adrenal gland": "vital",
    "blood": "vital",
    "blood vessel": "vital",
    "bone": "vital",
    "bone marrow": "vital",
    "brain": "vital",
    "eye": "vital",
    "heart": "vital",
    "kidney": "vital",
    "liver": "vital",
    "lung": "vital",
    "pancreas": "vital",
    "peripheral nerve": "vital",
    "pituitary gland": "vital",
    "skeletal muscle": "vital",
    "small intestine": "vital",
    "smooth muscle": "vital",
    "spinal cord": "vital",
    # Protected (ceiling <= 8 TPM)
    "buccal mucosa": "protected",
    "cartilage": "protected",
    "colon": "protected",
    "joint synovium": "protected",
    "lacrimal gland": "protected",
    "lymph node": "protected",
    "parathyroid gland": "protected",
    "salivary gland": "protected",
    "skin": "protected",
    "spleen": "protected",
    "stomach": "protected",
    "tendon": "protected",
    "tongue": "protected",
    "ureter": "protected",
    "urinary bladder": "protected",
    # Manageable (hold > 16 TPM, Unsafe > 128 TPM)
    "adipose tissue": "manageable",
    "olfactory epithelium": "manageable",
    "thyroid gland": "manageable",
}

# Disease-model, stressed, and 3'-tag (PolyA-Seq) Bgee canine experiments excluded from adult normal N
EXCLUDED_DISEASE_BGEE_EXPS = frozenset(
    {
        "SRP051588",  # degenerative mitral valve disease
        "DRP005124",  # tachypacing heart failure
        "ERP114741",  # hereditary nasal parakeratosis
        "SRP081080",  # juvenile dermatomyositis
        "SRP110851",  # atopic dermatitis skin
        "ERP015721",  # X-linked ectodermal dysplasia
        "SRP007359",  # Derti 2012 3'-end PolyA-Seq (length-divided TPM inflates short genes)
        "SRP055477",  # chronic stress exposure in pituitary-adrenal axis
    }
)

BGEE_DOG_ANATOMY_MAP: dict[str, tuple[str, str]] = {
    "brain": ("normal", "brain"),
    "cerebellum": ("normal", "brain"),
    "cerebral cortex": ("normal", "brain"),
    "frontal cortex": ("normal", "brain"),
    "occipital cortex": ("normal", "brain"),
    "occipital lobe": ("normal", "brain"),
    "prefrontal cortex": ("normal", "brain"),
    "temporal lobe": ("normal", "brain"),
    "hypothalamus": ("normal", "brain"),
    "olfactory bulb": ("normal", "brain"),
    "spinal cord": ("normal", "spinal cord"),
    "retina": ("normal", "eye"),
    "heart": ("normal", "heart"),
    "heart left ventricle": ("normal", "heart"),
    "heart right ventricle": ("normal", "heart"),
    "cardiac muscle of left ventricle": ("normal", "heart"),
    "left cardiac atrium": ("normal", "heart"),
    "right cardiac atrium": ("normal", "heart"),
    "lung": ("normal", "lung"),
    "liver": ("normal", "liver"),
    "adult mammalian kidney": ("normal", "kidney"),
    "kidney": ("normal", "kidney"),
    "metanephros cortex": ("normal", "kidney"),
    "renal medulla": ("normal", "kidney"),
    "pancreas": ("normal", "pancreas"),
    "stomach": ("normal", "stomach"),
    "small intestine": ("normal", "small intestine"),
    "jejunum": ("normal", "small intestine"),
    "colon": ("normal", "colon"),
    "large intestine": ("normal", "colon"),
    "skeletal muscle tissue": ("normal", "skeletal muscle"),
    "muscle tissue": ("normal", "skeletal muscle"),
    "hindlimb muscle": ("normal", "skeletal muscle"),
    "smooth muscle tissue": ("normal", "smooth muscle"),
    "bone marrow": ("normal", "bone marrow"),
    "cartilage tissue": ("normal", "cartilage"),
    "blood": ("normal", "blood"),
    "granulocyte": ("normal", "blood"),
    "spleen": ("normal", "spleen"),
    "lymph node": ("normal", "lymph node"),
    "urinary bladder": ("normal", "urinary bladder"),
    "mucosa of urinary bladder": ("normal", "urinary bladder"),
    "saliva-secreting gland": ("normal", "salivary gland"),
    "tongue": ("normal", "tongue"),
    "adrenal gland": ("normal", "adrenal gland"),
    "adrenal cortex": ("normal", "adrenal gland"),
    "pituitary gland": ("normal", "pituitary gland"),
    "thyroid gland": ("normal", "thyroid gland"),
    "adipose tissue": ("normal", "adipose tissue"),
    "olfactory segment of nasal mucosa": ("normal", "olfactory epithelium"),
    "nose": ("normal", "olfactory epithelium"),
    "zone of skin": ("normal", "skin"),
    # Note: isolated/cultured "keratinocyte" (SRP077559) excluded from intact adult skin biopsies.
    # Disposable ("disposable")
    "hair follicle": ("disposable", "hair follicle"),
    # Thymic ("thymic")
    "thymus": ("thymic", "thymus"),
    # Reproductive ("reproductive")
    "testis": ("reproductive", "testis"),
    "ovary": ("reproductive", "ovary"),
    "placenta": ("reproductive", "placenta"),
    "mammary gland": ("reproductive", "resting_mammary"),
}

GSE219045_DOG_ORGAN_MAP: dict[str, tuple[str, str]] = {
    "AdrenalGlands": ("normal", "adrenal gland"),
    "AdrenalGland": ("normal", "adrenal gland"),
    "Aorta": ("normal", "blood vessel"),
    "FemoralVein": ("normal", "blood vessel"),
    "BoneMarrow": ("normal", "bone marrow"),
    "PhysisMetaphysis": ("normal", "bone"),
    "BuccalMucosa": ("normal", "buccal mucosa"),
    "CaudateNucleus": ("normal", "brain"),
    "Cerebellum": ("normal", "brain"),
    "FrontalLobe": ("normal", "brain"),
    "Hippocampus": ("normal", "brain"),
    "SubcorticalWhiteMatter": ("normal", "brain"),
    "Thalamus": ("normal", "brain"),
    "CervicalSpinalCord": ("normal", "spinal cord"),
    "DorsalRootGanglia": ("normal", "peripheral nerve"),
    "SciaticNerve": ("normal", "peripheral nerve"),
    "Cornea": ("normal", "eye"),
    "Lens": ("normal", "eye"),
    "Retina": ("normal", "eye"),
    "Uvea": ("normal", "eye"),
    "LacrimalGland": ("normal", "lacrimal gland"),
    "Heart": ("normal", "heart"),
    "Lung": ("normal", "lung"),
    "Liver": ("normal", "liver"),
    "Kidney": ("normal", "kidney"),
    "Pancreas": ("normal", "pancreas"),
    "FundicStomach": ("normal", "stomach"),
    "PyloricStomach": ("normal", "stomach"),
    "Duodenum": ("normal", "small intestine"),
    "Jejunum": ("normal", "small intestine"),
    "Ileum": ("normal", "small intestine"),
    "Colon": ("normal", "colon"),
    "MesentericAdiposeTissue": ("normal", "adipose tissue"),
    "MesentericAdipose": ("normal", "adipose tissue"),
    "MesentericLymphNode": ("normal", "lymph node"),
    "PeyersPatch": ("normal", "lymph node"),
    "Spleen": ("normal", "spleen"),
    "WholeBlood": ("normal", "blood"),
    "OlfactoryEpithelium": ("normal", "olfactory epithelium"),
    "Parathyroid": ("normal", "parathyroid gland"),
    "Thyroid": ("normal", "thyroid gland"),
    # Male ThyroidParathyroid dissection is overwhelmingly thyroid (TG=28.8k, PTH=1.3 TPM) -> Manageable thyroid
    "ThyroidParathyroid": ("normal", "thyroid gland"),
    "PituitaryGland": ("normal", "pituitary gland"),
    "Pituitary": ("normal", "pituitary gland"),
    "ParotidGland": ("normal", "salivary gland"),
    "ParotidSalivaryGland": ("normal", "salivary gland"),
    "SubmandibularSalivaryGland": ("normal", "salivary gland"),
    "Quadriceps": ("normal", "skeletal muscle"),
    "Soleus": ("normal", "skeletal muscle"),
    "GastrocnemiusTendon": ("normal", "tendon"),
    "Synovium": ("normal", "joint synovium"),
    "Tongue": ("normal", "tongue"),
    "UrinaryBladder": ("normal", "urinary bladder"),
    # Disposable
    "Gallbladder": ("disposable", "gallbladder"),
    # Male & female reproductive
    "Testes": ("reproductive", "testis"),
    "EpididymisHead": ("reproductive", "epididymis"),
    "EpididymisTail": ("reproductive", "epididymis"),
    "Prostate": ("reproductive", "prostate"),
    # Note: CorpusSpongiosum (penile erectile tissue: KLK2=0, ACPP=11-23 TPM) is intentionally omitted from prostate.
    "Ovaries": ("reproductive", "ovary"),
    "Uterus": ("reproductive", "uterus"),
    "Cervix": ("reproductive", "cervix"),
    "Vagina": ("reproductive", "vagina"),
    "MammaryTissue": ("reproductive", "resting_mammary"),
}

PFIZER_CONDITION_MAP: dict[str, tuple[str, str]] = {
    # Somatic Vital
    "Adrenal": ("normal", "adrenal gland"),
    "Bone_Marrow": ("normal", "bone marrow"),
    "Cerebral_Cortex": ("normal", "brain"),
    "Cerebellum": ("normal", "brain"),
    "White_Blood_Cells": ("normal", "blood"),
    "Pancreas": ("normal", "pancreas"),
    "GI_Duodenum": ("normal", "small intestine"),
    "GI_Jejunum": ("normal", "small intestine"),
    "GI_Ileum": ("normal", "small intestine"),
    "Heart": ("normal", "heart"),
    "Kidney": ("normal", "kidney"),
    "Skeletal_Muscle": ("normal", "skeletal muscle"),
    "Eye": ("normal", "eye"),
    "Endothelium": ("normal", "blood vessel"),
    "Lung": ("normal", "lung"),
    "Pituitary": ("normal", "pituitary gland"),
    "Spinal_Cord": ("normal", "spinal cord"),
    "Liver": ("normal", "liver"),
    "Peripheral_Nerve": ("normal", "peripheral nerve"),
    # Somatic Protected
    "GI_Stomach": ("normal", "stomach"),
    "Parotid_Gland": ("normal", "salivary gland"),
    "Bladder": ("normal", "urinary bladder"),
    "Ureter": ("normal", "ureter"),
    "Lymph_Node": ("normal", "lymph node"),
    "Parathyroid": ("normal", "parathyroid gland"),
    "Spleen": ("normal", "spleen"),
    "GI_Colon": ("normal", "colon"),
    "Skin": ("normal", "skin"),
    # Somatic Manageable
    "Thyroid": ("normal", "thyroid gland"),
    # Thymic & Disposable
    "Thymus": ("thymic", "thymus"),
    "Tonsil": ("disposable", "tonsil"),
    # Reproductive
    "Testis": ("reproductive", "testis"),
    "Prostate": ("reproductive", "prostate"),
    "Ovary": ("reproductive", "ovary"),
    "Fallopian_Tube": ("reproductive", "fallopian tube"),
    "Uterus_Endometrium": ("reproductive", "endometrium"),
    "Uterus_Cervix": ("reproductive", "cervix"),
    "Breast/Mammary": ("reproductive", "resting_mammary"),
}

DENTAL_HOME_SYMBOLS = frozenset(
    {"AMELX", "AMBN", "ENAM", "DSPP", "MMP20", "KLK4", "ODAPH", "ODAM", "AMTN"}
)
TASTE_HOME_SYMBOLS = frozenset({"OTOP1"})
HAIR_FOLLICLE_KERATINS = frozenset(
    {*(f"KRT{i}" for i in range(25, 41)), *(f"KRT{i}" for i in range(71, 87))}
)

# Verified coordinate/sequence crosswalk for the 14 curated canine nominations onto CanFam3.1
CURATED_NOMINATION_TO_ENSCAFG: dict[str, tuple[str, ...]] = {
    "AKR1E2": ("ENSCAFG00000005329",),
    "CAGE1": ("ENSCAFG00000009556",),
    "CTCFL": ("ENSCAFG00000012058",),
    "DDX53": ("ENSCAFG00000045979",),
    "IGF2BP3": ("ENSCAFG00000002766",),
    "MAGE": ("ENSCAFG00000013604", "ENSCAFG00000018988"),
    "MAGEA13P": ("ENSCAFG00000018988",),
    "MAGEB10": ("ENSCAFG00000013604",),
    "NT5C1B": ("ENSCAFG00000003760",),
    "PAGE3-like": ("ENSCAFG00000031355",),
    "PRAME": ("ENSCAFG00000013613",),
    "SPECC1": ("ENSCAFG00000018081",),
    "SSX6": ("ENSCAFG00000015307",),
    "TPX2": ("ENSCAFG00000007075",),
}


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(4 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _merge_intervals(intervals: list[tuple[int, int]]) -> list[tuple[int, int]]:
    if not intervals:
        return []
    ordered = sorted(intervals)
    merged = [ordered[0]]
    for s, e in ordered[1:]:
        ps, pe = merged[-1]
        if s <= pe + 1:
            merged[-1] = (ps, max(pe, e))
        else:
            merged.append((s, e))
    return merged


def _counts_to_tpm(counts: pd.DataFrame, lengths_bp: pd.Series) -> pd.DataFrame:
    valid_len = lengths_bp.reindex(counts.index)
    keep = valid_len.notna() & valid_len.gt(0)
    sub = counts.loc[keep].astype(float).clip(lower=0.0)
    kb = valid_len.loc[keep].astype(float) / 1000.0
    rpk = sub.div(kb, axis=0)
    denom = rpk.sum(axis=0).replace(0.0, np.nan)
    return rpk.div(denom, axis=1) * 1e6


def _fpkm_to_tpm(fpkm: pd.DataFrame) -> pd.DataFrame:
    sub = fpkm.astype(float).clip(lower=0.0)
    denom = sub.sum(axis=0).replace(0.0, np.nan)
    return sub.div(denom, axis=1) * 1e6


def _project_peg_matrix(gene_tpm: pd.DataFrame, groups_df: pd.DataFrame) -> pd.DataFrame:
    gene_to_eid = {
        g: r.entity_id
        for r in groups_df.itertuples(index=False)
        for g in json.loads(r.member_gene_ids)
    }
    expected = groups_df.set_index("entity_id")["member_count"]
    sub = gene_tpm[gene_tpm.index.isin(gene_to_eid)].copy()
    if sub.empty:
        return pd.DataFrame(index=groups_df["entity_id"], columns=gene_tpm.columns, dtype=float)
    sub = sub.groupby(sub.index).max()
    sub["_eid"] = [gene_to_eid[g] for g in sub.index]
    cols = [c for c in sub.columns if c != "_eid"]
    summed = sub.groupby("_eid", sort=False)[cols].sum(min_count=1)
    present = sub.groupby("_eid", sort=False)[cols].count()
    complete = summed.where(present.eq(expected.reindex(summed.index), axis=0))
    return complete.reindex(groups_df["entity_id"])


def _or_share_ge5(gene_tpm: pd.DataFrame, or_gids: set[str]) -> pd.Series:
    or_sub = gene_tpm.loc[gene_tpm.index.isin(or_gids)]
    if len(or_sub) >= 150:
        return (or_sub >= 5.0).mean(axis=0)
    # Whole-transcriptome Cufflinks tables (e.g. GSE95183 HSA, GSE95184 LYM: 16,382 expressed
    # genes, 146 non-zero OR rows) drop all-zero rows; normalize against the full CanFam3.1
    # OR universe so clean cohorts are not discarded while gDNA-contaminated samples still fail.
    if len(or_sub) >= 100 and len(gene_tpm) >= 14_000 and len(or_gids) >= 150:
        return (or_sub >= 5.0).sum(axis=0) / float(len(or_gids))
    # Never pass gDNA QC vacuously when fewer than 100 OR genes are measured.
    return pd.Series(np.nan, index=gene_tpm.columns, dtype=float)


def _passes_or_qc(or_share: pd.Series, col: str, max_share: float = 0.025) -> bool:
    val = or_share.get(col, np.nan)
    return bool(pd.notna(val) and float(val) <= max_share)


def load_ensembl98_dog_reference(
    dog_in: Path,
) -> tuple[
    ReferenceIdentity,
    pd.DataFrame,
    pd.DataFrame,
    dict[str, int],
    dict[str, str],
    set[str],
    pd.DataFrame,
    pd.DataFrame,
    list[dict],
]:
    """Verify Ensembl 98 CanFam3.1 files, build PEGs, symbol index, OR set, and 31-mer risk."""
    reg = next(r for r in canine.references.registered_references() if r["id"] == "ensembl98")
    ref = ReferenceIdentity.from_dict(reg["identity"])
    gtf_path = dog_in / "Canis_familiaris.CanFam3.1.98.gtf.gz"
    pep_path = dog_in / "Canis_familiaris.CanFam3.1.pep.all.fa.gz"
    cdna_path = dog_in / "Canis_familiaris.CanFam3.1.cdna.all.fa.gz"
    ncrna_path = dog_in / "Canis_familiaris.CanFam3.1.ncrna.fa.gz"
    ft_path = dog_in / "GCF_011100685.1_UU_Cfam_GSD_1.0_feature_table.txt.gz"

    if _sha256(gtf_path) != ref.content_provenance["gtf"]:
        raise ValueError("CanFam3.1 GTF SHA-256 mismatch")
    if _sha256(pep_path) != ref.content_provenance["protein"]:
        raise ValueError("CanFam3.1 peptide FASTA SHA-256 mismatch")

    source_rows = [
        {
            "source_id": "ensembl98-gtf",
            "pillar": "reference_proteome",
            "filename": gtf_path.name,
            "unit": "annotation",
            "strain": "Boxer Tasha (CanFam3.1)",
            "bytes": gtf_path.stat().st_size,
            "sha256": _sha256(gtf_path),
        },
        {
            "source_id": "ensembl98-protein",
            "pillar": "reference_proteome",
            "filename": pep_path.name,
            "unit": "amino-acid sequence",
            "strain": "Boxer Tasha (CanFam3.1)",
            "bytes": pep_path.stat().st_size,
            "sha256": _sha256(pep_path),
        },
        {
            "source_id": "ensembl98-cdna",
            "pillar": "reference_proteome",
            "filename": cdna_path.name,
            "unit": "transcript sequence",
            "strain": "Boxer Tasha (CanFam3.1)",
            "bytes": cdna_path.stat().st_size,
            "sha256": _sha256(cdna_path),
        },
        {
            "source_id": "ensembl98-ncrna",
            "pillar": "reference_proteome",
            "filename": ncrna_path.name,
            "unit": "ncRNA sequence",
            "strain": "Boxer Tasha (CanFam3.1)",
            "bytes": ncrna_path.stat().st_size,
            "sha256": _sha256(ncrna_path),
        },
        {
            "source_id": "refseq106-feature-table",
            "pillar": "reference_proteome",
            "filename": ft_path.name,
            "unit": "NCBI GeneID crosswalk",
            "strain": "German Shepherd (UU_Cfam_GSD_1.0)",
            "bytes": ft_path.stat().st_size,
            "sha256": _sha256(ft_path),
        },
    ]

    # Parse RefSeq 106 feature_table GeneID -> symbol for unnamed Ensembl 98 genes carrying NCBI Acc
    refseq_gid_to_sym: dict[str, str] = {}
    with gzip.open(ft_path, "rt", encoding="utf-8", errors="replace") as fh:
        fh.readline()
        for line in fh:
            ps = line.rstrip("\n").split("\t")
            if len(ps) > 15 and ps[0] == "gene":
                rs_sym = ps[14].strip()
                rs_gid = ps[15].strip()
                if rs_gid and rs_sym and not rs_sym.startswith("LOC"):
                    refseq_gid_to_sym[rs_gid] = rs_sym

    explicit_unnamed_labels = {
        "ENSCAFG00000045979": "DDX53",
        "ENSCAFG00000015307": "SSX6",
        "ENSCAFG00000031355": "PAGE3-like",
        "ENSCAFG00000018988": "MAGEA13P",
    }

    attr_re = re.compile(r'(\w+)\s+"([^"]+)"')
    gene_meta: dict[str, tuple[str, str, str]] = {}  # gid -> (chrom, strand, raw_sym)
    exons_by_gene: dict[str, list[tuple[int, int]]] = defaultdict(list)

    with gzip.open(gtf_path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            chrom, _src, feat, start_s, end_s, _score, strand, _frame, attrs_s = parts
            if feat not in ("gene", "exon"):
                continue
            attrs = dict(attr_re.findall(attrs_s))
            gid = attrs.get("gene_id", "").split(".")[0]
            if not gid:
                continue
            if feat == "gene":
                if attrs.get("gene_biotype") == "protein_coding":
                    sym = attrs.get("gene_name") or explicit_unnamed_labels.get(gid, "")
                    gene_meta[gid] = (chrom, strand, sym)
            elif feat == "exon":
                exons_by_gene[gid].append((int(start_s), int(end_s)))

    exonic_bp: dict[str, int] = {}
    merged_exons: dict[str, list[tuple[int, int]]] = {}
    for gid, ivs in exons_by_gene.items():
        m = _merge_intervals(ivs)
        merged_exons[gid] = m
        exonic_bp[gid] = sum(e - s + 1 for s, e in m)

    by_chr_strand: dict[tuple[str, str], list[tuple[int, int, str]]] = defaultdict(list)
    for gid, (chrom, strand, _sym) in gene_meta.items():
        for s, e in merged_exons.get(gid, ()):
            by_chr_strand[(chrom, strand)].append((s, e, gid))

    same_strand_overlap_genes: set[str] = set()
    for ivs in by_chr_strand.values():
        ivs.sort()
        active_end = -1
        active_gid = ""
        for s, e, gid in ivs:
            if s <= active_end and gid != active_gid:
                same_strand_overlap_genes.add(gid)
                same_strand_overlap_genes.add(active_gid)
            if e > active_end:
                active_end = e
                active_gid = gid

    pep_records: list[dict] = []
    seen_coding_genes: set[str] = set()
    or_gids: set[str] = set()
    ncbi_acc_re = re.compile(r"\[Source:NCBI gene;Acc:(\d+)\]")
    or_sym_re = re.compile(r"^(?:COR\d+|OR\d+[A-Z]+\d+)", re.IGNORECASE)

    def _flush_pep(hdr: str, seq_parts: list[str]) -> None:
        if not hdr:
            return
        seq = "".join(seq_parts).strip()
        tokens = hdr[1:].split()
        pid = tokens[0].split(".")[0]
        kv = {}
        for tok in tokens[1:]:
            if ":" in tok and not tok.startswith("description:"):
                k, v = tok.split(":", 1)
                kv[k] = v
        loc_parts = tokens[2].split(":") if len(tokens) > 2 else []
        chrom = loc_parts[2] if len(loc_parts) >= 3 else ""
        gid = kv.get("gene", "").split(".")[0]
        tid = kv.get("transcript", "").split(".")[0]
        g_biotype = kv.get("gene_biotype", "")
        t_biotype = kv.get("transcript_biotype", "protein_coding")
        if g_biotype != "protein_coding" and gid not in gene_meta:
            return
        desc = hdr.split("description:", 1)[1] if "description:" in hdr else ""
        sym = kv.get("gene_symbol") or gene_meta.get(gid, ("", "", ""))[2]
        if not sym:
            m_acc = ncbi_acc_re.search(desc)
            if m_acc and m_acc.group(1) in refseq_gid_to_sym:
                sym = refseq_gid_to_sym[m_acc.group(1)]
            elif gid in explicit_unnamed_labels:
                sym = explicit_unnamed_labels[gid]
            else:
                sym = gid
        if or_sym_re.match(sym) or "olfactory receptor" in desc.lower():
            or_gids.add(gid)
        qual = (
            len(seq) >= 20
            and "*" not in seq
            and "X" not in seq
            and "U" not in seq
            and (seq.startswith("M") or chrom == "MT")
            and t_biotype not in {"nonsense_mediated_decay", "non_stop_decay", "retained_intron"}
        )
        seen_coding_genes.add(gid)
        pep_records.append(
            {
                "gene_id": gid,
                "symbol": sym,
                "transcript_id": tid,
                "protein_id": pid,
                "transcript_biotype": t_biotype,
                "sequence": seq,
                "is_qualified": qual,
            }
        )

    cur_hdr = ""
    cur_parts: list[str] = []
    with gzip.open(pep_path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                _flush_pep(cur_hdr, cur_parts)
                cur_hdr = line.rstrip("\n")
                cur_parts = []
            else:
                cur_parts.append(line.strip())
    _flush_pep(cur_hdr, cur_parts)

    for gid, (_chrom, _strand, raw_sym) in sorted(gene_meta.items()):
        if gid not in seen_coding_genes:
            sym = raw_sym or explicit_unnamed_labels.get(gid, gid)
            if or_sym_re.match(sym):
                or_gids.add(gid)
            pep_records.append(
                {
                    "gene_id": gid,
                    "symbol": sym,
                    "transcript_id": "",
                    "protein_id": "",
                    "transcript_biotype": "protein_coding",
                    "sequence": "",
                    "is_qualified": False,
                }
            )

    groups_df, seq_df = group_reference_proteins(pep_records, species="dog", reference=ref)
    symbol_by_gene: dict[str, str] = {}
    for r in pep_records:
        if r["gene_id"] not in symbol_by_gene or symbol_by_gene[r["gene_id"]].startswith("ENSCAFG"):
            symbol_by_gene[r["gene_id"]] = r["symbol"]

    # Assign canine home tissues; only dental pulp & taste bud lack quantitative normal TPM panels!
    home_by_eid: dict[str, str] = {}
    unmeasured_by_eid: dict[str, bool] = {}
    for row in groups_df.itertuples(index=False):
        gids = json.loads(row.member_gene_ids)
        syms_up = [symbol_by_gene.get(g, "").upper() for g in gids]
        homes: list[str] = []
        unmeas = False
        for g, su in zip(gids, syms_up):
            if su in DENTAL_HOME_SYMBOLS:
                homes.append("dental pulp")
                unmeas = True
            elif su.startswith(("TAS1R", "TAS2R")) or su in TASTE_HOME_SYMBOLS:
                homes.append("taste bud")
                unmeas = True
            elif su.startswith("VN1R") or re.match(r"^TAAR\d+$", su):
                homes.append("olfactory epithelium")
                unmeas = True
            elif su.startswith("KRTAP") or su in HAIR_FOLLICLE_KERATINS:
                homes.append("hair follicle")
            elif g in or_gids:
                homes.append("olfactory epithelium")
                unmeas = True
        if homes:
            home_by_eid[row.entity_id] = "; ".join(dict.fromkeys(homes))
        unmeasured_by_eid[row.entity_id] = unmeas
    groups_df["home_tissue"] = groups_df["entity_id"].map(home_by_eid).fillna("")
    groups_df["home_tissue_unmeasured"] = (
        groups_df["entity_id"].map(unmeasured_by_eid).fillna(False).astype(bool)
    )

    all_nom_gids = {g for gs in CURATED_NOMINATION_TO_ENSCAFG.values() for g in gs}
    groups_df["published_nomination"] = groups_df["member_gene_ids"].map(
        lambda s: bool(set(json.loads(s)) & all_nom_gids)
    )
    # Flag chimeric readthrough gene models in Ensembl 98 CanFam3.1 (e.g. ENSCAFG00000003760 merging NT5C1B + RDH14)
    chimeric_readthrough_gids = {"ENSCAFG00000003760"}
    groups_df["readthrough_locus"] = groups_df["member_gene_ids"].map(
        lambda s: bool(set(json.loads(s)) & chimeric_readthrough_gids)
    )
    single_exon_gids = {gid for gid in gene_meta if len(merged_exons.get(gid, ())) <= 1}

    # Build canine symbol-index.csv covering all symbols + 14 curated nominations + RefSeq GeneIDs
    sym_idx_rows: list[tuple[str, str]] = []
    for gid, sym in sorted(symbol_by_gene.items()):
        if sym and not sym.startswith("ENSCAFG"):
            sym_idx_rows.append((sym, gid))
    snap = canine.cta_snapshot()
    for cand in snap.candidates():
        cid = cand["id"]
        lbl = cand["label"]
        mapped_ens = CURATED_NOMINATION_TO_ENSCAFG.get(cid, ())
        for eg in mapped_ens:
            sym_idx_rows.append((cid, eg))
            sym_idx_rows.append((lbl, eg))
            for rgid in cand["gene_ids"]:
                sym_idx_rows.append((str(rgid), eg))
    sym_index_df = (
        pd.DataFrame(sym_idx_rows, columns=["symbol", "ensembl_gene_id"])
        .drop_duplicates()
        .sort_values(["symbol", "ensembl_gene_id"])
        .reset_index(drop=True)
    )

    # Two-pass phase-invariant 31-mer paralog check across all Ensembl 98 cDNA + ncRNA transcripts:
    # 1) Sample probe 31-mers (step=4) across protein-coding transcripts per PEG.
    # 2) Scan EVERY transcript in cdna.all.fa.gz + ncrna.fa.gz at step=1 (every base offset)
    #    so out-of-phase 5'-UTR shifts and processed pseudogenes/ncRNAs are caught identically.
    gene_to_entity = {
        g: r.entity_id
        for r in groups_df.itertuples(index=False)
        for g in json.loads(r.member_gene_ids)
    }
    cdna_seqs_by_gene: dict[str, list[bytes]] = defaultdict(list)
    c_hdr = ""
    c_parts: list[str] = []

    def _extract_gid(hdr: str) -> str:
        for tok in hdr[1:].split():
            if tok.startswith("gene:"):
                return tok.split(":", 1)[1].split(".")[0]
        return ""

    def _flush_coding_cdna(hdr: str, parts_l: list[str]) -> None:
        if not hdr:
            return
        gid = _extract_gid(hdr)
        if gid in gene_to_entity:
            cdna_seqs_by_gene[gid].append("".join(parts_l).encode("ascii", errors="ignore"))

    with gzip.open(cdna_path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                _flush_coding_cdna(c_hdr, c_parts)
                c_hdr = line.rstrip("\n")
                c_parts = []
            else:
                c_parts.append(line.strip())
    _flush_coding_cdna(c_hdr, c_parts)

    k = 31
    probe_step = 4
    MULTI = "__MULTI__"
    kmer_owners: dict[bytes, str] = {}
    probe_by_gene: dict[str, set[bytes]] = {}
    for gid, seqs in cdna_seqs_by_gene.items():
        eid = gene_to_entity[gid]
        seen_for_gene = {
            s[i : i + k] for s in seqs if len(s) >= k for i in range(0, len(s) - k + 1, probe_step)
        }
        probe_by_gene[gid] = seen_for_gene
        for km_b in seen_for_gene:
            prev = kmer_owners.get(km_b)
            if prev is None:
                kmer_owners[km_b] = eid
            elif prev != eid and prev != MULTI:
                kmer_owners[km_b] = MULTI

    def _scan_tx_step1(hdr: str, parts_l: list[str]) -> None:
        if not hdr:
            return
        gid = _extract_gid(hdr)
        if not gid:
            return
        owner = gene_to_entity.get(gid, f"NC:{gid}")
        s_b = "".join(parts_l).encode("ascii", errors="ignore")
        if len(s_b) < k:
            return
        for i in range(len(s_b) - k + 1):
            km_b = s_b[i : i + k]
            prev = kmer_owners.get(km_b)
            if prev is not None and prev != owner and prev != MULTI:
                kmer_owners[km_b] = MULTI

    for tx_path in (cdna_path, ncrna_path):
        if not tx_path.exists():
            continue
        t_hdr = ""
        t_parts: list[str] = []
        with gzip.open(tx_path, "rt", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith(">"):
                    _scan_tx_step1(t_hdr, t_parts)
                    t_hdr = line.rstrip("\n")
                    t_parts = []
                else:
                    t_parts.append(line.strip())
        _scan_tx_step1(t_hdr, t_parts)

    risk_rows = []
    for gid in sorted(gene_to_entity):
        seen_for_gene = probe_by_gene.get(gid, set())
        tot = len(seen_for_gene)
        amb = sum(1 for km_b in seen_for_gene if kmer_owners.get(km_b) == MULTI)
        shared_frac = (amb / tot) if tot > 0 else 0.0
        has_ov = gid in same_strand_overlap_genes
        risk_rows.append(
            {
                "gene_id": gid,
                "shared_kmer_fraction": round(shared_frac, 4),
                "same_strand_host_overlap": has_ov,
                "mapping_risk": bool(has_ov or shared_frac >= 0.05),
            }
        )
    return (
        ref,
        groups_df,
        seq_df,
        exonic_bp,
        symbol_by_gene,
        or_gids,
        single_exon_gids,
        pd.DataFrame(risk_rows),
        sym_index_df,
        source_rows,
    )


def load_dog_normal_and_repro_panels(
    scratch_dir: Path,
    dog_in: Path,
    extra_dir: Path,
    groups_df: pd.DataFrame,
    exonic_bp: dict[str, int],
    symbol_by_gene: dict[str, str],
    or_gids: set[str],
    risk_gids: set[str],
) -> tuple[
    pd.DataFrame, pd.DataFrame, pd.DataFrame, dict[str, set[str]], dict[str, float], list[dict]
]:
    """Aggregate canine normal N, Disposable D, thymic, and reproductive/embryonic TPM panels."""
    source_rows: list[dict] = []
    lib_tar = scratch_dir / "Canis_lupus_familiaris_RNA-Seq_experiments_libraries.tar.gz"
    source_rows.append(
        {
            "source_id": "bgee-15.2-dog-metadata",
            "pillar": "healthy_baseline_rna",
            "filename": lib_tar.name,
            "unit": "metadata",
            "strain": "multi-breed (explicit per library)",
            "bytes": lib_tar.stat().st_size,
            "sha256": _sha256(lib_tar),
        }
    )
    with tarfile.open(lib_tar) as tf:
        libs_meta = pd.read_csv(
            tf.extractfile("Canis_lupus_familiaris_RNA-Seq_libraries.tsv"), sep="\t"
        )
    for col in libs_meta.columns:
        if libs_meta[col].dtype == object:
            libs_meta[col] = libs_meta[col].astype(str).str.strip('"')

    # Order Bgee experiments with SRP181218 & SRP114662 first so SRA Run ID deduplication is deterministic
    all_exps = [
        e
        for e in libs_meta["Experiment ID"].drop_duplicates().tolist()
        if e not in EXCLUDED_DISEASE_BGEE_EXPS
    ]
    priority = {"SRP181218": 0, "SRP114662": 1, "SRP009687": 2}
    all_exps.sort(key=lambda x: (priority.get(x, 10), x))

    seen_run_keys: set[str] = set()
    somatic_peg_cols: dict[str, dict[str, pd.Series]] = defaultdict(dict)
    disposable_peg_cols: dict[str, dict[str, pd.Series]] = defaultdict(dict)
    thymic_peg_cols: dict[str, pd.Series] = {}
    repro_records: list[tuple[str, str, str, str, str, pd.Series]] = []
    male_skin_cols: list[pd.Series] = []

    for exp in all_exps:
        if exp == "SRP181218":
            fpath = dog_in / "bgee-srp181218.tsv.gz"
        elif exp == "SRP009687":
            fpath = dog_in / "bgee-srp009687-curl.tsv.gz"
        else:
            fpath = dog_in / f"Canis_lupus_familiaris_RNA-Seq_read_counts_TPM_{exp}.tsv.gz"
        if not fpath.is_file():
            continue

        exp_meta = libs_meta[libs_meta["Experiment ID"] == exp]
        keep_libs: dict[str, tuple[str, str, str, str, str]] = {}
        for _, mrow in exp_meta.iterrows():
            lid = str(mrow["Library ID"])
            run_key = str(mrow.get("Run IDs") or lid).strip()
            if run_key in seen_run_keys:
                continue
            anat = str(mrow["Anatomical entity name"])
            st_name = str(mrow["Stage name"])
            st_auth = str(mrow.get("Stage author annotation") or "").strip()
            strain = str(mrow.get("Strain") or "dog").strip()
            sex = str(mrow.get("Sex") or "na").strip()

            # BarkBase gestational d33/d36/d39/d44 libraries in SRP114662 are canine embryonic/fetal!
            if re.match(r"^d\d+$", st_auth, re.IGNORECASE) or any(
                k in st_name.lower() for k in ("embryo", "fetus", "neurula", "organogenesis")
            ):
                seen_run_keys.add(run_key)
                keep_libs[lid] = ("developmental", "embryo", st_auth or st_name, strain, sex)
                continue

            # Exclude neonatal/puppy/juvenile non-adult stages (preserving Uberon "post-juvenile" = adult)
            st_l = st_name.lower()
            if any(k in st_l for k in ("neonate", "neonatal", "puppy", "immature", "newborn")) or (
                "juvenile" in st_l and "post-juvenile" not in st_l
            ):
                continue

            mapped = BGEE_DOG_ANATOMY_MAP.get(anat)
            if mapped is None:
                continue
            scope, target_ctx = mapped
            seen_run_keys.add(run_key)
            keep_libs[lid] = (scope, target_ctx, st_name, strain, sex)

        if not keep_libs:
            continue

        source_rows.append(
            {
                "source_id": f"bgee-dog-{exp.lower()}",
                "pillar": "reproductive_and_developmental_rna"
                if exp in {"SRP071663", "ERP019830", "SRP024250", "SRP061328"}
                else "healthy_baseline_rna",
                "filename": fpath.name,
                "unit": "TPM",
                "strain": "recorded per library",
                "bytes": fpath.stat().st_size,
                "sha256": _sha256(fpath),
            }
        )

        chunks = []
        for chunk in pd.read_csv(
            fpath,
            sep="\t",
            usecols=["Library ID", "Gene ID", "TPM"],
            dtype={"Library ID": str, "Gene ID": str, "TPM": float},
            chunksize=2_000_000,
        ):
            chunk["Library ID"] = chunk["Library ID"].str.strip('"')
            sub_c = chunk[chunk["Library ID"].isin(keep_libs)].copy()
            if not sub_c.empty:
                sub_c["Gene ID"] = sub_c["Gene ID"].str.strip('"').str.split(".").str[0]
                chunks.append(sub_c)
        if not chunks:
            continue
        piv = pd.concat(chunks, ignore_index=True).pivot(
            index="Gene ID", columns="Library ID", values="TPM"
        )
        or_sh = _or_share_ge5(piv, or_gids)
        qc_cols = [
            lid
            for lid, (_sc, t_ctx, *_rest) in keep_libs.items()
            if lid in piv.columns
            and (t_ctx in {"olfactory epithelium", "testis"} or _passes_or_qc(or_sh, lid))
        ]
        if not qc_cols:
            continue
        peg_mat = _project_peg_matrix(piv[qc_cols], groups_df)
        for lid in qc_cols:
            scope, target_ctx, _st_lbl, strain, sex = keep_libs[lid]
            col = peg_mat[lid]
            donor_key = f"bgee:{exp}:{strain}:{sex}:{lid}"
            if scope == "normal":
                somatic_peg_cols[target_ctx][donor_key] = col
                if target_ctx == "skin" and sex.lower() == "male":
                    male_skin_cols.append(col)
            elif scope == "disposable":
                disposable_peg_cols[target_ctx][donor_key] = col
            elif scope == "thymic":
                thymic_peg_cols[donor_key] = col
            elif scope in ("reproductive", "developmental"):
                repro_records.append(
                    (f"bgee-dog-{exp.lower()}", lid, donor_key, scope, target_ctx, col)
                )

    # 2. GSE219045 300-sample sex-stratified canine organ atlas (FPKM -> exact within-sample linear TPM)
    g219_path = dog_in / "GSE219045_Dog_FPKM_table_Jun22.xlsx"
    source_rows.append(
        {
            "source_id": "gse219045-dog-atlas",
            "pillar": "healthy_baseline_rna",
            "filename": g219_path.name,
            "unit": "TPM (normalized from within-sample FPKM)",
            "strain": "Beagle sex-stratified reference",
            "bytes": g219_path.stat().st_size,
            "sha256": _sha256(g219_path),
        }
    )
    g219_df = pd.read_excel(g219_path, sheet_name="FPKM_table", engine="openpyxl")
    g219_df["GeneID"] = g219_df["GeneID"].astype(str).str.split(".").str[0]
    g219_df = g219_df.groupby("GeneID", sort=False).sum(numeric_only=True)
    g219_tpm = _fpkm_to_tpm(g219_df)
    g219_or = _or_share_ge5(g219_tpm, or_gids)
    g219_peg = _project_peg_matrix(g219_tpm, groups_df)

    # Group multiple sub-regions from the same Beagle donor within each somatic organ by donor median
    g219_somatic_by_dog: dict[tuple[str, str], list[pd.Series]] = defaultdict(list)
    g219_disp_by_dog: dict[tuple[str, str], list[pd.Series]] = defaultdict(list)
    fem_pat = re.compile(r"^Dog_Female_([A-Za-z]+)_(\d+)$")
    male_pat = re.compile(r"^Dog_([A-Za-z]+)_Male_(\d+)$")

    # Exclude 5 GSE219045 single-sample dissection-contaminated columns verified by marker audit:
    # Dog_Female_Parathyroid_1002 (pure thyroid: TG=85k, PTH=18), Dog_MesentericAdipose_Male_1001
    # (thyroid/parathyroid bleed: TG=341, PTH=150), Dog_Female_SciaticNerve_1002/1004 & Synovium_1004
    # (heavy skeletal muscle co-dissection: ACTA1/CKM=33k-44k TPM).
    g219_contaminated = frozenset(
        {
            "Dog_Female_Parathyroid_1002",
            "Dog_MesentericAdipose_Male_1001",
            "Dog_Female_SciaticNerve_1002",
            "Dog_Female_SciaticNerve_1004",
            "Dog_Female_Synovium_1004",
        }
    )

    for col_name in g219_peg.columns:
        if col_name in g219_contaminated:
            continue
        mf = fem_pat.match(col_name)
        mm = male_pat.match(col_name)
        if mf:
            organ_tag, dog_id, sex_tag = mf.group(1), mf.group(2), "F"
        elif mm:
            organ_tag, dog_id, sex_tag = mm.group(1), mm.group(2), "M"
        else:
            continue
        mapped = GSE219045_DOG_ORGAN_MAP.get(organ_tag)
        if mapped is None:
            continue
        scope, target_ctx = mapped
        if target_ctx not in {"olfactory epithelium", "testis"} and not _passes_or_qc(
            g219_or, col_name
        ):
            continue
        col_ser = g219_peg[col_name]
        donor_id = f"gse219045:{sex_tag}:{dog_id}"
        if scope == "normal":
            g219_somatic_by_dog[(target_ctx, donor_id)].append(col_ser)
        elif scope == "disposable":
            g219_disp_by_dog[(target_ctx, donor_id)].append(col_ser)
        elif scope == "reproductive":
            if target_ctx == "uterus":
                # Full-thickness canine bicornuate uterine necropsy sections span uterus, uterine_horn, & endometrium
                for u_comp in ("uterus", "uterine_horn", "endometrium"):
                    repro_records.append(
                        ("gse219045-dog-atlas", col_name, donor_id, "reproductive", u_comp, col_ser)
                    )
            else:
                repro_records.append(
                    ("gse219045-dog-atlas", col_name, donor_id, "reproductive", target_ctx, col_ser)
                )

    for (ctx, donor_id), sers in g219_somatic_by_dog.items():
        somatic_peg_cols[ctx][donor_id] = (
            sers[0] if len(sers) == 1 else pd.DataFrame(sers).median(axis=0)
        )
    for (ctx, donor_id), sers in g219_disp_by_dog.items():
        disposable_peg_cols[ctx][donor_id] = (
            sers[0] if len(sers) == 1 else pd.DataFrame(sers).median(axis=0)
        )

    # 3. GSE119810 normal female canine mammary biopsies (64 samples: resting vs milk-operon secretory/lactating)
    p119 = dog_in / "GSE119810_CMT_222S_FPKM.csv.gz"
    source_rows.append(
        {
            "source_id": "gse119810-normal-mammary",
            "pillar": "reproductive_and_developmental_rna",
            "filename": p119.name,
            "unit": "TPM (normalized from native ENSCAFG FPKM)",
            "strain": "companion dogs (64 normal female mammary glands)",
            "bytes": p119.stat().st_size,
            "sha256": _sha256(p119),
        }
    )
    df119 = pd.read_csv(p119, index_col=0)
    df119.index = df119.index.astype(str).str.split(".").str[0]
    norm_mam_cols = [c for c in df119.columns if str(c).endswith("-normal")]
    tpm119 = _fpkm_to_tpm(df119[norm_mam_cols])
    or119 = _or_share_ge5(tpm119, or_gids)
    qc_mam_cols = [c for c in norm_mam_cols if _passes_or_qc(or119, c)]
    milk_gids = [
        g
        for g in (
            "ENSCAFG00000008950",  # LALBA
            "ENSCAFG00000002881",  # CSN2
            "ENSCAFG00000030389",  # CSN1S1
            "ENSCAFG00000002889",  # CSN3
        )
        if g in tpm119.index
    ]
    milk_sub = tpm119.loc[milk_gids, qc_mam_cols]
    # Mask paralog-ambiguous / host-overlapped genes on Cufflinks multi-mapping FPKM (GSE119810),
    # matching GSE107746 Cufflinks FPKM qualification while Bgee/GSE219045 supply unique resting_mammary
    tpm119_clean = tpm119[qc_mam_cols].copy()
    tpm119_clean.loc[tpm119_clean.index.isin(risk_gids)] = np.nan
    peg119 = _project_peg_matrix(tpm119_clean, groups_df)
    for c in qc_mam_cols:
        # Classify mammary biopsies with overt milk-operon induction (including single-gene high
        # secretory outliers such as CMT-210-normal CSN3=56.8k / LALBA=6.6k and CMT-292-normal
        # CSN2=683 TPM) into lactating_mammary rather than resting_mammary.
        is_lact = (
            int((milk_sub[c] >= 5.0).sum()) >= 3 and float(milk_sub[c].max()) >= 15.0
        ) or float(milk_sub[c].max()) >= 100.0
        m_comp = "lactating_mammary" if is_lact else "resting_mammary"
        dog_id = c.removesuffix("-normal")
        repro_records.append(
            (
                "gse119810-normal-mammary",
                c,
                f"gse119810:{dog_id}",
                "reproductive",
                m_comp,
                peg119[c],
            )
        )

    male_skin_p95: dict[str, float] = {}
    if male_skin_cols:
        ms_mat = pd.DataFrame(male_skin_cols)
        ms_q = target_selection.summarize_normal_tissue_tpm(ms_mat, method="p95")
        male_skin_p95 = {str(k): float(v) for k, v in ms_q.items() if pd.notna(v)}

    # 3b. Dedicated healthy canine placenta RNA-seq cohorts (GSE126031 mid-gestation/prepartum +
    # GSE79121 term placenta) — closes canine CTA-P / RA-P placental blind spot (native CanFam3.1 ENSCAFG)
    placenta_dir = extra_dir / "placenta"
    exonic_series_norm = pd.Series(exonic_bp, dtype=float)
    if placenta_dir.is_dir():
        gse126_files = [
            ("Nescafe_midgest", placenta_dir / "GSM3589422_Nescafe_onlyPL.txt.gz"),
            ("Gold_midgest", placenta_dir / "GSM3589423_Gold_onlyPL.txt.gz"),
            ("Kurtulus_midgest", placenta_dir / "GSM3589424_Kurtulus_onlyPL.txt.gz"),
            ("Amy_prepartum", placenta_dir / "GSM3589425_Amy_onlyPL.txt.gz"),
            ("Kimba_prepartum", placenta_dir / "GSM3589426_Kimba_onlyPL.txt.gz"),
            ("Senta_prepartum", placenta_dir / "GSM3589427_Senta_onlyPL.txt.gz"),
        ]
        present_126 = [(lbl, p) for lbl, p in gse126_files if p.is_file()]
        if present_126:
            cnt_cols: dict[str, pd.Series] = {}
            for lbl, p in present_126:
                source_rows.append(
                    {
                        "source_id": f"gse126031-placenta-{lbl.lower()}",
                        "pillar": "reproductive_and_developmental_rna",
                        "filename": p.name,
                        "unit": "TPM (from native CanFam3.1 counts)",
                        "strain": f"healthy cross-breed canine placenta ({lbl}, GSE126031)",
                        "bytes": p.stat().st_size,
                        "sha256": _sha256(p),
                    }
                )
                d_pl = pd.read_csv(p, sep="\t")
                d_pl["gid"] = d_pl.iloc[:, 0].astype(str).str.split(".").str[0]
                d_pl = d_pl.drop_duplicates("gid").set_index("gid")
                cnt_cols[lbl] = pd.to_numeric(d_pl.iloc[:, 1], errors="coerce").fillna(0.0)
            cnt_df = pd.DataFrame(cnt_cols).fillna(0.0)
            tpm126 = _counts_to_tpm(cnt_df, exonic_series_norm)
            or126 = _or_share_ge5(tpm126, or_gids)
            qc126 = [c for c in tpm126.columns if _passes_or_qc(or126, c)]
            if qc126:
                peg126 = _project_peg_matrix(tpm126[qc126], groups_df)
                for c in qc126:
                    repro_records.append(
                        (
                            "gse126031-canine-placenta",
                            c,
                            f"gse126031:{c}",
                            "reproductive",
                            "placenta",
                            peg126[c],
                        )
                    )
        p79 = placenta_dir / "GSM2086258_canis_familiaris_genes.fpkm_tracking.gz"
        if p79.is_file():
            source_rows.append(
                {
                    "source_id": "gse79121-canine-term-placenta",
                    "pillar": "reproductive_and_developmental_rna",
                    "filename": p79.name,
                    "unit": "TPM (from native CanFam3.1 Cufflinks FPKM)",
                    "strain": "healthy adult canine term placenta (GSE79121)",
                    "bytes": p79.stat().st_size,
                    "sha256": _sha256(p79),
                }
            )
            df79 = pd.read_csv(p79, sep="\t")
            df79["gid"] = df79["gene_id"].astype(str).str.split(".").str[0]
            df79 = df79.drop_duplicates("gid").set_index("gid")
            fpkm79 = pd.to_numeric(df79["FPKM"], errors="coerce").fillna(0.0)
            s79 = float(fpkm79.sum())
            if s79 > 0:
                tpm79 = pd.DataFrame({"term_placenta": fpkm79 * (1e6 / s79)})
                or79 = _or_share_ge5(tpm79, or_gids)
                if _passes_or_qc(or79, "term_placenta"):
                    # Mask paralog-ambiguous genes on Cufflinks multi-mapping FPKM (same rule as GSE119810)
                    tpm79.loc[tpm79.index.isin(risk_gids)] = np.nan
                    peg79 = _project_peg_matrix(tpm79, groups_df)
                    repro_records.append(
                        (
                            "gse79121-canine-term-placenta",
                            "term_placenta",
                            "gse79121:term_placenta",
                            "reproductive",
                            "placenta",
                            peg79["term_placenta"],
                        )
                    )

    # 4. Supplementary companion-dog normal organ & primary macrophage RNA controls (<=2.5% OR gDNA QC)
    # Note: GSE196108 (NAC1..10) is intentionally excluded because it is 3'-end CEL-seq
    # (r(log_count, log_len) = -0.154); dividing 3'-tag counts by exonic_bp severely inflates short
    # genes. Full-length adult canine adrenal is already covered by GSE219045 & Bgee 15.2.
    extra_immune_gate_rows: list[dict] = []
    if extra_dir.is_dir():
        # 4b. GSE345838 normal canine peripheral blood (BL1..BL10) & bone marrow (BM1..BM5)
        p345_n = extra_dir / "GSE345838_Canine_Acute_Leukemia_featurecounts_raw_counts.txt.gz"
        if p345_n.is_file():
            df345_n = pd.read_csv(p345_n, sep="\t", comment="#")
            df345_n["Geneid"] = df345_n["Geneid"].astype(str).str.split(".").str[0]
            df345_n = df345_n.drop_duplicates("Geneid").set_index("Geneid")
            bl_bm_cols = [c for c in df345_n.columns if c.startswith(("BL", "BM"))]
            tpm345_n = _counts_to_tpm(df345_n[bl_bm_cols], df345_n["Length"].astype(float))
            or345_n = _or_share_ge5(tpm345_n, or_gids)
            qc_bl_bm = [c for c in bl_bm_cols if _passes_or_qc(or345_n, c)]
            if qc_bl_bm:
                peg345_n = _project_peg_matrix(tpm345_n[qc_bl_bm], groups_df)
                for c in qc_bl_bm:
                    ctx_345 = "blood" if c.startswith("BL") else "bone marrow"
                    somatic_peg_cols[ctx_345][f"gse345838:{c}"] = peg345_n[c]

        # 4c. GSE317244 normal canine gingiva (Gingiva-*, buccal mucosa)
        p317_n = extra_dir / "GSE317244_DS1_rawCounts.txt.gz"
        if p317_n.is_file():
            df317_n = pd.read_csv(p317_n, sep="\t", index_col=0)
            df317_n.index = df317_n.index.astype(str).str.split(".").str[0]
            df317_n = df317_n[~df317_n.index.duplicated(keep="first")]
            ging_cols = [c for c in df317_n.columns if str(c).startswith("Gingiva-")]
            tpm317_n = _counts_to_tpm(df317_n[ging_cols], exonic_series_norm)
            or317_n = _or_share_ge5(tpm317_n, or_gids)
            qc_ging = [c for c in ging_cols if _passes_or_qc(or317_n, c)]
            if qc_ging:
                peg317_n = _project_peg_matrix(tpm317_n[qc_ging], groups_df)
                for c in qc_ging:
                    somatic_peg_cols["buccal mucosa"][f"gse317244:{c}"] = peg317_n[c]

        # 4d. GSE288068 unaffected canine blood, liver, lung, spleen controls
        p288_n = extra_dir / "GSE288068_HS_MSU_RNAseq_Analysis_rawCounts.txt.gz"
        if p288_n.is_file():
            df288_n = pd.read_csv(p288_n, sep="\t")
            df288_n["Symbol"] = df288_n["Symbol"].astype(str).str.split(".").str[0]
            df288_n = df288_n.drop_duplicates("Symbol").set_index("Symbol")
            norm_288_map = {
                "HT5GWDSXX_18927780_S54": "blood",
                "HT5GWDSXX_18927782_S66": "blood",
                "HT5GWDSXX_18927808_S53": "blood",
                "HVTWLDSXX_18937521_S79": "liver",
                "HVTWLDSXX_18937523_S80": "lung",
                "HVTWLDSXX_18936778_S54": "spleen",
            }
            n288_cols = [c for c in norm_288_map if c in df288_n.columns]
            tpm288_n = _counts_to_tpm(df288_n[n288_cols], exonic_series_norm)
            or288_n = _or_share_ge5(tpm288_n, or_gids)
            qc_288 = [c for c in n288_cols if _passes_or_qc(or288_n, c)]
            if qc_288:
                peg288_n = _project_peg_matrix(tpm288_n[qc_288], groups_df)
                for c in qc_288:
                    somatic_peg_cols[norm_288_map[c]][f"gse288068:{c}"] = peg288_n[c]

        # 4e. GSE160124 fresh-frozen healthy canine brain controls (*_FF_control.bam)
        p160_n = extra_dir / "GSE160124_FCresult.txt.gz"
        if p160_n.is_file():
            df160_n = pd.read_csv(p160_n, sep="\t", comment="#")
            df160_n["Geneid"] = df160_n["Geneid"].astype(str).str.split(".").str[0]
            df160_n = df160_n.drop_duplicates("Geneid").set_index("Geneid")
            ff_ctrl = [c for c in df160_n.columns if str(c).endswith("_FF_control.bam")]
            tpm160_n = _counts_to_tpm(df160_n[ff_ctrl], df160_n["Length"].astype(float))
            or160_n = _or_share_ge5(tpm160_n, or_gids)
            qc_160 = [c for c in ff_ctrl if _passes_or_qc(or160_n, c)]
            if qc_160:
                peg160_n = _project_peg_matrix(tpm160_n[qc_160], groups_df)
                for c in qc_160:
                    somatic_peg_cols["brain"][f"gse160124:{c.split('_')[0]}"] = peg160_n[c]

        # 4f. GSE283373 mock primary canine alveolar macrophages (Protected <= 8 TPM replicated P95)
        p283 = extra_dir / "GSE283373_RawCountsAnnotated.xlsx"
        if p283.is_file():
            source_rows.append(
                {
                    "source_id": "gse283373-alveolar-macrophage",
                    "pillar": "normal_bulk_and_immune_safety",
                    "filename": p283.name,
                    "unit": "TPM (from primary canine alveolar macrophage raw counts)",
                    "strain": "healthy canine mock primary alveolar macrophages (n=4)",
                    "bytes": p283.stat().st_size,
                    "sha256": _sha256(p283),
                }
            )
            sym_cands_n: dict[str, list[str]] = defaultdict(list)
            for gid_s, sym_s in symbol_by_gene.items():
                if sym_s and not sym_s.startswith("ENSCAFG"):
                    sym_cands_n[sym_s.upper()].append(gid_s)
            sym_to_ens_n = {k: v[0] for k, v in sym_cands_n.items() if len(v) == 1}
            try:
                from oncoref.species_synonyms import load_species_synonyms

                syn_idx_n = load_species_synonyms("dog")
                for sym_up, (gid_s, _tier) in syn_idx_n.symbol_ci_map.items():
                    if gid_s in symbol_by_gene and sym_up not in sym_to_ens_n:
                        sym_to_ens_n[sym_up] = gid_s
            except FileNotFoundError:
                pass
            df283 = pd.read_excel(p283, sheet_name="Sheet 1", engine="openpyxl")
            mapped_283 = df283["SYMBOL"].astype(str).str.upper().map(sym_to_ens_n)
            try:
                from oncoref.species_synonyms import load_species_synonyms

                syn_idx_283 = load_species_synonyms("dog")
                # Fallback through species_synonyms on ENSEMBLE_ID (ROS_Cfam_1.0) and ENTREZID
                for col_fb in ("ENSEMBLE_ID", "ENTREZID"):
                    if col_fb in df283.columns:
                        miss = mapped_283.isna()
                        if miss.any():
                            toks = [
                                str(x).split(".")[0].strip()
                                for x in df283.loc[miss, col_fb].tolist()
                            ]
                            res_fb = syn_idx_283.resolve_many(toks)
                            fb_vals = [
                                g if (g and g in symbol_by_gene) else None for _, g, _, _ in res_fb
                            ]
                            mapped_283.loc[miss] = fb_vals
            except FileNotFoundError:
                pass
            df283["_gid"] = mapped_283
            df283 = df283.dropna(subset=["_gid"]).drop_duplicates("_gid").set_index("_gid")
            am_cols = ["140_non", "43_non", "45_non", "48_non"]
            tpm283 = _counts_to_tpm(df283[am_cols].astype(float), exonic_series_norm)
            or283 = _or_share_ge5(tpm283, or_gids)
            qc_am = [c for c in am_cols if _passes_or_qc(or283, c)]
            if len(qc_am) >= 2:
                peg283 = _project_peg_matrix(tpm283[qc_am], groups_df)
                arr283 = np.sort(
                    np.where(
                        np.isnan(peg283.to_numpy(dtype=float)),
                        -np.inf,
                        peg283.to_numpy(dtype=float),
                    ),
                    axis=1,
                )
                sec_hi = arr283[:, -2]
                p95_283 = peg283.quantile(0.95, axis=1)
                for ri, eid in enumerate(peg283.index):
                    if np.isfinite(sec_hi[ri]) and pd.notna(p95_283.iat[ri]):
                        bound_v = min(float(p95_283.iat[ri]), float(sec_hi[ri]))
                        if bound_v > 8.0:
                            extra_immune_gate_rows.append(
                                {
                                    "entity_id": str(eid),
                                    "layer": "Canine sorted primary macrophage RNA",
                                    "unsafe": True,
                                    "hold": False,
                                    "reason": f"alveolar macrophage (protected immune): {bound_v:.4g} TPM > 8",
                                }
                            )

    # Summarize somatic normal contexts by donor P95 -> comparison_normals + normal_gates
    normal_rows = []
    rna_gate_rows = []
    confirmed_organs: dict[str, set[str]] = defaultdict(set)

    for ctx, donor_series in sorted(somatic_peg_cols.items()):
        mat = pd.DataFrame(donor_series).T
        summarized = target_selection.summarize_normal_tissue_tpm(mat, method="p95")
        tier = SOMATIC_CONTEXT_TIER[ctx]
        for eid, val in summarized.items():
            if pd.isna(val):
                continue
            v = float(val)
            if v >= 1.0:
                confirmed_organs[eid].add(ctx)
            normal_rows.append(
                {
                    "entity_id": eid,
                    "source_id": "dog_somatic_panel",
                    "context_id": ctx,
                    "tissue": ctx,
                    "scope": "normal",
                    "value": v,
                    "comparison_id": COMPARISON_ID,
                    "unit": "TPM",
                    "qc_pass": True,
                    "identity_resolved": True,
                }
            )
            if tier == "vital" and v > 4.0:
                rna_gate_rows.append(
                    {
                        "entity_id": eid,
                        "layer": "Canine somatic bulk RNA",
                        "unsafe": True,
                        "hold": False,
                        "reason": f"{ctx} (vital): {v:.4g} TPM > 4",
                    }
                )
            elif tier == "protected" and v > 8.0:
                rna_gate_rows.append(
                    {
                        "entity_id": eid,
                        "layer": "Canine somatic bulk RNA",
                        "unsafe": True,
                        "hold": False,
                        "reason": f"{ctx} (protected): {v:.4g} TPM > 8",
                    }
                )
            elif tier == "manageable" and v > 128.0:
                rna_gate_rows.append(
                    {
                        "entity_id": eid,
                        "layer": "Canine somatic bulk RNA",
                        "unsafe": True,
                        "hold": False,
                        "reason": f"{ctx} (manageable): {v:.4g} TPM > 128",
                    }
                )
            elif tier == "manageable" and v > 16.0:
                rna_gate_rows.append(
                    {
                        "entity_id": eid,
                        "layer": "Canine somatic bulk RNA",
                        "unsafe": False,
                        "hold": True,
                        "reason": f"{ctx} (manageable hold): {v:.4g} TPM > 16",
                    }
                )

    for disp_ctx, donor_series in sorted(disposable_peg_cols.items()):
        dmat = pd.DataFrame(donor_series).T
        dsum = target_selection.summarize_normal_tissue_tpm(dmat, method="p95")
        for eid, val in dsum.items():
            if pd.notna(val):
                normal_rows.append(
                    {
                        "entity_id": eid,
                        "source_id": "dog_somatic_panel",
                        "context_id": disp_ctx,
                        "tissue": disp_ctx,
                        "scope": "disposable",
                        "value": float(val),
                        "comparison_id": COMPARISON_ID,
                        "unit": "TPM",
                        "qc_pass": True,
                        "identity_resolved": True,
                    }
                )

    if thymic_peg_cols:
        tmat = pd.DataFrame(thymic_peg_cols).T
        tsum = target_selection.summarize_normal_tissue_tpm(tmat, method="p95")
        for eid, val in tsum.items():
            if pd.notna(val):
                normal_rows.append(
                    {
                        "entity_id": eid,
                        "source_id": "dog_somatic_panel",
                        "context_id": "thymus",
                        "tissue": "thymus",
                        "scope": "thymic",
                        "value": float(val),
                        "comparison_id": COMPARISON_ID,
                        "unit": "TPM",
                        "qc_pass": True,
                        "identity_resolved": True,
                    }
                )

    repro_by_comp: dict[tuple[str, str], list[tuple[str, str, str, pd.Series]]] = defaultdict(list)
    for src_id, smp_id, donor_id, scope, comp, ser in repro_records:
        repro_by_comp[(scope, comp)].append((src_id, smp_id, donor_id, ser))

    repro_rows = []
    for (scope, comp), items in sorted(repro_by_comp.items()):
        mat = pd.DataFrame({f"{i}": ser for i, (_src, _smp, _dnr, ser) in enumerate(items)})
        valid_any = mat.notna().any(axis=1)
        sub_mat = mat.loc[valid_any]
        max_vals = sub_mat.max(axis=1)
        best_col = sub_mat.idxmax(axis=1)
        # For large mammary/testis panels (>15 samples), use P99 for HostContext while keeping sample max for RA!
        he_vals = sub_mat.quantile(0.99, axis=1) if sub_mat.shape[1] >= 15 else max_vals
        for eid, val in max_vals.items():
            idx_i = int(best_col.at[eid])
            src_id, smp_id, donor_id, _ = items[idx_i]
            h_v = float(he_vals.at[eid])
            rec = {
                "entity_id": eid,
                "source_id": src_id,
                "sample_id": smp_id,
                "participant_id": donor_id,
                "scope": scope,
                "compartment": comp,
                "tissue": comp.replace("_", " "),
                "value": float(val),
                "host_max_tpm": h_v,
                "comparison_id": COMPARISON_ID,
                "unit": "TPM",
                "qc_pass": True,
                "identity_resolved": True,
            }
            if comp == "resting_mammary":
                # Female mammary biopsies only; male canine mammary RNA is unmeasured (fail-closed None)
                rec["female_max_tpm"] = h_v
            if scope == "developmental":
                rec["cells"] = 100
                rec["positive_cells"] = 100
                rec["developmental_stage"] = "embryonic"
                rec["source_context"] = "embryo"
            repro_rows.append(rec)

    return (
        pd.DataFrame(normal_rows),
        pd.DataFrame(repro_rows),
        pd.DataFrame(
            rna_gate_rows + extra_immune_gate_rows,
            columns=["entity_id", "layer", "unsafe", "hold", "reason"],
        ),
        dict(confirmed_organs),
        male_skin_p95,
        source_rows,
    )


def load_dog_healthy_pbmc_scrna_umi(
    extra_dir: Path,
    coding_genes: set[str],
) -> tuple[pd.DataFrame, list[dict]]:
    """Parse GSE225599 10x single-cell UMI matrices across 7 healthy companion dogs (H_1..H_7).

    Evaluates donor-resolved circulating T/NK lymphocytes, monocytes, neutrophils (Protected)
    and platelets (Vital) on native CanFam3.1 ENSCAFG IDs through assess_rare_cell_rna,
    excluding the 10 osteosarcoma dogs (OS_1..OS_10) and Manageable B lymphocytes.
    """
    tar_path = extra_dir / "GSE225599_RAW.tar"
    if not tar_path.is_file():
        return pd.DataFrame(), []
    source_rows = [
        {
            "source_id": "gse225599-healthy-dog-pbmc-10x",
            "pillar": "normal_cell_and_rare_umi",
            "filename": tar_path.name,
            "unit": "UMI counts",
            "strain": "healthy companion dogs (7 donors H_1..H_7 circulating leukocytes)",
            "bytes": tar_path.stat().st_size,
            "sha256": _sha256(tar_path),
        }
    ]

    tnk_gids = {
        "ENSCAFG00000012802",  # CD3E
        "ENSCAFG00000031719",  # CD3D
        "ENSCAFG00000041713",  # CD4
        "ENSCAFG00000007464",  # CD8A
        "ENSCAFG00000023787",  # NCR1
        "ENSCAFG00000014071",  # PRF1
        "ENSCAFG00000025287",  # GZMB
    }
    # Note: CD79A (ENSCAFG00000004980) is intentionally omitted from b_gids because in Ensembl 98
    # CanFam3.1 its gene model captures ubiquitous adjacent RPS19 reads across ~82% of leukocytes
    # (matching scripts/build_dog_normal_scrna_umi.py).
    b_gids = {
        "ENSCAFG00000010381",  # MS4A1
        "ENSCAFG00000017303",  # CD19
        "ENSCAFG00000018150",  # CD79B
    }
    mono_gids = {
        "ENSCAFG00000000426",  # LYZ
        "ENSCAFG00000018219",  # CSF1R
    }
    neut_gids = {
        "ENSCAFG00000017557",  # S100A8
        "ENSCAFG00000023324",  # S100A12
    }
    plt_gids = {
        "ENSCAFG00000031174",  # PPBP
        "ENSCAFG00000014145",  # ITGA2B
    }

    pop_n_cells: dict[tuple[str, str, str, str], int] = defaultdict(int)
    pos_counts: dict[tuple[str, str, str, str, str], int] = defaultdict(int)
    multi_counts: dict[tuple[str, str, str, str, str], int] = defaultdict(int)
    assayed_genes: set[str] = set()

    from scipy.io import mmread

    with tarfile.open(tar_path) as tf:
        for i in range(7):
            donor_id = f"H_{i + 1}"
            prefix = f"GSM70509{8 + i:02d}_H_{i + 1}"
            with gzip.open(
                tf.extractfile(f"{prefix}_features.tsv.gz"), "rt", encoding="utf-8"
            ) as ffh:
                feat_gids = [ln.split("\t", 1)[0].split(".")[0] for ln in ffh]
            with gzip.open(tf.extractfile(f"{prefix}_matrix.mtx.gz"), "rb") as mfh:
                mat = mmread(mfh).tocsc()

            n_genes_per_cell = np.diff(mat.indptr)
            tot_umi_per_cell = np.asarray(mat.sum(axis=0)).ravel()
            gid_to_row = {g: r_i for r_i, g in enumerate(feat_gids)}
            for g in feat_gids:
                if g in coding_genes:
                    assayed_genes.add(g)

            def _score(
                marker_set: set[str], _g2r: dict[str, int] = gid_to_row, _m=mat
            ) -> np.ndarray:
                r_idxs = [_g2r[g] for g in marker_set if g in _g2r]
                if not r_idxs:
                    return np.zeros(_m.shape[1], dtype=np.float64)
                return np.asarray(_m[r_idxs, :].sum(axis=0)).ravel()

            s_tnk = _score(tnk_gids)
            s_b = _score(b_gids)
            s_mono = _score(mono_gids)
            s_neut = _score(neut_gids)
            s_plt = _score(plt_gids)

            # Standard droplet QC (>=200 genes, >=500 UMIs, & umi_per_gene >= 1.25 gDNA droplet screen
            # for nucleated leukocytes; >=50 genes & >=3 marker UMIs for anucleate platelets)
            qc_nuc = (
                (n_genes_per_cell >= 200)
                & (tot_umi_per_cell >= 500)
                & ((tot_umi_per_cell / np.maximum(n_genes_per_cell, 1)) >= 1.25)
            )
            is_b = qc_nuc & (s_b >= 2) & (s_b >= s_tnk) & (s_b >= s_mono)
            is_plt = (
                (s_plt >= 3)
                & (n_genes_per_cell >= 50)
                & (n_genes_per_cell < 1200)
                & (s_tnk == 0)
                & (s_b == 0)
            )
            is_neut = (
                qc_nuc
                & (~is_b)
                & (~is_plt)
                & (s_neut >= 5)
                & (s_neut > 2.0 * s_mono)
                & (s_tnk <= 1)
            )
            is_mono = (
                qc_nuc
                & (~is_b)
                & (~is_plt)
                & (~is_neut)
                & ((s_mono >= 2) | (s_neut >= 2))
                & (s_mono + s_neut > s_tnk)
            )
            is_tnk = qc_nuc & (~is_b) & (~is_plt) & (~is_neut) & (~is_mono) & (s_tnk >= 1)

            lineage_masks = [
                ("T/NK lymphocyte", "protected", is_tnk),
                ("monocyte", "protected", is_mono),
                ("neutrophil", "protected", is_neut),
                ("platelet", "vital", is_plt),
            ]
            mat_csr = mat.tocsr()
            coding_rows = [(r_i, g) for r_i, g in enumerate(feat_gids) if g in coding_genes]
            for cell_type, tier, mask in lineage_masks:
                n_c = int(mask.sum())
                if n_c < 10:
                    continue
                pop = (donor_id, "blood", tier, cell_type)
                pop_n_cells[pop] = n_c
                sub_csr = mat_csr[:, mask]
                indptr = sub_csr.indptr
                data = sub_csr.data
                for r_i, gid in coding_rows:
                    s_idx, e_idx = indptr[r_i], indptr[r_i + 1]
                    if e_idx == s_idx:
                        continue
                    row_vals = data[s_idx:e_idx]
                    n_pos = int((row_vals >= 1).sum())
                    if n_pos > 0:
                        n_mul = int((row_vals >= 2).sum())
                        pos_counts[(gid, *pop)] = n_pos
                        if n_mul > 0:
                            multi_counts[(gid, *pop)] = n_mul

    valid_pops = {pop: n for pop, n in pop_n_cells.items() if n >= 10}
    if not valid_pops:
        return pd.DataFrame(), source_rows
    sample_pop = next(iter(sorted(valid_pops)))
    sample_n = valid_pops[sample_pop]

    umi_rows = []
    genes_with_multi: set[str] = set()
    for (gid, donor_id, organ, tier, cell_type), n_pos in pos_counts.items():
        pop = (donor_id, organ, tier, cell_type)
        n_cells = valid_pops.get(pop)
        if n_cells is None:
            continue
        n_mul = multi_counts.get((gid, donor_id, organ, tier, cell_type), 0)
        if n_mul > 0:
            genes_with_multi.add(gid)
            umi_rows.append(
                {
                    "gene_id": gid,
                    "source_id": "gse225599_healthy_dog_pbmc",
                    "donor_id": donor_id,
                    "tissue": organ,
                    "cell_type": cell_type,
                    "tier": tier,
                    "n_cells": n_cells,
                    "n_positive": n_pos,
                    "n_multi": n_mul,
                }
            )
    s_donor, s_organ, s_tier, s_ct = sample_pop
    for gid in sorted(assayed_genes - genes_with_multi):
        umi_rows.append(
            {
                "gene_id": gid,
                "source_id": "gse225599_healthy_dog_pbmc",
                "donor_id": s_donor,
                "tissue": s_organ,
                "cell_type": s_ct,
                "tier": s_tier,
                "n_cells": sample_n,
                "n_positive": 0,
                "n_multi": 0,
            }
        )
    return pd.DataFrame(umi_rows), source_rows


def load_dog_expanded_scrna_umi(
    dog_sc_dir: Path,
    coding_genes: set[str],
) -> tuple[pd.DataFrame, list[dict]]:
    """Load expanded healthy adult canine 10x scRNA-seq rare-cell UMI panel.

    Built deterministically by ``scripts/build_dog_normal_scrna_umi.py`` from five
    independent healthy adult canine 10x Genomics atlases:
      - E-MTAB-14296 (healthy canine lung, 4 adult dogs)
      - GSE254005 (healthy canine duodenum h_1..h_3, 3 dogs; CIE disease dogs excluded)
      - GSE291209 (healthy canine bone marrow + CD34+ HSPCs, 3 dogs)
      - GSE301630 (independent healthy canine PBMC #2, 6 dogs, CanFam4 -> CanFam3.1)
      - GSE218355 (healthy adult Beagle circulating TCRab+ T cells, 4 dogs)
    """
    umi_path = dog_sc_dir / "dog-expanded-scrna-umi.csv.gz"
    if not umi_path.is_file():
        return pd.DataFrame(), []
    sources_path = dog_sc_dir / "dog-expanded-scrna-sources.json"
    source_rows = json.loads(sources_path.read_text()) if sources_path.is_file() else []
    df = pd.read_csv(umi_path, low_memory=False)
    if df.empty:
        return df, source_rows
    df["gene_id"] = df["gene_id"].astype(str).str.split(".").str[0]
    df = df[df["gene_id"].isin(coding_genes)].copy()
    df["source_id"] = df["source_id"].astype(str)
    df["donor_id"] = [
        did[len(sid) + 1 :] if did.startswith(f"{sid}:") else did
        for sid, did in zip(df["source_id"], df["donor_id"].astype(str))
    ]
    df["tier"] = df["tier"].astype(str).str.lower()
    cols = [
        "gene_id",
        "source_id",
        "donor_id",
        "tissue",
        "cell_type",
        "tier",
        "n_cells",
        "n_positive",
        "n_multi",
    ]
    return df[cols].copy(), source_rows


def _merge_dog_rare_cell_umi(frames: list[pd.DataFrame]) -> pd.DataFrame:
    """Concatenate canine rare-cell UMI panels without duplicate donor/cell rows."""
    non_empty = [f for f in frames if f is not None and not f.empty]
    if not non_empty:
        return pd.DataFrame()
    combined = pd.concat(non_empty, ignore_index=True)
    combined["tier"] = combined["tier"].astype(str).str.lower()
    combined = (
        combined.sort_values(
            ["gene_id", "source_id", "donor_id", "tissue", "cell_type", "n_multi", "n_cells"],
            ascending=[True, True, True, True, True, False, False],
        )
        .drop_duplicates(["gene_id", "source_id", "donor_id", "tissue", "cell_type"], keep="first")
        .reset_index(drop=True)
    )
    genes_with_multi = set(combined.loc[combined["n_multi"] > 0, "gene_id"])
    out_pos = combined[combined["n_multi"].gt(0)]
    out_zero = combined[~combined["gene_id"].isin(genes_with_multi)].drop_duplicates(
        ["gene_id"], keep="first"
    )
    return pd.concat([out_pos, out_zero], ignore_index=True)


def load_pfizer_dog_proteomics_gates(
    dog_in: Path,
    groups_df: pd.DataFrame,
    seq_df: pd.DataFrame,
    confirmed_organs: dict[str, set[str]],
) -> tuple[pd.DataFrame, dict[tuple[str, str], str], list[dict]]:
    """Evaluate Pfizer 38-tissue canine TMT proteomics (MSV000099744) with within-plex bleed QC."""
    abund_path = dog_in / "dog-protein-abundance.tsv"
    fasta_path = dog_in / "dog-protein-search.fasta"

    dog_assets = {a.id: a for a in canine.expression.assets() + canine.references.assets()}
    if _sha256(abund_path) != dog_assets["pfizer-dog-protein-matrix"].sha256:
        raise ValueError("Pfizer dog-protein-abundance.tsv SHA-256 mismatch")
    if _sha256(fasta_path) != dog_assets["pfizer-dog-search-fasta"].sha256:
        raise ValueError("Pfizer dog-protein-search.fasta SHA-256 mismatch")

    source_rows = [
        {
            "source_id": "pfizer-dog-protein",
            "pillar": "normal_protein",
            "filename": abund_path.name,
            "unit": "within-channel molar ppm (from rIBAQ)",
            "strain": "Beagle (3 male + 3 female pooled per tissue)",
            "bytes": abund_path.stat().st_size,
            "sha256": _sha256(abund_path),
        },
        {
            "source_id": "pfizer-dog-search-fasta",
            "pillar": "normal_protein",
            "filename": fasta_path.name,
            "unit": "searched UniProt canine FASTA",
            "strain": "Canis lupus familiaris (UP000002254)",
            "bytes": fasta_path.stat().st_size,
            "sha256": _sha256(fasta_path),
        },
    ]

    # Index CanFam3.1 sequences and unique single-gene symbols
    seq_to_eids: dict[str, set[str]] = defaultdict(set)
    ninemers_by_eid: dict[str, set[str]] = defaultdict(set)
    for r in seq_df.itertuples(index=False):
        s = str(r.sequence)
        if s:
            seq_to_eids[s].add(str(r.entity_id))
            if len(s) >= 9:
                ninemers_by_eid[str(r.entity_id)].update(s[i : i + 9] for i in range(len(s) - 8))

    sym_to_single_eid: dict[str, list[str]] = defaultdict(list)
    for r in groups_df.itertuples(index=False):
        if int(r.member_count) == 1 and "/" not in str(r.protein_group_label):
            sym_to_single_eid[str(r.protein_group_label).upper()].append(str(r.entity_id))
    unique_sym_eid = {k: v[0] for k, v in sym_to_single_eid.items() if len(v) == 1}

    # Parse dog-protein-search.fasta -> map UniProt accession to unique CanFam3.1 PEG
    gn_re = re.compile(r"\bGN=([^\s]+)")
    acc_to_eid: dict[str, str] = {}

    def _flush_pf(hdr: str, parts: list[str]) -> None:
        if not hdr:
            return
        seq = "".join(parts).strip()
        tok0 = hdr[1:].split()[0]
        acc = tok0.split("|")[1] if "|" in tok0 else tok0
        exact = seq_to_eids.get(seq, set())
        if len(exact) == 1:
            acc_to_eid[acc] = next(iter(exact))
            return
        m_gn = gn_re.search(hdr)
        if m_gn and len(seq) >= 30:
            gn = m_gn.group(1).upper()
            cand_eid = unique_sym_eid.get(gn)
            if cand_eid and cand_eid in ninemers_by_eid:
                q9 = {seq[i : i + 9] for i in range(len(seq) - 8)}
                denom_9 = min(len(q9), len(ninemers_by_eid[cand_eid]))
                if denom_9 > 0 and (len(q9 & ninemers_by_eid[cand_eid]) / denom_9) >= 0.80:
                    acc_to_eid[acc] = cand_eid

    f_hdr = ""
    f_parts: list[str] = []
    with fasta_path.open(encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                _flush_pf(f_hdr, f_parts)
                f_hdr = line.rstrip("\n")
                f_parts = []
            else:
                f_parts.append(line.strip())
    _flush_pf(f_hdr, f_parts)

    df = pd.read_csv(
        abund_path,
        sep="\t",
        usecols=["Protein", "Condition", "Mixture", "rIBAQ"],
        low_memory=False,
    )
    df["rIBAQ"] = pd.to_numeric(df["rIBAQ"], errors="coerce").fillna(0.0).clip(lower=0.0)
    # Channel totals use ALL quantified proteins per (Mixture, Condition) for true molar ppm
    chan_totals = (
        df.groupby(["Mixture", "Condition"])["rIBAQ"].transform("sum").replace(0.0, np.nan)
    )
    df["ppm"] = (df["rIBAQ"] / chan_totals) * 1e6

    # Map unambiguous single-PEG protein groups
    def _resolve_pg(pg_str: str) -> str | None:
        accs = [x.split("|")[1] if "|" in x else x for x in str(pg_str).split(";") if x.strip()]
        eids = {acc_to_eid[a] for a in accs if a in acc_to_eid}
        return next(iter(eids)) if len(eids) == 1 else None

    df["entity_id"] = [_resolve_pg(p) for p in df["Protein"]]
    mapped_df = df.dropna(subset=["entity_id"]).copy()
    agg = mapped_df.groupby(["entity_id", "Mixture", "Condition"], as_index=False)["ppm"].sum()

    repro_conds = {c for c, (sc, _) in PFIZER_CONDITION_MAP.items() if sc == "reproductive"}
    repro_by_eid_mix: dict[tuple[str, str], dict[str, float]] = defaultdict(dict)
    all_by_eid_mix: dict[tuple[str, str], dict[str, float]] = defaultdict(dict)
    for rr in agg.itertuples(index=False):
        all_by_eid_mix[(str(rr.entity_id), str(rr.Mixture))][str(rr.Condition)] = float(rr.ppm)
        if str(rr.Condition) in repro_conds:
            repro_by_eid_mix[(str(rr.entity_id), str(rr.Mixture))][str(rr.Condition)] = float(
                rr.ppm
            )
    repro_plex_max = {k: max(v.values()) for k, v in repro_by_eid_mix.items() if v}

    gate_rows: list[dict] = []
    repro_prot_status: dict[tuple[str, str], str] = {}
    somatic_max_by_eid_organ: dict[tuple[str, str], float] = defaultdict(float)

    for r in agg.itertuples(index=False):
        eid = str(r.entity_id)
        cond = str(r.Condition)
        mapped = PFIZER_CONDITION_MAP.get(cond)
        if mapped is None:
            continue
        scope, organ = mapped
        raw_ppm = float(r.ppm)
        if scope == "reproductive":
            # Subtract 10% same-plex TMT bleed from ANY higher channel in the same plex (e.g.
            # Testis -> Ovary in Pool1 AND Manageable Thyroid -> Fallopian_Tube in Pool3).
            oth_vals = [
                v for c2, v in all_by_eid_mix.get((eid, str(r.Mixture)), {}).items() if c2 != cond
            ]
            oth_max = max(oth_vals) if oth_vals else 0.0
            clean_repro_ppm = (
                max(0.0, raw_ppm - 0.10 * oth_max) if oth_max > 3.0 * raw_ppm else raw_ppm
            )
            if clean_repro_ppm >= 10.0:
                repro_prot_status[(eid, organ)] = "positive"
            continue
        if scope != "normal":
            continue
        plex_repro = float(repro_plex_max.get((eid, str(r.Mixture)), 0.0))
        # Apply 10% same-plex reproductive bleed subtraction only when the reproductive channel
        # strongly dominates (>3x somatic), preventing erasure of genuine dual-expressed Vital proteins.
        clean_ppm = max(0.0, raw_ppm - 0.10 * plex_repro) if plex_repro > 3.0 * raw_ppm else raw_ppm
        if clean_ppm > somatic_max_by_eid_organ[(eid, organ)]:
            somatic_max_by_eid_organ[(eid, organ)] = clean_ppm

    for (eid, organ), ppm in sorted(somatic_max_by_eid_organ.items()):
        if ppm >= 2.0:
            confirmed_organs.setdefault(eid, set()).add(organ)
        tier = SOMATIC_CONTEXT_TIER[organ]
        if tier == "vital":
            if ppm > 25.0:
                gate_rows.append(
                    {
                        "entity_id": eid,
                        "layer": "Pfizer canine normal proteomics",
                        "unsafe": True,
                        "hold": False,
                        "reason": f"{organ} (vital pooled protein): {ppm:.1f} ppm > 25",
                    }
                )
            elif ppm > 10.0:
                gate_rows.append(
                    {
                        "entity_id": eid,
                        "layer": "Pfizer canine normal proteomics review",
                        "unsafe": False,
                        "hold": True,
                        "reason": f"{organ} (vital pooled protein hold): {ppm:.1f} ppm > 10",
                    }
                )
        elif tier == "protected":
            if ppm > 50.0:
                gate_rows.append(
                    {
                        "entity_id": eid,
                        "layer": "Pfizer canine normal proteomics",
                        "unsafe": True,
                        "hold": False,
                        "reason": f"{organ} (protected pooled protein): {ppm:.1f} ppm > 50",
                    }
                )
            elif ppm > 20.0:
                gate_rows.append(
                    {
                        "entity_id": eid,
                        "layer": "Pfizer canine normal proteomics review",
                        "unsafe": False,
                        "hold": True,
                        "reason": f"{organ} (protected pooled protein hold): {ppm:.1f} ppm > 20",
                    }
                )
        elif tier == "manageable":
            if ppm > 250.0:
                gate_rows.append(
                    {
                        "entity_id": eid,
                        "layer": "Pfizer canine normal proteomics",
                        "unsafe": True,
                        "hold": False,
                        "reason": f"{organ} (manageable pooled protein): {ppm:.1f} ppm > 250",
                    }
                )
            elif ppm > 50.0:
                gate_rows.append(
                    {
                        "entity_id": eid,
                        "layer": "Pfizer canine normal proteomics review",
                        "unsafe": False,
                        "hold": True,
                        "reason": f"{organ} (manageable pooled protein hold): {ppm:.1f} ppm > 50",
                    }
                )

    # Qualitative single-paper RT-PCR notes (nemec2019 / hindriks2025) are preserved as structured
    # literature provenance in oncoref/data/species/dog/cta-evidence.json rather than hard overrides,
    # and activated canine T/NK/PBMC/myeloid effectors are gated holistically via load_dog_immune_panels().

    return (
        pd.DataFrame(gate_rows, columns=["entity_id", "layer", "unsafe", "hold", "reason"]),
        repro_prot_status,
        source_rows,
    )


def load_dog_immune_panels(
    dog_in: Path,
    groups_df: pd.DataFrame,
    exonic_bp: dict[str, int],
    symbol_by_gene: dict[str, str],
) -> tuple[pd.DataFrame, list[dict]]:
    """Evaluate resting & stimulated healthy canine PBMC and activated T-cell RNA-seq panels.

    Applies Protected <= 8 TPM via the replicated finite-sample P95 upper bound
    ``min(quantile(0.95), second_highest_donor)`` across >= 2 healthy donor dogs:
      - GSE226767: 4 healthy donor dogs (c1128, c1646, c1829, c1962), paired resting and
        PHA-stimulated PBMCs (1M-normalized across native CanFam3.1 ENSCAFG IDs).
      - GSE247355 (PMID:38554158): 3 healthy mixed-breed dogs (B_T_cell, E_T_cell, M_T_cell),
        untransduced activated primary canine T cells (CAR-transduced arms excluded; exact 1M CPM
        length-adjusted to linear TPM via CanFam3.1 exonic_bp).
    """
    exonic_series = pd.Series(exonic_bp, dtype=float)
    sym_to_gid: dict[str, str] = {}
    for gid, sym in symbol_by_gene.items():
        if sym:
            sym_to_gid.setdefault(sym.upper(), gid)

    def _replicated_p95(mat_cols: pd.DataFrame) -> pd.Series:
        arr = mat_cols.to_numpy(dtype=float)
        has_obs = np.isfinite(arr).any(axis=1)
        out = np.full(len(mat_cols), np.nan, dtype=float)
        if not has_obs.any():
            return pd.Series(out, index=mat_cols.index)
        sub = arr[has_obs]
        p95 = np.nanquantile(sub, 0.95, axis=1)
        sorted_arr = np.sort(np.where(np.isnan(sub), -np.inf, sub), axis=1)
        second_hi = sorted_arr[:, -2]
        second_hi = np.where(np.isneginf(second_hi), np.nan, second_hi)
        out[has_obs] = np.minimum(p95, second_hi)
        return pd.Series(out, index=mat_cols.index)

    def _project_peg(mat: pd.DataFrame) -> pd.DataFrame:
        gid_to_eid = {
            g: str(r.entity_id)
            for r in groups_df.itertuples(index=False)
            for g in json.loads(str(r.member_gene_ids))
        }
        eids = mat.index.map(gid_to_eid)
        sub = mat.loc[eids.notna()].copy()
        sub.index = eids[eids.notna()].to_numpy()
        return sub.groupby(level=0, sort=False).sum()

    source_rows: list[dict] = []
    pop_summaries: dict[str, pd.Series] = {}

    p226 = dog_in / "GSE226767_Partek_Canine_PBMC-_PHA_Normalized.txt.gz"
    if p226.is_file():
        source_rows.append(
            {
                "source_id": "gse226767-canine-pbmc-pha",
                "pillar": "normal_bulk_and_immune_safety",
                "filename": p226.name,
                "unit": "TPM (1M-normalized native ENSCAFG, resting & PHA-stimulated PBMC)",
                "strain": "4 healthy donor dogs (c1128, c1646, c1829, c1962), paired resting vs PHA",
                "bytes": p226.stat().st_size,
                "sha256": _sha256(p226),
            }
        )
        df226 = pd.read_csv(p226, sep="\t")
        gcol = "gene_id" if "gene_id" in df226.columns else "Ensembl ID"
        df226["gid"] = df226[gcol].astype(str).str.split(".").str[0]
        rest_cols = [c for c in ("c1128", "c1646", "c1829", "c1962") if c in df226.columns]
        stim_cols = [
            c
            for c in ("c1128_STIM", "c1646_STIM", "c1829_STIM", "c1962_STIM")
            if c in df226.columns
        ]
        all226 = rest_cols + stim_cols
        if all226:
            mat226 = df226.groupby("gid", sort=False)[all226].sum()
            mat226 = mat226.loc[mat226.index.isin(exonic_bp)]
            mat226 = mat226.div(mat226.sum(axis=0).replace(0.0, np.nan), axis=1) * 1e6
            peg226 = _project_peg(mat226)
            if len(rest_cols) >= 2:
                pop_summaries["GSE226767:PBMC_resting"] = _replicated_p95(peg226[rest_cols])
            if len(stim_cols) >= 2:
                pop_summaries["GSE226767:PBMC_PHA_stim"] = _replicated_p95(peg226[stim_cols])

    p247 = dog_in / "GSE247355_Car_T-Dual_vs_Single_Normalized_counts_CPM.txt.gz"
    if p247.is_file():
        source_rows.append(
            {
                "source_id": "gse247355-canine-activated-tcell",
                "pillar": "normal_bulk_and_immune_safety",
                "filename": p247.name,
                "unit": "TPM (length-adjusted from 1M CPM, untransduced activated canine T cells)",
                "strain": "3 healthy mixed-breed dogs (B/E/M untransduced activated T cells; PMID:38554158)",
                "bytes": p247.stat().st_size,
                "sha256": _sha256(p247),
            }
        )
        df247 = pd.read_csv(p247, sep="\t")
        ut_cols = [c for c in ("B_T_cell", "E_T_cell", "M_T_cell") if c in df247.columns]
        if ut_cols:
            gid247 = df247["Gene"].astype(str).str.upper().map(sym_to_gid)
            sub247 = df247.loc[gid247.notna(), ut_cols].copy()
            sub247.index = gid247[gid247.notna()].to_numpy()
            sub247 = sub247.groupby(level=0, sort=False).sum()
            lens = exonic_series.reindex(sub247.index).dropna()
            lens = lens[lens > 0]
            sub247 = sub247.loc[lens.index]
            rpk = sub247.div(lens / 1000.0, axis=0)
            tpm247 = rpk.div(rpk.sum(axis=0).replace(0.0, np.nan), axis=1) * 1e6
            peg247 = _project_peg(tpm247)
            if len(ut_cols) >= 2:
                pop_summaries["GSE247355:Activated_T_cell"] = _replicated_p95(peg247[ut_cols])

    gate_rows: list[dict] = []
    if pop_summaries:
        prot_df = pd.DataFrame(pop_summaries)
        valid = prot_df.notna().any(axis=1)
        p_sub = prot_df.loc[valid]
        p_max = p_sub.max(axis=1)
        p_top = p_sub.idxmax(axis=1)
        for eid, val in p_max[p_max > 8.0].items():
            gate_rows.append(
                {
                    "entity_id": str(eid),
                    "layer": "Canine resting & stimulated immune RNA",
                    "unsafe": True,
                    "hold": False,
                    "reason": f"{p_top.at[eid]} (protected immune): {float(val):.4g} TPM > 8",
                }
            )
    return pd.DataFrame(
        gate_rows, columns=["entity_id", "layer", "unsafe", "hold", "reason"]
    ), source_rows


def load_dog_tumor_cohorts(
    dog_in: Path,
    extra_dir: Path,
    groups_df: pd.DataFrame,
    exonic_bp: dict[str, int],
    symbol_by_gene: dict[str, str],
    or_gids: set[str],
    risk_gids: set[str],
    unsafe_eids: set[str],
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, list[dict]]:
    """Load 24 spontaneous canine patient tumor cohorts + 19 pure canine cancer cell lines on CanFam3.1."""
    exonic_series = pd.Series(exonic_bp, dtype=float)
    sym_candidates: dict[str, list[str]] = defaultdict(list)
    for gid, sym in symbol_by_gene.items():
        if sym and not sym.startswith("ENSCAFG"):
            sym_candidates[sym.upper()].append(gid)
    sym_to_ens = {k: v[0] for k, v in sym_candidates.items() if len(v) == 1}
    try:
        from oncoref.species_synonyms import load_species_synonyms

        syn_idx = load_species_synonyms("dog")
        for sym_up, (gid, _tier) in syn_idx.symbol_ci_map.items():
            if gid in symbol_by_gene and sym_up not in sym_to_ens:
                sym_to_ens[sym_up] = gid
    except FileNotFoundError:
        pass

    cohort_registry: list[dict] = []
    cell_line_registry: list[dict] = []
    source_rows: list[dict] = []
    # Store compactly: (source_id, cancer_code, sample_ids, participant_ids, peg_matrix)
    cohort_matrices: list[tuple[str, str, list[str], list[str], pd.DataFrame]] = []
    cell_line_matrices: list[tuple[str, str, str, list[str], pd.DataFrame]] = []

    MIN_MAPPED_COUNTS = 2_000_000.0

    def _qc_cols(
        tpm_frame: pd.DataFrame,
        cols: list[str],
        raw_counts: pd.DataFrame | None = None,
    ) -> list[str]:
        sh = _or_share_ge5(tpm_frame[cols], or_gids)
        kept = [c for c in cols if _passes_or_qc(sh, c)]
        if raw_counts is not None and kept:
            depths = raw_counts[kept].sum(axis=0)
            kept = [c for c in kept if float(depths[c]) >= MIN_MAPPED_COUNTS]
        return kept

    opp_strand_overlap_gids: set[str] | None = None
    unsafe_gids: set[str] = {
        gid
        for eid, mids in zip(
            groups_df["entity_id"].astype(str),
            groups_df["member_gene_ids"].astype(str),
            strict=False,
        )
        if eid in unsafe_eids
        for gid in json.loads(mids)
    }

    def _get_opposite_strand_overlap_gids() -> set[str]:
        """Protein-coding loci overlapping an Unsafe (somatic) opposite-strand gene (CanFam3.1 98 U 85).

        Unstranded count cohorts (GSE122916 PRAD, GSE122347 PTCL, GSE112474 BCL, GSE199292 URO,
        GSE130874 LYM_CHOP) bleed antisense reads from expressed somatic (Unsafe) genes into
        overlapping opposite-strand candidates (e.g. FANCD2->FANCD2OS, DTL->ENSCAFG00000012296,
        CEP192->ENSCAFG00000031370, OOEP->KHDC3L, FUT8->ENSCAFG00000016729, GLMN->C6H1orf146,
        AMDHD1->CCDC38). Restricting the mask to loci whose opposite-strand partner is Unsafe
        blocks somatic antisense bleed while preserving genuine bidirectional germline pairs
        whose partner is somatic-silent (e.g. CAPZA3/PLCZ1) (#900).
        """
        nonlocal opp_strand_overlap_gids
        if opp_strand_overlap_gids is not None:
            return opp_strand_overlap_gids
        attr_re = re.compile(r'(\w+)\s+"([^"]+)"')
        gtf_paths = [
            dog_in / "Canis_familiaris.CanFam3.1.98.gtf.gz",
            reference_data.ensure("ensembl85_dog_gtf"),
        ]
        opp: set[str] = set()
        for gtf_p in gtf_paths:
            if not gtf_p.is_file():
                continue
            by_chr: dict[str, list[tuple[int, int, str, str]]] = defaultdict(list)
            with gzip.open(gtf_p, "rt", errors="replace") as fh:
                for line in fh:
                    if not line or line.startswith("#"):
                        continue
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) < 9 or parts[2] != "gene":
                        continue
                    attrs = dict(attr_re.findall(parts[8]))
                    if attrs.get("gene_biotype") != "protein_coding":
                        continue
                    gid = attrs.get("gene_id", "").split(".")[0]
                    if gid:
                        by_chr[parts[0]].append((int(parts[3]), int(parts[4]), parts[6], gid))
            for ivs in by_chr.values():
                ivs.sort()
                for i, (_s1, e1, st1, g1) in enumerate(ivs):
                    for j in range(i + 1, len(ivs)):
                        s2, _e2, st2, g2 = ivs[j]
                        if s2 > e1:
                            break
                        if st1 != st2 and g1 != g2:
                            if g2 in unsafe_gids:
                                opp.add(g1)
                            if g1 in unsafe_gids:
                                opp.add(g2)
        opp_strand_overlap_gids = opp
        return opp_strand_overlap_gids

    # 1. OSA_NCI (GSE238110, primary & metastatic canine osteosarcoma, SYM_3 raw counts -> TPM)
    p238 = dog_in / "GSE238110_RawCountFile_combined.csv.gz"
    source_rows.append(
        {
            "source_id": "gse238110-osa",
            "pillar": "tumor_rna",
            "filename": p238.name,
            "unit": "TPM (from CanFam3 raw counts)",
            "strain": "spontaneous companion dogs (NCI COTC021/022)",
            "bytes": p238.stat().st_size,
            "sha256": _sha256(p238),
        }
    )
    df238 = pd.read_csv(p238)
    sym238 = df238["gene_id"].astype(str).str.replace(r"_3$", "", regex=True).str.upper()
    gid238 = sym238.map(sym_to_ens)
    df238 = df238.loc[gid238.notna()].copy()
    df238["_gid"] = gid238.loc[gid238.notna()]
    df238 = df238.drop_duplicates("_gid").set_index("_gid")
    osa238_raw = [
        c
        for c in df238.columns
        if c != "gene_id" and re.search(r"(?:_tumor$|__Tumor$|_Met_|_Me_T_)", str(c), re.IGNORECASE)
    ]
    tpm238 = _counts_to_tpm(df238[osa238_raw], exonic_series)
    osa238_cols = _qc_cols(tpm238, osa238_raw, raw_counts=df238)
    peg238 = _project_peg_matrix(tpm238[osa238_cols], groups_df)
    osa238_pids = [
        "GSE238110:"
        + re.sub(
            r"^\d+_",
            "",
            re.sub(r"(?:__|_)(?:tumor|Met.*|Me_T.*|Primary.*)$", "", str(c), flags=re.IGNORECASE),
        )
        for c in osa238_cols
    ]
    cohort_matrices.append(
        (
            "gse238110",
            "OSA_NCI",
            osa238_cols,
            osa238_pids,
            peg238,
        )
    )
    cohort_registry.append(
        {
            "cancer_code": "OSA_NCI",
            "label": "Spontaneous primary & metastatic appendicular osteosarcoma (NCI COTC021/022)",
            "model_kind": "spontaneous_patient_tumor",
            "strain": "multi-breed companion dogs",
            "mhc_haplotype": "diverse DLA",
            "source_accession": "GSE238110",
            "n_samples": len(osa238_cols),
            "native_feature_space": "CanFam3 symbol -> ENSCAFG",
            "quantification": "linear TPM from RSEM expected counts and CanFam3.1 exonic_bp",
        }
    )

    # Note: GSE304066 (OSA_COTC030) is quarantined per gse304066-osteosarcoma-audit.json.gz
    # ("blocked_provenance": fractional RSEM counts without effective lengths + unpinned CanFam4
    # suffixes) and GSE239948 (OSA_CCOGC) is quarantined because its GEO matrix is quantile-normalized
    # across samples with a hard floor of 3.0 replacing all zeros (24.0% of the matrix = 3.0).

    # 2. CMT (GSE119810, malignant spontaneous canine mammary carcinomas on native ENSCAFG, FPKM -> TPM;
    # excludes 45 benign mammary adenomas/mixed tumors labeled "tumor grade: Benign" in GEO metadata)
    p119 = dog_in / "GSE119810_CMT_222S_FPKM.csv.gz"
    p119_sm = dog_in / "GSE119810_series_matrix.txt.gz"
    benign_119: set[str] = set()
    if p119_sm.is_file():
        sm_titles: list[str] = []
        sm_grades: list[str] = []
        with gzip.open(p119_sm, "rt", encoding="utf-8", errors="replace") as fh:
            for ln in fh:
                if ln.startswith("!Sample_title"):
                    sm_titles = [x.strip('"') for x in ln.rstrip("\n").split("\t")[1:]]
                elif ln.startswith("!Sample_characteristics_ch1") and "tumor grade:" in ln:
                    sm_grades = [x.strip('"') for x in ln.rstrip("\n").split("\t")[1:]]
        benign_119 = {
            t
            for t, g in zip(sm_titles, sm_grades)
            if "benign" in g.lower() and t.endswith("-tumor")
        }
    df119 = pd.read_csv(p119, index_col=0)
    df119.index = df119.index.astype(str).str.split(".").str[0]
    cmt_raw = [c for c in df119.columns if str(c).endswith("-tumor") and str(c) not in benign_119]
    tpm119 = _fpkm_to_tpm(df119[cmt_raw])
    cmt_cols = _qc_cols(tpm119, cmt_raw)
    tpm119_t = tpm119[cmt_cols].copy()
    tpm119_t.loc[tpm119_t.index.isin(risk_gids)] = np.nan
    peg119 = _project_peg_matrix(tpm119_t, groups_df)
    cohort_matrices.append(
        (
            "gse119810",
            "CMT",
            cmt_cols,
            [f"GSE119810:{c.removesuffix('-tumor')}" for c in cmt_cols],
            peg119,
        )
    )
    cohort_registry.append(
        {
            "cancer_code": "CMT",
            "label": "Spontaneous canine mammary gland carcinoma",
            "model_kind": "spontaneous_patient_tumor",
            "strain": "multi-breed female companion dogs",
            "mhc_haplotype": "diverse DLA",
            "source_accession": "GSE119810",
            "n_samples": len(cmt_cols),
            "native_feature_space": "Ensembl gene (ENSCAFG)",
            "quantification": "within-sample linear TPM from FPKM",
        }
    )

    # 5. HSA (GSE95183, spontaneous canine visceral hemangiosarcoma DHSA-* on native ENSCAFG, FPKM -> TPM)
    p953 = dog_in / "GSE95183_fpkms_hemangiosarcoma.txt.gz"
    source_rows.append(
        {
            "source_id": "gse95183-hsa",
            "pillar": "tumor_rna",
            "filename": p953.name,
            "unit": "TPM (from native ENSCAFG FPKM)",
            "strain": "Golden Retriever & multi-breed companion dogs",
            "bytes": p953.stat().st_size,
            "sha256": _sha256(p953),
        }
    )
    df953 = pd.read_csv(p953, sep="\t")
    df953["tracking_id"] = df953["tracking_id"].astype(str).str.split(".").str[0]
    hsa_raw = [c for c in df953.columns if c.startswith("DHSA-")]
    df953 = df953.groupby("tracking_id", sort=False)[hsa_raw].sum()
    tpm953 = _fpkm_to_tpm(df953)
    hsa_cols = _qc_cols(tpm953, hsa_raw)
    tpm953_t = tpm953[hsa_cols].copy()
    tpm953_t.loc[tpm953_t.index.isin(risk_gids)] = np.nan
    peg953 = _project_peg_matrix(tpm953_t, groups_df)
    cohort_matrices.append(
        ("gse95183", "HSA", hsa_cols, [f"GSE95183:{c.split('.')[0]}" for c in hsa_cols], peg953)
    )
    cohort_registry.append(
        {
            "cancer_code": "HSA",
            "label": "Spontaneous canine visceral hemangiosarcoma",
            "model_kind": "spontaneous_patient_tumor",
            "strain": "multi-breed companion dogs",
            "mhc_haplotype": "diverse DLA",
            "source_accession": "GSE95183",
            "n_samples": len(hsa_cols),
            "native_feature_space": "Ensembl gene (ENSCAFG)",
            "quantification": "within-sample linear TPM from FPKM",
        }
    )

    # 6. LYM (GSE95184, spontaneous canine multicentric lymphoma DLYM-* on native ENSCAFG, FPKM -> TPM)
    p954 = dog_in / "GSE95184_fpkms_lymphoma.txt.gz"
    source_rows.append(
        {
            "source_id": "gse95184-lym",
            "pillar": "tumor_rna",
            "filename": p954.name,
            "unit": "TPM (from native ENSCAFG FPKM)",
            "strain": "multi-breed companion dogs",
            "bytes": p954.stat().st_size,
            "sha256": _sha256(p954),
        }
    )
    df954 = pd.read_csv(p954, sep="\t")
    df954["tracking_id"] = df954["tracking_id"].astype(str).str.split(".").str[0]
    lym_raw = [c for c in df954.columns if c.startswith("DLYM-")]
    df954 = df954.groupby("tracking_id", sort=False)[lym_raw].sum()
    tpm954 = _fpkm_to_tpm(df954)
    lym_cols = _qc_cols(tpm954, lym_raw)
    tpm954_t = tpm954[lym_cols].copy()
    tpm954_t.loc[tpm954_t.index.isin(risk_gids)] = np.nan
    peg954 = _project_peg_matrix(tpm954_t, groups_df)
    cohort_matrices.append(
        ("gse95184", "LYM", lym_cols, [f"GSE95184:{c.split('.')[0]}" for c in lym_cols], peg954)
    )
    cohort_registry.append(
        {
            "cancer_code": "LYM",
            "label": "Spontaneous canine multicentric B- and T-cell lymphoma",
            "model_kind": "spontaneous_patient_tumor",
            "strain": "multi-breed companion dogs",
            "mhc_haplotype": "diverse DLA",
            "source_accession": "GSE95184",
            "n_samples": len(lym_cols),
            "native_feature_space": "Ensembl gene (ENSCAFG)",
            "quantification": "within-sample linear TPM from FPKM",
        }
    )

    # 7. CLBL-1 DLBCL cell line (GSE287971, moved to pure in-vitro cell-line track)
    p287 = dog_in / "GSE287971_CountTable.tsv.gz"
    source_rows.append(
        {
            "source_id": "gse287971-dlbcl",
            "pillar": "tumor_rna",
            "filename": p287.name,
            "unit": "TPM (from native ENSCAFG raw counts)",
            "strain": "German Shepherd (CLBL-1 DLBCL cell line)",
            "bytes": p287.stat().st_size,
            "sha256": _sha256(p287),
        }
    )
    raw287 = pd.read_csv(p287, sep="\t", dtype=str)
    sub_hdr = raw287.iloc[0]
    dmso_raw = [c for c in raw287.columns[1:] if str(sub_hdr[c]).endswith("-D")]
    cnt287 = raw287.iloc[1:].copy()
    cnt287["#ID"] = cnt287["#ID"].astype(str).str.split(".").str[0]
    cnt287 = cnt287[cnt287["#ID"].str.startswith("ENSCAFG")].drop_duplicates("#ID").set_index("#ID")
    tpm287 = _counts_to_tpm(cnt287[dmso_raw].astype(float), exonic_series)
    dmso_cols = _qc_cols(tpm287, dmso_raw)
    peg287 = _project_peg_matrix(tpm287[dmso_cols], groups_df)
    cell_line_matrices.append(("gse287971", "CLBL-1", "DLBCL", dmso_cols, peg287))
    cell_line_registry.append(
        {
            "model_id": "CLBL-1",
            "cancer_code": "DLBCL",
            "label": "Canine diffuse large B-cell lymphoma line CLBL-1 (vehicle controls)",
            "strain": "German Shepherd",
            "mhc_haplotype": "DLA-88",
            "source_accession": "GSE287971",
            "n_samples": len(dmso_cols),
            "native_feature_space": "Ensembl gene (ENSCAFG)",
            "quantification": "linear TPM from raw counts and CanFam3.1 exonic_bp",
        }
    )

    # 8. GLIOMA (GSE284559, 18 spontaneous brachycephalic canine high-grade oligodendrogliomas, ENSCAFG counts -> TPM)
    p284 = dog_in / "GSE284559_RawCountsArnold.txt.gz"
    source_rows.append(
        {
            "source_id": "gse284559-glioma",
            "pillar": "tumor_rna",
            "filename": p284.name,
            "unit": "TPM (from native ENSCAFG raw counts)",
            "strain": "French Bulldog, Boxer & Boston Terrier",
            "bytes": p284.stat().st_size,
            "sha256": _sha256(p284),
        }
    )
    df284 = pd.read_csv(p284, sep="\t")
    df284["_gid"] = df284["NewName"].astype(str).str.split("_", n=1).str[0].str.split(".").str[0]
    gli_raw = [c for c in df284.columns if c not in {"NewName", "_gid"}]
    df284 = df284[df284["_gid"].str.startswith("ENSCAFG")].drop_duplicates("_gid").set_index("_gid")
    tpm284 = _counts_to_tpm(df284[gli_raw].astype(float), exonic_series)
    gli_cols = _qc_cols(tpm284, gli_raw, raw_counts=df284[gli_raw].astype(float))
    peg284 = _project_peg_matrix(tpm284[gli_cols], groups_df)
    cohort_matrices.append(
        ("gse284559", "GLIOMA", gli_cols, [f"GSE284559:{c}" for c in gli_cols], peg284)
    )
    cohort_registry.append(
        {
            "cancer_code": "GLIOMA",
            "label": "Spontaneous prosencephalic high-grade oligodendroglioma",
            "model_kind": "spontaneous_patient_tumor",
            "strain": "French Bulldog, Boxer & Boston Terrier",
            "mhc_haplotype": "diverse DLA",
            "source_accession": "GSE284559",
            "n_samples": len(gli_cols),
            "native_feature_space": "Ensembl gene (ENSCAFG)",
            "quantification": "linear TPM from raw counts and CanFam3.1 exonic_bp",
        }
    )

    if extra_dir.is_dir():
        # 9. LYM_CHOP (GSE130874, 25 de novo multicentric canine B/T-cell lymphomas, ENSCAFG raw counts)
        p130 = extra_dir / "GSE130874_read_count_matrix.tsv.gz"
        if p130.is_file():
            source_rows.append(
                {
                    "source_id": "gse130874-lym-chop",
                    "pillar": "tumor_rna",
                    "filename": p130.name,
                    "unit": "TPM (from native ENSCAFG raw counts)",
                    "strain": "multi-breed companion dogs (de novo multicentric lymphoma)",
                    "bytes": p130.stat().st_size,
                    "sha256": _sha256(p130),
                }
            )
            df130 = pd.read_csv(p130, sep="\t", index_col=0)
            df130.index = df130.index.astype(str).str.split(".").str[0]
            df130 = df130[~df130.index.duplicated(keep="first")]
            lym130_raw = list(df130.columns)
            tpm130 = _counts_to_tpm(df130[lym130_raw], exonic_series)
            lym130_cols = _qc_cols(tpm130, lym130_raw, raw_counts=df130)
            tpm130_m = tpm130[lym130_cols].copy()
            tpm130_m.loc[tpm130_m.index.isin(_get_opposite_strand_overlap_gids())] = np.nan
            peg130 = _project_peg_matrix(tpm130_m, groups_df)
            cohort_matrices.append(
                (
                    "gse130874",
                    "LYM_CHOP",
                    lym130_cols,
                    [f"GSE130874:{c.split('_')[0]}" for c in lym130_cols],
                    peg130,
                )
            )
            cohort_registry.append(
                {
                    "cancer_code": "LYM_CHOP",
                    "label": "Spontaneous de novo multicentric B- and T-cell lymphoma (CHOP cohort)",
                    "model_kind": "spontaneous_patient_tumor",
                    "strain": "multi-breed companion dogs",
                    "mhc_haplotype": "diverse DLA",
                    "source_accession": "GSE130874",
                    "n_samples": len(lym130_cols),
                    "native_feature_space": "Ensembl gene (ENSCAFG)",
                    "quantification": "linear TPM from raw counts and CanFam3.1 exonic_bp",
                }
            )

        # 10. GLIOMA_G23 (GSE160124, spontaneous Grade II/III canine oligodendroglioma; deduplicate FF vs FFPE per dog)
        p160 = extra_dir / "GSE160124_FCresult.txt.gz"
        if p160.is_file():
            source_rows.append(
                {
                    "source_id": "gse160124-glioma-g23",
                    "pillar": "tumor_rna",
                    "filename": p160.name,
                    "unit": "TPM (from native ENSCAFG featureCounts)",
                    "strain": "Boxer, French Bulldog & multi-breed companion dogs",
                    "bytes": p160.stat().st_size,
                    "sha256": _sha256(p160),
                }
            )
            df160 = pd.read_csv(p160, sep="\t", comment="#")
            df160["Geneid"] = df160["Geneid"].astype(str).str.split(".").str[0]
            df160 = df160.drop_duplicates("Geneid").set_index("Geneid")
            od_all = [c for c in df160.columns[5:] if str(c).endswith("_od.bam")]
            ff_dogs = {c.split("_")[0] for c in od_all if "_FF_od.bam" in c}
            od_dedup = [
                c for c in od_all if ("_FF_od.bam" in c) or (c.split("_")[0] not in ff_dogs)
            ]
            tpm160 = _counts_to_tpm(df160[od_dedup], df160["Length"].astype(float))
            od_cols = _qc_cols(tpm160, od_dedup, raw_counts=df160)
            peg160 = _project_peg_matrix(tpm160[od_cols], groups_df)
            cohort_matrices.append(
                (
                    "gse160124",
                    "GLIOMA_G23",
                    od_cols,
                    [f"GSE160124:{c.split('_')[0]}" for c in od_cols],
                    peg160,
                )
            )
            cohort_registry.append(
                {
                    "cancer_code": "GLIOMA_G23",
                    "label": "Spontaneous Grade II/III oligodendroglioma",
                    "model_kind": "spontaneous_patient_tumor",
                    "strain": "Boxer, French Bulldog & companion breeds",
                    "mhc_haplotype": "diverse DLA",
                    "source_accession": "GSE160124",
                    "n_samples": len(od_cols),
                    "native_feature_space": "Ensembl gene (ENSCAFG)",
                    "quantification": "linear TPM from featureCounts and Length",
                }
            )

        # 11. URO (GSE199292, spontaneous invasive bladder urothelial carcinoma, ENSCAFG expected counts)
        p199 = extra_dir / "GSE199292_All_Samples_Raw_Counts.txt.gz"
        if p199.is_file():
            source_rows.append(
                {
                    "source_id": "gse199292-uro",
                    "pillar": "tumor_rna",
                    "filename": p199.name,
                    "unit": "TPM (from native ENSCAFG counts)",
                    "strain": "spontaneous companion dogs (invasive bladder urothelial carcinoma)",
                    "bytes": p199.stat().st_size,
                    "sha256": _sha256(p199),
                }
            )
            df199 = pd.read_csv(p199, sep="\t")
            df199["Gene_ID"] = df199["Gene_ID"].astype(str).str.split(".").str[0]
            df199 = df199.drop_duplicates("Gene_ID").set_index("Gene_ID")
            uro_raw = list(df199.columns)
            tpm199 = _counts_to_tpm(df199[uro_raw], exonic_series)
            uro_cols = _qc_cols(tpm199, uro_raw, raw_counts=df199)
            tpm199_m = tpm199[uro_cols].copy()
            tpm199_m.loc[tpm199_m.index.isin(_get_opposite_strand_overlap_gids())] = np.nan
            peg199 = _project_peg_matrix(tpm199_m, groups_df)
            cohort_matrices.append(
                ("gse199292", "URO", uro_cols, [f"GSE199292:{c}" for c in uro_cols], peg199)
            )
            cohort_registry.append(
                {
                    "cancer_code": "URO",
                    "label": "Spontaneous invasive urinary bladder urothelial carcinoma",
                    "model_kind": "spontaneous_patient_tumor",
                    "strain": "multi-breed companion dogs",
                    "mhc_haplotype": "diverse DLA",
                    "source_accession": "GSE199292",
                    "n_samples": len(uro_cols),
                    "native_feature_space": "Ensembl gene (ENSCAFG)",
                    "quantification": "linear TPM from raw/expected counts and CanFam3.1 exonic_bp",
                }
            )

        # 12. STS (GSE214154, 29 spontaneous subcutaneous/oral soft-tissue sarcomas, ENSCAFG raw counts)
        p214 = extra_dir / "GSE214154_Canine_SoftTissueSarcoma_RNAseq_Raw_CountData.csv.gz"
        if p214.is_file():
            source_rows.append(
                {
                    "source_id": "gse214154-sts",
                    "pillar": "tumor_rna",
                    "filename": p214.name,
                    "unit": "TPM (from native ENSCAFG raw counts)",
                    "strain": "multi-breed companion dogs",
                    "bytes": p214.stat().st_size,
                    "sha256": _sha256(p214),
                }
            )
            df214 = pd.read_csv(p214)
            df214["ensembl_gene_id"] = df214["ensembl_gene_id"].astype(str).str.split(".").str[0]
            df214 = df214.drop_duplicates("ensembl_gene_id").set_index("ensembl_gene_id")
            sts_raw = [c for c in df214.columns if c != "Hugo_Symbol"]
            tpm214 = _counts_to_tpm(df214[sts_raw], exonic_series)
            sts_cols = _qc_cols(tpm214, sts_raw, raw_counts=df214)
            peg214 = _project_peg_matrix(tpm214[sts_cols], groups_df)
            cohort_matrices.append(
                ("gse214154", "STS", sts_cols, [f"GSE214154:{c}" for c in sts_cols], peg214)
            )
            cohort_registry.append(
                {
                    "cancer_code": "STS",
                    "label": "Spontaneous subcutaneous & oral soft-tissue sarcoma",
                    "model_kind": "spontaneous_patient_tumor",
                    "strain": "multi-breed companion dogs",
                    "mhc_haplotype": "diverse DLA",
                    "source_accession": "GSE214154",
                    "n_samples": len(sts_cols),
                    "native_feature_space": "Ensembl gene (ENSCAFG)",
                    "quantification": "linear TPM from raw counts and CanFam3.1 exonic_bp",
                }
            )

        # Note: GSE208664 (STS_SUB, Ion Torrent FFPE HTSeq counts) is quarantined because every
        # library falls below the 2,000,000 mapped-count depth floor (302k-900k counts, 7/34 failing
        # OR gDNA QC >2.5%); STS is cleanly covered by high-depth GSE214154 (median 50.9M counts).

        # 14-15. COSCC & CAA (GSE317244, spontaneous oral squamous cell carcinoma & acanthomatous ameloblastoma)
        p317 = extra_dir / "GSE317244_DS1_rawCounts.txt.gz"
        if p317.is_file():
            source_rows.append(
                {
                    "source_id": "gse317244-oral-tumors",
                    "pillar": "tumor_rna",
                    "filename": p317.name,
                    "unit": "TPM (from native ENSCAFG raw counts)",
                    "strain": "multi-breed companion dogs (oral tumors & gingiva)",
                    "bytes": p317.stat().st_size,
                    "sha256": _sha256(p317),
                }
            )
            df317 = pd.read_csv(p317, sep="\t", index_col=0)
            df317.index = df317.index.astype(str).str.split(".").str[0]
            df317 = df317[~df317.index.duplicated(keep="first")]
            # Note: CAA (canine acanthomatous ameloblastoma) is a benign (non-metastatic) odontogenic
            # tumor and is excluded from malignant CA qualification; keep malignant COSCC only.
            for o_code, o_pfx, o_lbl in (
                ("COSCC", "COSCC-", "Spontaneous canine oral squamous cell carcinoma"),
            ):
                o_raw = [c for c in df317.columns if str(c).startswith(o_pfx)]
                tpm317 = _counts_to_tpm(df317[o_raw], exonic_series)
                o_cols = _qc_cols(tpm317, o_raw, raw_counts=df317)
                peg317 = _project_peg_matrix(tpm317[o_cols], groups_df)
                cohort_matrices.append(
                    ("gse317244", o_code, o_cols, [f"GSE317244:{c}" for c in o_cols], peg317)
                )
                cohort_registry.append(
                    {
                        "cancer_code": o_code,
                        "label": o_lbl,
                        "model_kind": "spontaneous_patient_tumor",
                        "strain": "multi-breed companion dogs",
                        "mhc_haplotype": "diverse DLA",
                        "source_accession": "GSE317244",
                        "n_samples": len(o_cols),
                        "native_feature_space": "Ensembl gene (ENSCAFG)",
                        "quantification": "linear TPM from raw counts and CanFam3.1 exonic_bp",
                    }
                )

        # 16. HS (GSE288068, 18 spontaneous histiocytic sarcoma primary tumors + 3 HS cell lines BD/OD/PJ)
        p288 = extra_dir / "GSE288068_HS_MSU_RNAseq_Analysis_rawCounts.txt.gz"
        if p288.is_file():
            source_rows.append(
                {
                    "source_id": "gse288068-hs-tumors",
                    "pillar": "tumor_rna",
                    "filename": p288.name,
                    "unit": "TPM (from native ENSCAFG HTSeq raw counts)",
                    "strain": "Bernese Mountain Dog (spontaneous histiocytic sarcoma)",
                    "bytes": p288.stat().st_size,
                    "sha256": _sha256(p288),
                }
            )
            df288 = pd.read_csv(p288, sep="\t")
            df288["Symbol"] = df288["Symbol"].astype(str).str.split(".").str[0]
            df288 = df288.drop_duplicates("Symbol").set_index("Symbol")
            norm_288_set = {
                "HT5GWDSXX_18927780_S54",
                "HT5GWDSXX_18927782_S66",
                "HT5GWDSXX_18927808_S53",
                "HVTWLDSXX_18937521_S79",
                "HVTWLDSXX_18937523_S80",
                "HVTWLDSXX_18936778_S54",
            }
            hs_raw = [c for c in df288.columns if c not in norm_288_set]
            tpm288 = _counts_to_tpm(df288[hs_raw], exonic_series)
            hs_cols = _qc_cols(tpm288, hs_raw, raw_counts=df288)
            peg288 = _project_peg_matrix(tpm288[hs_cols], groups_df)
            cohort_matrices.append(
                ("gse288068", "HS", hs_cols, [f"GSE288068:{c}" for c in hs_cols], peg288)
            )
            cohort_registry.append(
                {
                    "cancer_code": "HS",
                    "label": "Spontaneous disseminated & hemophagocytic histiocytic sarcoma",
                    "model_kind": "spontaneous_patient_tumor",
                    "strain": "Bernese Mountain Dog",
                    "mhc_haplotype": "diverse DLA",
                    "source_accession": "GSE288068",
                    "n_samples": len(hs_cols),
                    "native_feature_space": "Ensembl gene (ENSCAFG)",
                    "quantification": "linear TPM from HTSeq raw counts and CanFam3.1 exonic_bp",
                }
            )

        p288_cl = extra_dir / "GSE288068_HS_BD_OD_PJ_RNAseq_rawCounts.txt.gz"
        if p288_cl.is_file():
            source_rows.append(
                {
                    "source_id": "gse288068-hs-lines",
                    "pillar": "tumor_rna",
                    "filename": p288_cl.name,
                    "unit": "TPM (from native ENSCAFG HTSeq raw counts)",
                    "strain": "Bernese Mountain Dog & Rottweiler HS cell lines (BD, OD, PJ)",
                    "bytes": p288_cl.stat().st_size,
                    "sha256": _sha256(p288_cl),
                }
            )
            df288_cl = pd.read_csv(p288_cl, sep="\t")
            df288_cl["Symbol"] = df288_cl["Symbol"].astype(str).str.split(".").str[0]
            df288_cl = df288_cl.drop_duplicates("Symbol").set_index("Symbol")
            hs_cl_raw = ["BD cells", "OD cells", "PJ cells"]
            tpm288_cl = _counts_to_tpm(df288_cl[hs_cl_raw], exonic_series)
            hs_cl_qc = _qc_cols(tpm288_cl, hs_cl_raw)
            peg288_cl = _project_peg_matrix(tpm288_cl[hs_cl_qc], groups_df)
            for c_cl, m_id, breed_cl in (
                ("BD cells", "HS_BD", "Bernese Mountain Dog"),
                ("OD cells", "HS_OD", "Bernese Mountain Dog"),
                ("PJ cells", "HS_PJ", "Rottweiler"),
            ):
                if c_cl in hs_cl_qc:
                    cell_line_matrices.append(("gse288068", m_id, "HS", [c_cl], peg288_cl[[c_cl]]))
                    cell_line_registry.append(
                        {
                            "model_id": m_id,
                            "cancer_code": "HS",
                            "label": f"Canine histiocytic sarcoma cell line {m_id}",
                            "strain": breed_cl,
                            "mhc_haplotype": "DLA",
                            "source_accession": "GSE288068",
                            "n_samples": 1,
                            "native_feature_space": "Ensembl gene (ENSCAFG)",
                            "quantification": "linear TPM from HTSeq raw counts and CanFam3.1 exonic_bp",
                        }
                    )

        # Note: GSE250310 (MNG, ungraded predominantly benign WHO Grade 1 meningiomas + necropsy
        # CNS-adjacent tissue) and GSE196108 (ACC, 3'-end CEL-seq + benign cortisol-secreting
        # adenomas) are quarantined from malignant length-divided bulk-TPM CA qualification.

        # 14. THCA (GSE289443, 30 spontaneous canine thyroid carcinomas TC*)
        p289 = extra_dir / "GSE289443_Canine_Thyroid_Carcinoma_Raw_CountData.csv.gz"
        if p289.is_file():
            source_rows.append(
                {
                    "source_id": "gse289443-thca",
                    "pillar": "tumor_rna",
                    "filename": p289.name,
                    "unit": "TPM (from native ENSCAFG raw counts)",
                    "strain": "multi-breed companion dogs (thyroid carcinoma)",
                    "bytes": p289.stat().st_size,
                    "sha256": _sha256(p289),
                }
            )
            df289 = pd.read_csv(p289)
            df289["ensembl_gene_id"] = df289["ensembl_gene_id"].astype(str).str.split(".").str[0]
            df289 = df289.drop_duplicates("ensembl_gene_id").set_index("ensembl_gene_id")
            thca_raw = [c for c in df289.columns if c != "Hugo_Symbol"]
            tpm289 = _counts_to_tpm(df289[thca_raw], exonic_series)
            thca_cols = _qc_cols(tpm289, thca_raw, raw_counts=df289)
            peg289 = _project_peg_matrix(tpm289[thca_cols], groups_df)
            cohort_matrices.append(
                ("gse289443", "THCA", thca_cols, [f"GSE289443:{c}" for c in thca_cols], peg289)
            )
            cohort_registry.append(
                {
                    "cancer_code": "THCA",
                    "label": "Spontaneous follicular & compact thyroid gland carcinoma",
                    "model_kind": "spontaneous_patient_tumor",
                    "strain": "multi-breed companion dogs",
                    "mhc_haplotype": "diverse DLA",
                    "source_accession": "GSE289443",
                    "n_samples": len(thca_cols),
                    "native_feature_space": "Ensembl gene (ENSCAFG)",
                    "quantification": "linear TPM from raw counts and CanFam3.1 exonic_bp",
                }
            )

        # 20. LEUK (GSE345838, ~110 spontaneous canine acute leukemias AL*, ENSCAFG featureCounts + Length)
        p345 = extra_dir / "GSE345838_Canine_Acute_Leukemia_featurecounts_raw_counts.txt.gz"
        if p345.is_file():
            source_rows.append(
                {
                    "source_id": "gse345838-acute-leukemia",
                    "pillar": "tumor_rna",
                    "filename": p345.name,
                    "unit": "TPM (from native ENSCAFG featureCounts)",
                    "strain": "multi-breed companion dogs (acute leukemia + BL/BM controls)",
                    "bytes": p345.stat().st_size,
                    "sha256": _sha256(p345),
                }
            )
            df345 = pd.read_csv(p345, sep="\t", comment="#")
            df345["Geneid"] = df345["Geneid"].astype(str).str.split(".").str[0]
            df345 = df345.drop_duplicates("Geneid").set_index("Geneid")
            al_raw = [c for c in df345.columns[5:] if str(c).startswith("AL")]
            tpm345 = _counts_to_tpm(df345[al_raw], df345["Length"].astype(float))
            al_cols = _qc_cols(tpm345, al_raw, raw_counts=df345)
            peg345 = _project_peg_matrix(tpm345[al_cols], groups_df)
            cohort_matrices.append(
                ("gse345838", "LEUK", al_cols, [f"GSE345838:{c}" for c in al_cols], peg345)
            )
            cohort_registry.append(
                {
                    "cancer_code": "LEUK",
                    "label": "Spontaneous canine acute myeloid & lymphoid leukemia",
                    "model_kind": "spontaneous_patient_tumor",
                    "strain": "multi-breed companion dogs",
                    "mhc_haplotype": "diverse DLA",
                    "source_accession": "GSE345838",
                    "n_samples": len(al_cols),
                    "native_feature_space": "Ensembl gene (ENSCAFG)",
                    "quantification": "linear TPM from featureCounts and Length",
                }
            )

        # Pure in-vitro mammary tumor cell lines (GSE230271, 8 MGT lines; exclude MDCK & TP53 K/O fibroblast)
        p230 = extra_dir / "GSE230271_MGT_10S_FPKM.csv.gz"
        if p230.is_file():
            source_rows.append(
                {
                    "source_id": "gse230271-mgt-lines",
                    "pillar": "tumor_rna",
                    "filename": p230.name,
                    "unit": "TPM (from native ENSCAFG FPKM)",
                    "strain": "canine mammary carcinoma cell lines (MGT 122..703#2)",
                    "bytes": p230.stat().st_size,
                    "sha256": _sha256(p230),
                }
            )
            df230 = pd.read_csv(p230, index_col=0)
            df230.index = df230.index.astype(str).str.split(".").str[0]
            mgt_raw = [c for c in df230.columns if str(c).startswith("MGT")]
            tpm230 = _fpkm_to_tpm(df230[mgt_raw])
            mgt_qc = _qc_cols(tpm230, mgt_raw)
            tpm230_t = tpm230[mgt_qc].copy()
            tpm230_t.loc[tpm230_t.index.isin(risk_gids)] = np.nan
            peg230 = _project_peg_matrix(tpm230_t, groups_df)
            for c_mgt in mgt_qc:
                m_id = c_mgt.replace(" ", "_").split("#")[0]
                cell_line_matrices.append(("gse230271", m_id, "CMT", [c_mgt], peg230[[c_mgt]]))
                cell_line_registry.append(
                    {
                        "model_id": m_id,
                        "cancer_code": "CMT",
                        "label": f"Canine mammary gland tumor cell line {c_mgt}",
                        "strain": "companion dog mammary line",
                        "mhc_haplotype": "DLA",
                        "source_accession": "GSE230271",
                        "n_samples": 1,
                        "native_feature_space": "Ensembl gene (ENSCAFG)",
                        "quantification": "within-sample linear TPM from FPKM",
                    }
                )

    # 21. MNG (GSE95048, Grenier et al. 2017 PLoS One, PMID:29073243: 13 spontaneous primary
    # canine meningiomas C_0..C_12 on native CanFam3.1 ENSCAFG FPKM -> linear TPM; strictly
    # excludes 3 normal arachnoid/dura controls N_0..N_2 and applies Cufflinks paralog mask)
    p950 = reference_data.local_path("gse95048_dog_meningioma_fpkm")
    if p950.is_file():
        source_rows.append(
            {
                "source_id": "gse95048-mng",
                "pillar": "tumor_rna",
                "filename": p950.name,
                "unit": "TPM (from native ENSCAFG FPKM)",
                "strain": "multi-breed companion dogs (primary intracranial meningioma)",
                "bytes": p950.stat().st_size,
                "sha256": _sha256(p950),
            }
        )
        df950 = pd.read_csv(
            p950,
            sep="\t",
            usecols=["tracking_id", "condition", "replicate", "FPKM"],
        )
        df950 = df950[df950["condition"].astype(str).eq("C")].copy()
        df950["tracking_id"] = df950["tracking_id"].astype(str).str.split(".").str[0]
        df950["sample_id"] = [f"C_{int(r)}" for r in df950["replicate"]]
        piv950 = (
            df950.groupby(["tracking_id", "sample_id"], sort=False)["FPKM"]
            .sum()
            .unstack(fill_value=0.0)
        )
        mng_raw = sorted(piv950.columns.tolist(), key=lambda x: int(x.split("_")[1]))
        tpm950 = _fpkm_to_tpm(piv950[mng_raw])
        mng_cols = _qc_cols(tpm950, mng_raw)
        tpm950_t = tpm950[mng_cols].copy()
        tpm950_t.loc[tpm950_t.index.isin(risk_gids)] = np.nan
        peg950 = _project_peg_matrix(tpm950_t, groups_df)
        cohort_matrices.append(
            ("gse95048", "MNG", mng_cols, [f"GSE95048:{c}" for c in mng_cols], peg950)
        )
        cohort_registry.append(
            {
                "cancer_code": "MNG",
                "label": "Spontaneous primary canine intracranial meningioma (Grenier 2017)",
                "model_kind": "spontaneous_patient_tumor",
                "strain": "multi-breed companion dogs",
                "mhc_haplotype": "diverse DLA",
                "source_accession": "GSE95048",
                "n_samples": len(mng_cols),
                "native_feature_space": "Ensembl gene (ENSCAFG)",
                "quantification": "within-sample linear TPM from Cufflinks FPKM (paralog-masked)",
            }
        )

    # 15. PCPG (GSE223526, van den Berg et al. 2023: 19 spontaneous canine pheochromocytoma &
    # paraganglioma primary tumors PPGL_* on native CanFam3.1 ENSCAFG featureCounts + Length;
    # strictly excludes 10 normal adrenal medulla controls NAM*)
    p223 = reference_data.ensure("gse223526_dog_ppgl_featurecounts")
    if p223.is_file():
        source_rows.append(
            {
                "source_id": "gse223526-pcpg",
                "pillar": "tumor_rna",
                "filename": p223.name,
                "unit": "TPM (from native ENSCAFG featureCounts)",
                "strain": "multi-breed companion dogs (pheochromocytoma & paraganglioma)",
                "bytes": p223.stat().st_size,
                "sha256": _sha256(p223),
            }
        )
        df223 = pd.read_csv(p223, sep="\t")
        df223["Geneid"] = df223["Geneid"].astype(str).str.split(".").str[0]
        df223 = df223.drop_duplicates("Geneid").set_index("Geneid")
        pcpg_raw = [c for c in df223.columns if str(c).startswith("PPGL_")]
        tpm223 = _counts_to_tpm(df223[pcpg_raw].astype(float), df223["Length"].astype(float))
        pcpg_cols = _qc_cols(tpm223, pcpg_raw, raw_counts=df223[pcpg_raw].astype(float))
        peg223 = _project_peg_matrix(tpm223[pcpg_cols], groups_df)
        cohort_matrices.append(
            ("gse223526", "PCPG", pcpg_cols, [f"GSE223526:{c}" for c in pcpg_cols], peg223)
        )
        cohort_registry.append(
            {
                "cancer_code": "PCPG",
                "label": "Spontaneous canine pheochromocytoma and paraganglioma (van den Berg 2023)",
                "model_kind": "spontaneous_patient_tumor",
                "strain": "multi-breed companion dogs",
                "mhc_haplotype": "diverse DLA",
                "source_accession": "GSE223526",
                "n_samples": len(pcpg_cols),
                "native_feature_space": "Ensembl gene (ENSCAFG)",
                "quantification": "linear TPM from featureCounts and Length",
            }
        )

    # Ensembl 85 CanFam3.1 merged exonic lengths for HTSeq cohorts quantified on CanFam3.1.85
    def _exonic_bp_from_gtf(gtf_path: Path) -> pd.Series:
        attr_re = re.compile(r'(\w+)\s+"([^"]+)"')
        exons_by_gene: dict[str, list[tuple[int, int]]] = defaultdict(list)
        with gzip.open(gtf_path, "rt", errors="replace") as fh:
            for line in fh:
                if not line or line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 9 or parts[2] != "exon":
                    continue
                attrs = dict(attr_re.findall(parts[8]))
                gid = attrs.get("gene_id", "").split(".")[0]
                if gid:
                    exons_by_gene[gid].append((int(parts[3]), int(parts[4])))
        return pd.Series(
            {
                gid: float(sum(e - s + 1 for s, e in _merge_intervals(ivs)))
                for gid, ivs in exons_by_gene.items()
            },
            dtype=float,
        )

    ens85_exonic: pd.Series | None = None

    def _get_ens85_exonic() -> pd.Series:
        nonlocal ens85_exonic
        if ens85_exonic is None:
            p_gtf85 = reference_data.ensure("ensembl85_dog_gtf")
            ens85_exonic = _exonic_bp_from_gtf(p_gtf85)
        return ens85_exonic

    # 16. PRAD (GSE122916, Thiemeyer/Packeiser 2019: 11 malignant spontaneous canine prostate
    # carcinomas across 9 tissue + 2 FNA independent companion dogs on CanFam3.1.85 unstranded
    # TopHat2/HTSeq counts; strictly excludes 14 non-malignant/BPH controls and masks
    # opposite-strand overlapping protein-coding loci against unstranded antisense bleed)
    p122916 = reference_data.ensure("gse122916_dog_prad_raw_tar")
    if p122916.is_file():
        source_rows.append(
            {
                "source_id": "gse122916-prad",
                "pillar": "tumor_rna",
                "filename": p122916.name,
                "unit": "TPM (from CanFam3.1.85 HTSeq counts)",
                "strain": "multi-breed companion dogs (prostate carcinoma)",
                "bytes": p122916.stat().st_size,
                "sha256": _sha256(p122916),
            }
        )
        prad_gsms = {f"GSM34880{i}" for i in range(20, 29)} | {"GSM3488041", "GSM3488042"}
        prad_series: dict[str, pd.Series] = {}
        with tarfile.open(p122916, "r:*") as tf:
            for member in sorted(tf.getmembers(), key=lambda m: m.name):
                if not member.isfile():
                    continue
                gsm = Path(member.name).name.split("_", 1)[0]
                if gsm not in prad_gsms:
                    continue
                fh = tf.extractfile(member)
                if fh is None:
                    continue
                with gzip.open(fh, "rt", errors="replace") as gfh:
                    s_df = pd.read_csv(gfh, sep="\t", header=None, names=["gid", "cnt"])
                s_df["gid"] = s_df["gid"].astype(str).str.split(".").str[0]
                s_df = s_df[s_df["gid"].str.startswith("ENSCAFG")].drop_duplicates("gid")
                prad_series[gsm] = s_df.set_index("gid")["cnt"].astype(float)
        df122916 = pd.DataFrame(prad_series).fillna(0.0)
        prad_raw = sorted(df122916.columns.tolist())
        tpm122916 = _counts_to_tpm(df122916[prad_raw], _get_ens85_exonic())
        prad_cols = _qc_cols(tpm122916, prad_raw, raw_counts=df122916[prad_raw])
        tpm122916_t = tpm122916[prad_cols].copy()
        tpm122916_t.loc[tpm122916_t.index.isin(_get_opposite_strand_overlap_gids())] = np.nan
        peg122916 = _project_peg_matrix(tpm122916_t, groups_df)
        cohort_matrices.append(
            ("gse122916", "PRAD", prad_cols, [f"GSE122916:{c}" for c in prad_cols], peg122916)
        )
        cohort_registry.append(
            {
                "cancer_code": "PRAD",
                "label": "Spontaneous canine prostate carcinoma (Thiemeyer 2019)",
                "model_kind": "spontaneous_patient_tumor",
                "strain": "multi-breed companion dogs",
                "mhc_haplotype": "diverse DLA",
                "source_accession": "GSE122916",
                "n_samples": len(prad_cols),
                "native_feature_space": "Ensembl gene (ENSCAFG)",
                "quantification": "linear TPM from CanFam3.1.85 unstranded HTSeq counts and Ensembl 85 exonic_bp (antisense-overlap-masked)",
            }
        )

    # 17. PTCL (GSE122347, Harris et al. 2019: 6 spontaneous canine CD4+ peripheral T-cell
    # lymphomas PTL1-3_BOX/OTH on CanFam3.1 unstranded TopHat2/DESeq2 size-factor-scaled HTSeq
    # counts whose constant per-sample scalar cancels identically to linear TPM under
    # _counts_to_tpm; masks opposite-strand overlapping protein-coding loci against unstranded
    # antisense bleed and masks genes > 4.0 TPM in the matched healthy sorted CD4+ T-cell
    # controls CNTRL1-3)
    p122347 = reference_data.ensure("gse122347_dog_ptcl_raw_tar")
    if p122347.is_file():
        source_rows.append(
            {
                "source_id": "gse122347-ptcl",
                "pillar": "tumor_rna",
                "filename": p122347.name,
                "unit": "TPM (from DESeq2 size-factor-scaled HTSeq counts)",
                "strain": "Boxer & multi-breed companion dogs (CD4+ peripheral T-cell lymphoma)",
                "bytes": p122347.stat().st_size,
                "sha256": _sha256(p122347),
            }
        )
        ptcl_series: dict[str, pd.Series] = {}
        ptcl_ctrl_series: dict[str, pd.Series] = {}
        with tarfile.open(p122347, "r:*") as tf:
            for member in sorted(tf.getmembers(), key=lambda m: m.name):
                if not member.isfile():
                    continue
                mname = Path(member.name).name
                if "_PTL" not in mname and "_CNTRL" not in mname:
                    continue
                gsm = mname.split("_", 1)[0]
                fh = tf.extractfile(member)
                if fh is None:
                    continue
                with gzip.open(fh, "rt", errors="replace") as gfh:
                    s_df = pd.read_csv(
                        gfh, sep="\t", skiprows=1, header=None, names=["gid", "sym", "cnt"]
                    )
                s_df["gid"] = s_df["gid"].astype(str).str.split(".").str[0]
                s_df = s_df[s_df["gid"].str.startswith("ENSCAFG")].drop_duplicates("gid")
                ser = s_df.set_index("gid")["cnt"].astype(float)
                if "_PTL" in mname:
                    ptcl_series[gsm] = ser
                else:
                    ptcl_ctrl_series[gsm] = ser
        df122347 = pd.DataFrame(ptcl_series).fillna(0.0)
        ptcl_raw = sorted(df122347.columns.tolist())
        tpm122347 = _counts_to_tpm(df122347[ptcl_raw], exonic_series)
        ptcl_cols = _qc_cols(tpm122347, ptcl_raw, raw_counts=df122347[ptcl_raw])
        tpm122347_t = tpm122347[ptcl_cols].copy()
        ptcl_mask = set(_get_opposite_strand_overlap_gids())
        if ptcl_ctrl_series:
            df122347_ctrl = pd.DataFrame(ptcl_ctrl_series).fillna(0.0)
            tpm122347_ctrl = _counts_to_tpm(df122347_ctrl, exonic_series)
            ctrl_high = tpm122347_ctrl.max(axis=1)
            ptcl_mask.update(ctrl_high[ctrl_high > 4.0].index.astype(str))
        tpm122347_t.loc[tpm122347_t.index.isin(ptcl_mask)] = np.nan
        peg122347 = _project_peg_matrix(tpm122347_t, groups_df)
        cohort_matrices.append(
            ("gse122347", "PTCL", ptcl_cols, [f"GSE122347:{c}" for c in ptcl_cols], peg122347)
        )
        cohort_registry.append(
            {
                "cancer_code": "PTCL",
                "label": "Spontaneous canine CD4+ peripheral T-cell lymphoma (Harris 2019)",
                "model_kind": "spontaneous_patient_tumor",
                "strain": "Boxer & multi-breed companion dogs",
                "mhc_haplotype": "diverse DLA",
                "source_accession": "GSE122347",
                "n_samples": len(ptcl_cols),
                "native_feature_space": "Ensembl gene (ENSCAFG)",
                "quantification": "linear TPM from unstranded DESeq2 size-factor-scaled HTSeq counts and CanFam3.1 exonic_bp (antisense-overlap and matched-CD4-control masked)",
            }
        )

    # 18. BCL (GSE112474, Taher et al. 2018: 7 flow-concordant spontaneous canine primary B-cell
    # lymphomas on CanFam3.1.85 unstranded TopHat2/HTSeq counts; strictly excludes cell lines,
    # discordant immunophenotypes, and 3 non-neoplastic lymph-node controls; masks opposite-strand
    # overlapping protein-coding loci and genes > 8.0 TPM in the 3 matched lymph-node controls)
    p112474 = reference_data.ensure("gse112474_dog_bcl_raw_tar")
    if p112474.is_file():
        source_rows.append(
            {
                "source_id": "gse112474-bcl",
                "pillar": "tumor_rna",
                "filename": p112474.name,
                "unit": "TPM (from CanFam3.1.85 HTSeq counts)",
                "strain": "multi-breed companion dogs (primary B-cell lymphoma)",
                "bytes": p112474.stat().st_size,
                "sha256": _sha256(p112474),
            }
        )
        bcl_gsms = {
            "GSM3070888",
            "GSM3070893",
            "GSM3070894",
            "GSM3070896",
            "GSM3070898",
            "GSM3070900",
            "GSM3070903",
        }
        bcl_ctrl_gsms = {"GSM3070897", "GSM3070901", "GSM3070904"}
        bcl_series: dict[str, pd.Series] = {}
        bcl_ctrl_series: dict[str, pd.Series] = {}
        with tarfile.open(p112474, "r:*") as tf:
            for member in sorted(tf.getmembers(), key=lambda m: m.name):
                if not member.isfile():
                    continue
                gsm = Path(member.name).name.split("_", 1)[0]
                if gsm not in (bcl_gsms | bcl_ctrl_gsms):
                    continue
                fh = tf.extractfile(member)
                if fh is None:
                    continue
                with gzip.open(fh, "rt", errors="replace") as gfh:
                    s_df = pd.read_csv(gfh, sep="\t", header=None, names=["gid", "cnt"])
                s_df["gid"] = s_df["gid"].astype(str).str.split(".").str[0]
                s_df = s_df[s_df["gid"].str.startswith("ENSCAFG")].drop_duplicates("gid")
                ser = s_df.set_index("gid")["cnt"].astype(float)
                if gsm in bcl_gsms:
                    bcl_series[gsm] = ser
                else:
                    bcl_ctrl_series[gsm] = ser
        df112474 = pd.DataFrame(bcl_series).fillna(0.0)
        bcl_raw = sorted(df112474.columns.tolist())
        tpm112474 = _counts_to_tpm(df112474[bcl_raw], _get_ens85_exonic())
        bcl_cols = _qc_cols(tpm112474, bcl_raw, raw_counts=df112474[bcl_raw])
        tpm112474_t = tpm112474[bcl_cols].copy()
        bcl_mask = set(_get_opposite_strand_overlap_gids())
        if bcl_ctrl_series:
            df112474_ctrl = pd.DataFrame(bcl_ctrl_series).fillna(0.0)
            tpm112474_ctrl = _counts_to_tpm(df112474_ctrl, _get_ens85_exonic())
            ctrl_high = tpm112474_ctrl.max(axis=1)
            bcl_mask.update(ctrl_high[ctrl_high > 8.0].index.astype(str))
        tpm112474_t.loc[tpm112474_t.index.isin(bcl_mask)] = np.nan
        peg112474 = _project_peg_matrix(tpm112474_t, groups_df)
        cohort_matrices.append(
            ("gse112474", "BCL", bcl_cols, [f"GSE112474:{c}" for c in bcl_cols], peg112474)
        )
        cohort_registry.append(
            {
                "cancer_code": "BCL",
                "label": "Spontaneous canine primary B-cell lymphoma (Taher 2018)",
                "model_kind": "spontaneous_patient_tumor",
                "strain": "multi-breed companion dogs",
                "mhc_haplotype": "diverse DLA",
                "source_accession": "GSE112474",
                "n_samples": len(bcl_cols),
                "native_feature_space": "Ensembl gene (ENSCAFG)",
                "quantification": "linear TPM from CanFam3.1.85 unstranded HTSeq counts and Ensembl 85 exonic_bp (antisense-overlap and matched-LN-control masked)",
            }
        )

    # 19. NRSTS (GSE142775, Kirsch / Somarelli et al. 2020: spontaneous canine primary
    # non-rhabdomyosarcoma soft-tissue sarcomas on CanFam3.1 STAR+RSEM genes.results native
    # linear TPM + expected_count; strictly excludes the 9 mouse GEMM/C2C12 files and enforces
    # MIN_MAPPED_COUNTS >= 2M via expected_count, retaining 9 primary canine tumors)
    p142775 = reference_data.ensure("gse142775_dog_nrsts_raw_tar")
    if p142775.is_file():
        source_rows.append(
            {
                "source_id": "gse142775-nrsts",
                "pillar": "tumor_rna",
                "filename": p142775.name,
                "unit": "TPM (native RSEM linear TPM)",
                "strain": "multi-breed companion dogs (non-rhabdomyosarcoma soft-tissue sarcoma)",
                "bytes": p142775.stat().st_size,
                "sha256": _sha256(p142775),
            }
        )
        nrsts_tpm_series: dict[str, pd.Series] = {}
        nrsts_cnt_series: dict[str, pd.Series] = {}
        with tarfile.open(p142775, "r:*") as tf:
            for member in sorted(tf.getmembers(), key=lambda m: m.name):
                if not member.isfile():
                    continue
                gsm = Path(member.name).name.split("_", 1)[0]
                fh = tf.extractfile(member)
                if fh is None:
                    continue
                with gzip.open(fh, "rt", errors="replace") as gfh:
                    s_df = pd.read_csv(gfh, sep="\t", usecols=["gene_id", "expected_count", "TPM"])
                s_df["gid"] = (
                    s_df["gene_id"].astype(str).str.split("_", n=1).str[0].str.split(".").str[0]
                )
                s_df = s_df[s_df["gid"].str.startswith("ENSCAFG")].drop_duplicates("gid")
                if s_df.empty:
                    continue
                s_idx = s_df.set_index("gid")
                nrsts_tpm_series[gsm] = s_idx["TPM"].astype(float)
                nrsts_cnt_series[gsm] = s_idx["expected_count"].astype(float)
        tpm142775 = pd.DataFrame(nrsts_tpm_series).fillna(0.0)
        cnt142775 = pd.DataFrame(nrsts_cnt_series).fillna(0.0)
        nrsts_raw = sorted(tpm142775.columns.tolist())
        nrsts_cols = _qc_cols(tpm142775, nrsts_raw, raw_counts=cnt142775[nrsts_raw])
        peg142775 = _project_peg_matrix(tpm142775[nrsts_cols], groups_df)
        cohort_matrices.append(
            ("gse142775", "NRSTS", nrsts_cols, [f"GSE142775:{c}" for c in nrsts_cols], peg142775)
        )
        cohort_registry.append(
            {
                "cancer_code": "NRSTS",
                "label": "Spontaneous canine non-rhabdomyosarcoma soft-tissue sarcoma (GSE142775)",
                "model_kind": "spontaneous_patient_tumor",
                "strain": "multi-breed companion dogs",
                "mhc_haplotype": "diverse DLA",
                "source_accession": "GSE142775",
                "n_samples": len(nrsts_cols),
                "native_feature_space": "Ensembl gene (ENSCAFG)",
                "quantification": "native STAR+RSEM linear TPM (depth >= 2M expected_count filter)",
            }
        )

    # 20. CMT_2026 (GSE308838 / PRJNA1332789: 19 spontaneous canine mammary gland carcinomas *_T
    # on CanFam3.1 raw counts + gene_length; strictly excludes 8 normal mammary tissues *_N and
    # routes the 2 pure mammary cancer cell lines CMT-U27 [CMC18_C] and CF41.Mg [CMC19_C] to the
    # non-promoting cell_line_matrices / cell-lines.csv track)
    p308 = reference_data.ensure("gse308838_dog_cmt_counts")
    if p308.is_file():
        source_rows.append(
            {
                "source_id": "gse308838-cmt",
                "pillar": "tumor_rna",
                "filename": p308.name,
                "unit": "TPM (from native ENSCAFG counts + gene_length)",
                "strain": "multi-breed female companion dogs (mammary gland carcinoma)",
                "bytes": p308.stat().st_size,
                "sha256": _sha256(p308),
            }
        )
        df308 = pd.read_csv(p308, sep="\t")
        df308["gene_id"] = df308["gene_id"].astype(str).str.split(".").str[0]
        df308 = df308[df308["gene_id"].str.startswith("ENSCAFG")].drop_duplicates("gene_id")
        df308 = df308.set_index("gene_id")
        cmt26_raw = [c for c in df308.columns if str(c).endswith("_T")]
        cmt26_cl_map = {"CMC18_C": "CMT-U27", "CMC19_C": "CF41.Mg"}
        cmt26_cl_raw = [c for c in cmt26_cl_map if c in df308.columns]
        len308 = pd.to_numeric(df308["gene_length"], errors="coerce")
        tpm308 = _counts_to_tpm(df308[cmt26_raw + cmt26_cl_raw].astype(float), len308)
        cmt26_cols = _qc_cols(tpm308, cmt26_raw, raw_counts=df308[cmt26_raw].astype(float))
        peg308 = _project_peg_matrix(tpm308[cmt26_cols], groups_df)
        cohort_matrices.append(
            ("gse308838", "CMT_2026", cmt26_cols, [f"GSE308838:{c}" for c in cmt26_cols], peg308)
        )
        cohort_registry.append(
            {
                "cancer_code": "CMT_2026",
                "label": "Spontaneous canine mammary gland carcinoma (GSE308838)",
                "model_kind": "spontaneous_patient_tumor",
                "strain": "multi-breed female companion dogs",
                "mhc_haplotype": "diverse DLA",
                "source_accession": "GSE308838",
                "n_samples": len(cmt26_cols),
                "native_feature_space": "Ensembl gene (ENSCAFG)",
                "quantification": "linear TPM from raw counts and gene_length",
            }
        )
        for raw_col in cmt26_cl_raw:
            cl_cols = _qc_cols(tpm308, [raw_col], raw_counts=df308[[raw_col]].astype(float))
            if not cl_cols:
                continue
            model_id = cmt26_cl_map[raw_col]
            peg_cl = _project_peg_matrix(tpm308[cl_cols], groups_df)
            cell_line_matrices.append(("gse308838", model_id, "CMT", cl_cols, peg_cl))
            cell_line_registry.append(
                {
                    "model_id": model_id,
                    "cancer_code": "CMT",
                    "label": f"Canine mammary carcinoma cell line {model_id}",
                    "strain": "companion dog mammary line",
                    "mhc_haplotype": "DLA",
                    "source_accession": "GSE308838",
                    "n_samples": len(cl_cols),
                    "native_feature_space": "Ensembl gene (ENSCAFG)",
                    "quantification": "linear TPM from raw counts and gene_length",
                }
            )

    # 21. CMT_CPMV (GSE242689 / PRJNA1014121, Alonso-Miguel / Fiering et al. 2024: 11 pre-treatment
    # baseline D0 spontaneous canine mammary carcinoma biopsies P1-D0..P11-D0 [HA_003..HA_023 odd]
    # on stranded CanFam3.1 featureCounts + Length; strictly excludes 11 post-CPMV D12-D17 biopsies)
    p242 = reference_data.ensure("gse242689_dog_cmt_cpmv_counts")
    if p242.is_file():
        source_rows.append(
            {
                "source_id": "gse242689-cmt-cpmv",
                "pillar": "tumor_rna",
                "filename": p242.name,
                "unit": "TPM (from native ENSCAFG featureCounts)",
                "strain": "multi-breed female companion dogs (pre-treatment mammary carcinoma)",
                "bytes": p242.stat().st_size,
                "sha256": _sha256(p242),
            }
        )
        df242 = pd.read_csv(p242)
        df242["Geneid"] = df242["Geneid"].astype(str).str.split(".").str[0]
        df242 = df242[df242["Geneid"].str.startswith("ENSCAFG")].drop_duplicates("Geneid")
        df242 = df242.set_index("Geneid")
        d0_tokens = {f"HA_{n:03d}" for n in range(3, 24, 2)}
        cpmv_col_map: dict[str, str] = {}
        for col in df242.columns:
            m_ha = re.search(r"(HA_\d{3})", str(col))
            if m_ha and m_ha.group(1) in d0_tokens:
                cpmv_col_map[col] = m_ha.group(1)
        cpmv_raw_cols = sorted(cpmv_col_map.keys(), key=lambda c: cpmv_col_map[c])
        mat242 = df242[cpmv_raw_cols].rename(columns=cpmv_col_map).astype(float)
        cpmv_raw = list(mat242.columns)
        # Lexogen QuantSeq 3' Rev is a 3'-end tag assay (slope log2(count) vs log2(Length) < 0.05);
        # direct within-sample CPM avoids length-division distortion on long transcripts (#900).
        slope242 = bulk_qc.estimate_count_length_slope(mat242, df242["Length"].astype(float))
        assert slope242 < 0.05, f"Unexpected full-length slope {slope242:.3f} on QuantSeq GSE242689"
        tpm242 = bulk_qc.counts_to_3prime_cpm(mat242)
        cpmv_cols = _qc_cols(tpm242, cpmv_raw, raw_counts=mat242)
        peg242 = _project_peg_matrix(tpm242[cpmv_cols], groups_df)
        cohort_matrices.append(
            ("gse242689", "CMT_CPMV", cpmv_cols, [f"GSE242689:{c}" for c in cpmv_cols], peg242)
        )
        cohort_registry.append(
            {
                "cancer_code": "CMT_CPMV",
                "label": "Spontaneous canine mammary carcinoma pre-treatment D0 (GSE242689)",
                "model_kind": "spontaneous_patient_tumor",
                "strain": "multi-breed female companion dogs",
                "mhc_haplotype": "diverse DLA",
                "source_accession": "GSE242689",
                "n_samples": len(cpmv_cols),
                "native_feature_space": "Ensembl gene (ENSCAFG)",
                "quantification": "direct linear CPM from Lexogen QuantSeq 3' Rev counts (pre-treatment D0 only)",
            }
        )

    # 22. OSA_PM (GSE199489 / PRJNA820287: 7 spontaneous primary canine osteosarcomas
    # Dog A..G - Tumor on stranded CanFam3.1 raw counts; strictly excludes 7 paired normal bone)
    p199489 = reference_data.ensure("gse199489_dog_osa_counts")
    if p199489.is_file():
        source_rows.append(
            {
                "source_id": "gse199489-osa-pm",
                "pillar": "tumor_rna",
                "filename": p199489.name,
                "unit": "TPM (from native ENSCAFG raw counts)",
                "strain": "multi-breed companion dogs (primary osteosarcoma)",
                "bytes": p199489.stat().st_size,
                "sha256": _sha256(p199489),
            }
        )
        df199489 = pd.read_csv(p199489, encoding="utf-8-sig")
        df199489["gene_id"] = df199489["gene_id"].astype(str).str.split(".").str[0]
        df199489 = (
            df199489[df199489["gene_id"].str.startswith("ENSCAFG")]
            .drop_duplicates("gene_id")
            .set_index("gene_id")
        )
        osa_pm_map = {
            c: re.sub(r"[^A-Za-z0-9]+", "_", str(c)).strip("_")
            for c in df199489.columns
            if "Tumor" in str(c)
        }
        mat199489 = df199489[list(osa_pm_map.keys())].rename(columns=osa_pm_map).astype(float)
        osa_pm_raw = list(mat199489.columns)
        tpm199489 = _counts_to_tpm(mat199489, exonic_series)
        osa_pm_cols = _qc_cols(tpm199489, osa_pm_raw, raw_counts=mat199489)
        peg199489 = _project_peg_matrix(tpm199489[osa_pm_cols], groups_df)
        cohort_matrices.append(
            ("gse199489", "OSA_PM", osa_pm_cols, [f"GSE199489:{c}" for c in osa_pm_cols], peg199489)
        )
        cohort_registry.append(
            {
                "cancer_code": "OSA_PM",
                "label": "Spontaneous primary canine osteosarcoma paired-normal study (GSE199489)",
                "model_kind": "spontaneous_patient_tumor",
                "strain": "multi-breed companion dogs",
                "mhc_haplotype": "diverse DLA",
                "source_accession": "GSE199489",
                "n_samples": len(osa_pm_cols),
                "native_feature_space": "Ensembl gene (ENSCAFG)",
                "quantification": "linear TPM from raw counts and CanFam3.1 exonic_bp",
            }
        )

    # 23. OSA_GR (GSE87649 / PRJNA345482, SubSeries of GSE95185, Scott/Modiano PMID:28193671:
    # 29 deduplicated spontaneous primary Golden Retriever osteosarcomas on TruSeq v2 +
    # TopHat2 + Cufflinks v2.2.1 FPKM; averages technical replicate DOS.46 / DOS.46.2 [r=0.9863],
    # excludes metastasis DOS.6M and osteoblast control CNOB, routes pure OSA lines OSCA.78 and
    # OSCA.8 to the non-promoting cell-line track, and applies standard Cufflinks paralog masking)
    p87649 = reference_data.ensure("gse87649_dog_osa_gr_fpkm")
    if p87649.is_file():
        source_rows.append(
            {
                "source_id": "gse87649-osa-gr",
                "pillar": "tumor_rna",
                "filename": p87649.name,
                "unit": "TPM (from Cufflinks FPKM)",
                "strain": "Golden Retriever companion dogs (primary osteosarcoma + OSCA lines)",
                "bytes": p87649.stat().st_size,
                "sha256": _sha256(p87649),
            }
        )
        df87 = pd.read_csv(p87649, sep="\t")
        # Build Ensembl 85 1:1 gene_name -> CanFam3.1 coding ENSCAFG fallback for older symbols
        e85_sym_to_gids: dict[str, set[str]] = defaultdict(set)
        p_gtf85 = reference_data.ensure("ensembl85_dog_gtf")
        if p_gtf85.is_file():
            attr_re_85 = re.compile(r'(\w+)\s+"([^"]+)"')
            with gzip.open(p_gtf85, "rt", errors="replace") as fh85:
                for line in fh85:
                    if not line or line.startswith("#"):
                        continue
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) < 9 or parts[2] != "gene":
                        continue
                    attrs = dict(attr_re_85.findall(parts[8]))
                    gid85 = attrs.get("gene_id", "").split(".")[0]
                    gnm85 = attrs.get("gene_name", "").strip()
                    if gid85 in symbol_by_gene and gnm85:
                        e85_sym_to_gids[gnm85.upper()].add(gid85)
        e85_1to1 = {k: next(iter(v)) for k, v in e85_sym_to_gids.items() if len(v) == 1}
        raw_id87 = df87.iloc[:, 0].astype(str).str.strip()
        mapped87 = raw_id87.map(
            lambda x: (
                x.split(".")[0]
                if x.startswith("ENSCAFG")
                else sym_to_ens.get(x.upper()) or e85_1to1.get(x.upper())
            )
        )
        df87_m = df87.loc[mapped87.notna()].copy()
        df87_m["_gid"] = mapped87.loc[mapped87.notna()].values
        dos_all = [c for c in df87.columns[1:] if str(c).startswith("DOS.")]
        osca_cl_raw = [c for c in df87.columns[1:] if str(c).startswith("OSCA.")]
        g87 = df87_m.groupby("_gid", sort=False)[dos_all + osca_cl_raw].sum().astype(float)
        if "DOS.46" in g87.columns and "DOS.46.2" in g87.columns:
            g87["DOS.46"] = 0.5 * (g87["DOS.46"] + g87["DOS.46.2"])
        osa_gr_raw = [c for c in dos_all if c not in {"DOS.46.2", "DOS.6M"}]
        tpm87 = _fpkm_to_tpm(g87[osa_gr_raw + osca_cl_raw])
        osa_gr_cols = _qc_cols(tpm87, osa_gr_raw)
        tpm87_t = tpm87[osa_gr_cols].copy()
        tpm87_t.loc[tpm87_t.index.isin(risk_gids)] = np.nan
        peg87 = _project_peg_matrix(tpm87_t, groups_df)
        cohort_matrices.append(
            ("gse87649", "OSA_GR", osa_gr_cols, [f"GSE87649:{c}" for c in osa_gr_cols], peg87)
        )
        cohort_registry.append(
            {
                "cancer_code": "OSA_GR",
                "label": "Spontaneous Golden Retriever primary osteosarcoma (Scott/Modiano 2017)",
                "model_kind": "spontaneous_patient_tumor",
                "strain": "Golden Retriever companion dogs",
                "mhc_haplotype": "diverse DLA",
                "source_accession": "GSE87649",
                "n_samples": len(osa_gr_cols),
                "native_feature_space": "CanFam3.1 symbol / ENSCAFG -> ENSCAFG",
                "quantification": "within-sample linear TPM from Cufflinks v2.2.1 FPKM",
            }
        )
        for cl_col in osca_cl_raw:
            cl_cols = _qc_cols(tpm87, [cl_col])
            if not cl_cols:
                continue
            tpm87_cl = tpm87[cl_cols].copy()
            tpm87_cl.loc[tpm87_cl.index.isin(risk_gids)] = np.nan
            peg_cl = _project_peg_matrix(tpm87_cl, groups_df)
            cell_line_matrices.append(("gse87649", cl_col, "OSA", cl_cols, peg_cl))
            cell_line_registry.append(
                {
                    "model_id": cl_col,
                    "cancer_code": "OSA",
                    "label": f"Canine Golden Retriever osteosarcoma cell line {cl_col}",
                    "strain": "Golden Retriever",
                    "mhc_haplotype": "DLA",
                    "source_accession": "GSE87649",
                    "n_samples": len(cl_cols),
                    "native_feature_space": "CanFam3.1 symbol / ENSCAFG -> ENSCAFG",
                    "quantification": "within-sample linear TPM from Cufflinks v2.2.1 FPKM",
                }
            )

    # 24. OSA_BON (GSE155646 / PRJNA650547, PMID:32854182: 3 spontaneous primary canine
    # osteosarcomas T1/T3/T10 on native ENSCAFG FPKM -> linear TPM; excludes 4 grossly
    # non-malignant bone controls N1/N3/N8/N9 and applies Cufflinks paralog/retrocopy masking)
    p155646 = reference_data.ensure("gse155646_dog_osa_fpkm")
    if p155646.is_file():
        source_rows.append(
            {
                "source_id": "gse155646-osa-bon",
                "pillar": "tumor_rna",
                "filename": p155646.name,
                "unit": "TPM (from native ENSCAFG FPKM)",
                "strain": "multi-breed companion dogs (primary osteosarcoma)",
                "bytes": p155646.stat().st_size,
                "sha256": _sha256(p155646),
            }
        )
        df155 = pd.read_csv(p155646, sep="\t")
        df155["gene_id"] = df155["gene_id"].astype(str).str.split(".").str[0]
        osa_bon_raw = [c for c in ("T1_FPKM", "T3_FPKM", "T10_FPKM") if c in df155.columns]
        g155 = (
            df155[df155["gene_id"].str.startswith("ENSCAFG")]
            .groupby("gene_id", sort=False)[osa_bon_raw]
            .sum()
            .astype(float)
        )
        tpm155 = _fpkm_to_tpm(g155)
        osa_bon_cols = _qc_cols(tpm155, osa_bon_raw)
        tpm155_t = tpm155[osa_bon_cols].copy()
        tpm155_t.loc[tpm155_t.index.isin(risk_gids)] = np.nan
        peg155 = _project_peg_matrix(tpm155_t, groups_df)
        cohort_matrices.append(
            (
                "gse155646",
                "OSA_BON",
                osa_bon_cols,
                [f"GSE155646:{c.removesuffix('_FPKM')}" for c in osa_bon_cols],
                peg155,
            )
        )
        cohort_registry.append(
            {
                "cancer_code": "OSA_BON",
                "label": "Spontaneous primary canine osteosarcoma bone-control study (GSE155646)",
                "model_kind": "spontaneous_patient_tumor",
                "strain": "multi-breed companion dogs",
                "mhc_haplotype": "diverse DLA",
                "source_accession": "GSE155646",
                "n_samples": len(osa_bon_cols),
                "native_feature_space": "Ensembl gene (ENSCAFG)",
                "quantification": "within-sample linear TPM from FPKM",
            }
        )

    # Pure canine melanoma cell lines CMM2 and CMM12 WT controls (GSE208269, non-promoting
    # cell_line_matrices / cell-lines.csv track; excludes 4 podoplanin KO arms)
    p208 = reference_data.ensure("gse208269_dog_mel_lines_tpm")
    if p208.is_file():
        source_rows.append(
            {
                "source_id": "gse208269-mel-lines",
                "pillar": "tumor_rna",
                "filename": p208.name,
                "unit": "TPM (native RSEM)",
                "strain": "canine melanoma cell lines (CMM2, CMM12 WT)",
                "bytes": p208.stat().st_size,
                "sha256": _sha256(p208),
            }
        )
        df208 = pd.read_csv(p208, sep="\t")
        df208["_gid"] = df208["gene_id"].astype(str).str.split("_").str[0].str.split(".").str[0]
        mel_cl_map = {"TPM_CMM2_control": "CMM2", "TPM_CMM12_control": "CMM12"}
        mel_cl_raw = [c for c in mel_cl_map if c in df208.columns]
        tpm208 = (
            df208[df208["_gid"].str.startswith("ENSCAFG")]
            .groupby("_gid", sort=False)[mel_cl_raw]
            .sum()
            .astype(float)
        )
        for raw_col in mel_cl_raw:
            cl_cols = _qc_cols(tpm208, [raw_col])
            if not cl_cols:
                continue
            model_id = mel_cl_map[raw_col]
            peg_cl = _project_peg_matrix(tpm208[cl_cols], groups_df)
            cell_line_matrices.append(("gse208269", model_id, "MEL", cl_cols, peg_cl))
            cell_line_registry.append(
                {
                    "model_id": model_id,
                    "cancer_code": "MEL",
                    "label": f"Canine malignant melanoma cell line {model_id} (WT control)",
                    "strain": "companion dog melanoma line",
                    "mhc_haplotype": "DLA",
                    "source_accession": "GSE208269",
                    "n_samples": len(cl_cols),
                    "native_feature_space": "Ensembl gene (ENSCAFG)",
                    "quantification": "native RSEM linear TPM",
                }
            )

    # Pure canine malignant melanoma cell line CMM10 normoxia replicates (GSE255845,
    # GSM8081599..GSM8081601; excludes hypoxia arm GSM8081596..8; non-promoting track)
    p255 = reference_data.ensure("gse255845_dog_mel_cmm10_tar")
    if p255.is_file():
        source_rows.append(
            {
                "source_id": "gse255845-mel-cmm10",
                "pillar": "tumor_rna",
                "filename": p255.name,
                "unit": "TPM (native)",
                "strain": "canine malignant melanoma cell line (CMM10 normoxia)",
                "bytes": p255.stat().st_size,
                "sha256": _sha256(p255),
            }
        )
        cmm10_mats: dict[str, pd.Series] = {}
        with tarfile.open(p255, "r") as tf255:
            for member in sorted(tf255.getnames()):
                if not any(gsm in member for gsm in ("GSM8081599", "GSM8081600", "GSM8081601")):
                    continue
                ef = tf255.extractfile(member)
                if ef is None:
                    continue
                with gzip.open(ef, "rt", errors="replace") as gz255:
                    dfm = pd.read_csv(gz255, sep="\t")
                dfm["_gid"] = dfm["ENSEMBL"].astype(str).str.split(".").str[0]
                col_name = Path(member).name.split("_")[0]
                cmm10_mats[col_name] = (
                    dfm[dfm["_gid"].str.startswith("ENSCAFG")]
                    .groupby("_gid", sort=False)["TPM"]
                    .sum()
                    .astype(float)
                )
        if cmm10_mats:
            tpm255 = pd.DataFrame(cmm10_mats).fillna(0.0)
            cmm10_cols = _qc_cols(tpm255, list(tpm255.columns))
            if cmm10_cols:
                peg_cmm10 = _project_peg_matrix(tpm255[cmm10_cols], groups_df)
                cell_line_matrices.append(("gse255845", "CMM10", "MEL", cmm10_cols, peg_cmm10))
                cell_line_registry.append(
                    {
                        "model_id": "CMM10",
                        "cancer_code": "MEL",
                        "label": "Canine malignant melanoma cell line CMM10 (normoxia)",
                        "strain": "companion dog melanoma line",
                        "mhc_haplotype": "DLA",
                        "source_accession": "GSE255845",
                        "n_samples": len(cmm10_cols),
                        "native_feature_space": "Ensembl gene (ENSCAFG)",
                        "quantification": "native linear TPM (normoxia replicates)",
                    }
                )

    # Emit exact comparison_tumors concisely for non-Unsafe PEGs: every sample observation >= 10.0 TPM
    # PLUS the global peak sample per PEG when max < 10.0 TPM (Unsafe PEGs exit in Stage 1 before tumor comparison).
    eids_list = groups_df["entity_id"].tolist()
    non_unsafe_mask = np.array([eid not in unsafe_eids for eid in eids_list], dtype=bool)
    best_below10: dict[str, tuple[float, str, str, str, str]] = {}
    tumor_rows: list[dict] = []

    for src_id, code, s_cols, p_ids, peg_mat in cohort_matrices:
        if not s_cols:
            continue
        arr = peg_mat[s_cols].to_numpy(dtype=np.float64)
        # 1. All non-Unsafe entries >= 10.0 TPM
        r_idxs, c_idxs = np.where(non_unsafe_mask[:, None] & np.isfinite(arr) & (arr >= 10.0))
        for ri, ci in zip(r_idxs.tolist(), c_idxs.tolist()):
            tumor_rows.append(
                {
                    "entity_id": eids_list[ri],
                    "source_id": src_id,
                    "sample_id": s_cols[ci],
                    "participant_id": p_ids[ci],
                    "cancer_code": code,
                    "value": float(arr[ri, ci]),
                    "comparison_id": COMPARISON_ID,
                    "unit": "TPM",
                    "qc_pass": True,
                    "identity_resolved": True,
                }
            )
        # 2. Track global peak per non-Unsafe PEG across all cohorts for rows whose max < 10.0
        safe_arr = np.where(np.isfinite(arr), arr, -np.inf)
        row_max = np.max(safe_arr, axis=1)
        row_arg = np.argmax(safe_arr, axis=1)
        for ri, mx in enumerate(row_max.tolist()):
            if not non_unsafe_mask[ri] or not np.isfinite(mx) or mx >= 10.0:
                continue
            eid = eids_list[ri]
            prev = best_below10.get(eid)
            if prev is None or mx > prev[0]:
                ci = int(row_arg[ri])
                best_below10[eid] = (mx, src_id, s_cols[ci], p_ids[ci], code)

    has_ge10 = {r["entity_id"] for r in tumor_rows}
    for eid, (mx, src_id, smp_id, part_id, code) in best_below10.items():
        if eid not in has_ge10:
            tumor_rows.append(
                {
                    "entity_id": eid,
                    "source_id": src_id,
                    "sample_id": smp_id,
                    "participant_id": part_id,
                    "cancer_code": code,
                    "value": float(mx),
                    "comparison_id": COMPARISON_ID,
                    "unit": "TPM",
                    "qc_pass": True,
                    "identity_resolved": True,
                }
            )

    cl_best_below10: dict[str, tuple[float, str, str, str, str]] = {}
    cl_rows: list[dict] = []
    for src_id, m_id, code, s_cols, peg_mat in cell_line_matrices:
        if not s_cols:
            continue
        arr_cl = peg_mat[s_cols].to_numpy(dtype=np.float64)
        r_idxs, c_idxs = np.where(non_unsafe_mask[:, None] & np.isfinite(arr_cl) & (arr_cl >= 10.0))
        for ri, ci in zip(r_idxs.tolist(), c_idxs.tolist()):
            cl_rows.append(
                {
                    "entity_id": eids_list[ri],
                    "source_id": src_id,
                    "sample_id": f"{m_id}:{s_cols[ci]}",
                    "model_id": m_id,
                    "cancer_code": code,
                    "value": float(arr_cl[ri, ci]),
                    "comparison_id": COMPARISON_ID,
                    "unit": "TPM",
                    "qc_pass": True,
                    "identity_resolved": True,
                }
            )
        safe_cl = np.where(np.isfinite(arr_cl), arr_cl, -np.inf)
        cl_max = np.max(safe_cl, axis=1)
        cl_arg = np.argmax(safe_cl, axis=1)
        for ri, mx in enumerate(cl_max.tolist()):
            if not non_unsafe_mask[ri] or not np.isfinite(mx) or mx >= 10.0:
                continue
            eid = eids_list[ri]
            prev = cl_best_below10.get(eid)
            if prev is None or mx > prev[0]:
                ci = int(cl_arg[ri])
                cl_best_below10[eid] = (mx, src_id, f"{m_id}:{s_cols[ci]}", m_id, code)

    cl_has_ge10 = {r["entity_id"] for r in cl_rows}
    for eid, (mx, src_id, smp_id, m_id, code) in cl_best_below10.items():
        if eid not in cl_has_ge10:
            cl_rows.append(
                {
                    "entity_id": eid,
                    "source_id": src_id,
                    "sample_id": smp_id,
                    "model_id": m_id,
                    "cancer_code": code,
                    "value": float(mx),
                    "comparison_id": COMPARISON_ID,
                    "unit": "TPM",
                    "qc_pass": True,
                    "identity_resolved": True,
                }
            )

    # Structured GEO/paper-verified assay provenance metadata (#900)
    dog_assay_meta: dict[str, tuple[str, str, str, str, str]] = {
        # accession: (library_selection, strandedness, preservation, quantifier, source_pmid)
        "GSE238110": ("polyA", "stranded", "fresh_frozen", "STAR_RSEM", "37591946;38659878;39412757"),
        "GSE119810": ("polyA", "stranded", "fresh_frozen", "Cufflinks", "32680987"),
        "GSE95183": ("polyA", "unstranded", "fresh_frozen", "Cufflinks", "28193671"),
        "GSE95184": ("polyA", "unstranded", "fresh_frozen", "Cufflinks", "28193671"),
        "GSE284559": ("ribo_depleted", "stranded", "ffpe", "HISAT2_counts", ""),
        "GSE130874": ("polyA", "unstranded", "fresh_frozen", "HISAT2_StringTie", "35317846"),
        "GSE160124": ("ribo_depleted", "stranded", "mixed", "featureCounts", ""),
        "GSE199292": ("polyA", "unstranded", "fresh_frozen", "Strand_NGS", ""),
        "GSE214154": ("polyA", "stranded", "fresh_frozen", "STAR_GeneCounts", "37369741"),
        "GSE317244": ("polyA", "stranded", "fresh_frozen", "STAR_GeneCounts", "42602547"),
        "GSE288068": ("ribo_depleted", "stranded", "fresh_frozen", "HTSeq", "40149290"),
        "GSE289443": ("ribo_depleted", "stranded", "fresh_frozen", "STAR_GeneCounts", "41353477"),
        "GSE345838": ("polyA", "stranded", "fresh_frozen", "featureCounts", ""),
        "GSE95048": ("ribo_depleted", "stranded", "ffpe", "Cufflinks", "29073243"),
        "GSE223526": ("polyA", "stranded", "fresh_frozen", "featureCounts", "37691636"),
        "GSE122916": ("polyA", "unstranded", "fresh_frozen", "HTSeq", "31519932;34768937"),
        "GSE122347": ("polyA", "unstranded", "fresh_frozen", "HTSeq", ""),
        "GSE112474": ("polyA", "unstranded", "fresh_frozen", "HTSeq", ""),
        "GSE142775": ("polyA", "stranded", "fresh_frozen", "STAR_RSEM", "32014859;32238403;33708626"),
        "GSE308838": ("polyA", "stranded", "fresh_frozen", "featureCounts", "42218196"),
        "GSE242689": ("3prime_tag", "stranded", "fresh_frozen", "featureCounts", "37759464"),
        "GSE199489": ("polyA", "stranded", "fresh_frozen", "HISAT2_counts", "35456486;36217551"),
        "GSE87649": ("polyA", "unstranded", "fresh_frozen", "Cufflinks", "28193671"),
        "GSE155646": ("polyA", "stranded", "fresh_frozen", "Cufflinks", "32854182"),
        "GSE287971": ("polyA", "stranded", "fresh_cell_line", "STAR_GeneCounts", "40351764"),
        "GSE230271": ("polyA", "stranded", "fresh_cell_line", "Cufflinks", ""),
        "GSE208269": ("polyA", "stranded", "fresh_cell_line", "STAR_RSEM", ""),
        "GSE255845": ("polyA", "stranded", "fresh_cell_line", "CLC_Genomics", ""),
    }

    for rec in cohort_registry:
        lib, strand, pres, quant, pmid = dog_assay_meta[rec["source_accession"]]
        rec["library_selection"] = lib
        rec["strandedness"] = strand
        rec["preservation"] = pres
        rec["quantifier"] = quant
        rec["source_pmid"] = pmid
    for rec in cell_line_registry:
        lib, strand, _pres, quant, pmid = dog_assay_meta[rec["source_accession"]]
        rec["library_selection"] = lib
        rec["strandedness"] = strand
        rec["preservation"] = "fresh_cell_line"
        rec["quantifier"] = quant
        rec["source_pmid"] = pmid

    return (
        pd.DataFrame(tumor_rows),
        pd.DataFrame(cl_rows),
        pd.DataFrame(cohort_registry),
        pd.DataFrame(cell_line_registry),
        source_rows,
    )


def build_all(
    scratch_dir: Path,
    out_root: Path,
    extra_dir: Path | None = None,
    dog_sc_dir: Path | None = None,
    normal_cache: Path | None = None,
) -> dict:
    dog_in = scratch_dir / "dog_inputs"
    eff_extra = extra_dir if extra_dir is not None else DEFAULT_EXTRA_DIR
    eff_dog_sc = dog_sc_dir if dog_sc_dir is not None else DEFAULT_DOG_SC_DIR
    if normal_cache is not None and normal_cache.is_file():
        import pickle

        print(
            f"1-3/6 Loading cached normal/repro/proteomics/scRNA panels from {normal_cache}...",
            flush=True,
        )
        with normal_cache.open("rb") as fh:
            cached = pickle.load(fh)
        (
            ref_dict,
            groups_df,
            seq_df,
            exonic_bp,
            symbol_by_gene,
            or_gids,
            single_exon_gids,
            mapping_risk_df,
            sym_index_df,
            ens_sources,
            risk_gids,
            comp_normals,
            comp_repro,
            rna_gates,
            confirmed_organs,
            norm_sources,
            prot_gates,
            repro_prot_status,
            prot_sources,
            imm_gates,
            umi_df,
            umi_sources,
        ) = cached
        ref = ReferenceIdentity.from_dict(ref_dict)
    else:
        print(
            "1/6 Qualifying Ensembl 98 CanFam3.1 proteome & 31-mer cDNA mapping risk...", flush=True
        )
        (
            ref,
            groups_df,
            seq_df,
            exonic_bp,
            symbol_by_gene,
            or_gids,
            single_exon_gids,
            mapping_risk_df,
            sym_index_df,
            ens_sources,
        ) = load_ensembl98_dog_reference(dog_in)
        print(
            f"    PEGs={len(groups_df):,}, sequences={len(seq_df):,}, coding_genes={len(symbol_by_gene):,}, OR_genes={len(or_gids)}",
            flush=True,
        )

        risk_gids = set(
            mapping_risk_df.loc[mapping_risk_df["mapping_risk"].astype(bool), "gene_id"].astype(str)
        )
        print(
            "2/6 Aggregating Bgee 15.2, GSE219045 & companion-dog normal/reproductive TPM panels...",
            flush=True,
        )
        comp_normals, comp_repro, rna_gates, confirmed_organs, _male_skin_p95, norm_sources = (
            load_dog_normal_and_repro_panels(
                scratch_dir,
                dog_in,
                eff_extra,
                groups_df,
                exonic_bp,
                symbol_by_gene,
                or_gids,
                risk_gids,
            )
        )
        print(
            f"    normal_obs={len(comp_normals):,}, repro_obs={len(comp_repro):,}, rna_gates={len(rna_gates):,}",
            flush=True,
        )

        print(
            "3/6 Evaluating Pfizer 38-tissue proteomics & 6 healthy canine 10x scRNA-seq atlases...",
            flush=True,
        )
        prot_gates, repro_prot_status, prot_sources = load_pfizer_dog_proteomics_gates(
            dog_in, groups_df, seq_df, confirmed_organs
        )
        imm_gates, imm_sources = load_dog_immune_panels(
            dog_in, groups_df, exonic_bp, symbol_by_gene
        )
        pbmc_umi_df, pbmc_umi_sources = load_dog_healthy_pbmc_scrna_umi(
            eff_extra, set(symbol_by_gene)
        )
        exp_umi_df, exp_umi_sources = load_dog_expanded_scrna_umi(eff_dog_sc, set(symbol_by_gene))
        umi_df = _merge_dog_rare_cell_umi([pbmc_umi_df, exp_umi_df])
        umi_sources = pbmc_umi_sources + exp_umi_sources + imm_sources
        print(
            f"    prot_gates={len(prot_gates):,}, imm_gates={len(imm_gates):,}, "
            f"repro_prot_positives={len(repro_prot_status):,}, "
            f"pbmc_umi={len(pbmc_umi_df):,}, expanded_sc_umi={len(exp_umi_df):,}, merged_umi={len(umi_df):,}",
            flush=True,
        )
        if normal_cache is not None:
            import pickle

            normal_cache.parent.mkdir(parents=True, exist_ok=True)
            tmp_cache = normal_cache.with_suffix(normal_cache.suffix + ".tmp")
            with tmp_cache.open("wb") as fh:
                pickle.dump(
                    (
                        ref.as_dict(),
                        groups_df,
                        seq_df,
                        exonic_bp,
                        symbol_by_gene,
                        or_gids,
                        single_exon_gids,
                        mapping_risk_df,
                        sym_index_df,
                        ens_sources,
                        risk_gids,
                        comp_normals,
                        comp_repro,
                        rna_gates,
                        confirmed_organs,
                        norm_sources,
                        prot_gates,
                        repro_prot_status,
                        prot_sources,
                        imm_gates,
                        umi_df,
                        umi_sources,
                    ),
                    fh,
                    protocol=pickle.HIGHEST_PROTOCOL,
                )
            tmp_cache.replace(normal_cache)

    all_gates = pd.concat([rna_gates, prot_gates, imm_gates], ignore_index=True)
    unsafe_eids = set(all_gates.loc[all_gates["unsafe"].astype(bool), "entity_id"].astype(str))

    # Also mask single-exon intronless retrogenes sharing >=50% 9-mers with Unsafe proteins
    # on Cufflinks mismatch-tolerant FPKM cohorts (GSE119810, GSE95183, GSE95184, GSE230271)
    unsafe_9mers: set[str] = set()
    for useq in seq_df.loc[seq_df["entity_id"].isin(unsafe_eids), "sequence"].astype(str):
        if len(useq) >= 9:
            unsafe_9mers.update(useq[i : i + 9] for i in range(len(useq) - 8))
    single_exon_unsafe50_gids: set[str] = set()
    single_exon_unsafe50_eids: set[str] = set()
    seqs_by_eid: dict[str, list[str]] = defaultdict(list)
    for r_s in seq_df.itertuples(index=False):
        if r_s.sequence:
            seqs_by_eid[str(r_s.entity_id)].append(str(r_s.sequence))
    for r_g in groups_df.itertuples(index=False):
        eid_s = str(r_g.entity_id)
        if eid_s in unsafe_eids:
            continue
        m_gids = json.loads(r_g.member_gene_ids)
        if not all(g in single_exon_gids for g in m_gids):
            continue
        cand_9mers = {
            s[i : i + 9]
            for s in seqs_by_eid.get(eid_s, ())
            if len(s) >= 9
            for i in range(len(s) - 8)
        }
        if cand_9mers and (len(cand_9mers & unsafe_9mers) / len(cand_9mers)) >= 0.50:
            single_exon_unsafe50_gids.update(m_gids)
            single_exon_unsafe50_eids.add(eid_s)
    if single_exon_unsafe50_eids:
        retro_holds = pd.DataFrame(
            [
                {
                    "entity_id": eid_r,
                    "layer": "CanFam3.1 intronless Unsafe-paralog retrocopy review",
                    "unsafe": False,
                    "hold": True,
                    "reason": "Single-exon locus sharing >=50% 9-mers with Unsafe somatic paralog (processed retrocopy risk)",
                }
                for eid_r in sorted(single_exon_unsafe50_eids)
            ]
        )
        all_gates = pd.concat([all_gates, retro_holds], ignore_index=True)
        comp_repro = comp_repro[
            ~(
                comp_repro["entity_id"].isin(single_exon_unsafe50_eids)
                & comp_repro["source_id"].eq("gse119810-normal-mammary")
            )
        ].reset_index(drop=True)
    cufflinks_mask_gids = risk_gids | single_exon_unsafe50_gids

    print("4/6 Loading spontaneous canine patient tumor cohorts & cancer cell lines...", flush=True)
    comp_tumors, comp_cell_lines, cohort_df, cell_line_df, tumor_sources = load_dog_tumor_cohorts(
        dog_in,
        eff_extra,
        groups_df,
        exonic_bp,
        symbol_by_gene,
        or_gids,
        cufflinks_mask_gids,
        unsafe_eids,
    )
    print(
        f"    tumor_obs={len(comp_tumors):,}, cohorts={len(cohort_df)} ({int(cohort_df['n_samples'].sum())} patient samples), cell_lines={len(cell_line_df)}",
        flush=True,
    )

    # Fold managed Phase 1/4 canine developmental, embryonic gonad, oocyte, and placental TPM evidence
    dog_dev_ev = developmental.developmental_evidence(species="dog", qualifying_only=True)
    dog_dev_rows: list[dict] = []
    for dr in dog_dev_ev.to_dict("records"):
        if str(dr["unit"]) != "TPM":
            continue
        dsrc = str(dr["source_id"])
        raw_comp = str(dr["anatomical_compartment"])
        dcomp = raw_comp if raw_comp in {"ovary", "placenta", "testis"} else "embryo"
        dscope = "reproductive" if dcomp in {"ovary", "placenta", "testis"} else "developmental"
        rec_d: dict[str, object] = {
            "entity_id": str(dr["entity_id"]),
            "source_id": dsrc,
            "sample_id": f"{dsrc}:{dcomp}",
            "participant_id": f"{dsrc}:replicated",
            "scope": dscope,
            "compartment": dcomp,
            "tissue": dcomp,
            "value": float(dr["max_value"]),
            "host_max_tpm": float(dr["max_value"]),
            "comparison_id": COMPARISON_ID,
            "unit": "TPM",
            "qc_pass": True,
            "identity_resolved": True,
        }
        if dscope == "developmental":
            rec_d["cells"] = 100
            rec_d["positive_cells"] = 100
            rec_d["developmental_stage"] = str(dr.get("developmental_window") or "embryonic")
            rec_d["source_context"] = "embryo"
        dog_dev_rows.append(rec_d)
    if dog_dev_rows:
        comp_repro = pd.concat([comp_repro, pd.DataFrame(dog_dev_rows)], ignore_index=True)
    for dsrc_id in (
        "gse200470_dog_oocyte",
        "gse256514_dog_oocyte",
        "gse347336_dog_prenatal_brain",
        "gse92283_dog_embryonic_gonad",
        "gse126031_dog_placenta",
    ):
        smeta = developmental.source_metadata(dsrc_id)
        art_key = str(smeta["artifacts"][0])
        art_spec = reference_data.REFERENCE_SOURCES[art_key]
        norm_sources.append(
            {
                "source_id": dsrc_id,
                "pillar": "reproductive_and_developmental_rna",
                "filename": str(art_spec["filename"]),
                "unit": str(smeta["unit"]),
                "strain": str(smeta["study"]),
                "bytes": int(art_spec["bytes"]),
                "sha256": str(art_spec["sha256"]),
            }
        )

    print("5/6 Running SpeciesScreeningSpec & canine HostContext sex-restriction...", flush=True)
    spec = SpeciesScreeningSpec(
        species="dog",
        reference=ref,
        policy_id=POLICY_SCHEMA_ID,
        comparison_id=COMPARISON_ID,
        comparability_reference="oncoref.dog-canfam31-panel.2026-12-05.1",
        comparison_unit="TPM",
        required_normal_contexts=REQUIRED_DOG_NORMAL_CONTEXTS,
        anatomy=anatomy_for_species("dog"),
    )
    res = evaluate_species_catalog(
        spec,
        groups_df,
        sequences=seq_df,
        normal_gates=all_gates,
        rare_cell_counts=umi_df if not umi_df.empty else None,
        mapping_risk=mapping_risk_df,
        confirmed_rare_cell_organs=confirmed_organs,
        comparison_normals=comp_normals,
        comparison_reproductive=comp_repro,
        comparison_tumors=comp_tumors,
        comparison_cell_lines=comp_cell_lines if not comp_cell_lines.empty else None,
    )

    cat = res.catalog.copy()
    full_host_exposure: dict[str, dict[str, dict]] = {eid: {} for eid in cat["entity_id"]}
    for r in comp_repro.itertuples(index=False):
        eid = str(r.entity_id)
        comp = str(r.compartment)
        is_dev = r.scope == "developmental"
        h_val = float(getattr(r, "host_max_tpm", r.value))
        p_stat = repro_prot_status.get((eid, comp), "not_assessed")
        prev = full_host_exposure[eid].get(comp)
        if prev is None or h_val > prev["max_tpm"]:
            entry: dict[str, object] = {
                "coverage": "measured",
                "max_tpm": round(h_val, 6),
                "max_ntpm": None,
                "protein_status": p_stat,
                "scope_complete": not is_dev,
            }
            if comp == "resting_mammary":
                # Female mammary biopsies only; male canine mammary RNA is unmeasured (fail-closed None)
                entry["female_max_tpm"] = round(h_val, 6)
            full_host_exposure[eid][comp] = entry

    # Record honest proteome_only coverage on canine fallopian tube (assayed in Pfizer Pool3 126)
    for eid in cat["entity_id"]:
        eid_s = str(eid)
        if "fallopian tube" not in full_host_exposure[eid_s]:
            full_host_exposure[eid_s]["fallopian tube"] = {
                "coverage": "proteome_only",
                "max_tpm": None,
                "max_ntpm": None,
                "protein_status": repro_prot_status.get((eid_s, "fallopian tube"), "not_assessed"),
                "scope_complete": False,
            }

    h0 = (
        cat[["normal_reference_tpm", "disposable_max_tpm"]]
        .max(axis=1, skipna=False)
        .clip(lower=1.0)
    )
    cat["single_tumor_threshold_tpm"] = np.where(
        cat["normal_reference_tpm"].notna(), 10.0 * h0, np.nan
    )

    thresh_by_eid = dict(zip(cat["entity_id"], cat["single_tumor_threshold_tpm"]))
    top_smp_by_eid: dict[str, str] = {}
    ctypes_10x_by_eid: dict[str, int] = {}
    for eid, tgrp in comp_tumors.groupby("entity_id", sort=False):
        th = thresh_by_eid.get(eid, np.nan)
        if pd.isna(th):
            continue
        best_r = tgrp.sort_values("value", ascending=False).iloc[0]
        top_smp_by_eid[eid] = str(best_r.sample_id)
        ctypes_10x_by_eid[eid] = int(tgrp.loc[tgrp["value"] >= th, "cancer_code"].nunique())
    cat["tumor_top_sample"] = cat["entity_id"].map(top_smp_by_eid).fillna("")
    cat["cancer_types_at_tenfold"] = cat["entity_id"].map(ctypes_10x_by_eid).fillna(0).astype(int)

    sex_df = classify_sex_restriction(cat, species="dog", host_evidence=full_host_exposure)
    sex_class_map = (
        sex_df.set_index("entity_id")["sex_restriction_class"].to_dict() if not sex_df.empty else {}
    )
    sex_code_map = (
        sex_df.set_index("entity_id")["sex_restriction_code"].to_dict() if not sex_df.empty else {}
    )
    cat["sex_restriction_class"] = cat["entity_id"].map(sex_class_map).fillna("")
    cat["sex_restriction_code"] = cat["entity_id"].map(sex_code_map).fillna("")

    data_dir = out_root / "oncoref" / "data"
    dog_dir = data_dir / "species" / "dog"
    dog_dir.mkdir(parents=True, exist_ok=True)

    sym_index_df.to_csv(
        dog_dir / "symbol-index.csv.gz",
        index=False,
        compression={"method": "gzip", "mtime": 0},
        lineterminator="\n",
    )

    cat_path = data_dir / "dog-target-selection.csv.gz"
    cat.to_csv(
        cat_path,
        index=False,
        compression={"method": "gzip", "mtime": 0},
        lineterminator="\n",
    )

    exp_rows = pd.DataFrame(
        [
            {
                "entity_id": eid,
                "exposures": json.dumps(
                    full_host_exposure[eid], sort_keys=True, separators=(",", ":")
                ),
            }
            for eid in cat["entity_id"]
        ]
    )
    exp_path = data_dir / "dog-host-exposure.csv.gz"
    exp_rows.to_csv(
        exp_path,
        index=False,
        compression={"method": "gzip", "mtime": 0},
        lineterminator="\n",
    )

    seq_out = res.sequences[
        [
            "entity_id",
            "gene_id",
            "transcript_id",
            "protein_id",
            "transcript_biotype",
            "sequence",
            "sequence_sha256",
            "matches_representative_sequence",
        ]
    ].copy()
    seq_path = data_dir / "dog-proteome-sequences.csv.gz"
    seq_out.to_csv(
        seq_path,
        index=False,
        compression={"method": "gzip", "mtime": 0},
        lineterminator="\n",
    )

    all_sources_df = pd.DataFrame(
        ens_sources + norm_sources + prot_sources + umi_sources + tumor_sources
    ).drop_duplicates("source_id")
    if "cohort" in all_sources_df.columns:
        all_sources_df["strain"] = all_sources_df["strain"].fillna(all_sources_df["cohort"])
        all_sources_df = all_sources_df.drop(columns=["cohort"])
    all_sources_df = all_sources_df[
        ["source_id", "pillar", "filename", "unit", "strain", "bytes", "sha256"]
    ]
    all_sources_df.to_csv(dog_dir / "screening-sources.csv", index=False, lineterminator="\n")
    cohort_df.to_csv(dog_dir / "tumor-cohorts.csv", index=False, lineterminator="\n")
    cell_line_df.to_csv(dog_dir / "cell-lines.csv", index=False, lineterminator="\n")

    cat_sha = _sha256(cat_path)
    exp_sha = _sha256(exp_path)
    seq_sha = _sha256(seq_path)
    if "representative_transcripts" in cat.columns:
        import gzip

        rep_doc = {
            "schema": "oncoref.species-representative-transcripts.v1",
            "species": "dog",
            "taxon_id": 9615,
            "catalog_data_sha256": cat_sha,
            "sequences_sha256": seq_sha,
            "rows": [json.loads(raw) for raw in cat["representative_transcripts"]],
        }
        (dog_dir / "representative-transcripts.json.gz").write_bytes(
            gzip.compress(
                json.dumps(rep_doc, separators=(",", ":")).encode("utf-8"),
                compresslevel=9,
                mtime=0,
            )
        )
    loci_count = int(cat["member_gene_ids"].map(json.loads).map(len).sum())

    summary_payload = {
        "schema": "oncoref.species-target-selection-metadata.v1",
        "taxon_id": 9615,
        "species": "dog",
        "scientific_name": "Canis lupus familiaris",
        "selection_status": "evaluated",
        "policy_id": POLICY_SCHEMA_ID,
        "comparison_id": COMPARISON_ID,
        "comparison_unit": "TPM",
        "symbol_index": "species/dog/symbol-index.csv.gz",
        "reference": ref.as_dict(),
        "data_sha256": cat_sha,
        "data_bytes": cat_path.stat().st_size,
        "host_exposure_sha256": exp_sha,
        "host_exposure_bytes": exp_path.stat().st_size,
        "sequences_sha256": seq_sha,
        "sequences_bytes": seq_path.stat().st_size,
        "required_normal_contexts": sorted(REQUIRED_DOG_NORMAL_CONTEXTS),
        "measured_reproductive_compartments": sorted(
            {r.compartment for r in comp_repro.itertuples(index=False)}
        ),
        "proteome_only_reproductive_compartments": ["fallopian tube"],
        "tumor_cohorts": cohort_df["cancer_code"].tolist(),
        "tumor_samples": int(cohort_df["n_samples"].sum()),
        "cell_line_models": cell_line_df["model_id"].tolist(),
        "cell_line_samples": int(cell_line_df["n_samples"].sum()),
        "summary": {
            "proteins": len(cat),
            "loci": loci_count,
            "sequences": len(seq_out),
            "categories": {
                c: int(cat["category"].eq(c).sum()) for c in target_selection.CATEGORIES
            },
            "classifications": {
                k: int(v) for k, v in cat["classification"].value_counts().sort_index().items()
            },
            "sex_restriction_codes": (
                {
                    k: int(v)
                    for k, v in sex_df["sex_restriction_code"].value_counts().sort_index().items()
                }
                if not sex_df.empty
                else {}
            ),
            "sex_restriction_classes": (
                {
                    k: int(v)
                    for k, v in sex_df["sex_restriction_class"].value_counts().sort_index().items()
                }
                if not sex_df.empty
                else {}
            ),
            "cta_activation_modes": {
                k: int(v)
                for k, v in cat.loc[cat["is_cta"].astype(bool), "tumor_activation_mode"]
                .value_counts()
                .sort_index()
                .items()
            },
        },
    }
    (dog_dir / "target-selection.json").write_text(json.dumps(summary_payload, indent=2) + "\n")
    print("DONE! Summary:", json.dumps(summary_payload["summary"], indent=2), flush=True)
    return summary_payload


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scratch-dir", type=Path, default=DEFAULT_SCRATCH_DIR)
    parser.add_argument("--extra-dir", type=Path, default=DEFAULT_EXTRA_DIR)
    parser.add_argument("--dog-sc-dir", type=Path, default=DEFAULT_DOG_SC_DIR)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--normal-cache", type=Path, default=None)
    args = parser.parse_args(argv)
    build_all(args.scratch_dir, args.root, args.extra_dir, args.dog_sc_dir, args.normal_cache)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
