#!/usr/bin/env python3
# Licensed under the Apache License, Version 2.0.
"""Build the quantitative Ensembl 115 GRCm39 murine antigen catalog (#734).

Evaluates all primary-assembly protein-coding loci in Mus musculus (taxon 10090,
Ensembl 115 GRCm39 / GCA_000001635.9) through the unified 3-stage OncoRef
target-selection architecture:

1. Reference proteome & PEG grouping: 66,668 Ensembl 115 peptide translations
   collapsed into identical-sequence PEG:<sha256[:20]> groups, plus GRCm39 exon
   geometry and 31-mer cDNA paralog mapping-risk flags.
2. Multi-modal normal safety gates:
   - Adult somatic bulk & blood RNA (12 Bgee 15.2 experiments + GSE219045
     sex-stratified preclinical organ atlas, 30 somatic contexts in linear TPM;
     Vital <= 4, Protected <= 8, Manageable <= 16 hold / > 128 Unsafe, zero
     negative-IHC multipliers).
   - Donor-resolved single-cell UMI screen (Tabula Muris 10x droplet across 10
     adult Vital/Protected somatic organs, 49,746 somatic QC cells).
   - Adult normal protein assays (MGI GXD 6.27 TS28 Immunohistochemistry
     MMO:0000498 & Immunoblot MMO:0000672 across Vital/Protected organs).
   - Curated primary somatic RT-PCR counterevidence (Sarma 1999 on Trap1a/P1A).
3. Symmetric 10 x max(N, D, 1 TPM) Cancer Antigen (CA), Reproductive Antigen
   (RA), and CTA = CA & RA enrichment across 8 strain-explicit murine tumor
   cohorts (MC38, CT26, B16F10, LLC, 4T1, KP_LUAD, BMPC_PRAD, P815; 36 control
   tumor libraries) and all 16 comparative murine reproductive, accessory-gland,
   bicornuate-tract, mammary, placental, and embryonic compartments.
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
import zipfile
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from oncoref import developmental, mouse, reference_data, target_selection  # noqa: E402
from oncoref.reference_identity import ReferenceIdentity  # noqa: E402
from oncoref.species_policies import POLICY_SCHEMA_ID  # noqa: E402
from oncoref.species_synonyms import SpeciesSynonymIndex, load_species_synonyms  # noqa: E402
from oncoref.species_target_selection import (  # noqa: E402
    SpeciesScreeningSpec,
    anatomy_for_species,
    classify_sex_restriction,
    evaluate_species_catalog,
    group_reference_proteins,
)

DEFAULT_ENS_DIR = Path(
    os.environ.get("ONCOREF_MOUSE_ENS115_DIR", str(ROOT / "tmp" / "ens115_mouse"))
)
DEFAULT_INPUT_DIR = Path(
    os.environ.get("ONCOREF_MOUSE_INPUTS_DIR", str(ROOT / "tmp" / "mouse_catalog_inputs"))
)
DEFAULT_EXTRA_DIR = Path(
    os.environ.get("ONCOREF_MOUSE_EXTRA_DIR", str(DEFAULT_INPUT_DIR.parent / "mouse_153_extra"))
)
DEFAULT_INTAKE_DIR = Path(
    os.environ.get("ONCOREF_MOUSE_INTAKE_DIR", str(ROOT / "tmp" / "cohort-intake"))
)
DEFAULT_CENSUS_DIR = Path(
    os.environ.get(
        "ONCOREF_MOUSE_CENSUS_DIR",
        str(ROOT / "tmp" / "normal-atlas" / "mouse-census-2025-11-08"),
    )
)
DEFAULT_ABC_DIR = Path(
    os.environ.get(
        "ONCOREF_MOUSE_ABC_DIR",
        str(ROOT / "tmp" / "normal-atlas" / "mouse-abc"),
    )
)
DEFAULT_ORGANS_DIR = Path(
    os.environ.get(
        "ONCOREF_MOUSE_ORGANS_DIR",
        str(ROOT / "tmp" / "normal-atlas" / "mouse-organs"),
    )
)

PRIMARY_CONTIGS = frozenset({*(str(i) for i in range(1, 20)), "X", "Y", "MT"})
COMPARISON_ID = "oncoref.mouse-grcm39-tpm.2026-12-04.2"

# 24 adult somatic contexts measured across the 41,233-gene Bgee 15.2 GRCm39 universe
REQUIRED_BGEE_NORMAL_CONTEXTS = frozenset(
    {
        "adipose tissue",
        "adrenal gland",
        "blood",
        "bone",
        "bone marrow",
        "brain",
        "colon",
        "esophagus",
        "eye",
        "heart",
        "kidney",
        "liver",
        "lung",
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
    "bronchus": "vital",
    "eye": "vital",
    "heart": "vital",
    "inner ear": "vital",
    "kidney": "vital",
    "liver": "vital",
    "lung": "vital",
    "pancreas": "vital",
    "peripheral nerve": "vital",
    "pituitary gland": "vital",
    "skeletal muscle": "vital",
    "small intestine": "vital",
    "spinal cord": "vital",
    # Protected (ceiling <= 8 TPM)
    "cartilage": "protected",
    "colon": "protected",
    "esophagus": "protected",
    "lymph node": "protected",
    "parathyroid gland": "protected",
    "salivary gland": "protected",
    "skin": "protected",
    "spleen": "protected",
    "stomach": "protected",
    "tongue": "protected",
    "urinary bladder": "protected",
    # Manageable (hold > 16 TPM, Unsafe > 128 TPM)
    "adipose tissue": "manageable",
    "olfactory epithelium": "manageable",
    "thyroid gland": "manageable",
}

BGEE_ANATOMY_MAP: dict[str, tuple[str, str]] = {
    # Somatic normal ("normal")
    "brain": ("normal", "brain"),
    "cerebellum": ("normal", "brain"),
    "cerebral cortex": ("normal", "brain"),
    "frontal cortex": ("normal", "brain"),
    "Ammon's horn": ("normal", "brain"),
    "olfactory bulb": ("normal", "brain"),
    "cortical layer V": ("normal", "brain"),
    "cortical plate": ("normal", "brain"),
    "granular layer of cerebellar cortex": ("normal", "brain"),
    "retinal neural layer": ("normal", "eye"),
    "retina": ("normal", "eye"),
    "heart": ("normal", "heart"),
    "lung": ("normal", "lung"),
    "liver": ("normal", "liver"),
    "adult mammalian kidney": ("normal", "kidney"),
    "kidney": ("normal", "kidney"),
    "pancreas": ("normal", "pancreas"),
    "esophagus": ("normal", "esophagus"),
    "stomach": ("normal", "stomach"),
    "small intestine": ("normal", "small intestine"),
    "duodenum": ("normal", "small intestine"),
    "jejunum": ("normal", "small intestine"),
    "ileum": ("normal", "small intestine"),
    "colon": ("normal", "colon"),
    "sigmoid colon": ("normal", "colon"),
    "large intestine": ("normal", "colon"),
    "skeletal muscle tissue": ("normal", "skeletal muscle"),
    "limb muscle": ("normal", "skeletal muscle"),
    "muscle tissue": ("normal", "skeletal muscle"),
    "quadriceps femoris": ("normal", "skeletal muscle"),
    "bone element": ("normal", "bone"),
    "bone marrow": ("normal", "bone marrow"),
    "leukocyte": ("normal", "blood"),
    "spleen": ("normal", "spleen"),
    "urinary bladder": ("normal", "urinary bladder"),
    "submandibular gland": ("normal", "salivary gland"),
    "adrenal gland": ("normal", "adrenal gland"),
    "pituitary gland": ("normal", "pituitary gland"),
    "thyroid gland": ("normal", "thyroid gland"),
    "adipose tissue": ("normal", "adipose tissue"),
    "adipose tissue of abdominal region": ("normal", "adipose tissue"),
    "brown adipose tissue": ("normal", "adipose tissue"),
    "gonadal fat pad": ("normal", "adipose tissue"),
    "subcutaneous adipose tissue": ("normal", "adipose tissue"),
    "olfactory epithelium": ("normal", "olfactory epithelium"),
    "zone of skin": ("normal", "skin"),
    # Thymic ("thymic")
    "thymus": ("thymic", "thymus"),
    # Adult reproductive ("reproductive")
    "testis": ("reproductive", "testis"),
    "caput epididymis": ("reproductive", "epididymis"),
    "corpus epididymis": ("reproductive", "epididymis"),
    "cauda epididymis": ("reproductive", "epididymis"),
    "ovary": ("reproductive", "ovary"),
    "uterus": ("reproductive", "uterus"),
    "thoracic mammary gland": ("reproductive", "resting_mammary"),
    "placenta": ("reproductive", "placenta"),
    # Embryonic / developmental ("developmental")
    "embryo": ("developmental", "embryo"),
    "late embryo": ("developmental", "embryo"),
    "forebrain": ("developmental", "embryo"),
    "midbrain": ("developmental", "embryo"),
    "hindbrain": ("developmental", "embryo"),
    "central nervous system": ("developmental", "embryo"),
    "neural tube": ("developmental", "embryo"),
    "limb": ("developmental", "embryo"),
    "embryonic facial prominence": ("developmental", "embryo"),
    "intestine": ("developmental", "embryo"),
}

_BGEE_ANATOMY_MAP_CI: dict[str, tuple[str, str]] = {
    k.casefold(): v for k, v in BGEE_ANATOMY_MAP.items()
}

# Verified Bgee 15.2 mouse SRP181218 anatomy mislabeling (#979): six 8-week C57/BL6J
# Heart libraries (Mouse_7..12_Heart; ENA SAMN10789940/9782/9841/9831/9822/9877;
# cardiac markers Myh6 1,127-2,579 TPM, Tnnt2 4,718-7,375 TPM, Myl2 9,079-11,923 TPM,
# colonic Muc2 <= 0.5 TPM) carry author annotation "Heart" but Bgee UBERON:0001155
# ("colon"), mirroring the same upstream Bgee 15.2 SRP181218 error in dog.
BGEE_SRP181218_HEART_MISLABELED_COLON_IDS: frozenset[str] = frozenset(
    {
        "SRX5279912",  # SAMN10789940 / GSM3575298 / L16_1279_Mouse_7_Heart
        "SRX5279922",  # SAMN10789782 / GSM3575308 / L16_1272_Mouse_8_Heart
        "SRX5279929",  # SAMN10789841 / GSM3575315 / L16_1600_Mouse_9_Heart
        "SRX5279939",  # SAMN10789831 / GSM3575325 / L16_1428_Mouse_10_Heart
        "SRX5279948",  # SAMN10789822 / GSM3575334 / L16_1230_Mouse_11_Heart
        "SRX5279958",  # SAMN10789877 / GSM3575344 / L16_1379_Mouse_12_Heart
    }
)


def resolve_bgee_library_anatomy(
    experiment_id: str,
    library_id: str,
    anatomical_entity_name: str,
    author_annotation: str = "",
) -> str:
    """Resolve Bgee 15.2 library anatomy with verified corrections and conflict checks (#979).

    Parameters
    ----------
    experiment_id : str
        Bgee / SRA study identifier (e.g. ``"SRP181218"``).
    library_id : str
        SRA experiment accession (e.g. ``"SRX5279912"``).
    anatomical_entity_name : str
        Bgee ``Anatomical entity name`` field.
    author_annotation : str, optional
        Bgee ``Anatomical entity author annotation`` field from the primary submission.

    Returns
    -------
    str
        Reconciled anatomical entity name for routing via :data:`BGEE_ANATOMY_MAP`.
    """
    exp = str(experiment_id).strip().strip('"')
    lid = str(library_id).strip().strip('"')
    anat = str(anatomical_entity_name).strip().strip('"')
    author = str(author_annotation or "").strip().strip('"')
    author_cf = author.casefold()

    if (
        exp == "SRP181218"
        and lid in BGEE_SRP181218_HEART_MISLABELED_COLON_IDS
        and anat == "colon"
        and author_cf == "heart"
    ):
        return "heart"

    mapped_anat = BGEE_ANATOMY_MAP.get(anat)
    mapped_author = _BGEE_ANATOMY_MAP_CI.get(author_cf)
    if mapped_anat is not None and mapped_author is not None and mapped_anat != mapped_author:
        raise ValueError(
            f"Unreconciled Bgee anatomy conflict in {exp}/{lid}: "
            f"Bgee anatomical entity {anat!r} (-> {mapped_anat}) contradicts "
            f"author annotation {author!r} (-> {mapped_author})"
        )
    return anat


def select_bgee_experiment_libraries(
    exp_meta: pd.DataFrame,
    experiment_id: str,
) -> dict[str, tuple[str, str, str]]:
    """Select eligible adult/developmental Bgee libraries with reconciled organ routing."""
    keep_libs: dict[str, tuple[str, str, str]] = {}
    has_author = "Anatomical entity author annotation" in exp_meta.columns
    for _, mrow in exp_meta.iterrows():
        lid = str(mrow["Library ID"]).strip().strip('"')
        anat = str(mrow["Anatomical entity name"]).strip().strip('"')
        author = str(mrow["Anatomical entity author annotation"]) if has_author else ""
        st = str(mrow["Stage name"]).strip().strip('"')
        reconciled_anat = resolve_bgee_library_anatomy(experiment_id, lid, anat, author)
        mapped = BGEE_ANATOMY_MAP.get(reconciled_anat)
        if mapped is None:
            continue
        scope, target_ctx = mapped
        if not _is_adult_healthy_bgee_stage(st, scope):
            continue
        keep_libs[lid] = (scope, target_ctx, st)
    return keep_libs


GSE219045_COL_MAP: dict[str, tuple[str, str]] = {
    "Adipose_Brown": ("normal", "adipose tissue"),
    "Adipose_Visceral": ("normal", "adipose tissue"),
    "Adipose_Subcutaneous": ("normal", "adipose tissue"),
    "AdrenalGland": ("normal", "adrenal gland"),
    "Aorta": ("normal", "blood vessel"),
    "CaudalVenaCava": ("normal", "blood vessel"),
    "Bladder": ("normal", "urinary bladder"),
    "BoneMarrow": ("normal", "bone marrow"),
    "Brain_Cerebellum": ("normal", "brain"),
    "Cerebellum": ("normal", "brain"),
    "Brain_Cortex": ("normal", "brain"),
    "Cortex": ("normal", "brain"),
    "Brain_FrontalCortex": ("normal", "brain"),
    "Brain_Frontal_Cortex": ("normal", "brain"),
    "Brain_Medulla": ("normal", "brain"),
    "Brain_Spinal_Cord": ("normal", "spinal cord"),
    "Cecum": ("normal", "colon"),
    "Colon": ("normal", "colon"),
    "Duodenum": ("normal", "small intestine"),
    "Ileum": ("normal", "small intestine"),
    "Jejunum": ("normal", "small intestine"),
    "Esophagus": ("normal", "esophagus"),
    "Eye": ("normal", "eye"),
    "Heart": ("normal", "heart"),
    "Kidney": ("normal", "kidney"),
    "Liver": ("normal", "liver"),
    "Lung": ("normal", "lung"),
    "MesentericLymphNode": ("normal", "lymph node"),
    "Pancreas": ("normal", "pancreas"),
    "Parathyroid": ("normal", "parathyroid gland"),
    "PituitaryGland": ("normal", "pituitary gland"),
    "SalivaryGland": ("normal", "salivary gland"),
    "SciaticNerve": ("normal", "peripheral nerve"),
    "SkeletalMuscle": ("normal", "skeletal muscle"),
    "Skin": ("normal", "skin"),
    "Spleen": ("normal", "spleen"),
    "Stomach": ("normal", "stomach"),
    "ThyroidGland": ("normal", "thyroid gland"),
    "Tongue": ("normal", "tongue"),
    "WholeBlood": ("normal", "blood"),
    "Thymus": ("thymic", "thymus"),
    "Testis": ("reproductive", "testis"),
    "Epididymis": ("reproductive", "epididymis"),
    "Prostate": ("reproductive", "prostate"),
    "Ovary": ("reproductive", "ovary"),
    "Uterus": ("reproductive", "uterus"),
    "Cervix": ("reproductive", "cervix"),
    "Vagina": ("reproductive", "vagina"),
    "MammaryTissue": ("reproductive", "resting_mammary"),
}

GXD_ORGAN_MAP: dict[str, str] = {
    "brain": "brain",
    "cerebellum": "brain",
    "cerebral cortex": "brain",
    "hippocampus": "brain",
    "olfactory lobe": "brain",
    "brainstem": "brain",
    "hypothalamus": "brain",
    "midbrain": "brain",
    "corpus striatum": "brain",
    "spinal cord": "spinal cord",
    "peripheral nervous system": "peripheral nerve",
    "sciatic nerve": "peripheral nerve",
    "eye": "eye",
    "retina": "eye",
    "inner ear": "inner ear",
    "cochlea": "inner ear",
    "heart": "heart",
    "aorta": "blood vessel",
    "lung": "lung",
    "trachea": "bronchus",
    "liver": "liver",
    "metanephros": "kidney",
    "renal cortex": "kidney",
    "kidney": "kidney",
    "pancreas": "pancreas",
    "esophagus": "esophagus",
    "stomach": "stomach",
    "small intestine": "small intestine",
    "duodenum": "small intestine",
    "jejunum": "small intestine",
    "ileum": "small intestine",
    "large intestine": "colon",
    "colon": "colon",
    "skeletal muscle": "skeletal muscle",
    "bone": "bone",
    "bone marrow": "bone marrow",
    "cartilage": "cartilage",
    "spleen": "spleen",
    "lymph node": "lymph node",
    "bladder": "urinary bladder",
    "urinary bladder": "urinary bladder",
    "submandibular gland": "salivary gland",
    "salivary gland": "salivary gland",
    "tongue": "tongue",
    "adrenal gland": "adrenal gland",
    "pituitary gland": "pituitary gland",
    "parathyroid gland": "parathyroid gland",
    "skin": "skin",
}

TM_TISSUE_MAP: dict[str, tuple[str, str]] = {
    "Heart_and_Aorta": ("heart", "vital"),
    "Kidney": ("kidney", "vital"),
    "Liver": ("liver", "vital"),
    "Lung": ("lung", "vital"),
    "Limb_Muscle": ("skeletal muscle", "vital"),
    "Marrow": ("bone marrow", "vital"),
    "Trachea": ("bronchus", "vital"),
    "Bladder": ("urinary bladder", "protected"),
    "Spleen": ("spleen", "protected"),
    "Tongue": ("tongue", "protected"),
}

HAIR_FOLLICLE_KERATINS = frozenset(
    {
        *(f"Krt{i}" for i in range(25, 41)),
        *(f"Krt{i}" for i in range(71, 87)),
    }
)
DENTAL_HOME_SYMBOLS = frozenset(
    {"Amelx", "Ambn", "Enam", "Dspp", "Mmp20", "Klk4", "Odaph", "Odam", "Amtn"}
)
TASTE_HOME_SYMBOLS = frozenset({"Otop1"})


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


def load_ensembl115_mouse_reference(
    ens_dir: Path,
) -> tuple[
    ReferenceIdentity,
    pd.DataFrame,
    pd.DataFrame,
    dict[str, int],
    dict[str, str],
    pd.DataFrame,
    list[dict],
]:
    """Verify Ensembl 115 GRCm39 files and build PEGs, exon lengths, and mapping risk."""
    reg = mouse.references.registered_references()[0]
    ref = ReferenceIdentity.from_dict(reg["identity"])
    role_files = {
        "gtf": ens_dir / "Mus_musculus.GRCm39.115.gtf.gz",
        "protein": ens_dir / "Mus_musculus.GRCm39.pep.all.fa.gz",
        "rna": ens_dir / "Mus_musculus.GRCm39.cdna.all.fa.gz",
        "ncrna": ens_dir / "Mus_musculus.GRCm39.ncrna.fa.gz",
    }
    source_rows = []
    for role, path in role_files.items():
        digest = _sha256(path)
        expected = ref.content_provenance[role]
        if digest != expected:
            raise ValueError(f"Ensembl 115 mouse {role} SHA-256 mismatch: {digest} != {expected}")
        source_rows.append(
            {
                "source_id": f"ensembl115-{role}",
                "pillar": "reference_proteome",
                "filename": path.name,
                "unit": "sequence/annotation",
                "strain": "C57BL/6J (GRCm39)",
                "bytes": path.stat().st_size,
                "sha256": digest,
            }
        )

    # 1. Parse GTF for primary-contig protein_coding genes, symbols, strand, and exon intervals
    gene_Attr_re = re.compile(r'(\w+)\s+"([^"]+)"')
    gene_meta: dict[str, tuple[str, str, str]] = {}  # gid -> (chrom, strand, symbol)
    exons_by_gene: dict[str, list[tuple[int, int]]] = defaultdict(list)

    with gzip.open(role_files["gtf"], "rt", encoding="utf-8") as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            chrom, _src, feat, start_s, end_s, _score, strand, _frame, attrs_s = parts
            if chrom not in PRIMARY_CONTIGS or feat not in ("gene", "exon"):
                continue
            attrs = dict(gene_Attr_re.findall(attrs_s))
            gid = attrs.get("gene_id", "").split(".")[0]
            if not gid:
                continue
            if feat == "gene":
                if attrs.get("gene_biotype") == "protein_coding":
                    gene_meta[gid] = (chrom, strand, attrs.get("gene_name") or gid)
            elif feat == "exon":
                exons_by_gene[gid].append((int(start_s), int(end_s)))

    exonic_bp: dict[str, int] = {}
    merged_exons: dict[str, list[tuple[int, int]]] = {}
    for gid, ivs in exons_by_gene.items():
        m = _merge_intervals(ivs)
        merged_exons[gid] = m
        exonic_bp[gid] = sum(e - s + 1 for s, e in m)

    # Same-strand coding-exon overlap check across primary contigs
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

    # 2. Parse pep.all.fa.gz
    pep_records: list[dict] = []
    seen_coding_genes: set[str] = set()

    def _flush_pep(hdr: str, seq_parts: list[str]) -> None:
        if not hdr:
            return
        seq = "".join(seq_parts).strip()
        tokens = hdr[1:].split()
        pid = tokens[0]
        kv = {}
        for tok in tokens[1:]:
            if ":" in tok:
                k, v = tok.split(":", 1)
                kv[k] = v
        loc_parts = tokens[2].split(":") if len(tokens) > 2 else []
        chrom = loc_parts[2] if len(loc_parts) >= 3 else ""
        if chrom not in PRIMARY_CONTIGS:
            return
        gid = kv.get("gene", "").split(".")[0]
        tid = kv.get("transcript", "").split(".")[0]
        g_biotype = kv.get("gene_biotype", "")
        t_biotype = kv.get("transcript_biotype", "protein_coding")
        if g_biotype != "protein_coding" and gid not in gene_meta:
            return
        sym = kv.get("gene_symbol") or gene_meta.get(gid, ("", "", gid))[2]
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
    with gzip.open(role_files["protein"], "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                _flush_pep(cur_hdr, cur_parts)
                cur_hdr = line.rstrip("\n")
                cur_parts = []
            else:
                cur_parts.append(line.strip())
    _flush_pep(cur_hdr, cur_parts)

    for gid, (_chrom, _strand, sym) in sorted(gene_meta.items()):
        if gid not in seen_coding_genes:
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

    groups_df, seq_df = group_reference_proteins(pep_records, species="mouse", reference=ref)
    symbol_by_gene = {gid: meta[2] for gid, meta in gene_meta.items()}
    for r in pep_records:
        symbol_by_gene.setdefault(r["gene_id"], r["symbol"])

    # Assign unmeasured murine home tissues (hair follicle, dental pulp, taste bud)
    home_by_entity: dict[str, str] = {}
    for row in groups_df.itertuples(index=False):
        gids = json.loads(row.member_gene_ids)
        syms = [symbol_by_gene.get(g, "") for g in gids]
        homes: list[str] = []
        for sym in syms:
            if sym.startswith("Krtap") or sym in HAIR_FOLLICLE_KERATINS:
                homes.append("hair follicle")
            elif sym in DENTAL_HOME_SYMBOLS:
                homes.append("dental pulp")
            elif sym.startswith(("Tas1r", "Tas2r")) or sym in TASTE_HOME_SYMBOLS:
                homes.append("taste bud")
            elif sym.startswith(("Olfr", "Vmn1r", "Vmn2r")) or re.match(
                r"^(?:Or\d+[a-z]+\d+|Taar\d+[a-z]*)$", sym, re.IGNORECASE
            ):
                homes.append("olfactory epithelium")
        if homes:
            home_by_entity[row.entity_id] = "; ".join(dict.fromkeys(homes))
    groups_df["home_tissue"] = groups_df["entity_id"].map(home_by_entity).fillna("")
    groups_df["published_nomination"] = groups_df["member_gene_ids"].map(
        lambda s: "ENSMUSG00000051257" in json.loads(s)
    )

    # 3. Compute 31-mer cDNA paralog ambiguity across distinct PEGs (cached by Ensembl provenance SHA-256)
    cache_key = hashlib.sha256(
        json.dumps(dict(ref.content_provenance), sort_keys=True).encode("utf-8")
    ).hexdigest()[:16]
    risk_cache = ens_dir / f".mapping-risk-{cache_key}.csv.gz"
    if risk_cache.is_file():
        mapping_risk_df = pd.read_csv(risk_cache)
        return ref, groups_df, seq_df, exonic_bp, symbol_by_gene, mapping_risk_df, source_rows

    gene_to_entity = {
        g: r.entity_id
        for r in groups_df.itertuples(index=False)
        for g in json.loads(r.member_gene_ids)
    }
    kmer_owners: dict[bytes, str] = {}
    ambig_kmer_counts: dict[str, int] = defaultdict(int)
    total_kmer_counts: dict[str, int] = defaultdict(int)

    # Two-pass phase-invariant 31-mer paralog check across all Ensembl 115 cDNA + ncRNA transcripts:
    # 1) Sample probe 31-mers (step=4) across protein-coding transcripts per PEG.
    # 2) Scan EVERY transcript in cdna.all.fa.gz + ncrna.fa.gz at step=1 (every base offset)
    #    so out-of-phase 5'-UTR shifts and processed pseudogenes/ncRNAs are caught identically.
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

    with gzip.open(role_files["rna"], "rt", encoding="utf-8") as fh:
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

    for role_key in ("rna", "ncrna"):
        tx_path = role_files.get(role_key)
        if tx_path is None or not tx_path.exists():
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

    for gid, seen_for_gene in probe_by_gene.items():
        total_kmer_counts[gid] = len(seen_for_gene)
        ambig_kmer_counts[gid] = sum(1 for km_b in seen_for_gene if kmer_owners.get(km_b) == MULTI)

    risk_rows = []
    for gid in sorted(gene_to_entity):
        tot = total_kmer_counts.get(gid, 0)
        shared_frac = (ambig_kmer_counts.get(gid, 0) / tot) if tot > 0 else 0.0
        has_overlap = gid in same_strand_overlap_genes
        risk_rows.append(
            {
                "gene_id": gid,
                "shared_kmer_fraction": round(shared_frac, 4),
                "same_strand_host_overlap": has_overlap,
                "mapping_risk": bool(has_overlap or shared_frac >= 0.05),
            }
        )
    mapping_risk_df = pd.DataFrame(risk_rows)
    mapping_risk_df.to_csv(risk_cache, index=False)
    return ref, groups_df, seq_df, exonic_bp, symbol_by_gene, mapping_risk_df, source_rows


def build_mgi_crosswalks(
    input_dir: Path, coding_genes: set[str], symbol_by_gene: dict[str, str]
) -> tuple[dict[str, list[str]], dict[str, str], dict[str, str]]:
    """Build MGI->ENSMUSG, unique Entrez->ENSMUSG, and unique Symbol->ENSMUSG crosswalks."""
    mgi_to_ens: dict[str, list[str]] = defaultdict(list)
    with (input_dir / "MRK_ENSEMBL.rpt").open(encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 6:
                continue
            mgi_id = parts[0].strip()
            ens_gid = parts[5].strip().split(".")[0]
            if (
                mgi_id.startswith("MGI:")
                and ens_gid in coding_genes
                and ens_gid not in mgi_to_ens[mgi_id]
            ):
                mgi_to_ens[mgi_id].append(ens_gid)

    entrez_candidates: dict[str, set[str]] = defaultdict(set)
    sym_candidates: dict[str, set[str]] = defaultdict(set)
    for gid, sym in symbol_by_gene.items():
        if gid in coding_genes and sym:
            sym_candidates[sym].add(gid)

    with (input_dir / "MGI_EntrezGene.rpt").open(encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            mgi_id = parts[0].strip()
            sym = parts[1].strip()
            status = parts[2].strip()
            entrez = parts[8].strip()
            ens_list = mgi_to_ens.get(mgi_id, [])
            if len(ens_list) != 1:
                continue
            ens_gid = ens_list[0]
            if entrez and entrez.isdigit():
                entrez_candidates[entrez].add(ens_gid)
            if status == "O" and sym and sym not in sym_candidates:
                sym_candidates[sym].add(ens_gid)

    entrez_to_ens = {k: next(iter(v)) for k, v in entrez_candidates.items() if len(v) == 1}
    sym_to_ens = {k: next(iter(v)) for k, v in sym_candidates.items() if len(v) == 1}
    # Fold in shipped sequence-anchored protein/gene synonyms (mm9/mm10 exact-sequence + unambiguous MGI history)
    # without ever overriding canonical official symbols or un-quarantining ambiguous symbols.
    try:
        from oncoref.species_synonyms import load_species_synonyms

        syn_idx = load_species_synonyms("mouse")
        for sym, (gid, _tier) in syn_idx.symbol_exact_map.items():
            if gid in coding_genes and sym not in sym_to_ens:
                sym_to_ens[sym] = gid
        for ez, (gid, _tier) in syn_idx.entrez_map.items():
            if gid in coding_genes and ez not in entrez_to_ens:
                entrez_to_ens[ez] = gid
    except FileNotFoundError:
        pass
    return dict(mgi_to_ens), entrez_to_ens, sym_to_ens


def _counts_to_tpm(counts: pd.DataFrame, lengths_bp: pd.Series) -> pd.DataFrame:
    valid_len = lengths_bp.reindex(counts.index)
    keep = valid_len.notna() & valid_len.gt(0)
    sub = counts.loc[keep].astype(float)
    kb = valid_len.loc[keep].astype(float) / 1000.0
    rpk = sub.div(kb, axis=0)
    denom = rpk.sum(axis=0).replace(0.0, np.nan)
    return rpk.div(denom, axis=1) * 1e6


def _fpkm_to_tpm(fpkm: pd.DataFrame) -> pd.DataFrame:
    sub = fpkm.astype(float).clip(lower=0.0)
    denom = sub.sum(axis=0).replace(0.0, np.nan)
    return sub.div(denom, axis=1) * 1e6


def _project_peg_matrix(gene_tpm: pd.DataFrame, groups_df: pd.DataFrame) -> pd.DataFrame:
    """Sum complete member-gene linear TPM per PEG within each library."""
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


def _is_adult_healthy_bgee_stage(stage_name: str, scope: str) -> bool:
    s = str(stage_name).lower()
    if scope == "developmental":
        return any(k in s for k in ("theiler", "neurula", "embryo", "gastrula"))
    if any(bad in s for bad in ("theiler", "neurula", "embryo", "neonate")):
        return False
    # Exclude pre-adult neonatal/juvenile stages (<=4 weeks) using word boundaries so "12-week" stays adult!
    if re.search(r"(?:\b4-6 days\b|\b[1-4]-week\b)", s):
        return False
    # Exclude senescent >15-month libraries so healthy adult baseline reflects prime/mature adult physiology
    return not bool(re.search(r"\b(?:18|21|24|27)-month\b", s))


def _mouse_olfr_gene_ids(symbol_by_gene: dict[str, str]) -> set[str]:
    return {
        gid
        for gid, sym in symbol_by_gene.items()
        if sym.startswith("Olfr") or re.match(r"^Or\d+[a-z]+\d+", sym, re.IGNORECASE)
    }


def _olfr_share_ge5(gene_tpm: pd.DataFrame, olfr_gids: set[str]) -> pd.Series:
    olfr_sub = gene_tpm.loc[gene_tpm.index.isin(olfr_gids)]
    if len(olfr_sub) < 200:
        # Never pass gDNA QC vacuously when fewer than 200 Olfr/Or genes are measured.
        return pd.Series(np.nan, index=gene_tpm.columns, dtype=float)
    return (olfr_sub >= 5.0).mean(axis=0)


def _olfr_share_ge2(gene_tpm: pd.DataFrame, olfr_gids: set[str]) -> pd.Series:
    olfr_sub = gene_tpm.loc[gene_tpm.index.isin(olfr_gids)]
    if len(olfr_sub) < 200:
        return pd.Series(np.nan, index=gene_tpm.columns, dtype=float)
    return (olfr_sub >= 2.0).mean(axis=0)


def _passes_olfr_qc(
    olfr_share: pd.Series,
    col: str,
    max_share: float = 0.025,
    olfr_share_ge2: pd.Series | None = None,
    max_share_ge2: float = 0.05,
) -> bool:
    val = olfr_share.get(col, np.nan)
    if not (pd.notna(val) and float(val) <= max_share):
        return False
    if olfr_share_ge2 is not None:
        v2 = olfr_share_ge2.get(col, np.nan)
        if not (pd.notna(v2) and float(v2) <= max_share_ge2):
            return False
    return True


def load_bgee_and_normal_panels(
    input_dir: Path,
    extra_dir: Path,
    groups_df: pd.DataFrame,
    exonic_bp: dict[str, int],
    symbol_by_gene: dict[str, str],
    entrez_to_ens: dict[str, str],
    sym_to_ens: dict[str, str],
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict[str, set[str]], list[dict]]:
    """Aggregate normal somatic N, thymic, and all 16 reproductive/developmental compartments."""
    olfr_gids = _mouse_olfr_gene_ids(symbol_by_gene)
    source_rows = []
    lib_tar = input_dir / "Mus_musculus_RNA-Seq_experiments_libraries.tar.gz"
    source_rows.append(
        {
            "source_id": "bgee-15.2-metadata",
            "pillar": "healthy_baseline_rna",
            "filename": lib_tar.name,
            "unit": "metadata",
            "strain": "multi-strain (explicit per library)",
            "bytes": lib_tar.stat().st_size,
            "sha256": _sha256(lib_tar),
        }
    )
    with tarfile.open(lib_tar) as tf:
        libs_meta = pd.read_csv(tf.extractfile("Mus_musculus_RNA-Seq_libraries.tsv"), sep="\t")
    for _col in (
        "Library ID",
        "Experiment ID",
        "Anatomical entity name",
        "Anatomical entity author annotation",
        "Stage name",
        "Sex",
        "Strain",
    ):
        if _col in libs_meta.columns:
            libs_meta[_col] = libs_meta[_col].fillna("").astype(str).str.strip('"')
    lib_info = libs_meta.set_index("Library ID")[
        ["Experiment ID", "Anatomical entity name", "Stage name", "Sex", "Strain"]
    ].to_dict("index")

    bgee_exps = [
        "SRP013027",
        "SRP199494",
        "SRP181218",
        "GSE41637",
        "SRP262332",
        # Note: SRP162729 ("Gene expression in day 4 pregnant uterus") is excluded from non-pregnant adult uterus.
        "GSE43520",
        "DRP003810",
        "ERP002178",
        "SRP007655",
        "SRP074355",
        "ERP104395",
    ]

    # Collect per-organ somatic PEG matrices (library columns) and reproductive/embryo PEG matrices
    somatic_peg_cols: dict[str, dict[str, pd.Series]] = defaultdict(dict)
    thymic_peg_cols: dict[str, pd.Series] = {}
    repro_records: list[tuple[str, str, str, str, str, pd.Series]] = []
    # tuple: (source_id, sample_id, donor_id, scope, compartment, peg_series)

    for exp in bgee_exps:
        fpath = input_dir / f"Mus_musculus_RNA-Seq_read_counts_TPM_{exp}.tsv.gz"
        source_rows.append(
            {
                "source_id": f"bgee-{exp.lower()}",
                "pillar": "healthy_baseline_rna"
                if exp != "DRP003810"
                else "reproductive_and_developmental_rna",
                "filename": fpath.name,
                "unit": "TPM",
                "strain": "recorded per library",
                "bytes": fpath.stat().st_size,
                "sha256": _sha256(fpath),
            }
        )
        exp_meta = libs_meta[libs_meta["Experiment ID"] == exp]
        keep_libs = select_bgee_experiment_libraries(exp_meta, exp)
        if not keep_libs:
            continue

        chunks = []
        for chunk in pd.read_csv(
            fpath,
            sep="\t",
            usecols=["Library ID", "Gene ID", "TPM"],
            dtype={"Library ID": str, "Gene ID": str, "TPM": float},
            chunksize=2_000_000,
        ):
            chunk["Library ID"] = chunk["Library ID"].str.strip('"')
            sub_chunk = chunk[chunk["Library ID"].isin(keep_libs)].copy()
            if not sub_chunk.empty:
                sub_chunk["Gene ID"] = sub_chunk["Gene ID"].str.strip('"').str.split(".").str[0]
                chunks.append(sub_chunk)
        if not chunks:
            continue

        sub = pd.concat(chunks, ignore_index=True)
        piv = sub.pivot(index="Gene ID", columns="Library ID", values="TPM")
        olfr_sh = _olfr_share_ge5(piv, olfr_gids)
        olfr_sh2 = _olfr_share_ge2(piv, olfr_gids)
        qc_keep_cols = [
            lid
            for lid, (_sc, t_ctx, _st) in keep_libs.items()
            if lid in piv.columns
            and (
                t_ctx in {"olfactory epithelium", "testis"}
                or _passes_olfr_qc(olfr_sh, lid, olfr_share_ge2=olfr_sh2)
            )
        ]
        if not qc_keep_cols:
            continue
        peg_mat = _project_peg_matrix(piv[qc_keep_cols], groups_df)

        for lid in qc_keep_cols:
            scope, target_ctx, st = keep_libs[lid]
            col = peg_mat[lid]
            info = lib_info.get(lid, {})
            strain = str(info.get("Strain") or "mouse").strip('"')
            sex = str(info.get("Sex") or "na").strip('"')
            donor_key = f"bgee:{exp}:{strain}:{sex}:{st}:{lid}"
            if scope == "normal":
                somatic_peg_cols[target_ctx][donor_key] = col
            elif scope == "thymic":
                thymic_peg_cols[donor_key] = col
            elif scope in ("reproductive", "developmental"):
                repro_records.append(
                    (f"bgee-{exp.lower()}", lid, donor_key, scope, target_ctx, col)
                )

    # 2. GSE219045_Mouse_FPKM_table_Mar22.xlsx is QUARANTINED (2026-12-03 organ-column swap audit):
    # Over 15 of 85 organ columns in the published GEO Excel table carry scrambled organ headers
    # (e.g. Mouse_Female_Esophagus is Testis [Prm2=10,113, Akap4=1,095, Mael=1,048 TPM], wiping out
    # 598 genuine mouse testis/germline genes; Mouse_Female_Duodenum is Seminal Vesicle [Sbp=42,784];
    # Mouse_Male_Testis and Mouse_Male_Prostate are Colon [Muc2=19,389]; Mouse_Female_Cecum is Ovary;
    # Mouse_Male_Skin is Stomach; Mouse_Female_MammaryTissue is Skeletal Muscle). All 24 required
    # somatic organs and 16 reproductive compartments remain 100% covered natively by Bgee 15.2 plus
    # dedicated per-compartment GEO cohorts below.

    # Note: GSE322844 ("Control_FPKM" / "DEN_FPKM") is excluded because its GEO tables contain
    # DESeq2 size-factor normalized counts (not FPKM) and only 77/106 measured Olfr genes (<200
    # gDNA QC floor); adult WT mouse liver is already cleanly covered natively by Bgee 15.2.

    # 3. Supplementary accessory reproductive & lactating mammary datasets (completing all 16 mouse compartments!)
    exonic_series = pd.Series(exonic_bp, dtype=float)
    sym_universe = pd.Index(sorted(set(sym_to_ens.values())), name="_gid")
    entrez_universe = pd.Index(sorted(set(entrez_to_ens.values())), name="_gid")

    # 3a. GSE295398 WT FVB/N ventral prostate (linear TPM via Entrez)
    p295 = input_dir / "GSE295398_TPM_all_samples.csv.gz"
    source_rows.append(
        {
            "source_id": "gse295398-prostate",
            "pillar": "reproductive_and_developmental_rna",
            "filename": p295.name,
            "unit": "TPM",
            "strain": "FVB/N wild type",
            "bytes": p295.stat().st_size,
            "sha256": _sha256(p295),
        }
    )
    df295 = pd.read_csv(p295)
    df295["_entrez"] = df295["Identifier"].astype(str).str.extract(r"list_uids=(\d+)")[0]
    df295["_gid"] = df295["_entrez"].map(entrez_to_ens)
    df295 = df295.dropna(subset=["_gid"]).drop_duplicates("_gid").set_index("_gid")
    peg295 = _project_peg_matrix(df295[["WT1", "WT2", "WT3", "WT4"]].astype(float), groups_df)
    for c in ("WT1", "WT2", "WT3", "WT4"):
        repro_records.append(
            ("gse295398-prostate", c, f"gse295398:{c}", "reproductive", "prostate", peg295[c])
        )

    # 3b. GSE287166 WT FVB anterior prostate (coagulating_gland) & ventral prostate
    # Authors dropped all-zero symbol rows prior to GEO deposit; restore 0.0 across the mapped symbol universe.
    p287 = input_dir / "GSE287166_NormalizedCounts.csv.gz"
    source_rows.append(
        {
            "source_id": "gse287166-anterior-prostate",
            "pillar": "reproductive_and_developmental_rna",
            "filename": p287.name,
            "unit": "TPM (from length-normalized counts)",
            "strain": "FVB wild type",
            "bytes": p287.stat().st_size,
            "sha256": _sha256(p287),
        }
    )
    df287 = pd.read_csv(p287, index_col=0)
    df287["_gid"] = df287.index.astype(str).map(sym_to_ens)
    df287 = (
        df287.dropna(subset=["_gid"])
        .groupby("_gid", sort=False)[["FVB1A", "FVB2A", "FVB3A", "FVB1V", "FVB2V", "FVB3V"]]
        .sum()
    )
    cnt287 = df287.reindex(sym_universe, fill_value=0.0)
    tpm287 = _counts_to_tpm(cnt287, exonic_series)
    peg287 = _project_peg_matrix(tpm287, groups_df)
    for c in ("FVB1A", "FVB2A", "FVB3A"):
        repro_records.append(
            (
                "gse287166-anterior-prostate",
                c,
                f"gse287166:{c}",
                "reproductive",
                "coagulating_gland",
                peg287[c],
            )
        )
    for c in ("FVB1V", "FVB2V", "FVB3V"):
        repro_records.append(
            (
                "gse287166-anterior-prostate",
                c,
                f"gse287166:{c}",
                "reproductive",
                "prostate",
                peg287[c],
            )
        )

    # 3c. GSE256440 healthy WT adult mouse seminal vesicle (3-mo & 13-mo; excludes 21-mo senescent;
    # replaces tumor-adjacent Trim28+/D9 mutant GSE263021; native ENSMUSG integer raw counts -> TPM)
    p256 = input_dir / "GSE256440_Count_SV_9Samples_reads_counts.xlsx"
    source_rows.append(
        {
            "source_id": "gse256440-seminal-vesicle",
            "pillar": "reproductive_and_developmental_rna",
            "filename": p256.name,
            "unit": "TPM (from native ENSMUSG raw counts)",
            "strain": "C57BL/6 WT adult seminal vesicle (3-mo & 13-mo, n=6)",
            "bytes": p256.stat().st_size,
            "sha256": _sha256(p256),
        }
    )
    df256 = pd.read_excel(p256, engine="openpyxl")
    df256["AccID"] = df256["AccID"].astype(str).str.split(".").str[0]
    df256 = df256.drop_duplicates("AccID").set_index("AccID")
    sv_cols = ["3-mo1", "3-mo2", "3-mo3", "13-mo1", "13-mo2", "13-mo3"]
    tpm256 = _counts_to_tpm(df256[sv_cols].astype(float), exonic_series)
    olfr256_5 = _olfr_share_ge5(tpm256, olfr_gids)
    olfr256_2 = _olfr_share_ge2(tpm256, olfr_gids)
    qc_sv = [c for c in sv_cols if _passes_olfr_qc(olfr256_5, c, olfr_share_ge2=olfr256_2)]
    peg256 = _project_peg_matrix(tpm256[qc_sv], groups_df)
    for c in qc_sv:
        repro_records.append(
            (
                "gse256440-seminal-vesicle",
                c,
                f"gse256440:{c}",
                "reproductive",
                "seminal vesicle",
                peg256[c],
            )
        )

    # 3d. GSE324827 WT Pgrflox/flox oviduct (fallopian tube)
    # Authors dropped all-zero symbol rows prior to GEO deposit; restore 0.0 across the mapped symbol universe.
    p324 = input_dir / "GSE324827_MyoPgrdd_RNAseq_RawCounts.csv.gz"
    source_rows.append(
        {
            "source_id": "gse324827-oviduct",
            "pillar": "reproductive_and_developmental_rna",
            "filename": p324.name,
            "unit": "TPM (from raw counts)",
            "strain": "C57BL/6 Pgrflox/flox WT control",
            "bytes": p324.stat().st_size,
            "sha256": _sha256(p324),
        }
    )
    df324 = pd.read_csv(p324)
    df324["_gid"] = df324["Gene Symbol"].astype(str).map(sym_to_ens)
    df324 = (
        df324.dropna(subset=["_gid"])
        .groupby("_gid", sort=False)[["PgrFlox1", "PgrFlox2", "PgrFlox3"]]
        .sum()
    )
    cnt324 = df324.reindex(exonic_series.index, fill_value=0.0)
    tpm324 = _counts_to_tpm(cnt324, exonic_series)
    peg324 = _project_peg_matrix(tpm324, groups_df)
    for c in ("PgrFlox1", "PgrFlox2", "PgrFlox3"):
        repro_records.append(
            ("gse324827-oviduct", c, f"gse324827:{c}", "reproductive", "fallopian tube", peg324[c])
        )

    # 3e. GSE198799 untreated WT uterine horn (native ENSMUSG)
    p198 = input_dir / "GSE198799_countTable.txt.gz"
    source_rows.append(
        {
            "source_id": "gse198799-uterine-horn",
            "pillar": "reproductive_and_developmental_rna",
            "filename": p198.name,
            "unit": "TPM (from native ENSMUSG counts)",
            "strain": "C3H untreated wild type",
            "bytes": p198.stat().st_size,
            "sha256": _sha256(p198),
        }
    )
    df198 = pd.read_csv(p198, sep="\t")
    df198["gene"] = df198["gene"].astype(str).str.split(".").str[0]
    df198 = df198.drop_duplicates("gene").set_index("gene")
    uh_cols = ["G_62_2L", "H_62_2R", "M_61_5L", "N_61_5R", "O_46L3L", "P_46L3R"]
    tpm198 = _counts_to_tpm(df198[uh_cols], exonic_series)
    olfr198 = _olfr_share_ge5(tpm198, olfr_gids)
    olfr198_2 = _olfr_share_ge2(tpm198, olfr_gids)
    uh_qc = [c for c in uh_cols if _passes_olfr_qc(olfr198, c, olfr_share_ge2=olfr198_2)]
    peg198 = _project_peg_matrix(tpm198[uh_qc], groups_df)
    # In Mus musculus the non-pregnant adult uterus is a duplex pair of uterine horns;
    # use uninjured non-pregnant GSE198799 for both "uterine_horn" and whole "uterus"
    # (replacing day-4 pregnant Bgee SRP162729).
    for c in uh_qc:
        for comp_name in ("uterine_horn", "uterus"):
            repro_records.append(
                (
                    "gse198799-uterine-horn",
                    c,
                    f"gse198799:{c}",
                    "reproductive",
                    comp_name,
                    peg198[c],
                )
            )

    # 3f. GSE223136 WT C57BL/6 estrous endometrium (native ENSMUSG + Length)
    p223 = input_dir / "GSE223136_counts2.tsv.gz"
    source_rows.append(
        {
            "source_id": "gse223136-endometrium",
            "pillar": "reproductive_and_developmental_rna",
            "filename": p223.name,
            "unit": "TPM (from native ENSMUSG featureCounts)",
            "strain": "C57BL/6 wild type",
            "bytes": p223.stat().st_size,
            "sha256": _sha256(p223),
        }
    )
    df223 = pd.read_csv(p223, sep="\t")
    df223["Geneid"] = df223["Geneid"].astype(str).str.split(".").str[0]
    df223 = df223.drop_duplicates("Geneid").set_index("Geneid")
    endo_cols = ["CONT1_ATGTCA", "CONT2_CGATGT", "CONT4_ACTTGA"]
    tpm223 = _counts_to_tpm(df223[endo_cols], df223["Length"].astype(float))
    peg223 = _project_peg_matrix(tpm223, groups_df)
    for c in endo_cols:
        repro_records.append(
            ("gse223136-endometrium", c, f"gse223136:{c}", "reproductive", "endometrium", peg223[c])
        )

    # 3g. GSE85815 WT non-pregnant cervix (native ENSMUSG + Mu_feature_length)
    p858 = input_dir / "GSE85815_mouse_feature_lengths_and_read_counts.csv.gz"
    source_rows.append(
        {
            "source_id": "gse85815-cervix",
            "pillar": "reproductive_and_developmental_rna",
            "filename": p858.name,
            "unit": "TPM (from native ENSMUSG counts)",
            "strain": "C57BL/6 non-pregnant wild type",
            "bytes": p858.stat().st_size,
            "sha256": _sha256(p858),
        }
    )
    df858 = pd.read_csv(p858)
    df858["Mm_Ensembl_Gene_ID"] = df858["Mm_Ensembl_Gene_ID"].astype(str).str.split(".").str[0]
    df858 = df858.drop_duplicates("Mm_Ensembl_Gene_ID").set_index("Mm_Ensembl_Gene_ID")
    cerv_cols = ["Mm_NP2_read_count", "Mm_NP3_read_count"]
    tpm858 = _counts_to_tpm(df858[cerv_cols], df858["Mu_feature_length"].astype(float))
    peg858 = _project_peg_matrix(tpm858, groups_df)
    for c in cerv_cols:
        repro_records.append(
            ("gse85815-cervix", c, f"gse85815:{c}", "reproductive", "cervix", peg858[c])
        )

    # 3h. GSE60450 WT FVB/N lactating & virgin mammary gland (EntrezGeneID + Length)
    # Restore 0.0 across mapped Entrez loci omitted as unexpressed in the GEO featureCounts table.
    p604 = input_dir / "GSE60450_Lactation-GenewiseCounts.txt.gz"
    source_rows.append(
        {
            "source_id": "gse60450-mammary-lactation",
            "pillar": "reproductive_and_developmental_rna",
            "filename": p604.name,
            "unit": "TPM (from Entrez featureCounts)",
            "strain": "FVB/N wild type",
            "bytes": p604.stat().st_size,
            "sha256": _sha256(p604),
        }
    )
    df604 = pd.read_csv(p604, sep="\t")
    df604["_gid"] = df604["EntrezGeneID"].astype(str).map(entrez_to_ens)
    df604 = df604.dropna(subset=["_gid"]).drop_duplicates("_gid").set_index("_gid")
    mam_cols = [c for c in df604.columns if c.startswith("MCL1-")]
    len604 = df604["Length"].astype(float).reindex(entrez_universe).fillna(exonic_series)
    cnt604 = df604[mam_cols].reindex(entrez_universe, fill_value=0.0)
    tpm604 = _counts_to_tpm(cnt604, len604)
    peg604 = _project_peg_matrix(tpm604, groups_df)
    # Note: GSE60450 FACS-dissociated mammary populations underwent warm enzymatic collagenase
    # digestion (inducing acute myeloid stress cytokines Csf3/Cxcl2/Fos 500-7,800 TPM). Intact
    # flash-frozen resting_mammary is already covered by Bgee 15.2 and GSE219045; GSE60450 supplies
    # virgin luminal/basal resting_mammary and 2-day lactating_mammary while sorted/activated immune
    # panels (load_mouse_immune_panels) independently gate inducible myeloid/immune transcripts.
    for c in mam_cols:
        prefix = c.split("_", 1)[0]
        if prefix in {"MCL1-LA", "MCL1-LB", "MCL1-DG", "MCL1-DH"}:
            repro_records.append(
                (
                    "gse60450-mammary-lactation",
                    c,
                    f"gse60450:{prefix}",
                    "reproductive",
                    "resting_mammary",
                    peg604[c],
                )
            )
        elif prefix in {"MCL1-LE", "MCL1-LF", "MCL1-DK", "MCL1-DL"}:
            repro_records.append(
                (
                    "gse60450-mammary-lactation",
                    c,
                    f"gse60450:{prefix}",
                    "reproductive",
                    "lactating_mammary",
                    peg604[c],
                )
            )

    # 3i. GSE66582 Wu et al. Nature 2016 preimplantation mouse embryos (zygote, early 2-cell,
    # 2-cell, 4-cell, 8-cell, ICM; excludes cultured mESC line) for murine ZGA / cleavage RA-P support.
    p665 = DEFAULT_INTAKE_DIR / "mouse_v2" / "GSE66582" / "GSE66582_stage_FPKM.txt.gz"
    if p665.is_file():
        source_rows.append(
            {
                "source_id": "gse66582-preimplantation-embryo",
                "pillar": "reproductive_and_developmental_rna",
                "filename": p665.name,
                "unit": "TPM (within-stage normalized from FPKM)",
                "strain": "C57BL/6N x DBA/2N preimplantation embryos",
                "bytes": p665.stat().st_size,
                "sha256": _sha256(p665),
            }
        )
        m_syn = load_species_synonyms("mouse")
        df665 = pd.read_csv(p665, sep="\t")
        gcol665 = df665.columns[0]
        emb_cols = [
            c
            for c in ("zygote", "early_2cell", "2cell", "4cell", "8cell", "ICM")
            if c in df665.columns
        ]
        df665 = df665.set_index(gcol665)[emb_cols]
        tpm665 = _map_matrix_via_synonyms(df665, m_syn, is_counts=False)
        peg665 = _project_peg_matrix(tpm665, groups_df)
        for c in emb_cols:
            if c in peg665.columns:
                repro_records.append(
                    (
                        "gse66582-preimplantation-embryo",
                        c,
                        f"gse66582:{c}",
                        "developmental",
                        "embryo",
                        peg665[c],
                    )
                )

    # 3j. GSE347412 WT adult mouse vaginal tissue (3 sham-control libraries; native ENSMUSG raw
    # counts). Replaces quarantined GSE219045 Mouse_Female_Vagina (which was mislabeled skeletal
    # muscle), completing all 16/16 mouse reproductive/developmental compartments so sex-restricted
    # CTA-M and CTA-P partitioning is measured cleanly across every female reproductive organ.
    p347 = DEFAULT_INTAKE_DIR / "mouse_v2" / "GSE347412" / "GSE347412_gene_processed_data.xlsx"
    if p347.is_file():
        source_rows.append(
            {
                "source_id": "gse347412-vagina",
                "pillar": "reproductive_and_developmental_rna",
                "filename": p347.name,
                "unit": "TPM (from native ENSMUSG raw counts)",
                "strain": "C57BL/6 wild-type adult sham-control vaginal tissue",
                "bytes": p347.stat().st_size,
                "sha256": _sha256(p347),
            }
        )
        df347 = pd.read_excel(
            p347,
            usecols=["gene_id", "count.Control_1", "count.Control_2", "count.Control_3"],
        )
        df347["gene_id"] = df347["gene_id"].astype(str).str.split(".").str[0]
        df347 = df347.drop_duplicates("gene_id").set_index("gene_id")
        vag_cols = ["count.Control_1", "count.Control_2", "count.Control_3"]
        cnt347 = df347[vag_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
        # Restore 0.0 across canonical Ensembl 115 coding loci omitted as unexpressed in the sheet.
        cnt347 = cnt347.reindex(exonic_series.index, fill_value=0.0)
        tpm347 = _counts_to_tpm(cnt347, exonic_series)
        olfr347_5 = _olfr_share_ge5(tpm347, olfr_gids)
        olfr347_2 = _olfr_share_ge2(tpm347, olfr_gids)
        qc347 = [c for c in vag_cols if _passes_olfr_qc(olfr347_5, c, olfr_share_ge2=olfr347_2)]
        if qc347:
            peg347 = _project_peg_matrix(tpm347[qc347], groups_df)
            for c in qc347:
                repro_records.append(
                    (
                        "gse347412-vagina",
                        c,
                        f"gse347412:{c}",
                        "reproductive",
                        "vagina",
                        peg347[c],
                    )
                )

    # Summarize somatic normal contexts by donor P95 -> comparison_normals + normal_gates + confirmed_rare_cell_organs
    normal_rows = []
    rna_gate_rows = []
    confirmed_organs: dict[str, set[str]] = defaultdict(set)

    for ctx, donor_series in sorted(somatic_peg_cols.items()):
        mat = pd.DataFrame(donor_series).T  # rows = donors, cols = entity_id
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
                    "source_id": "mouse_somatic_panel",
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
                        "layer": "Mouse somatic bulk RNA",
                        "unsafe": True,
                        "hold": False,
                        "reason": f"{ctx} (vital): {v:.4g} TPM > 4",
                    }
                )
            elif tier == "protected" and v > 8.0:
                rna_gate_rows.append(
                    {
                        "entity_id": eid,
                        "layer": "Mouse somatic bulk RNA",
                        "unsafe": True,
                        "hold": False,
                        "reason": f"{ctx} (protected): {v:.4g} TPM > 8",
                    }
                )
            elif tier == "manageable" and v > 128.0:
                rna_gate_rows.append(
                    {
                        "entity_id": eid,
                        "layer": "Mouse somatic bulk RNA",
                        "unsafe": True,
                        "hold": False,
                        "reason": f"{ctx} (manageable): {v:.4g} TPM > 128",
                    }
                )
            elif tier == "manageable" and v > 16.0:
                rna_gate_rows.append(
                    {
                        "entity_id": eid,
                        "layer": "Mouse somatic bulk RNA",
                        "unsafe": False,
                        "hold": True,
                        "reason": f"{ctx} (manageable hold): {v:.4g} TPM > 16",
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
                        "source_id": "mouse_somatic_panel",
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

    # Build comparison_reproductive concisely: retain per-(compartment, source_id, sample_id) observations
    # To keep memory & runtime tight across 22k PEGs x ~190 reproductive/embryo libraries (~4.1M rows -> summarize per
    # (compartment, source_id) max + top witness sample so both RA peak and HostContext max_tpm are 100% exact!):
    repro_by_comp: dict[tuple[str, str], list[tuple[str, str, str, pd.Series]]] = defaultdict(list)
    for src_id, smp_id, donor_id, scope, comp, ser in repro_records:
        repro_by_comp[(scope, comp)].append((src_id, smp_id, donor_id, ser))

    repro_rows = []
    for (scope, comp), items in sorted(repro_by_comp.items()):
        cols_dict = {f"{i}": ser for i, (_src, _smp, _dnr, ser) in enumerate(items)}
        mat = pd.DataFrame(cols_dict)  # index = entity_id, cols = sample idx
        valid_any = mat.notna().any(axis=1)
        sub_mat = mat.loc[valid_any]
        max_vals = sub_mat.max(axis=1)
        best_col = sub_mat.idxmax(axis=1)
        for eid, val in max_vals.items():
            idx_i = int(best_col.at[eid])
            src_id, smp_id, donor_id, _ = items[idx_i]
            rec = {
                "entity_id": eid,
                "source_id": src_id,
                "sample_id": smp_id,
                "participant_id": donor_id,
                "scope": scope,
                "compartment": comp,
                "tissue": comp.replace("_", " "),
                "value": float(val),
                "comparison_id": COMPARISON_ID,
                "unit": "TPM",
                "qc_pass": True,
                "identity_resolved": True,
            }
            if scope == "developmental":
                rec["cells"] = 100
                rec["positive_cells"] = 100
                rec["developmental_stage"] = "embryonic"
                rec["source_context"] = "embryo"
            repro_rows.append(rec)

    return (
        pd.DataFrame(normal_rows),
        pd.DataFrame(repro_rows),
        pd.DataFrame(rna_gate_rows, columns=["entity_id", "layer", "unsafe", "hold", "reason"]),
        dict(confirmed_organs),
        source_rows,
    )


def load_mouse_immune_panels(
    input_dir: Path,
    extra_dir: Path,
    groups_df: pd.DataFrame,
    exonic_bp: dict[str, int],
    symbol_by_gene: dict[str, str],
    sym_to_ens: dict[str, str],
) -> tuple[pd.DataFrame, list[dict]]:
    """Evaluate sorted & activated murine immune RNA panels (GSE109125, GSE122108, GSE181223).

    Applies Protected <= 8 TPM across adult peripheral innate & adaptive immune subsets
    (including LPS-, IL-4/LPS-, anti-CD3/CD40-, thioglycollate-, LCMV-, and injury-activated
    macrophages, monocytes, neutrophils, DCs, microglia, mast cells, ILCs, NK cells, and T cells)
    and Manageable (hold > 16 TPM, Unsafe > 128 TPM) across mature B-cell subsets, using the
    replicated finite-sample P95 upper bound ``min(quantile(0.95), second_highest_replicate)``
    across populations with >= 2 biological replicates so single-tube FACS splash outliers
    never trigger false exclusions.
    """
    exonic_series = pd.Series(exonic_bp, dtype=float)
    olfr_gids = {
        gid
        for gid, sym in symbol_by_gene.items()
        if sym.startswith("Olfr") or re.match(r"^Or\d+[a-z]+\d+", sym, re.IGNORECASE)
    }

    p109 = input_dir / "GSE109125_Gene_count_table_GENCODE_vM25.csv.gz"
    p122 = input_dir / "GSE122108_Gene_count_table_GENCODE_vM25.csv.gz"
    p181 = input_dir / "GSE181223_mm_BMDM_RNAseq_EGR2WT_EGR2KO_IL4LPS_TPM_counts.txt.gz"
    source_rows = [
        {
            "source_id": "immgen-uli-gse109125",
            "pillar": "normal_bulk_and_immune_safety",
            "filename": p109.name,
            "unit": "TPM (from GENCODE vM25 sorted immune counts)",
            "strain": "C57BL/6J (ImmGen ULI adult immune)",
            "bytes": p109.stat().st_size,
            "sha256": _sha256(p109),
        },
        {
            "source_id": "immgen-mnp-gse122108",
            "pillar": "normal_bulk_and_immune_safety",
            "filename": p122.name,
            "unit": "TPM (from GENCODE vM25 mononuclear phagocyte counts)",
            "strain": "C57BL/6J (ImmGen MNP resident & inflamed)",
            "bytes": p122.stat().st_size,
            "sha256": _sha256(p122),
        },
        {
            "source_id": "gse181223-bmdm-lps",
            "pillar": "normal_bulk_and_immune_safety",
            "filename": p181.name,
            "unit": "TPM (Salmon native ENSMUSG)",
            "strain": "C57BL/6 WT primary BMDM (CTRL, IL-4, LPS, IL-4+LPS)",
            "bytes": p181.stat().st_size,
            "sha256": _sha256(p181),
        },
    ]

    def _replicated_p95(mat_cols: pd.DataFrame) -> pd.Series:
        # Rows = entity_id, columns = >= 2 biological replicates of one sorted immune population.
        arr = mat_cols.to_numpy(dtype=float)
        has_obs = np.isfinite(arr).any(axis=1)
        out = np.full(len(mat_cols), np.nan, dtype=float)
        if not has_obs.any():
            return pd.Series(out, index=mat_cols.index)
        sub = arr[has_obs]
        p95 = np.nanquantile(sub, 0.95, axis=1)
        # Finite-sample replication guard: require >= 2 biological replicates to support the bound
        sorted_arr = np.sort(np.where(np.isnan(sub), -np.inf, sub), axis=1)
        second_hi = sorted_arr[:, -2]
        second_hi = np.where(np.isneginf(second_hi), np.nan, second_hi)
        out[has_obs] = np.minimum(p95, second_hi)
        return pd.Series(out, index=mat_cols.index)

    pop_summaries: dict[str, tuple[str, pd.Series]] = {}

    # 1. GSE181223 WT primary BMDM across resting, IL-4, LPS, and IL-4+LPS conditions
    df181 = pd.read_csv(p181, sep="\t")
    df181["gene_id"] = df181["gene_id"].astype(str).str.split(".").str[0]
    wt_cols = [c for c in df181.columns if c.startswith("WT_")]
    mat181 = df181.groupby("gene_id", sort=False)[wt_cols].sum()
    mat181 = mat181.loc[mat181.index.isin(exonic_bp)]
    mat181 = mat181.div(mat181.sum(axis=0).replace(0.0, np.nan), axis=1) * 1e6
    peg181 = _project_peg_matrix(mat181, groups_df)
    for cond in ("WT_CTRL", "WT_IL4", "WT_LPS", "WT_IL4LPS"):
        cs = [c for c in peg181.columns if c.startswith(f"{cond}_")]
        if len(cs) >= 2:
            pop_summaries[f"BMDM:{cond}"] = ("protected", _replicated_p95(peg181[cs]))

    # 2. GSE109125 ImmGen ULI adult peripheral immune subsets
    df109 = pd.read_csv(p109)
    gid109 = df109["GeneSymbol"].astype(str).map(sym_to_ens)
    skip_109 = (
        ".Th",
        "BEC.",
        "LEC.",
        "FRC.",
        "Ep.",
        "IAP.",
        "LTHSC.",
        "STHSC.",
        "MMP",
        "proB.",
        "B.FrE.",
    )
    cols109 = [
        c for c in df109.columns if c != "GeneSymbol" and not any(tok in c for tok in skip_109)
    ]
    sub109 = df109.loc[gid109.notna(), cols109].copy()
    sub109.index = gid109[gid109.notna()].to_numpy()
    sub109 = sub109.groupby(level=0, sort=False).sum()
    tot109 = sub109.sum(axis=0)
    tpm109 = _counts_to_tpm(sub109, exonic_series)
    olfr109 = _olfr_share_ge5(tpm109, olfr_gids)
    olfr109_2 = _olfr_share_ge2(tpm109, olfr_gids)
    keep109 = [
        c
        for c in cols109
        if tot109[c] >= 500_000 and _passes_olfr_qc(olfr109, c, olfr_share_ge2=olfr109_2)
    ]
    peg109 = _project_peg_matrix(tpm109[keep109], groups_df)
    by_pop109: dict[str, list[str]] = defaultdict(list)
    for c in keep109:
        base = c.split("#", 1)[0] if "#" in c else c.rsplit(".", 1)[0]
        by_pop109[base].append(c)
    for pop, cs in sorted(by_pop109.items()):
        if len(cs) < 2:
            continue
        tier = "manageable" if pop.startswith(("B.", "B1")) else "protected"
        pop_summaries[f"ImmGen:{pop}"] = (tier, _replicated_p95(peg109[cs]))

    # 3. GSE122108 ImmGen adult resident & inflammatory mononuclear phagocytes (exclude embryonic/neonatal & thymic)
    df122 = pd.read_csv(p122)
    gid122 = df122["GeneSymbol"].astype(str).map(sym_to_ens)
    dev_or_thymic_pat = re.compile(
        r"(?:\.E\d|\bYS\b|\.d\d+\.EB\b|\.EB\b|\.Neo\b|\.P\d+\b|Fetal|embryo|\.Th(?:\.|#|$))",
        re.IGNORECASE,
    )
    cols122 = [c for c in df122.columns if c != "GeneSymbol" and not dev_or_thymic_pat.search(c)]
    sub122 = df122.loc[gid122.notna(), cols122].copy()
    sub122.index = gid122[gid122.notna()].to_numpy()
    sub122 = sub122.groupby(level=0, sort=False).sum()
    tot122 = sub122.sum(axis=0)
    tpm122 = _counts_to_tpm(sub122, exonic_series)
    olfr122 = _olfr_share_ge5(tpm122, olfr_gids)
    olfr122_2 = _olfr_share_ge2(tpm122, olfr_gids)
    keep122 = [
        c
        for c in cols122
        if tot122[c] >= 500_000 and _passes_olfr_qc(olfr122, c, olfr_share_ge2=olfr122_2)
    ]
    peg122 = _project_peg_matrix(tpm122[keep122], groups_df)
    by_pop122: dict[str, list[str]] = defaultdict(list)
    for c in keep122:
        base = c.split("#", 1)[0] if "#" in c else c.rsplit(".", 1)[0]
        by_pop122[base].append(c)
    for pop, cs in sorted(by_pop122.items()):
        if len(cs) < 2:
            continue
        pop_summaries[f"ImmGenMNP:{pop}"] = ("protected", _replicated_p95(peg122[cs]))

    if extra_dir.is_dir():
        # 4. GSE287306 WT splenic naive & IL-15-stimulated NK cells (ENSMUSG expected counts -> TPM)
        p287_nk = extra_dir / "GSE287306_Khanna_-_Rajiv_RNASeq.genes.ExpectedCounts.csv.gz"
        if p287_nk.is_file():
            source_rows.append(
                {
                    "source_id": "gse287306-splenic-il15-nk",
                    "pillar": "normal_bulk_and_immune_safety",
                    "filename": p287_nk.name,
                    "unit": "TPM (from native ENSMUSG expected counts)",
                    "strain": "C57BL/6 WT splenic naive & IL-15-treated NK cells",
                    "bytes": p287_nk.stat().st_size,
                    "sha256": _sha256(p287_nk),
                }
            )
            df287_nk = pd.read_csv(p287_nk)
            df287_nk["Ensembl Gene ID"] = (
                df287_nk["Ensembl Gene ID"].astype(str).str.split(".").str[0]
            )
            nk_cols = [c for c in df287_nk.columns if c.startswith(("naiveNK", "IL15NK"))]
            df287_nk = df287_nk.drop_duplicates("Ensembl Gene ID").set_index("Ensembl Gene ID")
            tpm287_nk = _counts_to_tpm(df287_nk[nk_cols], exonic_series)
            olfr287_nk = _olfr_share_ge5(tpm287_nk, olfr_gids)
            olfr287_nk2 = _olfr_share_ge2(tpm287_nk, olfr_gids)
            qc287_nk = [
                c for c in nk_cols if _passes_olfr_qc(olfr287_nk, c, olfr_share_ge2=olfr287_nk2)
            ]
            if qc287_nk:
                peg287_nk = _project_peg_matrix(tpm287_nk[qc287_nk], groups_df)
                for pfx_nk in ("naiveNK", "IL15NK"):
                    cs_nk = [c for c in qc287_nk if c.startswith(pfx_nk)]
                    if len(cs_nk) >= 2:
                        pop_summaries[f"GSE287306:{pfx_nk}"] = (
                            "protected",
                            _replicated_p95(peg287_nk[cs_nk]),
                        )

        # 5. GSE336796 WT splenic & vehicle/ionomycin-stimulated NK cells (ENSMUSG linear TPM)
        p336_sp = extra_dir / "GSE336796_tpm_table_with_symbol.csv.gz"
        if p336_sp.is_file():
            source_rows.append(
                {
                    "source_id": "gse336796-splenic-nk",
                    "pillar": "normal_bulk_and_immune_safety",
                    "filename": p336_sp.name,
                    "unit": "TPM (native ENSMUSG)",
                    "strain": "C57BL/6 WT splenic NK subsets",
                    "bytes": p336_sp.stat().st_size,
                    "sha256": _sha256(p336_sp),
                }
            )
            df336_sp = pd.read_csv(p336_sp)
            df336_sp["X"] = df336_sp["X"].astype(str).str.split(".").str[0]
            wt_sp_cols = ["WT1_SP", "WT2_SP", "WT3_SP"]
            df336_sp = df336_sp.drop_duplicates("X").set_index("X")
            tpm336_sp = df336_sp[wt_sp_cols].astype(float)
            olfr336_sp = _olfr_share_ge5(tpm336_sp, olfr_gids)
            olfr336_sp2 = _olfr_share_ge2(tpm336_sp, olfr_gids)
            qc336_sp = [
                c for c in wt_sp_cols if _passes_olfr_qc(olfr336_sp, c, olfr_share_ge2=olfr336_sp2)
            ]
            if len(qc336_sp) >= 2:
                peg336_sp = _project_peg_matrix(tpm336_sp[qc336_sp], groups_df)
                pop_summaries["GSE336796:WT_SP_NK"] = (
                    "protected",
                    _replicated_p95(peg336_sp[qc336_sp]),
                )

        p336_io = extra_dir / "GSE336796_vehicle_vs_iono_TPM.csv.gz"
        if p336_io.is_file():
            source_rows.append(
                {
                    "source_id": "gse336796-iono-nk",
                    "pillar": "normal_bulk_and_immune_safety",
                    "filename": p336_io.name,
                    "unit": "TPM (native ENSMUSG)",
                    "strain": "C57BL/6 WT vehicle & ionomycin-activated NK cells",
                    "bytes": p336_io.stat().st_size,
                    "sha256": _sha256(p336_io),
                }
            )
            df336_io = pd.read_csv(p336_io)
            df336_io["gene_id"] = df336_io["gene_id"].astype(str).str.split(".").str[0]
            io_cols = ["V1", "V2", "V3", "I1", "I2", "I3"]
            df336_io = df336_io.drop_duplicates("gene_id").set_index("gene_id")
            tpm336_io = df336_io[io_cols].astype(float)
            olfr336_io = _olfr_share_ge5(tpm336_io, olfr_gids)
            olfr336_io2 = _olfr_share_ge2(tpm336_io, olfr_gids)
            qc336_io = [
                c for c in io_cols if _passes_olfr_qc(olfr336_io, c, olfr_share_ge2=olfr336_io2)
            ]
            peg336_io = _project_peg_matrix(tpm336_io[qc336_io], groups_df)
            # Keep physiological WT_Vehicle_NK as a hard Protected immune gate; demote supraphysiological
            # ionomycin-induced anergic NK (WT_Iono_NK) to an Other:Review hold rather than hard Unsafe.
            cs_veh = [c for c in qc336_io if c.startswith("V")]
            if len(cs_veh) >= 2:
                pop_summaries["GSE336796:WT_Vehicle_NK"] = (
                    "protected",
                    _replicated_p95(peg336_io[cs_veh]),
                )
            cs_iono = [c for c in qc336_io if c.startswith("I")]
            if len(cs_iono) >= 2:
                pop_summaries["GSE336796:WT_Iono_NK"] = (
                    "protected_hold",
                    _replicated_p95(peg336_io[cs_iono]),
                )

        # 6. GSE261667 WT lymph-node CD8+ CTLs expanded in IL-2 or IL-15 (PMID:40359130; Pim1/2 dKO excluded)
        p261_ctl = input_dir / "GSE261667_TPM.csv.gz"
        if p261_ctl.is_file():
            source_rows.append(
                {
                    "source_id": "gse261667-wt-il2-il15-ctl",
                    "pillar": "normal_bulk_and_immune_safety",
                    "filename": p261_ctl.name,
                    "unit": "TPM (native ENSMUSG, WT IL-2/IL-15 CD8+ CTL)",
                    "strain": "C57BL/6 WT lymph-node CD8+ CTL (IL-2 effector & IL-15 memory; PMID:40359130)",
                    "bytes": p261_ctl.stat().st_size,
                    "sha256": _sha256(p261_ctl),
                }
            )
            df261 = pd.read_csv(p261_ctl)
            df261["ensembl_gene_id"] = df261["ensembl_gene_id"].astype(str).str.split(".").str[0]
            wt_ctl_groups = {
                "WT_IL2_CTL": ["TPM_JMM01", "TPM_JMM02", "TPM_JMM03"],
                "WT_IL15_CTL": ["TPM_JMM07", "TPM_JMM08", "TPM_JMM09"],
            }
            wt_ctl_cols = [c for cols in wt_ctl_groups.values() for c in cols if c in df261.columns]
            if wt_ctl_cols:
                mat261 = df261.groupby("ensembl_gene_id", sort=False)[wt_ctl_cols].sum()
                mat261 = mat261.loc[mat261.index.isin(exonic_bp)]
                mat261 = mat261.div(mat261.sum(axis=0).replace(0.0, np.nan), axis=1) * 1e6
                peg261 = _project_peg_matrix(mat261, groups_df)
                for grp_name, grp_cols in wt_ctl_groups.items():
                    cs_ctl = [c for c in grp_cols if c in peg261.columns]
                    if len(cs_ctl) >= 2:
                        pop_summaries[f"GSE261667:{grp_name}"] = (
                            "protected",
                            _replicated_p95(peg261[cs_ctl]),
                        )

        # Note: GSE302070 (IL-2-IC splenic subsets) is excluded because every column in its GEO count
        # table is a single-replicate (_a) library that never passes the >=2-replicate immune gate.

    prot_df = pd.DataFrame({k: s for k, (t, s) in pop_summaries.items() if t == "protected"})
    prot_hold_df = pd.DataFrame(
        {k: s for k, (t, s) in pop_summaries.items() if t == "protected_hold"}
    )
    man_df = pd.DataFrame({k: s for k, (t, s) in pop_summaries.items() if t == "manageable"})

    gate_rows: list[dict] = []
    if not prot_hold_df.empty:
        valid_ph = prot_hold_df.notna().any(axis=1)
        ph_sub = prot_hold_df.loc[valid_ph]
        ph_max = ph_sub.max(axis=1)
        ph_pop = ph_sub.idxmax(axis=1)
        for eid, val in ph_max.items():
            if val > 8.0:
                gate_rows.append(
                    {
                        "entity_id": str(eid),
                        "layer": "Murine supraphysiological activated immune review",
                        "unsafe": False,
                        "hold": True,
                        "reason": f"{ph_pop.loc[eid]} (ionomycin-stimulated NK hold): {val:.4g} TPM > 8",
                    }
                )
    if not prot_df.empty:
        valid_p = prot_df.notna().any(axis=1)
        p_sub = prot_df.loc[valid_p]
        p_max = p_sub.max(axis=1)
        p_top = p_sub.idxmax(axis=1)
        for eid, val in p_max[p_max > 8.0].items():
            gate_rows.append(
                {
                    "entity_id": eid,
                    "layer": "Mouse sorted & activated immune RNA",
                    "unsafe": True,
                    "hold": False,
                    "reason": f"{p_top.at[eid]} (protected immune): {float(val):.4g} TPM > 8",
                }
            )
    if not man_df.empty:
        valid_m = man_df.notna().any(axis=1)
        m_sub = man_df.loc[valid_m]
        m_max = m_sub.max(axis=1)
        m_top = m_sub.idxmax(axis=1)
        for eid, val in m_max[m_max > 128.0].items():
            gate_rows.append(
                {
                    "entity_id": eid,
                    "layer": "Mouse sorted & activated immune RNA",
                    "unsafe": True,
                    "hold": False,
                    "reason": f"{m_top.at[eid]} (manageable B-cell): {float(val):.4g} TPM > 128",
                }
            )
        for eid, val in m_max[(m_max > 16.0) & (m_max <= 128.0)].items():
            gate_rows.append(
                {
                    "entity_id": eid,
                    "layer": "Mouse sorted B-cell Manageable hold",
                    "unsafe": False,
                    "hold": True,
                    "reason": f"{m_top.at[eid]} (manageable B-cell hold): {float(val):.4g} TPM > 16",
                }
            )

    return pd.DataFrame(
        gate_rows, columns=["entity_id", "layer", "unsafe", "hold", "reason"]
    ), source_rows


def load_mgi_gxd_protein_gates(
    input_dir: Path,
    groups_df: pd.DataFrame,
    mgi_to_ens: dict[str, list[str]],
    confirmed_organs: dict[str, set[str]],
) -> tuple[pd.DataFrame, list[dict]]:
    """Evaluate adult TS28 Immunohistochemistry & Immunoblot detections from MGI GXD 6.27."""
    gxd_path = input_dir / "EXPRESSION_MGI.tsv.gz"
    mrk_path = input_dir / "MRK_ENSEMBL.rpt"
    source_rows = [
        {
            "source_id": "mgi-gxd-6.27",
            "pillar": "normal_protein",
            "filename": gxd_path.name,
            "unit": "curated TS28 IHC/Immunoblot detections",
            "strain": "curated adult mouse",
            "bytes": gxd_path.stat().st_size,
            "sha256": _sha256(gxd_path),
        },
        {
            "source_id": "mgi-mrk-ensembl",
            "pillar": "normal_protein",
            "filename": mrk_path.name,
            "unit": "MGI-to-ENSMUSG crosswalk",
            "strain": "GRCm39",
            "bytes": mrk_path.stat().st_size,
            "sha256": _sha256(mrk_path),
        },
    ]

    gene_to_eid = {
        g: r.entity_id
        for r in groups_df.itertuples(index=False)
        for g in json.loads(r.member_gene_ids)
    }

    with gzip.open(gxd_path, "rt", encoding="utf-8") as fh:
        doc = json.load(fh)

    pubs_by_eid_organ: dict[tuple[str, str], set[str]] = defaultdict(set)
    for rec in doc.get("data", ()):
        if rec.get("assay") not in {"MMO:0000498", "MMO:0000672"}:
            continue
        if rec.get("whenExpressed", {}).get("stageName") != "TS28":
            continue
        stmt = rec.get("whereExpressed", {}).get("whereExpressedStatement", "").strip().lower()
        organ = GXD_ORGAN_MAP.get(stmt)
        if organ is None:
            continue
        tier = SOMATIC_CONTEXT_TIER.get(organ)
        if tier not in {"vital", "protected"}:
            continue
        mgi_id = rec.get("geneId", "")
        ens_list = mgi_to_ens.get(mgi_id, [])
        if len(ens_list) != 1:
            continue
        eid = gene_to_eid.get(ens_list[0])
        if eid is None:
            continue
        pub = rec.get("evidence", {}).get("publicationId") or "MGI"
        pubs_by_eid_organ[(eid, organ)].add(pub)
        confirmed_organs.setdefault(eid, set()).add(organ)

    gate_rows = []
    for (eid, organ), pubs in sorted(pubs_by_eid_organ.items()):
        tier = SOMATIC_CONTEXT_TIER[organ]
        n_pubs = len(pubs)
        if n_pubs >= 2:
            gate_rows.append(
                {
                    "entity_id": eid,
                    "layer": "MGI GXD adult normal protein",
                    "unsafe": True,
                    "hold": False,
                    "reason": f"{organ} ({tier} adult IHC/WB, {n_pubs} publications)",
                }
            )
        else:
            gate_rows.append(
                {
                    "entity_id": eid,
                    "layer": "MGI GXD single-publication adult protein review",
                    "unsafe": False,
                    "hold": True,
                    "reason": f"{organ} ({tier} adult IHC/WB, 1 publication: {next(iter(pubs))})",
                }
            )

    # Qualitative single-paper RT-PCR notes (e.g. Sarma 1999 on Trap1a/P1A) are preserved as
    # provenance annotations in oncoref/data/species/mouse/cta-evidence.json rather than hard
    # classification overrides; IL-2/IL-15-inducible cytolytic effectors (including Gzmd/e/f/g)
    # are gated holistically from measured WT activated CD8+ CTL TPM (GSE261667) above.

    return pd.DataFrame(
        gate_rows, columns=["entity_id", "layer", "unsafe", "hold", "reason"]
    ), source_rows


_MOUSE_MANAGEABLE_B_PLASMA_RE = re.compile(
    r"(?:\b(?:naive |memory |immature |mature |germinal center |follicular |marginal zone |"
    r"transitional |precursor |late pro-|pro-|pre-)?b cell\b|\bplasma cell\b|\bplasmablast\b)",
    re.IGNORECASE,
)


def load_tabula_muris_rare_cell_umi(
    input_dir: Path,
    sym_to_ens: dict[str, str],
) -> tuple[pd.DataFrame, list[dict]]:
    """Parse Tabula Muris 10x droplet UMI matrices across adult Vital & Protected somatic organs."""
    zip_path = input_dir / "tabula_muris_droplet.zip"
    ann_path = input_dir / "annotations_droplet.csv"
    zip_sha = _sha256(zip_path)
    ann_sha = _sha256(ann_path)
    source_rows = [
        {
            "source_id": "tabula-muris-10x-droplet",
            "pillar": "normal_cell_and_rare_umi",
            "filename": zip_path.name,
            "unit": "UMI counts",
            "strain": "C57BL/6JN (3-month adult)",
            "bytes": zip_path.stat().st_size,
            "sha256": zip_sha,
        },
        {
            "source_id": "tabula-muris-10x-annotations",
            "pillar": "normal_cell_and_rare_umi",
            "filename": ann_path.name,
            "unit": "cell ontology annotations",
            "strain": "C57BL/6JN (3-month adult)",
            "bytes": ann_path.stat().st_size,
            "sha256": ann_sha,
        },
    ]

    sym_sig = hashlib.sha256(
        "\n".join(f"{k}={v}" for k, v in sorted(sym_to_ens.items())).encode("utf-8")
    ).hexdigest()[:12]
    cache_path = input_dir / f".tabula-muris-umi-v3-{zip_sha[:12]}-{ann_sha[:12]}-{sym_sig}.csv.gz"
    if cache_path.is_file():
        return pd.read_csv(cache_path), source_rows

    ann = pd.read_csv(ann_path, low_memory=False)
    ann = ann[ann["tissue"].isin(TM_TISSUE_MAP) & ann["cell_ontology_class"].notna()].copy()
    # Exclude Manageable B-cell / plasma-cell lineages consistently with Census & organ atlases
    tm_ct = ann["cell_ontology_class"].astype(str)
    tm_b_plasma = tm_ct.str.contains(_MOUSE_MANAGEABLE_B_PLASMA_RE, na=False) & ~tm_ct.str.contains(
        "reticular cell", case=False, na=False
    )
    ann = ann[~tm_b_plasma].copy()
    # Map (channel, barcode_prefix) -> (donor_id, tissue, tier, cell_type)
    ann["_bc_core"] = ann["cell"].astype(str).str.rsplit("_", n=1).str[-1]
    by_channel: dict[str, dict[str, tuple[str, str, str, str]]] = {}
    for ch, grp in ann.groupby("channel", sort=False):
        organ, tier = TM_TISSUE_MAP[grp["tissue"].iloc[0]]
        by_channel[str(ch)] = {
            bc: (str(mid), organ, tier, str(ct))
            for bc, mid, ct in zip(grp["_bc_core"], grp["mouse.id"], grp["cell_ontology_class"])
        }

    pop_n_cells: dict[tuple[str, str, str, str], int] = defaultdict(int)
    pos_counts: dict[tuple[str, str, str, str, str], int] = defaultdict(int)
    multi_counts: dict[tuple[str, str, str, str, str], int] = defaultdict(int)
    assayed_genes: set[str] = set()

    with zipfile.ZipFile(zip_path) as zf:
        mtx_members = sorted(
            n
            for n in zf.namelist()
            if n.startswith("droplet/") and n.endswith("/matrix.mtx") and "__MACOSX" not in n
        )
        for mtx_name in mtx_members:
            folder = mtx_name.rsplit("/", 1)[0]
            folder_base = folder.rsplit("/", 1)[-1]  # e.g. Bladder-10X_P4_3
            channel = folder_base.split("-", 1)[1] if "-" in folder_base else folder_base
            cell_lookup = by_channel.get(channel)
            if not cell_lookup:
                continue

            with zf.open(f"{folder}/genes.tsv") as gfh:
                raw_genes = [ln.decode("utf-8").rstrip("\n").split("\t")[0] for ln in gfh]
            gene_map: dict[int, str] = {}
            gid_freq: dict[str, int] = defaultdict(int)
            for idx1, sym in enumerate(raw_genes, start=1):
                gid = sym_to_ens.get(sym)
                if gid:
                    gene_map[idx1] = gid
                    gid_freq[gid] += 1
                    assayed_genes.add(gid)
            dup_gids = {gid for gid, cnt in gid_freq.items() if cnt > 1}

            with zf.open(f"{folder}/barcodes.tsv") as bfh:
                raw_bcs = [ln.decode("utf-8").strip().split("-")[0] for ln in bfh]
            col_pop: dict[int, tuple[str, str, str, str]] = {}
            for idx1, bc in enumerate(raw_bcs, start=1):
                pop = cell_lookup.get(bc)
                if pop is not None:
                    col_pop[idx1] = pop
                    pop_n_cells[pop] += 1
            if not col_pop:
                continue

            with zf.open(mtx_name) as mfh:
                # Only aggregate per (gid, c_idx) for the tiny set of legacy multi-symbol genes
                # mapping to one canonical gene so 99.9%+ of rows stay O(1) without double-counting.
                dup_cell_umi: dict[tuple[str, int], int] = defaultdict(int)
                dims_seen = False
                for raw_ln in mfh:
                    if raw_ln.startswith(b"%"):
                        continue
                    if not dims_seen:
                        dims_seen = True
                        continue
                    parts = raw_ln.split()
                    if len(parts) < 3:
                        continue
                    c_idx = int(parts[1])
                    pop = col_pop.get(c_idx)
                    if pop is None:
                        continue
                    g_idx = int(parts[0])
                    gid = gene_map.get(g_idx)
                    if gid is None:
                        continue
                    val = int(float(parts[2]))
                    if val < 1:
                        continue
                    if gid in dup_gids:
                        dup_cell_umi[(gid, c_idx)] += val
                    else:
                        key = (gid, *pop)
                        pos_counts[key] += 1
                        if val >= 2:
                            multi_counts[key] += 1
                for (gid, c_idx), total_umi in dup_cell_umi.items():
                    key = (gid, *col_pop[c_idx])
                    pos_counts[key] += 1
                    if total_umi >= 2:
                        multi_counts[key] += 1

    valid_pops = {pop: n for pop, n in pop_n_cells.items() if n >= 10}
    # Pick a >=1,000-cell population for zero-witness rows so assess_rare_cell_rna marks genes below_screen
    sample_pop = max(valid_pops.items(), key=lambda kv: kv[1])[0]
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
                    "source_id": "tabula_muris_consortium",
                    "donor_id": donor_id,
                    "tissue": organ,
                    "cell_type": cell_type,
                    "tier": tier,
                    "n_cells": n_cells,
                    "n_positive": n_pos,
                    "n_multi": n_mul,
                }
            )

    # Every other assayed Tabula Muris gene with 0 multi-molecule cells in >=10-cell populations
    # gets one compact witness row so assess_rare_cell_rna records status="below_screen" quickly.
    s_donor, s_organ, s_tier, s_ct = sample_pop
    for gid in sorted(assayed_genes - genes_with_multi):
        umi_rows.append(
            {
                "gene_id": gid,
                "source_id": "tabula_muris_consortium",
                "donor_id": s_donor,
                "tissue": s_organ,
                "cell_type": s_ct,
                "tier": s_tier,
                "n_cells": sample_n,
                "n_positive": 0,
                "n_multi": 0,
            }
        )

    umi_df = pd.DataFrame(umi_rows)
    umi_df.to_csv(cache_path, index=False)
    return umi_df, source_rows


def load_mouse_census_rare_cell_umi(
    census_dir: Path,
    coding_genes: set[str],
    *,
    exclude_nucleus: bool = False,
) -> tuple[pd.DataFrame, list[dict]]:
    """Load adult somatic CZ CELLxGENE Census mus_musculus UMI rare-cell panel.

    Built deterministically by ``scripts/extract_mouse_census_rare_cell.py``. Enforces:
    - integer raw UMI counts only (``n_fractional == 0``)
    - exclusion of Manageable B-cell / plasma-cell lineages (keeping stromal reticular cells)
    - alignment of ``trachea`` -> ``bronchus`` (vital) with Tabula Muris & bulk tiers
    - preference for whole-cell ``scRNA-seq`` over ``snRNA-seq`` when the exact same donor
      and cell type were profiled by both suspension types, while retaining ``snRNA-seq``
      for fragile cell types that lyse during whole-cell dissociation (e.g., cerebellar
      Purkinje neurons expressing Sycp1/Lhx5/Skor1/Ros1, trigeminal neurons, myofibers),
      matching Human OncoRef's CELLxGENE Census + Siletti snRNA-seq architecture.
    """
    umi_path = census_dir / "mouse-census-rare-cell-umi.csv.gz"
    if not umi_path.is_file():
        return pd.DataFrame(), []
    summary_path = census_dir / "rare-cell-summary.json"
    summary = json.loads(summary_path.read_text()) if summary_path.is_file() else {}
    release = summary.get("census_release", "2025-11-08")
    n_cells_panel = summary.get("n_panel_cells", 0)
    n_studies_panel = summary.get("n_studies", 0)
    source_rows = [
        {
            "source_id": f"cellxgene-census-mouse-{release}",
            "pillar": "normal_cell_and_rare_umi",
            "filename": umi_path.name,
            "unit": "UMI counts",
            "strain": (
                f"adult Mus musculus ({n_cells_panel:,} somatic UMI cells across "
                f"{n_studies_panel} Census {release} studies)"
            ),
            "bytes": umi_path.stat().st_size,
            "sha256": _sha256(umi_path),
        }
    ]
    df = pd.read_csv(umi_path, low_memory=False)
    if df.empty:
        return df, source_rows
    df["gene_id"] = df["gene_id"].astype(str).str.split(".").str[0]
    df = df[df["gene_id"].isin(coding_genes)].copy()
    if "n_fractional" in df.columns:
        df = df[pd.to_numeric(df["n_fractional"], errors="coerce").fillna(0).eq(0)].copy()
    if exclude_nucleus and "suspension_type" in df.columns:
        df = df[~df["suspension_type"].astype(str).eq("nucleus")].copy()
    ct_str = df["cell_type"].astype(str)
    is_b_plasma = ct_str.str.contains(
        _MOUSE_MANAGEABLE_B_PLASMA_RE, na=False
    ) & ~ct_str.str.contains("reticular cell", case=False, na=False)
    df = df[~is_b_plasma].copy()
    # Strip redundant "<source_id>:" prefix if present so donor_id matches Tabula Muris 10x
    df["source_id"] = df["source_id"].astype(str)
    df["donor_id"] = [
        did[len(sid) + 1 :] if did.startswith(f"{sid}:") else did
        for sid, did in zip(df["source_id"], df["donor_id"].astype(str))
    ]
    df["tissue"] = df["tissue"].astype(str).replace({"trachea": "bronchus"})
    df["tier"] = df["tier"].astype(str).str.lower()
    df.loc[df["tissue"].eq("bronchus"), "tier"] = "vital"
    # Prefer whole-cell ("cell") over "nucleus" when the exact same donor+organ+cell_type has both
    df["_is_nuc"] = (
        df["suspension_type"].astype(str).eq("nucleus").astype(int)
        if "suspension_type" in df.columns
        else 0
    )
    df = (
        df.sort_values(
            ["gene_id", "source_id", "donor_id", "tissue", "cell_type", "_is_nuc", "n_cells"],
            ascending=[True, True, True, True, True, True, False],
        )
        .drop_duplicates(["gene_id", "source_id", "donor_id", "tissue", "cell_type"], keep="first")
        .reset_index(drop=True)
    )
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


def load_mouse_abc_brain_umi(
    abc_dir: Path,
    coding_genes: set[str],
) -> tuple[pd.DataFrame, list[dict]]:
    """Load Allen Brain Cell Atlas WMB-10Xv3 adult whole-mouse-brain UMI rare-cell panel.

    Built deterministically by ``scripts/extract_mouse_abc_brain_umi.py``. Enforces
    strict integer UMI counts (``n_fractional == 0``), Vital brain tiering, and
    exclusion of infiltrating ``338 Lymphoid NN`` clusters.
    """
    umi_path = abc_dir / "mouse-abc-rare-cell-umi.csv.gz"
    if not umi_path.is_file():
        return pd.DataFrame(), []
    summary_path = abc_dir / "mouse-abc-summary.json"
    summary = json.loads(summary_path.read_text()) if summary_path.is_file() else {}
    n_cells_panel = int(summary.get("n_panel_cells", 0))
    n_regions = int(summary.get("n_regions", 0))
    n_subclasses = int(summary.get("n_subclasses", 0))
    source_rows = [
        {
            "source_id": "allen-brain-cell-wmb-10xv3",
            "pillar": "normal_cell_and_rare_umi",
            "filename": umi_path.name,
            "unit": "UMI counts",
            "strain": (
                f"adult Mus musculus ({n_cells_panel:,} whole-cell 10x v3 brain cells across "
                f"{n_regions} Allen WMB-10Xv3 regions, {n_subclasses} subclasses; Yao et al. Nature 2023)"
            ),
            "bytes": umi_path.stat().st_size,
            "sha256": _sha256(umi_path),
        }
    ]
    df = pd.read_csv(umi_path, low_memory=False)
    if df.empty:
        return df, source_rows
    df["gene_id"] = df["gene_id"].astype(str).str.split(".").str[0]
    df = df[df["gene_id"].isin(coding_genes)].copy()
    if "n_fractional" in df.columns:
        df = df[pd.to_numeric(df["n_fractional"], errors="coerce").fillna(0).eq(0)].copy()
    df = df[~df["cell_type"].astype(str).eq("338 Lymphoid NN")].copy()
    df["source_id"] = df["source_id"].astype(str)
    df["donor_id"] = df["donor_id"].astype(str)
    df["tissue"] = "brain"
    df["tier"] = "vital"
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


def load_mouse_organ_scrna_umi(
    organs_dir: Path,
    coding_genes: set[str],
) -> tuple[pd.DataFrame, list[dict]]:
    """Load 16-study healthy adult WT mouse organ 10x scRNA-seq rare-cell UMI panel.

    Built deterministically by ``scripts/build_mouse_organ_scrna_umi.py`` from verified
    control GSM matrices fetched by ``scripts/fetch_mouse_organ_scrna.py`` across 10
    adult somatic organs (esophagus, stomach, pituitary gland, adrenal gland, spinal cord,
    cornea/eye, salivary gland, bone/osteoclasts, bronchus/trachea, and colon).
    """
    umi_path = organs_dir / "mouse-organ-scrna-umi.csv.gz"
    if not umi_path.is_file():
        return pd.DataFrame(), []
    summary_path = organs_dir / "mouse-organ-scrna-sources.json"
    summary = json.loads(summary_path.read_text()) if summary_path.is_file() else {}
    n_cells_panel = int(summary.get("n_total_non_b_cells", 0))
    n_studies = int(summary.get("n_studies", 0))
    n_organs = int(summary.get("n_organs", 0))
    source_rows = [
        {
            "source_id": "mouse-organ-geo-scrna-panel",
            "pillar": "normal_cell_and_rare_umi",
            "filename": umi_path.name,
            "unit": "UMI counts",
            "strain": (
                f"adult WT Mus musculus ({n_cells_panel:,} somatic non-B 10x UMI cells across "
                f"{n_studies} GEO studies and {n_organs} organs)"
            ),
            "bytes": umi_path.stat().st_size,
            "sha256": _sha256(umi_path),
        }
    ]
    df = pd.read_csv(umi_path, low_memory=False)
    if df.empty:
        return df, source_rows
    df["gene_id"] = df["gene_id"].astype(str).str.split(".").str[0]
    df = df[df["gene_id"].isin(coding_genes)].copy()
    if "n_fractional" in df.columns:
        df = df[pd.to_numeric(df["n_fractional"], errors="coerce").fillna(0).eq(0)].copy()
    df["source_id"] = df["source_id"].astype(str)
    df["donor_id"] = df["donor_id"].astype(str)
    df["tissue"] = df["tissue"].astype(str)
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


_ALLEN_MOUSE_BRAIN_SOURCES = frozenset(
    {
        "allen_wmb_10xv3",
        "census:e3aa612b",  # Yao et al. 2021 Allen Isocortex & HPF
        "census:ae1420fe",  # BICCN MOp mini-atlas sharing Allen 6-digit LIMS mouse IDs
    }
)
_AIBS_LIMS_ID_RE = re.compile(r"(\d{6})$")


def resolve_mouse_rare_cell_provenance(source_id: str, donor_id: str) -> tuple[str, str]:
    """Deduplicate overlapping Allen Institute mouse brain studies & shared 6-digit LIMS mice.

    Mirrors human ``allen_reference_brain`` and mouse ``tabula_muris_consortium`` provenance
    grouping so overlapping Allen Institute brain datasets (Yao 2021 MOp/Isocortex + Yao 2023
    WMB-10Xv3) are never double-counted as two independent brain studies.
    """
    study = str(source_id).strip()
    donor = str(donor_id).strip()
    if study in _ALLEN_MOUSE_BRAIN_SOURCES:
        m = _AIBS_LIMS_ID_RE.search(donor)
        canon = m.group(1) if m else donor
        return "allen_mouse_brain_consortium", f"allen_mouse_brain_consortium:{canon}"
    return study, f"{study}:{donor}"


def _merge_rare_cell_umi_frames(frames: list[pd.DataFrame]) -> pd.DataFrame:
    """Concatenate rare-cell UMI panels without duplicate (gene, study, donor, tissue, cell_type)."""
    non_empty = [f for f in frames if f is not None and not f.empty]
    if not non_empty:
        return pd.DataFrame()
    combined = pd.concat(non_empty, ignore_index=True)
    combined["tier"] = combined["tier"].astype(str).str.lower()
    # Keep real multi-UMI observations ahead of zero-witness rows, and larger populations on overlap
    combined = (
        combined.sort_values(
            ["gene_id", "source_id", "donor_id", "tissue", "cell_type", "n_multi", "n_cells"],
            ascending=[True, True, True, True, True, False, False],
        )
        .drop_duplicates(["gene_id", "source_id", "donor_id", "tissue", "cell_type"], keep="first")
        .reset_index(drop=True)
    )
    # Drop redundant zero-witness rows for genes that already have >=1 real multi-UMI row
    genes_with_multi = set(combined.loc[combined["n_multi"] > 0, "gene_id"])
    # For genes with only zero-witness rows, keep one witness row per gene
    out_pos = combined[combined["n_multi"].gt(0)]
    out_zero = combined[~combined["gene_id"].isin(genes_with_multi)].drop_duplicates(
        ["gene_id"], keep="first"
    )
    return pd.concat([out_pos, out_zero], ignore_index=True)


def _map_matrix_via_synonyms(
    df: pd.DataFrame,
    syn_idx: SpeciesSynonymIndex,
    *,
    is_counts: bool,
    lengths_bp: pd.Series | None = None,
    custom_lengths: pd.Series | None = None,
    already_tpm: bool = False,
) -> pd.DataFrame:
    """Normalize on full measured transcriptome first, then map to canonical GRCm39 ENSMUSG without zero-filling."""
    num = df.apply(pd.to_numeric, errors="coerce").clip(lower=0.0)
    raw_ids = [str(x).strip() for x in num.index]
    resolved = syn_idx.resolve_many(raw_ids)

    if already_tpm:
        tpm_raw = num
    elif is_counts:
        gids = [g for _, g, _, _ in resolved]
        if custom_lengths is not None:
            lens = pd.to_numeric(custom_lengths, errors="coerce").reindex(num.index)
        else:
            assert lengths_bp is not None
            lens = pd.Series(
                [lengths_bp.get(g, np.nan) if g else np.nan for g in gids], index=num.index
            )
        valid = lens.notna() & lens.gt(0)
        sub = num.loc[valid]
        kb = lens.loc[valid] / 1000.0
        rpk = sub.div(kb, axis=0)
        denom = rpk.sum(axis=0).replace(0.0, np.nan)
        tpm_raw = rpk.div(denom, axis=1) * 1e6
        resolved = [r for r, ok in zip(resolved, valid.tolist()) if ok]
    else:
        denom = num.sum(axis=0).replace(0.0, np.nan)
        tpm_raw = num.div(denom, axis=1) * 1e6

    tier_priority = {
        "canonical_gene_id": 0,
        "exact_protein_sequence_gene_id": 1,
        "entrez_gene_id": 2,
        "canonical_symbol": 3,
        "exact_protein_sequence_symbol": 4,
        "registry_history_symbol": 5,
    }
    best_row_for_gid: dict[str, tuple[int, int]] = {}
    for pos, (_, gid, _, tier) in enumerate(resolved):
        if gid is None:
            continue
        pr = tier_priority.get(tier, 99)
        prev = best_row_for_gid.get(gid)
        if prev is None or pr < prev[0]:
            best_row_for_gid[gid] = (pr, pos)

    sel_gids = list(best_row_for_gid.keys())
    sel_pos = [best_row_for_gid[g][1] for g in sel_gids]
    gene_tpm = tpm_raw.iloc[sel_pos].copy()
    gene_tpm.index = pd.Index(sel_gids, name="gene_id")
    return gene_tpm


def _parse_geo_series_matrix(path: Path) -> pd.DataFrame:
    rows: dict[str, list[str]] = {}
    chars: list[list[str]] = []
    with gzip.open(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_geo_accession\t"):
                rows["gsm"] = [x.strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_title\t"):
                rows["title"] = [x.strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_source_name_ch1\t"):
                rows["source"] = [x.strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1\t"):
                chars.append([x.strip('"') for x in line.rstrip("\r\n").split("\t")[1:]])
    df = pd.DataFrame(rows)
    for i, c in enumerate(chars):
        if len(c) == len(df):
            df[f"c{i}"] = c
    return df


def load_mouse_tumor_cohorts(
    input_dir: Path,
    extra_dir: Path,
    groups_df: pd.DataFrame,
    exonic_bp: dict[str, int],
    symbol_by_gene: dict[str, str],
    entrez_to_ens: dict[str, str],
    sym_to_ens: dict[str, str],
    risk_gids: set[str],
    unsafe_eids: set[str],
    intake_dir: Path | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, list[dict]]:
    """Load strain-explicit in-vivo murine tumor cohorts + 9 pure in-vitro cancer cell lines in linear TPM."""
    exonic_series = pd.Series(exonic_bp, dtype=float)
    olfr_gids = _mouse_olfr_gene_ids(symbol_by_gene)
    cohort_registry: list[dict] = []
    cell_line_registry: list[dict] = []
    source_rows: list[dict] = []
    cohort_matrices: list[tuple[str, str, list[str], list[str], pd.DataFrame]] = []
    cell_line_matrices: list[tuple[str, str, str, list[str], pd.DataFrame]] = []

    def _qc_cols(tpm_frame: pd.DataFrame, cols: list[str]) -> list[str]:
        sh5 = _olfr_share_ge5(tpm_frame[cols], olfr_gids)
        sh2 = _olfr_share_ge2(tpm_frame[cols], olfr_gids)
        return [c for c in cols if _passes_olfr_qc(sh5, c, olfr_share_ge2=sh2)]

    # 1. MC38 (C57BL/6 colorectal carcinoma, GSE355313, n=4 in-vivo subcutaneous tumors A1..A4)
    p_mc38 = input_dir / "GSE355313_gene_count.csv.gz"
    source_rows.append(
        {
            "source_id": "gse355313-mc38",
            "pillar": "tumor_rna",
            "filename": p_mc38.name,
            "unit": "TPM (from native ENSMUSG counts + gene_length)",
            "strain": "C57BL/6 (H-2b)",
            "bytes": p_mc38.stat().st_size,
            "sha256": _sha256(p_mc38),
        }
    )
    df_mc38 = pd.read_csv(p_mc38)
    df_mc38["gene_id"] = df_mc38["gene_id"].astype(str).str.split(".").str[0]
    df_mc38 = df_mc38.drop_duplicates("gene_id").set_index("gene_id")
    tpm_mc38 = _counts_to_tpm(
        df_mc38[["A1", "A2", "A3", "A4"]], df_mc38["gene_length"].astype(float)
    )
    mc38_cols = _qc_cols(tpm_mc38, ["A1", "A2", "A3", "A4"])
    peg_mc38 = _project_peg_matrix(tpm_mc38[mc38_cols], groups_df)
    mc38_sids = [f"MC38_{c}" for c in mc38_cols]
    peg_mc38.columns = mc38_sids
    cohort_matrices.append(
        ("gse355313", "MC38", mc38_sids, [f"GSE355313:{c}" for c in mc38_cols], peg_mc38)
    )
    cohort_registry.append(
        {
            "cancer_code": "MC38",
            "label": "MC38 subcutaneous colon adenocarcinoma",
            "model_kind": "syngeneic_graft",
            "strain": "C57BL/6",
            "mhc_haplotype": "H-2b",
            "source_accession": "GSE355313",
            "n_samples": len(mc38_cols),
            "native_feature_space": "Ensembl gene (ENSMUSG)",
            "quantification": "linear TPM from raw counts and gene_length",
        }
    )

    # 2-4. B16F10 (n=3), CT26 (n=4), LLC (n=3) in-vivo PBS control tumors (GSE334005, linear TPM)
    p_334 = input_dir / "GSE334005_RNAseq_CT26_B16F10_LLC_tpm.tsv.gz"
    source_rows.append(
        {
            "source_id": "gse334005-syngeneic-tpm",
            "pillar": "tumor_rna",
            "filename": p_334.name,
            "unit": "TPM",
            "strain": "C57BL/6 (B16F10, LLC) & BALB/c (CT26)",
            "bytes": p_334.stat().st_size,
            "sha256": _sha256(p_334),
        }
    )
    df_334 = pd.read_csv(p_334, sep="\t")
    df_334["_gid"] = df_334["gene_id"].astype(str).map(entrez_to_ens)
    df_334 = df_334.dropna(subset=["_gid"]).drop_duplicates("_gid").set_index("_gid")
    pbs_raw_cols = [c for c in df_334.columns if "_PBS_" in c]
    tpm_334 = df_334[pbs_raw_cols].astype(float)
    pbs_cols = _qc_cols(tpm_334, pbs_raw_cols)
    peg_334 = _project_peg_matrix(tpm_334[pbs_cols], groups_df)
    for code, prefix, strain, hap, label in [
        ("B16F10", "B16_PBS_", "C57BL/6", "H-2b", "B16-F10 subcutaneous melanoma"),
        ("CT26", "CT26_PBS_", "BALB/c", "H-2d", "CT26 subcutaneous colon carcinoma"),
        ("LLC", "LLC_PBS_", "C57BL/6", "H-2b", "Lewis lung carcinoma (LLC) subcutaneous graft"),
    ]:
        c_sub = [c for c in pbs_cols if c.startswith(prefix)]
        cohort_matrices.append(
            ("gse334005", code, c_sub, [f"GSE334005:{c}" for c in c_sub], peg_334[c_sub])
        )
        cohort_registry.append(
            {
                "cancer_code": code,
                "label": label,
                "model_kind": "syngeneic_graft",
                "strain": strain,
                "mhc_haplotype": hap,
                "source_accession": "GSE334005",
                "n_samples": len(c_sub),
                "native_feature_space": "NCBI Entrez GeneID -> MGI -> ENSMUSG",
                "quantification": "author linear TPM",
            }
        )

    # 5. KP_LUAD (C57BL/6 primary Kras;Trp53 lung adenocarcinoma GEMM, GSE277076, n=10 sgControl primary tumors)
    p_kp = input_dir / "GSE277076_202212051509_X_13772_I_raw.txt.gz"
    source_rows.append(
        {
            "source_id": "gse277076-kp-luad",
            "pillar": "tumor_rna",
            "filename": p_kp.name,
            "unit": "TPM (from raw counts)",
            "strain": "C57BL/6 Kras;Trp53 GEMM (H-2b)",
            "bytes": p_kp.stat().st_size,
            "sha256": _sha256(p_kp),
        }
    )
    df_kp = pd.read_csv(p_kp, sep="\t", index_col=0)
    df_kp["_gid"] = df_kp.index.astype(str).map(sym_to_ens)
    kp_raw_cols = [
        "AF1567",
        "AH1551",
        "AH1746",
        "AS1614",
        "AS1698",
        "AS1707",
        "AS1710",
        "AS1711",
        "AS1712",
        "AU1855",
    ]
    df_kp = df_kp.dropna(subset=["_gid"]).groupby("_gid", sort=False)[kp_raw_cols].sum()
    tpm_kp = _counts_to_tpm(df_kp[kp_raw_cols], exonic_series)
    kp_cols = _qc_cols(tpm_kp, kp_raw_cols)
    peg_kp = _project_peg_matrix(tpm_kp[kp_cols], groups_df)
    kp_sids = [f"KP_{c}" for c in kp_cols]
    peg_kp.columns = kp_sids
    cohort_matrices.append(
        ("gse277076", "KP_LUAD", kp_sids, [f"GSE277076:{c}" for c in kp_cols], peg_kp)
    )
    cohort_registry.append(
        {
            "cancer_code": "KP_LUAD",
            "label": "Primary Kras;Trp53 lung adenocarcinoma GEMM",
            "model_kind": "primary_gemm",
            "strain": "C57BL/6",
            "mhc_haplotype": "H-2b",
            "source_accession": "GSE277076",
            "n_samples": len(kp_cols),
            "native_feature_space": "MGI/Ensembl official symbol -> ENSMUSG",
            "quantification": "linear TPM from raw counts and Ensembl 115 exonic_bp",
        }
    )

    # 6. BMPC_PRAD (FVB primary & metastatic MYC;Pten prostate adenocarcinoma GEMM, GSE287166, n=6)
    df_bmpc = pd.read_csv(input_dir / "GSE287166_NormalizedCounts.csv.gz", index_col=0)
    df_bmpc["_gid"] = df_bmpc.index.astype(str).map(sym_to_ens)
    df_bmpc = df_bmpc.dropna(subset=["_gid"]).drop_duplicates("_gid").set_index("_gid")
    bmpc_raw_cols = ["BMPC_Pri1", "BMPC_Pri2", "BMPC_Pri3", "BMPC_Met1", "BMPC_Met2", "BMPC_Met3"]
    tpm_bmpc = _counts_to_tpm(df_bmpc[bmpc_raw_cols], exonic_series)
    bmpc_cols = _qc_cols(tpm_bmpc, bmpc_raw_cols)
    if bmpc_cols:
        peg_bmpc = _project_peg_matrix(tpm_bmpc[bmpc_cols], groups_df)
        cohort_matrices.append(
            ("gse287166", "BMPC_PRAD", bmpc_cols, [f"GSE287166:{c}" for c in bmpc_cols], peg_bmpc)
        )
        cohort_registry.append(
            {
                "cancer_code": "BMPC_PRAD",
                "label": "BMPC MYC;Pten primary & metastatic prostate adenocarcinoma GEMM",
                "model_kind": "primary_gemm",
                "strain": "FVB",
                "mhc_haplotype": "H-2q",
                "source_accession": "GSE287166",
                "n_samples": len(bmpc_cols),
                "native_feature_space": "MGI/Ensembl official symbol -> ENSMUSG",
                "quantification": "linear TPM from normalized counts and Ensembl 115 exonic_bp",
            }
        )

    # Pure in-vitro cell lines moved out of in-vivo CA admission: 4T1 & P815
    p_4t1 = input_dir / "GSE332912_TPM_values.csv.gz"
    source_rows.append(
        {
            "source_id": "gse332912-4t1",
            "pillar": "tumor_rna",
            "filename": p_4t1.name,
            "unit": "TPM",
            "strain": "BALB/c (H-2d, 4T1 mammary carcinoma cell line)",
            "bytes": p_4t1.stat().st_size,
            "sha256": _sha256(p_4t1),
        }
    )
    df_4t1 = pd.read_csv(p_4t1)
    df_4t1["ID"] = df_4t1["ID"].astype(str).str.split(".").str[0]
    df_4t1 = df_4t1.drop_duplicates("ID").set_index("ID")
    tpm_4t1 = df_4t1[["XW1", "XW2", "XW3"]].astype(float)
    cols_4t1 = _qc_cols(tpm_4t1, ["XW1", "XW2", "XW3"])
    peg_4t1 = _project_peg_matrix(tpm_4t1[cols_4t1], groups_df)
    cell_line_matrices.append(("gse332912", "4T1", "MAMMARY", cols_4t1, peg_4t1))
    cell_line_registry.append(
        {
            "model_id": "4T1",
            "cancer_code": "MAMMARY",
            "label": "4T1 triple-negative mammary carcinoma cell line",
            "strain": "BALB/c",
            "mhc_haplotype": "H-2d",
            "source_accession": "GSE332912",
            "n_samples": len(cols_4t1),
            "native_feature_space": "Ensembl gene (ENSMUSG)",
            "quantification": "author linear TPM",
        }
    )

    p_p815 = input_dir / "GSE181773_gene_fpkm.txt.gz"
    source_rows.append(
        {
            "source_id": "gse181773-p815",
            "pillar": "tumor_rna",
            "filename": p_p815.name,
            "unit": "TPM (from native ENSMUSG FPKM)",
            "strain": "DBA/2 (H-2d, P815 mastocytoma cell line)",
            "bytes": p_p815.stat().st_size,
            "sha256": _sha256(p_p815),
        }
    )
    df_p815 = pd.read_csv(
        p_p815,
        sep="\t",
        usecols=["gene_id", "FPKM.NC_1", "FPKM.NC_2", "FPKM.NC_3"],
    )
    df_p815["gene_id"] = df_p815["gene_id"].astype(str).str.split(".").str[0]
    df_p815 = df_p815.groupby("gene_id", sort=False)[["FPKM.NC_1", "FPKM.NC_2", "FPKM.NC_3"]].sum()
    tpm_p815 = _fpkm_to_tpm(df_p815)
    p815_cols = _qc_cols(tpm_p815, ["FPKM.NC_1", "FPKM.NC_2", "FPKM.NC_3"])
    peg_p815 = _project_peg_matrix(tpm_p815[p815_cols], groups_df)
    cell_line_matrices.append(("gse181773", "P815", "MAST", p815_cols, peg_p815))
    cell_line_registry.append(
        {
            "model_id": "P815",
            "cancer_code": "MAST",
            "label": "P815 mastocytoma cell line (native DBA/2 source of P1A/Trap1a)",
            "strain": "DBA/2",
            "mhc_haplotype": "H-2d",
            "source_accession": "GSE181773",
            "n_samples": len(p815_cols),
            "native_feature_space": "Ensembl gene (ENSMUSG)",
            "quantification": "within-sample linear TPM from FPKM",
        }
    )

    if extra_dir.is_dir():
        # 7-8. EMT6 (BALB/c mammary graft) & RM1 (C57BL/6 prostate graft) in-vivo PBS tumors (GSE334006)
        p334_6 = extra_dir / "GSE334006_RNAseq_RM1_EMT6_tpm.tsv.gz"
        if p334_6.is_file():
            source_rows.append(
                {
                    "source_id": "gse334006-rm1-emt6-tpm",
                    "pillar": "tumor_rna",
                    "filename": p334_6.name,
                    "unit": "TPM",
                    "strain": "C57BL/6 (RM1) & BALB/c (EMT6) in-vivo grafts",
                    "bytes": p334_6.stat().st_size,
                    "sha256": _sha256(p334_6),
                }
            )
            df334_6 = pd.read_csv(p334_6, sep="\t")
            df334_6["_gid"] = df334_6["gene_id"].astype(str).map(entrez_to_ens)
            df334_6 = df334_6.dropna(subset=["_gid"]).drop_duplicates("_gid").set_index("_gid")
            pbs334_6 = [c for c in df334_6.columns if "_PBS_" in c]
            tpm334_6 = df334_6[pbs334_6].astype(float)
            qc334_6 = _qc_cols(tpm334_6, pbs334_6)
            peg334_6 = _project_peg_matrix(tpm334_6[qc334_6], groups_df)
            for code, pfx, strain, hap, lbl in (
                ("EMT6", "EMT6_PBS_", "BALB/c", "H-2d", "EMT6 mammary carcinoma in-vivo graft"),
                ("RM1", "RM1_PBS_", "C57BL/6", "H-2b", "RM1 prostate carcinoma in-vivo graft"),
            ):
                cs_sub = [c for c in qc334_6 if c.startswith(pfx)]
                if cs_sub:
                    cohort_matrices.append(
                        (
                            "gse334006",
                            code,
                            cs_sub,
                            [f"GSE334006:{c}" for c in cs_sub],
                            peg334_6[cs_sub],
                        )
                    )
                    cohort_registry.append(
                        {
                            "cancer_code": code,
                            "label": lbl,
                            "model_kind": "syngeneic_graft",
                            "strain": strain,
                            "mhc_haplotype": hap,
                            "source_accession": "GSE334006",
                            "n_samples": len(cs_sub),
                            "native_feature_space": "NCBI Entrez GeneID -> MGI -> ENSMUSG",
                            "quantification": "author linear TPM",
                        }
                    )

        # 9. B78_MEL (GSE304809, C57BL/6 B78 melanoma in-vivo PBS grafts Sam3, Sam4, Sam5)
        p304 = extra_dir / "GSE304809_raw_counts_all_samples.tsv.gz"
        if p304.is_file():
            df304 = pd.read_csv(p304, sep="\t")
            df304["_gid"] = df304["Gene"].astype(str).map(sym_to_ens)
            df304 = df304.dropna(subset=["_gid"]).drop_duplicates("_gid").set_index("_gid")
            b78_raw = ["Sam3", "Sam4", "Sam5"]
            tpm304 = _counts_to_tpm(df304[b78_raw], exonic_series)
            b78_cols = _qc_cols(tpm304, b78_raw)
            if b78_cols:
                source_rows.append(
                    {
                        "source_id": "gse304809-b78-melanoma",
                        "pillar": "tumor_rna",
                        "filename": p304.name,
                        "unit": "TPM (from RSEM raw counts)",
                        "strain": "C57BL/6 (H-2b, B78 melanoma in-vivo PBS grafts)",
                        "bytes": p304.stat().st_size,
                        "sha256": _sha256(p304),
                    }
                )
                peg304 = _project_peg_matrix(tpm304[b78_cols], groups_df)
                b78_sids = [f"B78_{c}" for c in b78_cols]
                peg304.columns = b78_sids
                cohort_matrices.append(
                    (
                        "gse304809",
                        "B78_MEL",
                        b78_sids,
                        [f"GSE304809:{c}" for c in b78_cols],
                        peg304,
                    )
                )
                cohort_registry.append(
                    {
                        "cancer_code": "B78_MEL",
                        "label": "B78 amelanotic melanoma subcutaneous graft",
                        "model_kind": "syngeneic_graft",
                        "strain": "C57BL/6",
                        "mhc_haplotype": "H-2b",
                        "source_accession": "GSE304809",
                        "n_samples": len(b78_cols),
                        "native_feature_space": "MGI/Ensembl official symbol -> ENSMUSG",
                        "quantification": "linear TPM from raw counts and Ensembl 115 exonic_bp",
                    }
                )

        # 10-13. Orthotopic & autochthonous murine gliomas (GSE341165: GL261, CT-2A, SB28, MADR PBS tumors)
        p341 = extra_dir / "GSE341165_MurineGliomaBulkRNAseq_STAR_GeneCounts.GEO.txt.gz"
        if p341.is_file():
            source_rows.append(
                {
                    "source_id": "gse341165-murine-glioma-tumors",
                    "pillar": "tumor_rna",
                    "filename": p341.name,
                    "unit": "TPM (from STAR gene counts)",
                    "strain": "C57BL/6 orthotopic & autochthonous gliomas (GL261, CT2A, SB28, MADR)",
                    "bytes": p341.stat().st_size,
                    "sha256": _sha256(p341),
                }
            )
            df341 = pd.read_csv(p341, sep="\t")
            df341["_gid"] = df341["Sample"].astype(str).map(sym_to_ens)
            gli_pbs_cols = [c for c in df341.columns if c != "Sample" and "-PBS-" in c]
            df341 = df341.dropna(subset=["_gid"]).groupby("_gid", sort=False)[gli_pbs_cols].sum()
            tpm341 = _counts_to_tpm(df341[gli_pbs_cols], exonic_series)
            qc341 = _qc_cols(tpm341, gli_pbs_cols)
            peg341 = _project_peg_matrix(tpm341[qc341], groups_df)
            for code, tok, mkind, lbl in (
                (
                    "GL261_TUMOR",
                    "-GL261-PBS-",
                    "syngeneic_graft",
                    "GL261 orthotopic intracranial glioma",
                ),
                (
                    "CT2A_TUMOR",
                    "-CT2A-PBS-",
                    "syngeneic_graft",
                    "CT-2A orthotopic high-grade astrocytoma",
                ),
                (
                    "SB28_TUMOR",
                    "-SB28-PBS-",
                    "syngeneic_graft",
                    "SB28 orthotopic poorly immunogenic glioblastoma",
                ),
                (
                    "MADR_GLIOMA",
                    "-MADR-GBO-PBS-",
                    "primary_gemm",
                    "MADR-mEGFRvIII autochthonous glioma",
                ),
            ):
                cs_g = [c for c in qc341 if tok in c]
                if cs_g:
                    cohort_matrices.append(
                        (
                            "gse341165",
                            code,
                            cs_g,
                            [f"GSE341165:{c}" for c in cs_g],
                            peg341[cs_g],
                        )
                    )
                    cohort_registry.append(
                        {
                            "cancer_code": code,
                            "label": lbl,
                            "model_kind": mkind,
                            "strain": "C57BL/6",
                            "mhc_haplotype": "H-2b",
                            "source_accession": "GSE341165",
                            "n_samples": len(cs_g),
                            "native_feature_space": "MGI/Ensembl official symbol -> ENSMUSG",
                            "quantification": "linear TPM from STAR raw counts and Ensembl 115 exonic_bp",
                        }
                    )

        # Note: GSE322844 (DEN_HCC) is excluded because its GEO file is DESeq2 size-factor
        # normalized counts (not FPKM) with only 106 measured Olfr genes (<200 gDNA QC floor).

        # Additional pure in-vitro murine cancer cell lines: EO771, Hepa1-6, ID8, GL261_LINE, MB49, MOC1, MOC22
        p309 = extra_dir / "GSE309307_raw_counts-mouse.txt.gz"
        if p309.is_file():
            source_rows.append(
                {
                    "source_id": "gse309307-eo771-line",
                    "pillar": "tumor_rna",
                    "filename": p309.name,
                    "unit": "TPM (from native ENSMUSG raw counts)",
                    "strain": "C57BL/6 (H-2b, EO771 mammary carcinoma line WT untreated)",
                    "bytes": p309.stat().st_size,
                    "sha256": _sha256(p309),
                }
            )
            df309 = pd.read_csv(p309, sep="\t")
            df309.index = df309.index.astype(str).str.split(".").str[0]
            df309 = df309[~df309.index.duplicated(keep="first")]
            eo_raw = [c for c in df309.columns if str(c).startswith("WT_") and "_T" not in str(c)]
            tpm309 = _counts_to_tpm(df309[eo_raw], exonic_series)
            eo_qc = _qc_cols(tpm309, eo_raw)
            if eo_qc:
                peg309 = _project_peg_matrix(tpm309[eo_qc], groups_df)
                cell_line_matrices.append(("gse309307", "EO771", "MAMMARY", eo_qc, peg309))
                cell_line_registry.append(
                    {
                        "model_id": "EO771",
                        "cancer_code": "MAMMARY",
                        "label": "EO771 mammary adenocarcinoma cell line (WT untreated)",
                        "strain": "C57BL/6",
                        "mhc_haplotype": "H-2b",
                        "source_accession": "GSE309307",
                        "n_samples": len(eo_qc),
                        "native_feature_space": "Ensembl gene (ENSMUSG)",
                        "quantification": "linear TPM from raw counts and Ensembl 115 exonic_bp",
                    }
                )

        p329 = extra_dir / "GSE329164_gene.count.matrix.annotation.csv.gz"
        if p329.is_file():
            source_rows.append(
                {
                    "source_id": "gse329164-hepa16-line",
                    "pillar": "tumor_rna",
                    "filename": p329.name,
                    "unit": "TPM (from native ENSMUSG raw counts)",
                    "strain": "C57BL/6L (H-2b, Hepa1-6 hepatoma cell line DMSO vehicle)",
                    "bytes": p329.stat().st_size,
                    "sha256": _sha256(p329),
                }
            )
            df329 = pd.read_csv(p329, usecols=["Gene id", "Control1", "Control2", "Control3"])
            df329["Gene id"] = df329["Gene id"].astype(str).str.split(".").str[0]
            df329 = df329.drop_duplicates("Gene id").set_index("Gene id")
            hepa_raw = ["Control1", "Control2", "Control3"]
            tpm329 = _counts_to_tpm(df329[hepa_raw], exonic_series)
            hepa_qc = _qc_cols(tpm329, hepa_raw)
            if hepa_qc:
                peg329 = _project_peg_matrix(tpm329[hepa_qc], groups_df)
                cell_line_matrices.append(("gse329164", "Hepa1-6", "HCC", hepa_qc, peg329))
                cell_line_registry.append(
                    {
                        "model_id": "Hepa1-6",
                        "cancer_code": "HCC",
                        "label": "Hepa1-6 hepatocellular carcinoma cell line (DMSO controls)",
                        "strain": "C57BL/6L",
                        "mhc_haplotype": "H-2b",
                        "source_accession": "GSE329164",
                        "n_samples": len(hepa_qc),
                        "native_feature_space": "Ensembl gene (ENSMUSG)",
                        "quantification": "linear TPM from raw counts and Ensembl 115 exonic_bp",
                    }
                )

        p349_3 = extra_dir / "GSE349387_OVCAR5_OVCAR8_ID8_Vehicle_NDNB25_expression_matrix.tsv.gz"
        if p349_3.is_file():
            source_rows.append(
                {
                    "source_id": "gse349387-id8-line",
                    "pillar": "tumor_rna",
                    "filename": p349_3.name,
                    "unit": "TPM (from native ENSMUSG counts)",
                    "strain": "C57BL/6 (H-2b, ID8 ovarian carcinoma cell line vehicle)",
                    "bytes": p349_3.stat().st_size,
                    "sha256": _sha256(p349_3),
                }
            )
            id8_raw = [
                "ID8_Vehicle_Rep1_count",
                "ID8_Vehicle_Rep2_count",
                "ID8_Vehicle_Rep3_count",
            ]
            df349_3 = pd.read_csv(p349_3, sep="\t", usecols=["gene_id", *id8_raw])
            df349_3 = df349_3[df349_3["gene_id"].astype(str).str.startswith("ENSMUSG")].copy()
            df349_3["gene_id"] = df349_3["gene_id"].astype(str).str.split(".").str[0]
            df349_3 = df349_3.drop_duplicates("gene_id").set_index("gene_id")
            tpm349_3 = _counts_to_tpm(df349_3[id8_raw], exonic_series)
            id8_qc = _qc_cols(tpm349_3, id8_raw)
            if id8_qc:
                peg349_3 = _project_peg_matrix(tpm349_3[id8_qc], groups_df)
                cell_line_matrices.append(("gse349387", "ID8", "OV", id8_qc, peg349_3))
                cell_line_registry.append(
                    {
                        "model_id": "ID8",
                        "cancer_code": "OV",
                        "label": "ID8 ovarian surface epithelial carcinoma cell line (vehicle)",
                        "strain": "C57BL/6",
                        "mhc_haplotype": "H-2b",
                        "source_accession": "GSE349387",
                        "n_samples": len(id8_qc),
                        "native_feature_space": "Ensembl gene (ENSMUSG)",
                        "quantification": "linear TPM from expected counts and Ensembl 115 exonic_bp",
                    }
                )

        p349_6 = extra_dir / "GSE349688_Processed-Data-File.txt.gz"
        if p349_6.is_file():
            source_rows.append(
                {
                    "source_id": "gse349688-gl261-line",
                    "pillar": "tumor_rna",
                    "filename": p349_6.name,
                    "unit": "TPM (native ENSMUSG)",
                    "strain": "C57BL/6 (H-2b, GL261 glioma cell line untreated controls)",
                    "bytes": p349_6.stat().st_size,
                    "sha256": _sha256(p349_6),
                }
            )
            gl_cl_raw = ["TPM (Control-1)", "TPM (Control-2)", "TPM (Control-3)"]
            df349_6 = pd.read_csv(
                p349_6,
                sep="\t",
                encoding="utf-16",
                comment="#",
                usecols=["Gene ID", *gl_cl_raw],
            )
            df349_6["Gene ID"] = df349_6["Gene ID"].astype(str).str.split(".").str[0]
            df349_6 = df349_6.drop_duplicates("Gene ID").set_index("Gene ID")
            tpm349_6 = df349_6[gl_cl_raw].astype(float)
            gl_cl_qc = _qc_cols(tpm349_6, gl_cl_raw)
            if gl_cl_qc:
                peg349_6 = _project_peg_matrix(tpm349_6[gl_cl_qc], groups_df)
                cell_line_matrices.append(("gse349688", "GL261_LINE", "GLIOMA", gl_cl_qc, peg349_6))
                cell_line_registry.append(
                    {
                        "model_id": "GL261_LINE",
                        "cancer_code": "GLIOMA",
                        "label": "GL261 glioma cell line (in-vitro untreated controls)",
                        "strain": "C57BL/6",
                        "mhc_haplotype": "H-2b",
                        "source_accession": "GSE349688",
                        "n_samples": len(gl_cl_qc),
                        "native_feature_space": "Ensembl gene (ENSMUSG)",
                        "quantification": "author linear TPM",
                    }
                )

        p350 = extra_dir / "GSE350232_tpm.txt.gz"
        if p350.is_file():
            source_rows.append(
                {
                    "source_id": "gse350232-mb49-line",
                    "pillar": "tumor_rna",
                    "filename": p350.name,
                    "unit": "TPM (native ENSMUSG)",
                    "strain": "C57BL/6 (H-2b, MB49 bladder carcinoma cell line controls)",
                    "bytes": p350.stat().st_size,
                    "sha256": _sha256(p350),
                }
            )
            mb_raw = ["C_2", "C_3", "C_4"]
            df350 = pd.read_csv(p350, sep="\t", usecols=["GeneID", *mb_raw])
            df350["GeneID"] = df350["GeneID"].astype(str).str.split(".").str[0]
            df350 = df350.drop_duplicates("GeneID").set_index("GeneID")
            tpm350 = df350[mb_raw].astype(float)
            mb_qc = _qc_cols(tpm350, mb_raw)
            if mb_qc:
                peg350 = _project_peg_matrix(tpm350[mb_qc], groups_df)
                cell_line_matrices.append(("gse350232", "MB49", "BLCA", mb_qc, peg350))
                cell_line_registry.append(
                    {
                        "model_id": "MB49",
                        "cancer_code": "BLCA",
                        "label": "MB49 urothelial bladder carcinoma cell line (control medium)",
                        "strain": "C57BL/6",
                        "mhc_haplotype": "H-2b",
                        "source_accession": "GSE350232",
                        "n_samples": len(mb_qc),
                        "native_feature_space": "Ensembl gene (ENSMUSG)",
                        "quantification": "author linear TPM",
                    }
                )

        for moc_fn, moc_id, moc_cols_raw, moc_lbl in (
            (
                "GSE326892_MOC1expression.txt.gz",
                "MOC1",
                ["A1", "A2", "A3"],
                "MOC1 indolent immunogenic oral squamous carcinoma cell line",
            ),
            (
                "GSE326892_MOC22expression.txt.gz",
                "MOC22",
                ["A7", "A8", "A9"],
                "MOC22 aggressive oral squamous carcinoma cell line",
            ),
        ):
            p_moc = extra_dir / moc_fn
            if p_moc.is_file():
                df_moc = pd.read_csv(p_moc, sep="\t")
                df_moc["_gid"] = df_moc["id"].astype(str).map(sym_to_ens)
                df_moc = df_moc.dropna(subset=["_gid"]).drop_duplicates("_gid").set_index("_gid")
                cnt_moc = np.round(np.power(2.0, df_moc[moc_cols_raw].astype(float)) - 1.0).clip(
                    lower=0.0
                )
                tpm_moc = _counts_to_tpm(cnt_moc, exonic_series)
                moc_qc = _qc_cols(tpm_moc, moc_cols_raw)
                if moc_qc:
                    source_rows.append(
                        {
                            "source_id": f"gse326892-{moc_id.lower()}-line",
                            "pillar": "tumor_rna",
                            "filename": p_moc.name,
                            "unit": "TPM (from log2(count+1) raw counts)",
                            "strain": f"C57BL/6 (H-2b, {moc_id} oral cancer cell line controls)",
                            "bytes": p_moc.stat().st_size,
                            "sha256": _sha256(p_moc),
                        }
                    )
                    peg_moc = _project_peg_matrix(tpm_moc[moc_qc], groups_df)
                    cell_line_matrices.append(("gse326892", moc_id, "HNSCC", moc_qc, peg_moc))
                    cell_line_registry.append(
                        {
                            "model_id": moc_id,
                            "cancer_code": "HNSCC",
                            "label": moc_lbl,
                            "strain": "C57BL/6",
                            "mhc_haplotype": "H-2b",
                            "source_accession": "GSE326892",
                            "n_samples": len(moc_qc),
                            "native_feature_space": "MGI/Ensembl official symbol -> ENSMUSG",
                            "quantification": "linear TPM from HTSeq raw counts and Ensembl 115 exonic_bp",
                        }
                    )

    # 15–35. Expanded in-vivo primary GEMM, carcinogen, and syngeneic mouse cohorts (+21 cohorts)
    # mapped via shipped AA21 all-isoform sequence-anchored synonym index (oncoref.species_synonyms)
    eff_intake = intake_dir if intake_dir is not None else DEFAULT_INTAKE_DIR
    if eff_intake.is_dir():
        syn_idx = load_species_synonyms("mouse")

        def _admit_cohort(
            src_id: str,
            acc: str,
            code: str,
            label: str,
            model_kind: str,
            strain: str,
            mhc: str,
            feature_space: str,
            quant: str,
            gene_tpm: pd.DataFrame,
            file_paths: list[Path],
            sample_to_patient: dict[str, str] | None = None,
        ) -> None:
            all_cols = list(gene_tpm.columns)
            qc_cols = _qc_cols(gene_tpm, all_cols)
            if not qc_cols:
                return
            for fp in file_paths:
                if fp.is_file():
                    source_rows.append(
                        {
                            "source_id": src_id if len(file_paths) == 1 else f"{src_id}-{fp.stem}",
                            "pillar": "tumor_rna",
                            "filename": fp.name,
                            "unit": quant,
                            "strain": f"{strain} ({mhc})",
                            "bytes": fp.stat().st_size,
                            "sha256": _sha256(fp),
                        }
                    )
            peg_m = _project_peg_matrix(gene_tpm[qc_cols], groups_df)
            p_ids = [
                (sample_to_patient.get(c, f"{acc}:{c}") if sample_to_patient else f"{acc}:{c}")
                for c in qc_cols
            ]
            cohort_matrices.append((src_id, code, qc_cols, p_ids, peg_m))
            cohort_registry.append(
                {
                    "cancer_code": code,
                    "label": label,
                    "model_kind": model_kind,
                    "strain": strain,
                    "mhc_haplotype": mhc,
                    "source_accession": acc,
                    "n_samples": len(qc_cols),
                    "native_feature_space": feature_space,
                    "quantification": quant,
                }
            )

        ms_dir = eff_intake / "mouse"
        ms2_dir = eff_intake / "mouse_v2"

        # 15. SCLC_GEMM (GSE89660, n=14 primary RPM & RPR2 SCLC GEMMs)
        p896 = ms_dir / "GSE89660" / "GSE89660_RPM_RPR2_fpkm.txt.gz"
        if p896.is_file():
            df896 = pd.read_csv(p896, sep="\t", index_col=0)
            df896.columns = [c.strip() for c in df896.columns]
            tpm896 = _map_matrix_via_synonyms(df896, syn_idx, is_counts=False)
            _admit_cohort(
                "gse89660-sclc-gemm",
                "GSE89660",
                "SCLC_GEMM",
                "Primary Rb1;Trp53;Myc / Rbl2 small-cell lung cancer GEMM",
                "primary_gemm",
                "Mixed C57BL/6;129",
                "H-2b",
                "Sequence-anchored symbol -> ENSMUSG",
                "linear TPM from full-transcriptome FPKM",
                tpm896,
                [p896],
            )

        # 16. HGSOC_INVIVO (GSE242835, n=38 in-vivo IB/IP high-grade serous ovarian tumors, excluding 65 cell lines)
        p242 = ms_dir / "GSE242835" / "GSE242835_tpm_matrix_mouse.csv.gz"
        p242_ann = ms_dir / "GSE242835" / "GSE242835_mouse_sample_annotation.csv.gz"
        if p242.is_file() and p242_ann.is_file():
            ann242 = pd.read_csv(p242_ann)
            inv242 = ann242[ann242["Tissue type"].isin(["IB tumour", "IP tumour"])][
                "Sample code"
            ].tolist()
            df242 = pd.read_csv(p242, index_col=0)
            inv242 = [c for c in inv242 if c in df242.columns]
            tpm242 = _map_matrix_via_synonyms(
                df242[inv242], syn_idx, is_counts=False, already_tpm=True
            )
            _admit_cohort(
                "gse242835-hgsoc-invivo",
                "GSE242835",
                "HGSOC_INVIVO",
                "High-grade serous ovarian carcinoma orthotopic/IP in-vivo tumors",
                "syngeneic_graft",
                "C57BL/6 & FVB/N",
                "H-2b/H-2q",
                "Sequence-anchored symbol -> ENSMUSG",
                "author linear TPM",
                tpm242,
                [p242],
            )

        # 17. MPNST_GEMM (GSE172221, n=22 primary mouse MPNST GEMMs on GPL24247)
        p172_tar = ms_dir / "GSE172221" / "GSE172221_RAW.tar"
        p172_sm = ms_dir / "GSE172221" / "GSE172221-GPL24247_series_matrix.txt.gz"
        if p172_tar.is_file() and p172_sm.is_file():
            sm172 = _parse_geo_series_matrix(p172_sm)
            mouse_gsms_172 = set(sm172["gsm"])
            cols172 = {}
            with tarfile.open(p172_tar) as tf:
                for name in tf.getnames():
                    gsm = Path(name).name.split("_")[0]
                    if gsm not in mouse_gsms_172:
                        continue
                    mem = tf.extractfile(name)
                    if not mem:
                        continue
                    with gzip.open(mem, "rt") as gfh:
                        tdf = pd.read_csv(gfh, sep="\t", usecols=["geneID", "TPM"])
                    tdf["geneID"] = tdf["geneID"].astype(str).str.split(".").str[0]
                    cols172[gsm] = tdf.drop_duplicates("geneID").set_index("geneID")["TPM"]
            if cols172:
                tpm172 = _map_matrix_via_synonyms(
                    pd.DataFrame(cols172), syn_idx, is_counts=False, already_tpm=True
                )
                _admit_cohort(
                    "gse172221-mpnst-gemm",
                    "GSE172221",
                    "MPNST_GEMM",
                    "Primary malignant peripheral nerve sheath tumor GEMM",
                    "primary_gemm",
                    "C57BL/6",
                    "H-2b",
                    "Ensembl gene (ENSMUSG)",
                    "author RSEM linear TPM",
                    tpm172,
                    [p172_tar],
                )

        # 18. OSA_GEMM (GSE226634, n=6 primary Osx1-Cre;Rb1;Trp53 osteosarcoma GEMMs)
        p226 = ms_dir / "GSE226634" / "GSE226634_counts_allsamples.csv.gz"
        if p226.is_file():
            df226 = pd.read_csv(p226, index_col=0)
            tpm226 = _map_matrix_via_synonyms(
                df226, syn_idx, is_counts=True, lengths_bp=exonic_series
            )
            _admit_cohort(
                "gse226634-osa-gemm",
                "GSE226634",
                "OSA_GEMM",
                "Primary Osx1-Cre;Rb1;Trp53 osteosarcoma GEMM",
                "primary_gemm",
                "C57BL/6",
                "H-2b",
                "Ensembl gene (ENSMUSG)",
                "linear TPM from raw counts and Ensembl 115 exonic_bp",
                tpm226,
                [p226],
            )

        # 19. OSCC_4NQO (GSE229289, n=6 primary invasive 4NQO oral squamous cell carcinomas;
        # excludes pre-invasive Carcinoma in situ / Dysplasia / Hyperplasia / Normal)
        p229 = ms_dir / "GSE229289" / "GSE229289_readcount_table.txt.gz"
        p229_sm = ms_dir / "GSE229289" / "GSE229289_series_matrix.txt.gz"
        if p229.is_file() and p229_sm.is_file():
            sm229 = _parse_geo_series_matrix(p229_sm)
            oscc_cols = []
            for r in sm229.itertuples(index=False):
                if "invasive carcinoma" in str(getattr(r, "c1", "")).lower():
                    m_tok = re.search(r"\(([A-Z]\d+)\)", str(r.title))
                    if m_tok:
                        oscc_cols.append(m_tok.group(1))
            df229 = pd.read_csv(p229, sep="\t", index_col=0)
            oscc_cols = [c for c in oscc_cols if c in df229.columns]
            tpm229 = _map_matrix_via_synonyms(
                df229[oscc_cols], syn_idx, is_counts=True, lengths_bp=exonic_series
            )
            _admit_cohort(
                "gse229289-oscc-4nqo",
                "GSE229289",
                "OSCC_4NQO",
                "Primary invasive 4NQO carcinogen-induced oral squamous cell carcinoma",
                "carcinogen_primary",
                "C57BL/6",
                "H-2b",
                "Ensembl gene (ENSMUSG)",
                "linear TPM from raw counts and Ensembl 115 exonic_bp",
                tpm229,
                [p229],
            )

        # 20. BLCA_BBN (GSE220999, n=24 BBN-derived BURP urothelial bladder syngeneic allografts)
        p220 = ms_dir / "GSE220999" / "GSE220999_BURP_rsem.gene.estimated.counts.csv.gz"
        if p220.is_file():
            df220 = pd.read_csv(p220, index_col=0)
            tpm220 = _map_matrix_via_synonyms(
                df220, syn_idx, is_counts=True, lengths_bp=exonic_series
            )
            _admit_cohort(
                "gse220999-blca-bbn",
                "GSE220999",
                "BLCA_BBN",
                "BBN-derived BURP urothelial bladder carcinoma syngeneic allografts",
                "syngeneic_graft",
                "C57BL/6",
                "H-2b",
                "Ensembl gene (ENSMUSG)",
                "linear TPM from RSEM counts and Ensembl 115 exonic_bp",
                tpm220,
                [p220],
            )

        # 21. PDAC_KPC (GSE290898, n=24 autochthonous KPC pancreatic ductal adenocarcinoma)
        p290 = ms_dir / "GSE290898" / "GSE290898_normCounts_Pancreata_KPC_Controls.txt.gz"
        if p290.is_file():
            df290 = pd.read_csv(p290, sep="\t").set_index("ENSMUSG")
            kpc_cols = [c for c in df290.columns if c.startswith("KPC_")]
            tpm290 = _map_matrix_via_synonyms(
                df290[kpc_cols], syn_idx, is_counts=True, lengths_bp=exonic_series
            )
            _admit_cohort(
                "gse290898-pdac-kpc",
                "GSE290898",
                "PDAC_KPC",
                "Primary autochthonous KPC pancreatic ductal adenocarcinoma GEMM",
                "primary_gemm",
                "C57BL/6",
                "H-2b",
                "Ensembl gene (ENSMUSG)",
                "linear TPM from normalized counts and Ensembl 115 exonic_bp",
                tpm290,
                [p290],
            )

        # 22. NB_MYCN (GSE179550, n=6 vehicle-treated syngeneic 9464D/975A2 TH-MYCN-derived allografts)
        p179 = ms_dir / "GSE179550" / "GSE179550_RAW.tar"
        if p179.is_file():
            cols179 = {}
            with tarfile.open(p179) as tf:
                for name in tf.getnames():
                    if "veh" not in name.lower():
                        continue
                    mem = tf.extractfile(name)
                    if not mem:
                        continue
                    with gzip.open(mem, "rt") as gfh:
                        tdf = pd.read_csv(gfh, sep="\t")
                    cols179[Path(name).name.replace(".txt.gz", "")] = tdf.set_index(tdf.columns[0])[
                        tdf.columns[1]
                    ]
            if cols179:
                tpm179 = _map_matrix_via_synonyms(pd.DataFrame(cols179), syn_idx, is_counts=False)
                _admit_cohort(
                    "gse179550-nb-mycn",
                    "GSE179550",
                    "NB_MYCN",
                    "Syngeneic 9464D/975A2 neuroblastoma allografts (vehicle)",
                    "syngeneic_graft",
                    "C57BL/6",
                    "H-2b",
                    "Ensembl gene (ENSMUSG)",
                    "linear TPM from full-transcriptome FPKM",
                    tpm179,
                    [p179],
                )

        # 23. MEL_BP_GEMM (GSE151134, n=6 primary Braf;Pten cutaneous melanoma GEMMs)
        p151 = ms_dir / "GSE151134" / "GSE151134_RawCounts_6samples.xlsx"
        if p151.is_file():
            df151 = pd.read_excel(p151).dropna(subset=["Geneid"]).set_index("Geneid")
            mel_cols = [
                c
                for c in ("KO_9", "KO_10", "KO_11", "WT_12", "WT_13", "WT_14")
                if c in df151.columns
            ]
            tpm151 = _map_matrix_via_synonyms(
                df151[mel_cols], syn_idx, is_counts=True, lengths_bp=exonic_series
            )
            _admit_cohort(
                "gse151134-mel-bp-gemm",
                "GSE151134",
                "MEL_BP_GEMM",
                "Primary 4-OHT Braf;Pten cutaneous melanoma GEMM",
                "primary_gemm",
                "C57BL/6",
                "H-2b",
                "Ensembl gene (ENSMUSG)",
                "linear TPM from raw counts and Ensembl 115 exonic_bp",
                tpm151,
                [p151],
            )

        # 24. MEL_M1M4 (GSE144946, n=29 untreated/isotype in-vivo M1–M4 melanoma allografts)
        p144 = ms_dir / "GSE144946" / "GSE144946_GEO_GlennRNAseq46_rpkm.txt.gz"
        p144_sm = ms_dir / "GSE144946" / "GSE144946_series_matrix.txt.gz"
        if p144.is_file() and p144_sm.is_file():
            sm144 = _parse_geo_series_matrix(p144_sm)
            keep144 = []
            for r in sm144.itertuples(index=False):
                if "cell line" in str(r.source).lower():
                    continue
                tr = str(getattr(r, "c2", "")).lower()
                if "untreated" in tr or "isotype" in tr:
                    keep144.append(str(r.title).strip().split()[-1])
            df144 = pd.read_csv(p144, sep="\t", index_col=0)
            keep144 = [c for c in keep144 if c in df144.columns]
            tpm144 = _map_matrix_via_synonyms(df144[keep144], syn_idx, is_counts=False)
            _admit_cohort(
                "gse144946-mel-m1m4",
                "GSE144946",
                "MEL_M1M4",
                "M1–M4 genetically diverse melanoma in-vivo allografts (untreated/isotype)",
                "syngeneic_graft",
                "C57BL/6",
                "H-2b",
                "Sequence-anchored symbol -> ENSMUSG",
                "linear TPM from full-transcriptome RPKM",
                tpm144,
                [p144],
            )

        # 25. CRC_AOMDSS (GSE178145, n=6 primary AOM/DSS colorectal tumors)
        p178 = ms_dir / "GSE178145" / "GSE178145_count_table.txt.gz"
        p178_sm = ms_dir / "GSE178145" / "GSE178145_series_matrix.txt.gz"
        if p178.is_file() and p178_sm.is_file():
            sm178 = _parse_geo_series_matrix(p178_sm)
            crc_pref = []
            for r in sm178.itertuples(index=False):
                tp = str(getattr(r, "c1", "")).lower()
                if "week-7" in tp or "week-10" in tp:
                    m_tok = re.search(r"\[([^\]]+)\]", str(r.title))
                    if m_tok:
                        crc_pref.append(m_tok.group(1))
            df178 = pd.read_csv(p178, sep="\t", index_col=0)
            crc_cols = [c for c in df178.columns if any(c.startswith(p) for p in crc_pref)]
            tpm178 = _map_matrix_via_synonyms(
                df178[crc_cols], syn_idx, is_counts=True, lengths_bp=exonic_series
            )
            _admit_cohort(
                "gse178145-crc-aomdss",
                "GSE178145",
                "CRC_AOMDSS",
                "Primary AOM/DSS carcinogen-induced colorectal carcinoma",
                "carcinogen_primary",
                "C57BL/6",
                "H-2b",
                "Ensembl gene (ENSMUSG)",
                "linear TPM from raw counts and Ensembl 115 exonic_bp",
                tpm178,
                [p178],
            )

        # 26. MAMMARY_PYMT (GSE196626, n=12 primary MMTV-PyMT mammary GEMMs)
        p196 = ms_dir / "GSE196626" / "GSE196626_Gene_Raw_Counts.txt.gz"
        if p196.is_file():
            df196 = pd.read_csv(p196, sep="\t").set_index("Gene_ID")
            jmg_cols = [c for c in df196.columns if c.startswith("JMG")]
            tpm196 = _map_matrix_via_synonyms(
                df196[jmg_cols], syn_idx, is_counts=True, lengths_bp=exonic_series
            )
            _admit_cohort(
                "gse196626-mammary-pymt",
                "GSE196626",
                "MAMMARY_PYMT",
                "Primary MMTV-PyMT mammary carcinoma GEMM",
                "primary_gemm",
                "C57BL/6J",
                "H-2b",
                "Ensembl gene (ENSMUSG)",
                "linear TPM from raw counts and Ensembl 115 exonic_bp",
                tpm196,
                [p196],
            )

        # 27. MAMMARY_MULTI (GSE124821, n=175 untreated in-vivo multi-GEMM mammary/TNBC tumors)
        p124 = ms_dir / "GSE124821" / "GSE124821_In_Vivo_Normalized_Matrix.txt.gz"
        if p124.is_file():
            with gzip.open(p124, "rt", errors="replace") as fh:
                meta124 = {}
                for _ in range(25):
                    ln = fh.readline().rstrip("\r\n")
                    if ln:
                        p_tok = ln.split("\t")
                        meta124[p_tok[0]] = p_tok[1:]
            df124 = pd.read_csv(p124, sep="\t", skiprows=25, index_col=0, low_memory=False)
            untreated_124 = [
                bs
                for bs, tr in zip(
                    meta124.get("biosample_accession", []), meta124.get("Treatment", [])
                )
                if tr.strip().lower() in {"no", "untreated", "none"} and bs in df124.columns
            ]
            tpm124 = _map_matrix_via_synonyms(
                df124[untreated_124], syn_idx, is_counts=True, lengths_bp=exonic_series
            )
            _admit_cohort(
                "gse124821-mammary-multi",
                "GSE124821",
                "MAMMARY_MULTI",
                "Multi-GEMM untreated in-vivo mammary / TNBC tumor atlas",
                "primary_gemm",
                "FVB/BALB/c/C57BL/6",
                "H-2q/H-2d/H-2b",
                "Sequence-anchored symbol -> ENSMUSG",
                "linear TPM from UQ-normalized counts and Ensembl 115 exonic_bp",
                tpm124,
                [p124],
            )

        # 28. MAMMARY_MM9 (GSE150928, n=49 primary mammary GEMMs across 49 distinct mice)
        p150 = eff_intake / "GSE150928" / "GSE150928_metomic.RNASeq335Final.anno_rpkm.txt.gz"
        p150_spec = (
            ROOT / "docs" / "audits" / "animal-tumor-intake-20261130" / "mouse-specimens.csv"
        )
        if p150.is_file() and p150_spec.is_file():
            ms_spec = pd.read_csv(p150_spec)
            staged_150 = ms_spec[ms_spec["status"] == "staged"]
            df150 = pd.read_csv(p150, sep="\t", index_col=0)
            prim_map_150 = {
                r.source_id: f"GSE150928:{r.animal_id}"
                for r in staged_150.itertuples(index=False)
                if r.source_id in df150.columns
            }
            if prim_map_150:
                tpm150 = _map_matrix_via_synonyms(
                    df150[list(prim_map_150.keys())], syn_idx, is_counts=False
                )
                _admit_cohort(
                    "gse150928-mammary-mm9",
                    "GSE150928",
                    "MAMMARY_MM9",
                    "Primary MMTV-PyMT/Myc/Neu mammary GEMM cohort (49 distinct mice)",
                    "primary_gemm",
                    "Multi-strain (FVB/CAST/MOLF/BL10/BL6)",
                    "H-2q/H-2b/multi",
                    "AA21 sequence-anchored mm9 symbol -> GRCm39 ENSMUSG",
                    "linear TPM from full-transcriptome RPKM",
                    tpm150,
                    [p150],
                    sample_to_patient=prim_map_150,
                )

        # 29. SS_SNF5_GEMM (GSE153856, n=22 primary SS18-SSX synovial sarcoma & Smarcb1-/- tumors)
        p153 = ms2_dir / "GSE153856" / "GSE153856_hSS2_Snf5_counts.txt.gz"
        if p153.is_file():
            df153 = pd.read_csv(p153, sep="\t", index_col=0)
            tpm153 = _map_matrix_via_synonyms(
                df153, syn_idx, is_counts=True, lengths_bp=exonic_series
            )
            _admit_cohort(
                "gse153856-ss-snf5-gemm",
                "GSE153856",
                "SS_SNF5_GEMM",
                "Primary SS18-SSX synovial sarcoma and Smarcb1-/- mouse tumor GEMM",
                "primary_gemm",
                "C57BL/6",
                "H-2b",
                "Ensembl gene (ENSMUSG)",
                "linear TPM from raw counts and Ensembl 115 exonic_bp",
                tpm153,
                [p153],
            )

        # 30. SS18SSX_GEMM (GSE269772, n=46 primary SS18::SSX1/2 synovial sarcoma GEMMs)
        p269_a = ms2_dir / "GSE269772" / "GSE269772_21411_counts.txt.gz"
        p269_b = ms2_dir / "GSE269772" / "GSE269772_22643_counts.txt.gz"
        if p269_a.is_file() and p269_b.is_file():
            df269_a = pd.read_csv(p269_a, sep="\t", index_col=0)
            df269_b = pd.read_csv(p269_b, sep="\t", index_col=0)
            df269 = df269_a.join(df269_b, how="inner")
            tpm269 = _map_matrix_via_synonyms(
                df269, syn_idx, is_counts=True, lengths_bp=exonic_series
            )
            _admit_cohort(
                "gse269772-ss18ssx-gemm",
                "GSE269772",
                "SS18SSX_GEMM",
                "Primary SS18::SSX1/2 synovial sarcoma GEMM",
                "primary_gemm",
                "C57BL/6",
                "H-2b",
                "Ensembl gene (ENSMUSG)",
                "linear TPM from raw counts and Ensembl 115 exonic_bp",
                tpm269,
                [p269_a, p269_b],
            )

        # 31. NEPC_GEMM (GSE271053, n=40 primary NPp53SBT2 neuroendocrine & adenocarcinoma prostate GEMMs;
        # excludes 3 cross-batch control technical duplicates flagged in GEO series matrix)
        p271 = ms2_dir / "GSE271053" / "GSE271053_raw_counts.txt.gz"
        p271_sm = ms2_dir / "GSE271053" / "GSE271053_series_matrix.txt.gz"
        if p271.is_file():
            df271 = pd.read_csv(p271, sep=r"\s+")
            if p271_sm.is_file():
                sm271 = _parse_geo_series_matrix(p271_sm)
                drop271 = {
                    str(r.title).strip()
                    for r in sm271.itertuples(index=False)
                    if "cross batch control" in str(getattr(r, "c1", "")).lower()
                }
                keep271 = [c for c in df271.columns if c not in drop271]
                df271 = df271[keep271]
            tpm271 = _map_matrix_via_synonyms(
                df271, syn_idx, is_counts=True, lengths_bp=exonic_series
            )
            _admit_cohort(
                "gse271053-nepc-gemm",
                "GSE271053",
                "NEPC_GEMM",
                "Primary NPp53SBT2 neuroendocrine & adenocarcinoma prostate GEMM",
                "primary_gemm",
                "C57BL/6",
                "H-2b",
                "Sequence-anchored symbol -> ENSMUSG",
                "linear TPM from raw counts and Ensembl 115 exonic_bp",
                tpm271,
                [p271],
            )

        # 32. CCRCC_VHL_GEMM (GSE275231, n=10 primary Vhl-deficient clear-cell kidney tumors Mus_T1..10)
        p275 = ms2_dir / "GSE275231" / "GSE275231_Raw_gene_count.txt.gz"
        if p275.is_file():
            df275 = pd.read_csv(p275, sep="\t").set_index("gene_id")
            t_cols_275 = [c for c in df275.columns if c.startswith("Mus_T")]
            len275 = df275["gene_length"] if "gene_length" in df275.columns else None
            tpm275 = _map_matrix_via_synonyms(
                df275[t_cols_275],
                syn_idx,
                is_counts=True,
                lengths_bp=exonic_series,
                custom_lengths=len275,
            )
            _admit_cohort(
                "gse275231-ccrcc-vhl-gemm",
                "GSE275231",
                "CCRCC_VHL_GEMM",
                "Primary Vhl-deficient clear-cell renal cell carcinoma GEMM",
                "primary_gemm",
                "C57BL/6",
                "H-2b",
                "Ensembl gene (ENSMUSG)",
                "linear TPM from raw counts and gene_length",
                tpm275,
                [p275],
            )

        # 33. RMS_GEMM (GSE283870, n=8 primary aP2-Cre;SmoM2 & Ptch-/- rhabdomyosarcoma bulk tumors)
        p283 = (
            ms2_dir
            / "GSE283870"
            / "GSE283870_HATLE-304077-STRANDED_RSEM_gene_TPM.2023-09-07_01-48-33.txt.gz"
        )
        if p283.is_file():
            df283 = pd.read_csv(p283, sep="\t").set_index("geneID")
            rms_cols = [
                "2630539_MEH689",
                "2630540_MEH690",
                "2630541_MEH691",
                "2630542_MEH692",
                "2630543_MEH693",
                "2630544_MEH694",
                "2630545_MEH695",
                "2630546_MEH696",
            ]
            rms_cols = [c for c in rms_cols if c in df283.columns]
            tpm283 = _map_matrix_via_synonyms(
                df283[rms_cols], syn_idx, is_counts=False, already_tpm=True
            )
            _admit_cohort(
                "gse283870-rms-gemm",
                "GSE283870",
                "RMS_GEMM",
                "Primary aP2-Cre;SmoM2 and Ptch1-/- rhabdomyosarcoma GEMM",
                "primary_gemm",
                "C57BL/6",
                "H-2b",
                "Ensembl gene (ENSMUSG)",
                "author stranded RSEM linear TPM",
                tpm283,
                [p283],
            )

        # 34. CSCC_GEMM (GSE300269, n=6 primary K14-Cre;Trp53 & Wwox;Trp53 cutaneous SCC tumors)
        p300 = ms2_dir / "GSE300269" / "GSE300269_raw_counts.txt.gz"
        if p300.is_file():
            df300 = pd.read_csv(p300, sep="\t", index_col=0)
            scc_cols = [c for c in df300.columns if "scc" in c.lower()]
            tpm300 = _map_matrix_via_synonyms(
                df300[scc_cols], syn_idx, is_counts=True, lengths_bp=exonic_series
            )
            _admit_cohort(
                "gse300269-cscc-gemm",
                "GSE300269",
                "CSCC_GEMM",
                "Primary K14-Cre;Trp53 / Wwox cutaneous squamous cell carcinoma GEMM (FACS-sorted tumor cells)",
                "primary_gemm",
                "C57BL/6",
                "H-2b",
                "Ensembl gene (ENSMUSG)",
                "linear TPM from raw counts and Ensembl 115 exonic_bp",
                tpm300,
                [p300],
            )

        # 35. STS_TWIST2_GEMM (GSE344298, n=9 primary Twist2+ FN-RMS & UPS soft-tissue sarcomas)
        p344_a = ms2_dir / "GSE344298" / "GSE344298_TPKT_counts_renamed.csv.gz"
        p344_b = ms2_dir / "GSE344298" / "GSE344298_TPMT_counts_renamed.csv.gz"
        if p344_a.is_file() and p344_b.is_file():
            df344_a = (
                pd.read_csv(p344_a).set_index("Geneid").drop(columns=["gene_name"], errors="ignore")
            )
            df344_b = (
                pd.read_csv(p344_b).set_index("Geneid").drop(columns=["gene_name"], errors="ignore")
            )
            df344 = df344_a.join(df344_b, how="inner")
            tpm344 = _map_matrix_via_synonyms(
                df344, syn_idx, is_counts=True, lengths_bp=exonic_series
            )
            _admit_cohort(
                "gse344298-sts-twist2-gemm",
                "GSE344298",
                "STS_TWIST2_GEMM",
                "Primary Twist2+ FN-RMS & UPS soft-tissue sarcoma GEMM (FACS-sorted tumor cells)",
                "primary_gemm",
                "C57BL/6",
                "H-2b",
                "Ensembl gene (ENSMUSG)",
                "linear TPM from raw counts and Ensembl 115 exonic_bp",
                tpm344,
                [p344_a, p344_b],
            )

    eids_list = groups_df["entity_id"].tolist()
    non_unsafe_mask = np.array([eid not in unsafe_eids for eid in eids_list], dtype=bool)
    best_below10: dict[str, tuple[float, str, str, str, str]] = {}
    tumor_rows: list[dict] = []

    for src_id, code, s_cols, p_ids, peg_mat in cohort_matrices:
        if not s_cols:
            continue
        arr = peg_mat[s_cols].to_numpy(dtype=np.float64)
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

    return (
        pd.DataFrame(tumor_rows),
        pd.DataFrame(cl_rows),
        pd.DataFrame(cohort_registry),
        pd.DataFrame(cell_line_registry),
        source_rows,
    )


def build_all(
    ens_dir: Path,
    input_dir: Path,
    out_root: Path,
    extra_dir: Path | None = None,
    intake_dir: Path | None = None,
    census_dir: Path | None = None,
    abc_dir: Path | None = None,
    organs_dir: Path | None = None,
    exclude_nucleus: bool = False,
) -> dict:
    eff_extra = extra_dir if extra_dir is not None else DEFAULT_EXTRA_DIR
    eff_intake = intake_dir if intake_dir is not None else DEFAULT_INTAKE_DIR
    eff_census = census_dir if census_dir is not None else DEFAULT_CENSUS_DIR
    eff_abc = abc_dir if abc_dir is not None else DEFAULT_ABC_DIR
    eff_organs = organs_dir if organs_dir is not None else DEFAULT_ORGANS_DIR
    print("1/6 Qualifying Ensembl 115 GRCm39 proteome & 31-mer cDNA mapping risk...", flush=True)
    ref, groups_df, seq_df, exonic_bp, symbol_by_gene, mapping_risk_df, ens_sources = (
        load_ensembl115_mouse_reference(ens_dir)
    )
    coding_genes = set(symbol_by_gene)
    risk_gids = set(
        mapping_risk_df.loc[mapping_risk_df["mapping_risk"].astype(bool), "gene_id"].astype(str)
    )
    print(
        f"    PEGs={len(groups_df):,}, sequences={len(seq_df):,}, coding_genes={len(coding_genes):,}",
        flush=True,
    )

    print("2/6 Building MGI / Entrez / Ensembl crosswalks...", flush=True)
    mgi_to_ens, entrez_to_ens, sym_to_ens = build_mgi_crosswalks(
        input_dir, coding_genes, symbol_by_gene
    )
    print(
        f"    MGI->ENS={len(mgi_to_ens):,}, Entrez->ENS={len(entrez_to_ens):,}, Symbol->ENS={len(sym_to_ens):,}",
        flush=True,
    )

    print(
        "3/6 Aggregating Bgee 15.2, GSE219045, WT liver & 16-compartment reproductive/embryo TPM panels...",
        flush=True,
    )
    comp_normals, comp_repro, rna_gates, confirmed_organs, norm_sources = (
        load_bgee_and_normal_panels(
            input_dir, eff_extra, groups_df, exonic_bp, symbol_by_gene, entrez_to_ens, sym_to_ens
        )
    )
    print(
        f"    normal_obs={len(comp_normals):,}, repro_obs={len(comp_repro):,}, rna_gates={len(rna_gates):,}",
        flush=True,
    )

    print(
        "4/6 Evaluating ImmGen/splenic/IL-15/IL-2 immune RNA, MGI GXD TS28 protein, Tabula Muris & Census 10x UMI...",
        flush=True,
    )
    imm_gates, imm_sources = load_mouse_immune_panels(
        input_dir, eff_extra, groups_df, exonic_bp, symbol_by_gene, sym_to_ens
    )
    gxd_gates, gxd_sources = load_mgi_gxd_protein_gates(
        input_dir, groups_df, mgi_to_ens, confirmed_organs
    )
    tm_umi_df, tm_sources = load_tabula_muris_rare_cell_umi(input_dir, sym_to_ens)
    census_umi_df, census_sources = load_mouse_census_rare_cell_umi(
        eff_census, coding_genes, exclude_nucleus=exclude_nucleus
    )
    abc_umi_df, abc_sources = load_mouse_abc_brain_umi(eff_abc, coding_genes)
    organ_umi_df, organ_sources = load_mouse_organ_scrna_umi(eff_organs, coding_genes)
    umi_df = _merge_rare_cell_umi_frames([tm_umi_df, census_umi_df, abc_umi_df, organ_umi_df])
    tm_sources = tm_sources + census_sources + abc_sources + organ_sources
    print(
        f"    imm_gates={len(imm_gates):,}, gxd_gates={len(gxd_gates):,}, "
        f"tm_umi={len(tm_umi_df):,}, census_umi={len(census_umi_df):,}, "
        f"abc_umi={len(abc_umi_df):,}, organ_umi={len(organ_umi_df):,}, merged_umi={len(umi_df):,}",
        flush=True,
    )

    all_gates = pd.concat([rna_gates, imm_gates, gxd_gates], ignore_index=True)
    unsafe_eids = set(all_gates.loc[all_gates["unsafe"].astype(bool), "entity_id"].astype(str))

    print(
        "5/6 Loading in-vivo murine tumor cohorts (baseline + 21 expanded GEMM/carcinogen cohorts) & 9 pure cell lines...",
        flush=True,
    )
    comp_tumors, comp_cell_lines, cohort_df, cell_line_df, tumor_sources = load_mouse_tumor_cohorts(
        input_dir,
        eff_extra,
        groups_df,
        exonic_bp,
        symbol_by_gene,
        entrez_to_ens,
        sym_to_ens,
        risk_gids,
        unsafe_eids,
        intake_dir=eff_intake,
    )
    print(
        f"    tumor_obs={len(comp_tumors):,}, cohorts={len(cohort_df)} ({int(cohort_df['n_samples'].sum())} in-vivo samples), cell_lines={len(cell_line_df)}",
        flush=True,
    )

    # Fold managed Phase 1 oocyte TPM, Phase 2 placental trophoblast UMI-CPM, and Phase 3 spermatogenesis UMI-CPM evidence
    mouse_dev_ev = developmental.developmental_evidence(species="mouse", qualifying_only=True)
    mouse_dev_tpm_rows: list[dict] = []
    mouse_dev_umi_rows: list[dict] = []
    for dr in mouse_dev_ev.to_dict("records"):
        dsrc = str(dr["source_id"])
        dunit = str(dr["unit"])
        raw_comp = str(dr["anatomical_compartment"])
        dcomp = raw_comp if raw_comp in {"ovary", "placenta", "testis"} else "embryo"
        if dunit == "TPM":
            dscope = "reproductive" if dcomp in {"ovary", "placenta", "testis"} else "developmental"
            rec_m: dict[str, object] = {
                "entity_id": str(dr["entity_id"]),
                "source_id": dsrc,
                "sample_id": f"{dsrc}:{dcomp}",
                "participant_id": f"{dsrc}:replicated",
                "scope": dscope,
                "compartment": dcomp,
                "tissue": dcomp,
                "value": float(dr["max_value"]),
                "comparison_id": COMPARISON_ID,
                "unit": "TPM",
                "qc_pass": True,
                "identity_resolved": True,
            }
            if dscope == "developmental":
                rec_m["cells"] = 100
                rec_m["positive_cells"] = 100
                rec_m["developmental_stage"] = str(dr.get("developmental_window") or "embryonic")
                rec_m["source_context"] = "embryo"
            mouse_dev_tpm_rows.append(rec_m)
        elif dunit in {"CPM", "UMI-CPM"} and float(dr["detection_pct"]) >= 10.0:
            mouse_dev_umi_rows.append(
                {
                    "entity_id": str(dr["entity_id"]),
                    "source_id": dsrc,
                    "compartment": dcomp,
                    "unit": "UMI-CPM",
                    "value": float(dr["max_value"]),
                    "detection_pct": float(dr["detection_pct"]),
                    "n_replicates_at_10x": int(dr["n_embryos_at_10x"]),
                    "qualifies_cell_supported": True,
                }
            )
    if mouse_dev_tpm_rows:
        comp_repro = pd.concat([comp_repro, pd.DataFrame(mouse_dev_tpm_rows)], ignore_index=True)
    comp_dev_umi = pd.DataFrame(mouse_dev_umi_rows) if mouse_dev_umi_rows else None
    for msrc_id in (
        "gse200470_mouse_oocyte",
        "gse152248_mouse_placenta_snrna",
        "gse109033_mouse_testis_scrna",
        "gse66582_mouse_preimplantation",
        "emtab6967_mouse_gastrulation",
    ):
        smeta = developmental.source_metadata(msrc_id)
        art_key = str(smeta["artifacts"][0])
        art_spec = reference_data.REFERENCE_SOURCES[art_key]
        norm_sources.append(
            {
                "source_id": msrc_id,
                "pillar": "reproductive_and_developmental_rna",
                "filename": str(art_spec["filename"]),
                "unit": str(smeta["unit"]),
                "strain": str(smeta["study"]),
                "bytes": int(art_spec["bytes"]),
                "sha256": str(art_spec["sha256"]),
            }
        )

    print(
        "6/6 Running SpeciesScreeningSpec & 16-compartment HostContext sex-restriction...",
        flush=True,
    )
    spec = SpeciesScreeningSpec(
        species="mouse",
        reference=ref,
        policy_id=POLICY_SCHEMA_ID,
        comparison_id=COMPARISON_ID,
        comparability_reference="oncoref.mouse-grcm39-panel.2026-12-04.2",
        comparison_unit="TPM",
        required_normal_contexts=REQUIRED_BGEE_NORMAL_CONTEXTS,
        anatomy=anatomy_for_species("mouse"),
        rare_cell_provenance_resolver=resolve_mouse_rare_cell_provenance,
    )
    res = evaluate_species_catalog(
        spec,
        groups_df,
        sequences=seq_df,
        normal_gates=all_gates,
        rare_cell_counts=umi_df,
        mapping_risk=mapping_risk_df,
        confirmed_rare_cell_organs=confirmed_organs,
        comparison_normals=comp_normals,
        comparison_reproductive=comp_repro,
        comparison_tumors=comp_tumors,
        comparison_cell_lines=comp_cell_lines if not comp_cell_lines.empty else None,
        comparison_developmental_umi_cpm=comp_dev_umi,
    )

    cat = res.catalog.copy()
    # Populate full 16-compartment host_exposure for EVERY entity in the catalog (so HostContext works on all rows)
    full_host_exposure: dict[str, dict[str, dict]] = {eid: {} for eid in cat["entity_id"]}
    for r in comp_repro.itertuples(index=False):
        is_dev = r.scope == "developmental"
        prev = full_host_exposure[r.entity_id].get(r.compartment)
        if prev is None or r.value > prev["max_tpm"]:
            full_host_exposure[r.entity_id][str(r.compartment)] = {
                "coverage": "measured",
                "max_tpm": round(float(r.value), 6),
                "max_ntpm": None,
                "protein_status": "not_assessed",
                "scope_complete": not is_dev,
            }
    if comp_dev_umi is not None and not comp_dev_umi.empty:
        for ur in comp_dev_umi.itertuples(index=False):
            ueid = str(ur.entity_id)
            ucomp = str(ur.compartment)
            uval = round(float(ur.value), 3)
            if ueid not in full_host_exposure:
                continue
            prev = full_host_exposure[ueid].get(ucomp)
            if prev is None:
                full_host_exposure[ueid][ucomp] = {
                    "coverage": "measured",
                    "max_tpm": None,
                    "max_umi_cpm": uval,
                    "unit": "UMI-CPM",
                    "max_ntpm": None,
                    "protein_status": "not_assessed",
                    "scope_complete": False,
                }
            else:
                prev_umi = prev.get("max_umi_cpm")
                if prev_umi is None or uval > float(prev_umi):
                    prev["max_umi_cpm"] = uval

    # Add human-parity convenience columns used by CLI/reports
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

    # Re-verify sex_restriction_class & sex_restriction_code against full_host_exposure
    sex_df = classify_sex_restriction(cat, species="mouse", host_evidence=full_host_exposure)
    sex_class_map = (
        sex_df.set_index("entity_id")["sex_restriction_class"].to_dict() if not sex_df.empty else {}
    )
    sex_code_map = (
        sex_df.set_index("entity_id")["sex_restriction_code"].to_dict() if not sex_df.empty else {}
    )
    cat["sex_restriction_class"] = cat["entity_id"].map(sex_class_map).fillna("")
    cat["sex_restriction_code"] = cat["entity_id"].map(sex_code_map).fillna("")

    data_dir = out_root / "oncoref" / "data"
    mouse_dir = data_dir / "species" / "mouse"
    mouse_dir.mkdir(parents=True, exist_ok=True)

    cat_path = data_dir / "mouse-target-selection.csv.gz"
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
    exp_path = data_dir / "mouse-host-exposure.csv.gz"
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
    seq_path = data_dir / "mouse-proteome-sequences.csv.gz"
    # Preserve existing mouse-proteome-sequences.csv.gz byte-for-byte when Ensembl 115 sequences are unchanged
    write_seq = not seq_path.exists()
    if not write_seq:
        existing_seq = pd.read_csv(seq_path, compression="gzip", keep_default_na=False)
        existing_seq["matches_representative_sequence"] = (
            existing_seq["matches_representative_sequence"].astype(str).eq("True")
        )
        if not existing_seq.equals(seq_out.reset_index(drop=True)):
            write_seq = True
    if write_seq:
        seq_out.to_csv(
            seq_path,
            index=False,
            compression={"method": "gzip", "mtime": 0},
            lineterminator="\n",
        )

    all_sources_df = pd.DataFrame(
        ens_sources + norm_sources + imm_sources + gxd_sources + tm_sources + tumor_sources
    ).drop_duplicates("source_id")
    all_sources_df = all_sources_df[
        ["source_id", "pillar", "filename", "unit", "strain", "bytes", "sha256"]
    ]
    all_sources_df.to_csv(mouse_dir / "screening-sources.csv", index=False, lineterminator="\n")

    mouse_assay_meta: dict[str, tuple[str, str, str, str, str]] = {
        "GSE355313": ("polyA", "unknown", "fresh_frozen", "featureCounts", ""),
        "GSE334005": ("polyA", "stranded", "fresh_frozen", "other", "42705862"),
        "GSE277076": ("polyA", "unknown", "fresh_frozen", "HTSeq", ""),
        "GSE334006": ("polyA", "stranded", "fresh_frozen", "other", "42705862"),
        "GSE341165": ("polyA", "unknown", "fresh_frozen", "STAR_counts", ""),
        "GSE89660": ("polyA", "stranded", "fresh_frozen", "STAR_RSEM", "28089889"),
        "GSE242835": ("polyA", "unknown", "fresh_frozen", "Kallisto", "37957414"),
        "GSE172221": ("ribo_depleted", "stranded", "fresh_frozen", "STAR_RSEM", "34647023"),
        "GSE226634": ("ribo_depleted", "unknown", "fresh_frozen", "STAR_counts", "37871911"),
        "GSE229289": ("polyA", "stranded", "fresh_frozen", "STAR_counts", "37669022"),
        "GSE220999": ("polyA", "unknown", "fresh_frozen", "STAR_RSEM", "36816919"),
        "GSE290898": ("polyA", "unknown", "fresh_frozen", "other", "41564862"),
        "GSE179550": ("polyA", "unknown", "fresh_frozen", "HISAT2_counts", "34844980"),
        "GSE151134": ("polyA", "unknown", "fresh_frozen", "STAR_counts", "33953176;36868570"),
        "GSE144946": ("exome_capture", "unknown", "fresh_frozen", "other", "32284588;37173324"),
        "GSE178145": ("polyA", "unknown", "fresh_frozen", "Cufflinks", "35712778;38012744"),
        "GSE196626": ("polyA", "unknown", "fresh_frozen", "STAR_counts", "40316741"),
        "GSE124821": ("polyA", "unknown", "fresh_frozen", "Salmon", "31730857;40624726;42599213"),
        "GSE150928": ("polyA", "unknown", "fresh_frozen", "other", ""),
        "GSE153856": ("polyA", "stranded", "fresh_frozen", "STAR_RSEM", "34078620"),
        "GSE269772": ("ribo_depleted", "stranded", "fresh_frozen", "featureCounts", "41423472"),
        "GSE271053": ("polyA", "unknown", "fresh_frozen", "Kallisto", "39253480;42207152"),
        "GSE275231": ("polyA", "unknown", "fresh_frozen", "other", "39365820"),
        "GSE283870": ("ribo_depleted", "stranded", "fresh_frozen", "STAR_RSEM", "40996886"),
        "GSE300269": ("ribo_depleted", "stranded", "fresh_frozen", "Salmon", "41984841"),
        "GSE344298": ("polyA", "stranded", "fresh_frozen", "featureCounts", "42789298"),
        "GSE332912": ("polyA", "unknown", "fresh_cell_line", "STAR_counts", ""),
        "GSE181773": ("polyA", "stranded", "fresh_cell_line", "other", ""),
        "GSE309307": ("polyA", "unknown", "fresh_cell_line", "featureCounts", "42704368"),
        "GSE329164": ("polyA", "unknown", "fresh_cell_line", "HISAT2_counts", "42855467"),
        "GSE349387": ("polyA", "stranded", "fresh_cell_line", "STAR_counts", ""),
        "GSE349688": ("polyA", "unknown", "fresh_cell_line", "other", ""),
        "GSE350232": ("polyA", "stranded", "fresh_cell_line", "HISAT2_counts", ""),
    }
    for df_reg, is_cl in ((cohort_df, False), (cell_line_df, True)):
        for col_idx, col_name in enumerate(
            ("library_selection", "strandedness", "preservation", "quantifier", "source_pmid")
        ):
            df_reg[col_name] = [
                "fresh_cell_line"
                if (is_cl and col_name == "preservation")
                else mouse_assay_meta.get(str(acc), ("unknown", "unknown", "unknown", "other", ""))[
                    col_idx
                ]
                for acc in df_reg["source_accession"].astype(str)
            ]

    cohort_df.to_csv(mouse_dir / "tumor-cohorts.csv", index=False, lineterminator="\n")
    cell_line_df.to_csv(mouse_dir / "cell-lines.csv", index=False, lineterminator="\n")

    cat_sha = _sha256(cat_path)
    exp_sha = _sha256(exp_path)
    seq_sha = _sha256(seq_path)
    if "representative_transcripts" in cat.columns:
        import gzip

        rep_doc = {
            "schema": "oncoref.species-representative-transcripts.v1",
            "species": "mouse",
            "taxon_id": 10090,
            "catalog_data_sha256": cat_sha,
            "sequences_sha256": seq_sha,
            "rows": [json.loads(raw) for raw in cat["representative_transcripts"]],
        }
        (mouse_dir / "representative-transcripts.json.gz").write_bytes(
            gzip.compress(
                json.dumps(rep_doc, separators=(",", ":")).encode("utf-8"),
                compresslevel=9,
                mtime=0,
            )
        )

    loci_count = int(cat["member_gene_ids"].map(json.loads).map(len).sum())
    summary_payload = {
        "schema": "oncoref.species-target-selection-metadata.v1",
        "taxon_id": 10090,
        "species": "mouse",
        "scientific_name": "Mus musculus",
        "selection_status": "evaluated",
        "policy_id": POLICY_SCHEMA_ID,
        "comparison_id": COMPARISON_ID,
        "comparison_unit": "TPM",
        "reference": ref.as_dict(),
        "data_sha256": cat_sha,
        "data_bytes": cat_path.stat().st_size,
        "host_exposure_sha256": exp_sha,
        "host_exposure_bytes": exp_path.stat().st_size,
        "sequences_sha256": seq_sha,
        "sequences_bytes": seq_path.stat().st_size,
        "required_normal_contexts": sorted(REQUIRED_BGEE_NORMAL_CONTEXTS),
        "measured_reproductive_compartments": sorted(
            {r.compartment for r in comp_repro.itertuples(index=False)}
        ),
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
    (mouse_dir / "target-selection.json").write_text(json.dumps(summary_payload, indent=2) + "\n")
    print("DONE! Summary:", json.dumps(summary_payload["summary"], indent=2), flush=True)
    return summary_payload


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ens-dir", type=Path, default=DEFAULT_ENS_DIR)
    parser.add_argument("--input-dir", type=Path, default=DEFAULT_INPUT_DIR)
    parser.add_argument("--extra-dir", type=Path, default=DEFAULT_EXTRA_DIR)
    parser.add_argument("--census-dir", type=Path, default=DEFAULT_CENSUS_DIR)
    parser.add_argument("--abc-dir", type=Path, default=DEFAULT_ABC_DIR)
    parser.add_argument("--organs-dir", type=Path, default=DEFAULT_ORGANS_DIR)
    parser.add_argument(
        "--exclude-nucleus",
        action="store_true",
        help="Exclude snRNA-seq nucleus suspensions from CELLxGENE Census (retained by default for fragile Purkinje/neuronal/myofiber cells).",
    )
    parser.add_argument("--root", type=Path, default=ROOT)
    args = parser.parse_args(argv)
    build_all(
        args.ens_dir,
        args.input_dir,
        args.root,
        args.extra_dir,
        census_dir=args.census_dir,
        abc_dir=args.abc_dir,
        organs_dir=args.organs_dir,
        exclude_nucleus=args.exclude_nucleus,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
