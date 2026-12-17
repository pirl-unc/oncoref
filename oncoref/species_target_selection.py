# Licensed under the Apache License, Version 2.0.
"""Cross-species target-selection pipeline over pluggable native data sources.

Human, dog and mouse share the same three-stage screening architecture while
keeping species, reference identities, anatomical compartments and measurement
scales strictly separate:

1. Reference proteome & protein-equivalence grouping (identical amino-acid
   translations within one verified ReferenceIdentity collapse into PEG:<sha256>;
   9-mer containment against Unsafe sequences uses the species' own proteome).
2. Normal-tissue safety & shared eligibility gates (pluggable bulk/cell/protein
   safety layers plus donor-resolved rare-cell UMI grading), followed by
   symmetric 10 x max(N, D, floor) cancer (CA) and reproductive/developmental (RA)
   enrichment on one declared, reference-compatible expression scale.
3. Downstream host-anatomy protection (HostContext parameterized by comparative
   mammalian anatomy from normal-tissue-taxonomy.yaml), the 4-way physiological
   sex-restriction partition (RA-M/CTA-M, RA-F/CTA-F, RA-P/CTA-P, RA-MF/CTA-MF;
   legacy aliases MRA/FRA/ERA/PRA/SRA), and peptide subtraction.

No human expression, safety call or threshold calibration is transferred across
species by orthology. Where a species lacks a reference-reconciled normal or
tumor comparison panel in the wheel, its packaged catalog rows remain explicitly
unassessed (Other:Review) with machine-readable missing-input diagnostics.
"""

from __future__ import annotations

import hashlib
import json
from collections.abc import Callable, Iterable
from copy import deepcopy
from dataclasses import asdict, dataclass, field
from functools import lru_cache
from typing import TYPE_CHECKING, Any

import numpy as np
import pandas as pd

from . import cta_selection_policy, cta_sequence_overlap, normal_tissues, target_selection
from .antigen_criteria import DEFAULT_CRITERIA, AntigenCriteria, normalize_tissue_name
from .expression_contract import ExpressionContract
from .load_dataset import _register_derived_cache
from .reference_identity import ReferenceIdentity
from .scalars import clean_text
from .species import Species, resolve_species

if TYPE_CHECKING:
    from .species_expression import ExpressionDataset

COMPARATIVE_COMPARISON_UNITS = ("TPM", "nTPM", "pTPM", "TMM-CPM")
DEV_UMI_REQUIRED_COLUMNS = (
    "entity_id",
    "source_id",
    "unit",
    "compartment",
    "value",
    "detection_pct",
    "n_replicates_at_10x",
    "qualifies_cell_supported",
)
DEV_UMI_ALLOWED_UNITS = frozenset({"UMI-CPM", "CPM"})

SEX_RESTRICTION_CLASSES = (
    "Male-restricted",
    "Female-restricted",
    "Pregnancy / peripartum-only",
    "Shared male & female",
)
SEX_SETS: dict[str, tuple[str, bool]] = {
    "RA-M": ("Male-restricted", False),
    "RA-F": ("Female-restricted", False),
    "RA-P": ("Pregnancy / peripartum-only", False),
    "RA-MF": ("Shared male & female", False),
    "CTA-M": ("Male-restricted", True),
    "CTA-F": ("Female-restricted", True),
    "CTA-P": ("Pregnancy / peripartum-only", True),
    "CTA-MF": ("Shared male & female", True),
    # Legacy shorthand aliases preserved for backward compatibility
    "RA-E": ("Pregnancy / peripartum-only", False),
    "CTA-E": ("Pregnancy / peripartum-only", True),
    "MRA": ("Male-restricted", False),
    "FRA": ("Female-restricted", False),
    "ERA": ("Pregnancy / peripartum-only", False),
    "PRA": ("Pregnancy / peripartum-only", False),
    "SRA": ("Shared male & female", False),
}

TUMOR_ACTIVATION_MODES = (
    "",
    "ectopic",
    "lineage_retained",
    "ectopic_and_lineage_retained",
)

TUMOR_SUPPORT_TIERS = (
    "",
    "replicated",
    "single_sample",
)

HOMOLOGOUS_CANCER_CODES_BY_COMPARTMENT: dict[str, frozenset[str]] = {
    "testis": frozenset({"TGCT"}),
    "embryo": frozenset({"TGCT"}),
    "placenta": frozenset({"TGCT"}),
    "ovary": frozenset(
        {"OV", "FTC", "PPC", "GCT_OV", "GCT_OV_DYS", "GCT_OV_IMT", "GCT_OV_YST", "HGSOC_INVIVO"}
    ),
    "fallopian tube": frozenset({"OV", "FTC", "PPC", "HGSOC_INVIVO"}),
    "uterus": frozenset(
        {
            "UCEC",
            "UCEC_CNH",
            "UCEC_CNL",
            "UCEC_MSI",
            "UCEC_POLE",
            "UCS",
            "SARC_ESS",
            "SARC_ESS_HG",
            "SARC_ESS_LG",
        }
    ),
    "uterine_horn": frozenset(
        {
            "UCEC",
            "UCEC_CNH",
            "UCEC_CNL",
            "UCEC_MSI",
            "UCEC_POLE",
            "UCS",
            "SARC_ESS",
            "SARC_ESS_HG",
            "SARC_ESS_LG",
        }
    ),
    "endometrium": frozenset(
        {
            "UCEC",
            "UCEC_CNH",
            "UCEC_CNL",
            "UCEC_MSI",
            "UCEC_POLE",
            "UCS",
            "SARC_ESS",
            "SARC_ESS_HG",
            "SARC_ESS_LG",
        }
    ),
    "cervix": frozenset({"CESC", "CESC_HPVneg"}),
    "vagina": frozenset(),
    "epididymis": frozenset(),
    "seminal vesicle": frozenset({"RM1", "NEPC_GEMM"}),
    "prostate": frozenset({"PRAD", "RM1", "NEPC_GEMM"}),
    "coagulating_gland": frozenset({"RM1", "NEPC_GEMM"}),
    "resting_breast": frozenset(
        {
            "BRCA",
            "BRCA_Basal",
            "BRCA_HER2",
            "BRCA_LumA",
            "BRCA_LumB",
            "BRCA_Normal",
            "BRCA_TNBC",
        }
    ),
    "lactating_breast": frozenset(
        {
            "BRCA",
            "BRCA_Basal",
            "BRCA_HER2",
            "BRCA_LumA",
            "BRCA_LumB",
            "BRCA_Normal",
            "BRCA_TNBC",
        }
    ),
    "resting_mammary": frozenset(
        {
            "CMT",
            "CMT_2026",
            "CMT_CPMV",
            "EMT6",
            "MAMMARY",
            "MAMMARY_PYMT",
            "MAMMARY_MULTI",
            "MAMMARY_MM9",
        }
    ),
    "lactating_mammary": frozenset(
        {
            "CMT",
            "CMT_2026",
            "CMT_CPMV",
            "EMT6",
            "MAMMARY",
            "MAMMARY_PYMT",
            "MAMMARY_MULTI",
            "MAMMARY_MM9",
        }
    ),
    "cutaneous_melanocyte": frozenset({"SKCM", "UVM", "MEL", "B16F10", "MEL_BP_GEMM", "MEL_M1M4"}),
    "thyroid gland": frozenset({"THCA", "ATC"}),
    "hair follicle": frozenset({"BCC", "cSCC", "CSCC_GEMM"}),
    "bone": frozenset(
        {
            "SARC_OS",
            "SARC_OS_CONVENTIONAL",
            "SARC_OS_HIGH_GRADE_SURFACE",
            "SARC_OS_LOW_GRADE_CENTRAL",
            "SARC_OS_PAROSTEAL",
            "SARC_OS_PERIOSTEAL",
            "SARC_OS_SECONDARY",
            "OSA",
            "OSA_GEMM",
            "OSA_NCI",
            "OSA_PM",
            "OSA_GR",
            "OSA_BON",
        }
    ),
    "dental pulp": frozenset(),
    "taste bud": frozenset({"HNSC", "HNSC_HPVneg", "HNSC_HPVpos", "OSCC_4NQO"}),
    "buccal mucosa": frozenset({"HNSC", "HNSC_HPVneg", "HNSC_HPVpos", "OSCC_4NQO", "COSCC"}),
    "olfactory epithelium": frozenset(),
    "nasal mucosa": frozenset({"HNSC", "HNSC_HPVneg", "HNSC_HPVpos", "NPC", "OSCC_4NQO"}),
    "urinary bladder": frozenset({"BLCA", "URO", "BLCA_BBN"}),
    "brain": frozenset(
        {
            "GBM",
            "LGG",
            "MBL",
            "MBL_WNT",
            "MBL_SHH",
            "MBL_G3",
            "MBL_G4",
            "ATRT",
            "EPN",
            "DIPG",
            "ASTB",
            "GLIOMA",
            "GLIOMA_G23",
            "GL261_TUMOR",
            "CT2A_TUMOR",
            "SB28_TUMOR",
            "MADR_GLIOMA",
        }
    ),
    "liver": frozenset({"LIHC", "HEPB", "HCC"}),
    "lung": frozenset(
        {
            "LUAD",
            "LUAD_EGFR",
            "LUAD_KRAS",
            "LUAD_STK11",
            "LUSC",
            "NSCLC",
            "SCLC",
            "SCLC_ASCL1",
            "SCLC_NEUROD1",
            "NEC_LUNG",
            "NEC_LUNG_LARGECELL",
            "NET_LUNG",
            "LLC",
            "KP_LUAD",
            "SCLC_GEMM",
        }
    ),
    "colon": frozenset(
        {
            "COAD",
            "COAD_MSI",
            "COAD_MSS",
            "READ",
            "READ_MSI",
            "READ_MSS",
            "CRC",
            "CRC_MSI",
            "MC38",
            "CT26",
            "CRC_AOMDSS",
        }
    ),
}


@lru_cache(maxsize=1)
def cancer_type_parent_map() -> dict[str, str]:
    """Return ``{code: parent_code}`` from packaged ``cancer-type-registry.csv``."""
    from importlib.resources import files

    path = files("oncoref").joinpath("data/cancer-type-registry.csv")
    if not path.is_file():
        return {}
    with path.open("rb") as fh:
        df = pd.read_csv(fh, usecols=["code", "parent_code"])
    return {
        str(c).strip(): str(p).strip()
        for c, p in zip(df["code"], df["parent_code"].fillna(""), strict=False)
        if str(c).strip() and str(p).strip()
    }


@lru_cache(maxsize=1)
def _cancer_type_descendants_map() -> dict[str, frozenset[str]]:
    """Return ``{ancestor_code: frozenset(descendant_codes)}`` across human ontology."""
    parent_map = cancer_type_parent_map()
    desc: dict[str, set[str]] = {}
    for code in parent_map:
        cur = code
        seen = {cur}
        while cur in parent_map:
            par = parent_map[cur]
            if not par or par in seen:
                break
            desc.setdefault(par, set()).add(code)
            seen.add(par)
            cur = par
    return {k: frozenset(v) for k, v in desc.items()}


@lru_cache(maxsize=4)
def _species_live_cancer_codes(species_name: str) -> frozenset[str]:
    """Return the live union of registered tumor cohort and cell-line cancer codes for a species."""
    resolved = resolve_species(species_name)
    codes: set[str] = set()
    if resolved.taxon_id == 9606:
        from importlib.resources import files

        reg = files("oncoref").joinpath("data/cancer-type-registry.csv")
        if reg.is_file():
            with reg.open("rb") as fh:
                df = pd.read_csv(fh, usecols=["code"])
            codes.update(df["code"].dropna().astype(str).str.strip())
    cohorts = packaged_species_tumor_cohorts(resolved)
    if "cancer_code" in cohorts.columns:
        codes.update(cohorts["cancer_code"].dropna().astype(str).str.strip())
    lines = packaged_species_cell_lines(resolved)
    if "cancer_code" in lines.columns:
        codes.update(lines["cancer_code"].dropna().astype(str).str.strip())
    return frozenset(c for c in codes if c)


def homologous_cancer_codes(
    compartments: str | Iterable[str],
    *,
    species: Species | str | int | None = None,
) -> frozenset[str]:
    """Return homologous tumor cancer codes for one or more normal compartments.

    Expands human subtypes via ``parent_code`` inheritance in ``cancer-type-registry.csv``
    so any child subtype inherits its parent's homologous compartment automatically.
    When ``species`` is given, restricts the returned codes to that species' live
    cohort and registry code universe.
    """
    if isinstance(compartments, str):
        comp_tokens = [compartments.strip()] if compartments.strip() else []
    else:
        comp_tokens = [str(c).strip() for c in compartments if c and str(c).strip()]
    base: set[str] = set()
    for comp in comp_tokens:
        base.update(HOMOLOGOUS_CANCER_CODES_BY_COMPARTMENT.get(comp, frozenset()))
        base.update(HOMOLOGOUS_CANCER_CODES_BY_COMPARTMENT.get(comp.lower(), frozenset()))
    if not base:
        return frozenset()
    desc_map = _cancer_type_descendants_map()
    expanded = set(base)
    for code in list(base):
        expanded.update(desc_map.get(code, frozenset()))
    if species is not None:
        resolved = resolve_species(species)
        expanded &= _species_live_cancer_codes(resolved.name)
    return frozenset(expanded)


def _to_int(value: object) -> int:
    if isinstance(value, (int, float, np.number, str)):
        return int(value)
    return int(str(value))


def _to_float(value: object) -> float:
    if isinstance(value, (int, float, np.number, str)):
        return float(value)
    return float(str(value))


def classify_tumor_support(
    *,
    is_cancer_antigen: bool,
    samples_at_tenfold: object = 0,
    independent_patients_at_tenfold: object = 0,
) -> str:
    """Classify tumor replication support as ``replicated``, ``single_sample``, or ``""``."""
    if not is_cancer_antigen:
        return ""
    patients = (
        _to_int(independent_patients_at_tenfold)
        if pd.notna(independent_patients_at_tenfold) and independent_patients_at_tenfold != ""
        else 0
    )
    samples = (
        _to_int(samples_at_tenfold)
        if pd.notna(samples_at_tenfold) and samples_at_tenfold != ""
        else 0
    )
    return "replicated" if (patients >= 2 or samples >= 2) else "single_sample"


def classify_tumor_activation_mode(
    *,
    is_cancer_antigen: bool,
    qualifying_cancer_codes: Iterable[str],
    reproductive_qualifying_compartments: str = "",
    home_tissue: str = "",
) -> str:
    """Classify a qualified CA/CTA as ectopic, lineage_retained, or ectopic_and_lineage_retained.

    Preserves ``CTA = CA & RA`` while distinguishing pure ectopic reactivation across
    non-homologous somatic malignancies from homologous native-organ lineage retention
    (e.g. ``Pbsn`` in ``BMPC_PRAD``, ``CSN3`` in ``CMT``, ``TGCT``-only germ-cell factors).
    """
    if not is_cancer_antigen:
        return ""
    codes = {str(c).strip() for c in qualifying_cancer_codes if c and str(c).strip()}
    comps = {
        c.strip() for c in str(reproductive_qualifying_compartments or "").split("|") if c.strip()
    }
    homes = {
        h.strip()
        for chunk in str(home_tissue or "").split(";")
        for h in chunk.split("|")
        if h.strip()
    }
    homologous = homologous_cancer_codes(comps | homes)
    if not codes:
        return "ectopic"
    parent_map = cancer_type_parent_map()

    def _is_homologous_code(code: str) -> bool:
        if code in homologous:
            return True
        cur = code
        seen = {cur}
        while cur in parent_map:
            par = parent_map[cur]
            if not par or par in seen:
                break
            if par in homologous:
                return True
            seen.add(par)
            cur = par
        return False

    has_homologous = any(_is_homologous_code(c) for c in codes)
    has_ectopic = any(not _is_homologous_code(c) for c in codes)
    if has_ectopic and has_homologous:
        return "ectopic_and_lineage_retained"
    if has_homologous:
        return "lineage_retained"
    return "ectopic"


def _default_nonhuman_rare_cell_provenance(source_id: str, donor_id: str) -> tuple[str, str]:
    return source_id, f"{source_id}:{donor_id}"


@dataclass(frozen=True)
class SpeciesAnatomyProfile:
    """Species-applicable reproductive, mammary, thymic and disposable compartments."""

    taxon_id: int
    species: str
    core_reproductive_compartments: tuple[str, ...]
    male_accessory_compartments: tuple[str, ...]
    female_tract_compartments: tuple[str, ...]
    mammary_compartments: tuple[str, ...]
    disposable_compartments: tuple[str, ...]
    thymic_compartments: tuple[str, ...]
    unmeasured_home_tissues: tuple[str, ...]

    @property
    def extended_reproductive_compartments(self) -> tuple[str, ...]:
        return (
            *self.male_accessory_compartments,
            *self.female_tract_compartments,
            *self.mammary_compartments,
        )

    @property
    def reproductive_compartments(self) -> tuple[str, ...]:
        return (*self.core_reproductive_compartments, *self.extended_reproductive_compartments)

    @property
    def lactating_mammary_compartment(self) -> str:
        return next(
            (c for c in self.mammary_compartments if c.startswith("lactating_")),
            self.mammary_compartments[0],
        )

    @property
    def resting_mammary_compartment(self) -> str:
        return next(
            (c for c in self.mammary_compartments if c.startswith("resting_")),
            self.mammary_compartments[-1],
        )

    @property
    def male_sex_compartments(self) -> tuple[str, ...]:
        gonad = ("testis",) if "testis" in self.core_reproductive_compartments else ()
        return (*gonad, *self.male_accessory_compartments)

    @property
    def female_sex_compartments(self) -> tuple[str, ...]:
        gonad = ("ovary",) if "ovary" in self.core_reproductive_compartments else ()
        return (*gonad, *self.female_tract_compartments)

    @property
    def peripartum_compartments(self) -> tuple[str, ...]:
        placenta = ("placenta",) if "placenta" in self.core_reproductive_compartments else ()
        return (*placenta, self.lactating_mammary_compartment)

    @property
    def male_adult_protected_compartments(self) -> tuple[str, ...]:
        if self.taxon_id == 10090:
            # Fetal androgen regression at E14.5 ablates mammary buds in male Mus musculus.
            return self.male_sex_compartments
        return (*self.male_sex_compartments, self.resting_mammary_compartment)

    @property
    def female_adult_protected_compartments(self) -> tuple[str, ...]:
        return (*self.female_sex_compartments, self.resting_mammary_compartment)

    def normalize_compartments(self, values: object) -> tuple[str, ...]:
        if isinstance(values, (str, bytes)):
            example = (
                values.decode("utf-8", errors="replace") if isinstance(values, bytes) else values
            )
            raise ValueError(
                f"Tissue choices must be a tuple of compartment names "
                f"(for example ({example!r},)), not a bare {type(values).__name__}: {values!r}"
            )
        if not isinstance(values, tuple):
            raise ValueError("Tissue choices must be tuples of names")
        aliases: dict[str, tuple[str, ...]] = {
            c.replace("_", " "): (c,) for c in self.reproductive_compartments
        }
        for c in self.reproductive_compartments:
            aliases[c] = (c,)
        if "uterine_horn" in self.female_tract_compartments:
            aliases["uterus"] = ("uterus", "uterine_horn", "endometrium")
            aliases["uterine horn"] = ("uterine_horn",)
        else:
            aliases["uterus"] = ("uterus", "endometrium")
        aliases["oviduct"] = ("fallopian tube",)
        aliases["mammary"] = self.mammary_compartments
        aliases["mammary gland"] = self.mammary_compartments
        aliases["mammary tissue"] = self.mammary_compartments
        aliases["breast"] = self.mammary_compartments
        lactating = next((c for c in self.mammary_compartments if c.startswith("lactating_")), None)
        resting = next((c for c in self.mammary_compartments if c.startswith("resting_")), None)
        if lactating:
            aliases["lactating breast"] = (lactating,)
            aliases["lactating mammary"] = (lactating,)
        if resting:
            aliases["resting breast"] = (resting,)
            aliases["resting mammary"] = (resting,)
        found: set[str] = set()
        for name in values:
            if not isinstance(name, str):
                raise ValueError("Tissue names must be strings")
            key = " ".join(name.lower().replace("_", " ").split())
            if key not in aliases:
                raise ValueError(
                    f"Unknown compartment {name!r} for species {self.species!r}; "
                    f"valid compartments: {self.reproductive_compartments}"
                )
            found.update(aliases[key])
        return tuple(c for c in self.reproductive_compartments if c in found)

    def as_dict(self) -> dict:
        return {
            **asdict(self),
            "extended_reproductive_compartments": list(self.extended_reproductive_compartments),
            "reproductive_compartments": list(self.reproductive_compartments),
            "male_sex_compartments": list(self.male_sex_compartments),
            "female_sex_compartments": list(self.female_sex_compartments),
            "peripartum_compartments": list(self.peripartum_compartments),
            "male_adult_protected_compartments": list(self.male_adult_protected_compartments),
            "female_adult_protected_compartments": list(self.female_adult_protected_compartments),
        }


def anatomy_for_species(species: Species | str | int = "human") -> SpeciesAnatomyProfile:
    """Derive species-valid screening and host-protection anatomy from the central taxonomy."""
    resolved = resolve_species(species)
    scopes = normal_tissues.normal_tissue_scopes(species=resolved)
    repro = scopes["reproductive"]
    disposable_scope = scopes["permitted_normal"]

    core = tuple(c for c in ("embryo", "placenta", "testis", "ovary") if c in repro)
    male_candidates = (
        ("epididymis", "epididymis"),
        ("prostate", "prostate"),
        ("coagulating_gland", "coagulating_gland"),
        ("seminal_vesicle", "seminal vesicle"),
    )
    male_accessory = tuple(label for cid, label in male_candidates if cid in repro)
    female_candidates = (
        ("fallopian_tube", "fallopian tube"),
        ("uterus", "uterus"),
        ("uterine_horn", "uterine_horn"),
        ("endometrium", "endometrium"),
        ("cervix", "cervix"),
        ("vagina", "vagina"),
    )
    female_tract = tuple(label for cid, label in female_candidates if cid in repro)
    mammary = (
        ("lactating_breast", "resting_breast")
        if resolved.taxon_id == 9606
        else ("lactating_mammary", "resting_mammary")
    )
    disposable_candidates = (
        ("appendix", "appendix"),
        ("gallbladder", "gallbladder"),
        ("tonsil", "tonsil"),
        ("hair_follicle", "hair follicle"),
        ("cutaneous_melanocyte", "cutaneous_melanocyte"),
    )
    doc = normal_tissues.normal_tissue_taxonomy()
    applicable = {
        cid
        for cid, concept in doc["concepts"].items()
        if resolved.taxon_id in concept.get("taxon_ids", doc["taxon_ids"])
    }
    disposable = tuple(
        label
        for cid, label in disposable_candidates
        if cid in disposable_scope or (cid in {"gallbladder", "tonsil"} and cid in applicable)
    )
    thymic = ("thymus",) if "thymus" in applicable else ()
    return SpeciesAnatomyProfile(
        taxon_id=resolved.taxon_id,
        species=resolved.name,
        core_reproductive_compartments=core,
        male_accessory_compartments=male_accessory,
        female_tract_compartments=female_tract,
        mammary_compartments=mammary,
        disposable_compartments=disposable,
        thymic_compartments=thymic,
        unmeasured_home_tissues=target_selection.UNMEASURED_HOME_TISSUES,
    )


def group_reference_proteins(
    records: pd.DataFrame | Iterable[dict],
    *,
    species: Species | str | int,
    reference: ReferenceIdentity,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Collapse identical qualified translations into protein-equivalence groups."""
    resolved = resolve_species(species)
    if reference.taxon_id != resolved.taxon_id:
        raise ValueError("ReferenceIdentity taxon_id does not match requested species")
    frame = records.copy() if isinstance(records, pd.DataFrame) else pd.DataFrame(list(records))
    if frame.empty or "gene_id" not in frame:
        raise ValueError("Protein grouping requires at least one record with gene_id")
    for col, default in (
        ("symbol", ""),
        ("transcript_id", ""),
        ("protein_id", ""),
        ("transcript_biotype", "protein_coding"),
        ("sequence", ""),
    ):
        if col not in frame:
            frame[col] = default
        frame[col] = frame[col].fillna("").astype(str)
    if "is_qualified" not in frame:
        frame["is_qualified"] = frame.sequence.str.len().gt(0)
    else:
        frame["is_qualified"] = frame["is_qualified"].astype(bool) & frame.sequence.str.len().gt(0)

    rep_by_gene: dict[str, tuple[str, str, str, bool, int, bool]] = {}
    symbols_by_gene: dict[str, str] = {}
    for gid, group in frame.groupby("gene_id", sort=True):
        if not isinstance(gid, str) or not gid.strip():
            raise ValueError("gene_id must be a nonempty string")
        sym = next((s for s in group.symbol if s), gid)
        symbols_by_gene[gid] = sym
        qual = group[group.is_qualified].copy()
        if qual.empty:
            rep_by_gene[gid] = ("", "", "", False, 0, False)
        else:
            qual["_seq_len"] = qual.sequence.str.len()
            best = qual.sort_values(
                ["_seq_len", "transcript_id", "protein_id"], ascending=[False, True, True]
            ).iloc[0]
            digest = hashlib.sha256(best.sequence.encode("utf-8")).hexdigest()
            rep_tid = str(best.transcript_id or gid)
            distinct_alt = max(0, int(qual.sequence.nunique()) - 1)
            has_u = bool(qual.sequence.str.contains("U", regex=False).any())
            rep_by_gene[gid] = (best.sequence, digest, rep_tid, True, distinct_alt, has_u)

    grouped_genes: dict[str, list[str]] = {}
    rep_digest_by_entity: dict[str, list[str]] = {}
    rep_tx_by_entity: dict[str, list[str]] = {}
    qual_by_entity: dict[str, bool] = {}
    alt_isoforms_by_entity: dict[str, int] = {}
    has_u_by_entity: dict[str, bool] = {}
    for gid, (_seq, digest, rep_tid, ok, distinct_alt, has_u) in sorted(rep_by_gene.items()):
        if ok:
            eid = "PEG:" + digest[:20]
            grouped_genes.setdefault(eid, []).append(gid)
            rep_digest_by_entity[eid] = [digest]
            rep_tx_by_entity.setdefault(eid, []).append(rep_tid)
            qual_by_entity[eid] = True
            alt_isoforms_by_entity[eid] = max(alt_isoforms_by_entity.get(eid, 0), distinct_alt)
            has_u_by_entity[eid] = has_u_by_entity.get(eid, False) or has_u
        else:
            eid = f"UNTRANSLATED:{resolved.taxon_id}:{gid}"
            grouped_genes[eid] = [gid]
            rep_digest_by_entity[eid] = []
            rep_tx_by_entity[eid] = []
            qual_by_entity[eid] = False
            alt_isoforms_by_entity[eid] = 0
            has_u_by_entity[eid] = False

    gene_to_entity = {gid: eid for eid, gids in grouped_genes.items() for gid in gids}
    group_rows = []
    for eid, gids in sorted(grouped_genes.items()):
        gids = sorted(gids)
        labels = sorted(dict.fromkeys(symbols_by_gene[g] for g in gids))
        group_rows.append(
            {
                "taxon_id": resolved.taxon_id,
                "species": resolved.name,
                "reference_id": reference.reference_id,
                "entity_id": eid,
                "protein_group_label": "/".join(labels),
                "representative_gene_id": gids[0],
                "member_gene_ids": json.dumps(gids),
                "member_count": len(gids),
                "representative_sequence_sha256s": json.dumps(rep_digest_by_entity[eid]),
                "representative_transcripts": json.dumps(sorted(set(rep_tx_by_entity[eid]))),
                "alternative_isoform_count": alt_isoforms_by_entity[eid],
                "has_selenocysteine": has_u_by_entity[eid],
                "identity_translation_pass": qual_by_entity[eid],
            }
        )
    groups_df = pd.DataFrame(group_rows)

    seq_rows = []
    for row in frame[frame.sequence.str.len().gt(0)].itertuples(index=False):
        eid = gene_to_entity[row.gene_id]
        digest = hashlib.sha256(row.sequence.encode("utf-8")).hexdigest()
        reps = set(rep_digest_by_entity[eid])
        seq_rows.append(
            {
                "entity_id": eid,
                "gene_id": row.gene_id,
                "transcript_id": row.transcript_id or row.gene_id,
                "protein_id": row.protein_id,
                "transcript_biotype": row.transcript_biotype or "protein_coding",
                "sequence": row.sequence,
                "sequence_sha256": digest,
                "matches_representative_sequence": (pd.NA if not reps else digest in reps),
            }
        )
    seq_df = pd.DataFrame(
        seq_rows,
        columns=[
            "entity_id",
            "gene_id",
            "transcript_id",
            "protein_id",
            "transcript_biotype",
            "sequence",
            "sequence_sha256",
            "matches_representative_sequence",
        ],
    )
    seq_df["matches_representative_sequence"] = seq_df["matches_representative_sequence"].astype(
        "boolean"
    )
    seq_df.attrs["taxon_id"] = resolved.taxon_id
    seq_df.attrs["species"] = resolved.name
    seq_df.attrs["reference_id"] = reference.reference_id
    return groups_df, seq_df


def group_proteome(
    proteome,
    *,
    species: Species | str | int,
    reference: ReferenceIdentity,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Build protein-equivalence groups directly from an ``orfdata.Proteome``."""
    rows = [
        {
            "gene_id": entry.gene_id,
            "symbol": getattr(entry, "gene_symbol", None)
            or getattr(entry, "gene_name", None)
            or entry.gene_id,
            "transcript_id": getattr(entry, "transcript_id", "") or "",
            "protein_id": entry.accession,
            "transcript_biotype": getattr(entry, "biotype", "protein_coding") or "protein_coding",
            "sequence": entry.sequence,
            "is_qualified": getattr(entry, "kind", "annotated") == "annotated"
            and bool(entry.sequence),
        }
        for entry in proteome
        if getattr(entry, "gene_id", None)
    ]
    return group_reference_proteins(rows, species=species, reference=reference)


def _project_complete_group_matrix(
    dataset: ExpressionDataset,
    proteins: pd.DataFrame,
    *,
    feature_to_gene: dict[str, str] | None = None,
    allow_unresolved_reference: bool = False,
) -> pd.DataFrame:
    contract: ExpressionContract = dataset.contract
    if set(proteins["taxon_id"].unique()) != {contract.taxon_id}:
        raise ValueError("ExpressionDataset taxon_id disagrees with protein inventory")
    ref_ids = set(proteins["reference_id"].unique())
    if contract.reference is not None:
        if ref_ids != {contract.reference.reference_id} and feature_to_gene is None:
            raise ValueError(
                "ExpressionDataset reference differs from protein inventory; supply an explicit feature_to_gene crosswalk"
            )
    elif not allow_unresolved_reference and feature_to_gene is None:
        raise ValueError(
            f"ExpressionDataset {contract.source_id!r} has unresolved quantification reference; "
            "reconcile reference identity or pass an explicit feature_to_gene mapping"
        )
    values = dataset.values
    if feature_to_gene is not None:
        mapped_index = values.index.map(feature_to_gene)
        keep = mapped_index.notna()
        values = values.loc[keep].copy()
        values.index = mapped_index[keep]
        if values.index.duplicated().any():
            raise ValueError("feature_to_gene maps multiple source features to the same gene_id")
    sample_cols = list(values.columns)
    gene_to_entity = {
        g: r.entity_id for r in proteins.itertuples() for g in json.loads(str(r.member_gene_ids))
    }
    expected_members = proteins.set_index("entity_id").member_count
    sub = values[values.index.isin(gene_to_entity)].copy()
    sub["entity_id"] = [gene_to_entity[g] for g in sub.index]
    summed = sub.groupby("entity_id")[sample_cols].sum(min_count=1)
    present_counts = sub.groupby("entity_id")[sample_cols].count()
    complete = summed.where(present_counts.eq(expected_members.reindex(summed.index), axis=0))
    return complete.reindex(proteins.entity_id)


def observations_from_expression_dataset(
    dataset: ExpressionDataset,
    proteins: pd.DataFrame,
    *,
    comparison_id: str,
    feature_to_gene: dict[str, str] | None = None,
    normal_stat: str = "p95",
    allow_unresolved_reference: bool = False,
) -> dict[str, pd.DataFrame]:
    """Project a native ``ExpressionDataset`` onto protein-group comparison tables."""
    contract: ExpressionContract = dataset.contract
    if contract.measurement.feature_level != "gene":
        raise ValueError(
            f"Gene-level comparison requires gene measurements, got {contract.measurement.feature_level!r}"
        )
    if contract.measurement.unit not in COMPARATIVE_COMPARISON_UNITS:
        raise ValueError(
            f"ExpressionDataset unit {contract.measurement.unit!r} is not in {COMPARATIVE_COMPARISON_UNITS}"
        )
    complete = _project_complete_group_matrix(
        dataset,
        proteins,
        feature_to_gene=feature_to_gene,
        allow_unresolved_reference=allow_unresolved_reference,
    )
    species_obj = resolve_species(contract.taxon_id)
    anatomy = anatomy_for_species(species_obj)
    samples = dataset.samples
    sample_cols = list(complete.columns)

    normal_rows, repro_rows, tumor_rows = [], [], []
    if contract.context == "tumor":
        for lib_id in sample_cols:
            s = samples.loc[lib_id]
            donor = (
                f"{contract.source_id}:{s['donor_id']}"
                if s["pooling"] == "single"
                and isinstance(s.get("donor_id"), str)
                and s["donor_id"].strip()
                else ""
            )
            col = complete[lib_id]
            for eid, val in col.items():
                tumor_rows.append(
                    {
                        "entity_id": eid,
                        "source_id": contract.source_id,
                        "sample_id": str(s["library_id"]),
                        "participant_id": donor,
                        "cancer_code": str(s.get("cancer_code") or s.get("tissue") or "TUMOR"),
                        "value": val,
                        "comparison_id": comparison_id,
                        "unit": contract.measurement.unit,
                        "qc_pass": pd.notna(val),
                        "identity_resolved": pd.notna(val),
                    }
                )
    elif contract.context == "normal":
        tissue_buckets: dict[tuple[str, str], list[str]] = {}
        for lib_id in sample_cols:
            s = samples.loc[lib_id]
            stage_raw = s.get("stage") if "stage" in s else None
            raw_tissue = str(s["tissue"]).strip()
            phys_state = (
                str(s["physiological_state"]).strip().lower()
                if "physiological_state" in s and pd.notna(s["physiological_state"])
                else None
            )
            lookup_tissue = raw_tissue
            raw_lower = " ".join(raw_tissue.lower().replace("_", " ").split())
            if raw_lower in {"lactating mammary", "lactating mammary gland", "lactating breast"}:
                lookup_tissue = (
                    "breast"
                    if anatomy.lactating_mammary_compartment == "lactating_breast"
                    else "mammary gland"
                )
                phys_state = phys_state or "lactating"
            elif raw_lower in {"resting mammary", "resting mammary gland", "resting breast"}:
                lookup_tissue = (
                    "breast"
                    if anatomy.resting_mammary_compartment == "resting_breast"
                    else "mammary gland"
                )
                phys_state = phys_state or "resting"
            ann = normal_tissues.resolve_normal_tissue(
                lookup_tissue,
                species=species_obj,
                stage=stage_raw,
                source_id="anatomy",
                context="normal",
            )
            cid = ann.concept_id or raw_tissue.lower()
            label = cid.replace("_", " ")
            if ann.stage in {"embryonic", "fetal"} or "embryonic_or_fetal" in ann.scopes:
                donor = (
                    f"{contract.source_id}:{s['donor_id']}"
                    if s["pooling"] == "single"
                    and isinstance(s.get("donor_id"), str)
                    and s["donor_id"].strip()
                    else ""
                )
                for eid, val in complete[lib_id].items():
                    repro_rows.append(
                        {
                            "entity_id": eid,
                            "source_id": contract.source_id,
                            "sample_id": str(s["library_id"]),
                            "participant_id": donor,
                            "scope": "developmental",
                            "compartment": "embryo",
                            "developmental_stage": str(stage_raw or ann.stage),
                            "source_context": raw_tissue,
                            "cells": int(s.get("cells", 20)),
                            "positive_cells": int(s.get("positive_cells", 20)),
                            "value": val,
                            "comparison_id": comparison_id,
                            "unit": contract.measurement.unit,
                            "qc_pass": pd.notna(val),
                            "identity_resolved": pd.notna(val),
                        }
                    )
            elif "reproductive" in ann.scopes:
                comp = (
                    anatomy.lactating_mammary_compartment
                    if phys_state == "lactating" or ann.physiological_state == "lactating"
                    else anatomy.resting_mammary_compartment
                    if cid in {"mammary_tissue", "mammary_glandular", "breast"}
                    else cid
                    if cid in anatomy.reproductive_compartments
                    else label
                )
                donor = (
                    f"{contract.source_id}:{s['donor_id']}"
                    if s["pooling"] == "single"
                    and isinstance(s.get("donor_id"), str)
                    and s["donor_id"].strip()
                    else ""
                )
                for eid, val in complete[lib_id].items():
                    repro_rows.append(
                        {
                            "entity_id": eid,
                            "source_id": contract.source_id,
                            "sample_id": str(s["library_id"]),
                            "participant_id": donor,
                            "scope": "reproductive",
                            "compartment": comp,
                            "tissue": label,
                            "value": val,
                            "comparison_id": comparison_id,
                            "unit": contract.measurement.unit,
                            "qc_pass": pd.notna(val),
                            "identity_resolved": pd.notna(val),
                        }
                    )
            elif cid == "thymus":
                tissue_buckets.setdefault(("thymus", "thymic"), []).append(lib_id)
            elif label in anatomy.disposable_compartments or cid in anatomy.disposable_compartments:
                tissue_buckets.setdefault((label, "disposable"), []).append(lib_id)
            elif ann.mapping_status == "mapped":
                tissue_buckets.setdefault((label, "normal"), []).append(lib_id)

        for (context_id, scope), libs in sorted(tissue_buckets.items()):
            mat = complete[libs].T
            donor_keys = [
                str(samples.loc[lib, "donor_id"])
                if samples.loc[lib, "pooling"] == "single"
                and isinstance(samples.loc[lib].get("donor_id"), str)
                and samples.loc[lib, "donor_id"].strip()
                else f"__lib__:{lib}"
                for lib in libs
            ]
            by_donor = mat.groupby(donor_keys, sort=False).median()
            summarized = target_selection.summarize_normal_tissue_tpm(by_donor, method=normal_stat)
            for eid, val in summarized.items():
                normal_rows.append(
                    {
                        "entity_id": eid,
                        "source_id": contract.source_id,
                        "context_id": context_id,
                        "tissue": context_id,
                        "scope": scope,
                        "value": val,
                        "comparison_id": comparison_id,
                        "unit": contract.measurement.unit,
                        "qc_pass": pd.notna(val),
                        "identity_resolved": pd.notna(val),
                    }
                )
    else:
        raise ValueError(f"Unsupported ExpressionDataset context {contract.context!r}")

    return {
        "normals": pd.DataFrame(normal_rows),
        "reproductive": pd.DataFrame(repro_rows),
        "tumors": pd.DataFrame(tumor_rows),
    }


def assess_normal_rna_dataset_gates(
    dataset: ExpressionDataset,
    proteins: pd.DataFrame,
    *,
    tier_ceilings: dict[str, float] | None = None,
    feature_to_gene: dict[str, str] | None = None,
    normal_stat: str = "p95",
    allow_unresolved_reference: bool = False,
) -> pd.DataFrame:
    """Evaluate tiered normal somatic RNA ceilings directly from a species ``ExpressionDataset``."""
    from . import tissue_tiers

    contract = dataset.contract
    if contract.context != "normal":
        raise ValueError("Normal RNA safety gates require a normal ExpressionDataset")
    if contract.measurement.unit not in COMPARATIVE_COMPARISON_UNITS:
        raise ValueError(
            f"Unsupported unit {contract.measurement.unit!r} for normal RNA safety gate"
        )
    ceilings = tier_ceilings or {
        "vital": cta_selection_policy.TIER_BASES["vital"],
        "protected": cta_selection_policy.TIER_BASES["protected"],
        "manageable_hold": cta_selection_policy.TIER_BASES["manageable"],
        "manageable_unsafe": cta_selection_policy.MANAGEABLE_UNSAFE_FLOOR,
    }
    complete = _project_complete_group_matrix(
        dataset,
        proteins,
        feature_to_gene=feature_to_gene,
        allow_unresolved_reference=allow_unresolved_reference,
    )
    species_obj = resolve_species(contract.taxon_id)
    anatomy = anatomy_for_species(species_obj)
    samples = dataset.samples

    organ_libs: dict[tuple[str, str], list[str]] = {}
    for lib_id in complete.columns:
        s = samples.loc[lib_id]
        stage_raw = s.get("stage") if "stage" in s else None
        ann = normal_tissues.resolve_normal_tissue(
            s["tissue"], species=species_obj, stage=stage_raw, source_id="anatomy", context="normal"
        )
        if ann.mapping_status != "mapped" or ann.stage in {"embryonic", "fetal"}:
            continue
        if "reproductive" in ann.scopes or ann.concept_id == "thymus":
            continue
        label = (ann.concept_id or str(s["tissue"]).strip().lower()).replace("_", " ")
        if (
            label in anatomy.disposable_compartments
            or ann.concept_id in anatomy.disposable_compartments
        ):
            continue
        tier = tissue_tiers.consequences(label, None, stage="adult", resolution="bulk")["tier"]
        if tier in {"vital", "protected", "manageable"}:
            organ_libs.setdefault((label, tier), []).append(lib_id)

    rows = []
    unit = contract.measurement.unit
    for (organ, tier), libs in sorted(organ_libs.items()):
        mat = complete[libs].T
        donor_keys = [
            str(samples.loc[lib, "donor_id"])
            if samples.loc[lib, "pooling"] == "single"
            and isinstance(samples.loc[lib].get("donor_id"), str)
            and samples.loc[lib, "donor_id"].strip()
            else f"__lib__:{lib}"
            for lib in libs
        ]
        by_donor = mat.groupby(donor_keys, sort=False).median()
        summarized = target_selection.summarize_normal_tissue_tpm(by_donor, method=normal_stat)
        for eid, val in summarized.items():
            if pd.isna(val):
                continue
            v = float(val)
            if tier in {"vital", "protected"} and v > ceilings[tier]:
                rows.append(
                    {
                        "entity_id": eid,
                        "layer": f"{contract.source_id} normal bulk RNA",
                        "unsafe": True,
                        "hold": False,
                        "reason": f"{organ} ({tier}): {v:g} {unit} > {ceilings[tier]:g}",
                    }
                )
            elif tier == "manageable" and v > ceilings["manageable_unsafe"]:
                rows.append(
                    {
                        "entity_id": eid,
                        "layer": f"{contract.source_id} normal bulk RNA",
                        "unsafe": True,
                        "hold": False,
                        "reason": f"{organ} (manageable): {v:g} {unit} > {ceilings['manageable_unsafe']:g}",
                    }
                )
            elif tier == "manageable" and v > ceilings["manageable_hold"]:
                rows.append(
                    {
                        "entity_id": eid,
                        "layer": f"{contract.source_id} normal bulk RNA",
                        "unsafe": False,
                        "hold": True,
                        "reason": f"{organ} (manageable hold): {v:g} {unit} > {ceilings['manageable_hold']:g}",
                    }
                )
    return pd.DataFrame(rows, columns=["entity_id", "layer", "unsafe", "hold", "reason"])


def assess_pooled_protein_gates(
    dataset: ExpressionDataset,
    proteins: pd.DataFrame,
    *,
    feature_to_gene: dict[str, str],
    min_abundance: float = 1e5,
    hold_only: bool = False,
) -> pd.DataFrame:
    """Evaluate affirmative normal-protein detections from pooled proteomics (e.g. canine iBAQ).

    Pooled tissue channels lack individual-donor and cell-type resolution: positive
    Vital/Protected detection supplies an exclusion (or review hold when ``hold_only=True``),
    while absent/zero values never grant negative-IHC RNA ceiling multipliers.
    """
    from . import tissue_tiers

    contract = dataset.contract
    if contract.context != "normal":
        raise ValueError("Pooled protein safety gates require a normal ExpressionDataset")
    complete = _project_complete_group_matrix(
        dataset, proteins, feature_to_gene=feature_to_gene, allow_unresolved_reference=True
    )
    species_obj = resolve_species(contract.taxon_id)
    anatomy = anatomy_for_species(species_obj)
    samples = dataset.samples
    rows = []
    for lib_id in complete.columns:
        s = samples.loc[lib_id]
        ann = normal_tissues.resolve_normal_tissue(
            s["tissue"], species=species_obj, source_id="anatomy", context="normal"
        )
        if (
            ann.mapping_status != "mapped"
            or "reproductive" in ann.scopes
            or ann.concept_id == "thymus"
        ):
            continue
        label = (ann.concept_id or str(s["tissue"]).strip().lower()).replace("_", " ")
        if (
            label in anatomy.disposable_compartments
            or ann.concept_id in anatomy.disposable_compartments
        ):
            continue
        tier = tissue_tiers.consequences(label, None, stage="adult", resolution="bulk")["tier"]
        if tier not in {"vital", "protected"}:
            continue
        for eid, val in complete[lib_id].items():
            if pd.notna(val) and float(val) >= min_abundance:
                rows.append(
                    {
                        "entity_id": eid,
                        "layer": f"{contract.source_id} pooled normal protein",
                        "unsafe": not hold_only,
                        "hold": hold_only,
                        "reason": (
                            f"{label} ({tier} pooled {contract.measurement.unit}): "
                            f"{float(val):g} >= {min_abundance:g}"
                        ),
                    }
                )
    return pd.DataFrame(rows, columns=["entity_id", "layer", "unsafe", "hold", "reason"])


def classify_sex_restriction(
    table: pd.DataFrame | None = None,
    *,
    species: Species | str | int = "human",
    host_evidence: dict | None = None,
    max_tpm: float = 8.0,
    max_ntpm: float = 8.0,
    negative_ihc_multiplier: float | None = None,
) -> pd.DataFrame:
    """Partition Reproductive Antigens (RA) and CTAs into RA-{M,F,P,MF} and CTA-{M,F,P,MF}.

    Uses the species' own comparative non-pregnant, non-lactating adult reproductive
    and mammary anatomy from ``anatomy_for_species(species)`` (grouping ``embryo``,
    ``placenta``, and ``lactating_mammary`` into the unified ``Pregnancy / peripartum-only``
    partition ``RA-P`` / ``CTA-P``, with ``RA-E`` / ``CTA-E`` / ``ERA`` / ``PRA`` kept as
    backward-compatible selector aliases). Missing opposite-sex organ coverage fails closed
    (never assuming an unmeasured female or male organ is silent).
    """
    from dataclasses import replace

    from . import host_context

    if table is None:
        resolved = resolve_species(species)
        frame = packaged_species_results(resolved)
    else:
        frame = table.copy()
        inferred = frame.attrs.get(
            "species",
            str(frame["species"].iloc[0]) if "species" in frame and len(frame) else species,
        )
        resolved = resolve_species(inferred)

    anatomy = anatomy_for_species(resolved)
    ref_host = host_context.HostContext(
        max_tpm=max_tpm,
        max_ntpm=max_ntpm,
        negative_ihc_multiplier=negative_ihc_multiplier,
        species=resolved.name,
    )
    cols = [
        "entity_id",
        "protein_group_label",
        "classification",
        "is_cta",
        "sex_restriction_class",
        "sex_restriction_code",
        "female_all_adult_eligible",
        "male_all_adult_eligible",
        "female_sex_organ_only_eligible",
        "male_sex_organ_only_eligible",
        "male_sex_organ_max_tpm",
        "female_sex_organ_max_tpm",
        "resting_breast_max_tpm",
        "tumor_max_tpm",
        "tumor_top_cancer_code",
        "reproductive_qualifying_compartments",
    ]
    from .cta_nomination_ledger import REVIEW_FIELDS

    release_fields = [c for c in REVIEW_FIELDS if c in frame]
    if release_fields and "category" in frame:
        release_fields.insert(0, "category")
    cols += release_fields
    ra = frame[frame.is_reproductive_antigen.astype(bool)].copy()
    if ra.empty:
        return pd.DataFrame(columns=cols)

    ra.attrs["taxon_id"] = resolved.taxon_id
    ra.attrs["species"] = resolved.name
    exposures = (
        _packaged_species_host_exposure_ref(resolved) if host_evidence is None else host_evidence
    )

    # Compartments assayed strictly by pooled normal proteomics ("proteome_only", e.g. canine
    # Fallopian_Tube in MSV000099744 where no public species RNA-seq atlas exists) remain
    # fail-closed in direct HostContext(protect=...) calls while allowing sex-restriction
    # partitioning when >=3 female reproductive RNA organs are measured and proteome_only
    # compartments have no positive/unresolved protein detection.
    fem_proteome_only: set[str] = set()
    if exposures:
        cov_by_comp: dict[str, set[str]] = {
            c: set() for c in anatomy.female_adult_protected_compartments
        }
        for eid in ra["entity_id"]:
            rec_e = exposures.get(eid, {})
            for c in anatomy.female_adult_protected_compartments:
                cov = rec_e.get(c, {}).get("coverage")
                if cov:
                    cov_by_comp[c].add(str(cov))
        measured_fem_rna = [c for c, covs in cov_by_comp.items() if "measured" in covs]
        if len(measured_fem_rna) >= 3:
            fem_proteome_only = {
                c
                for c, covs in cov_by_comp.items()
                if "measured" not in covs and "proteome_only" in covs
            }

    fem_all_prot = tuple(
        c for c in anatomy.female_adult_protected_compartments if c not in fem_proteome_only
    )
    fem_sex_prot = tuple(c for c in anatomy.female_sex_compartments if c not in fem_proteome_only)

    f_all_host = host_context.from_legacy(
        "female-patient",
        protect_tissues=fem_all_prot,
        lactating=False,
        species=resolved,
    )
    f_sex_host = host_context.from_legacy(
        "female-patient",
        protect_tissues=fem_sex_prot,
        lactating=False,
        species=resolved,
    )
    m_all_host = host_context.from_legacy(
        "male-patient",
        protect_tissues=anatomy.male_adult_protected_compartments,
        species=resolved,
    )
    m_sex_host = host_context.from_legacy(
        "male-patient",
        protect_tissues=anatomy.male_sex_compartments,
        species=resolved,
    )
    assert f_all_host is not None
    assert f_sex_host is not None
    assert m_all_host is not None
    assert m_sex_host is not None
    eff_ihc_mult = ref_host.negative_ihc_multiplier
    f_all_host = replace(
        f_all_host,
        max_tpm=ref_host.max_tpm,
        max_ntpm=ref_host.max_ntpm,
        negative_ihc_multiplier=eff_ihc_mult,
    )
    f_sex_host = replace(
        f_sex_host,
        max_tpm=ref_host.max_tpm,
        max_ntpm=ref_host.max_ntpm,
        negative_ihc_multiplier=eff_ihc_mult,
    )
    m_all_host = replace(
        m_all_host,
        max_tpm=ref_host.max_tpm,
        max_ntpm=ref_host.max_ntpm,
        negative_ihc_multiplier=eff_ihc_mult,
    )
    m_sex_host = replace(
        m_sex_host,
        max_tpm=ref_host.max_tpm,
        max_ntpm=ref_host.max_ntpm,
        negative_ihc_multiplier=eff_ihc_mult,
    )

    ra_idx = ra.set_index("entity_id", drop=False)
    f_all = host_context.assess(ra_idx, f_all_host, evidence=exposures)
    f_sex = host_context.assess(ra_idx, f_sex_host, evidence=exposures)
    m_all = host_context.assess(ra_idx, m_all_host, evidence=exposures)
    m_sex = host_context.assess(ra_idx, m_sex_host, evidence=exposures)

    def max_comp_tpm(
        eid: str, compartments: tuple[str, ...], *, prefer_sex_key: str = "female_max_tpm"
    ) -> float:
        rec = exposures.get(eid, {})
        vals = []
        for c in compartments:
            if c not in rec:
                continue
            c_rec = rec[c]
            v = (
                c_rec.get(prefer_sex_key, c_rec.get("max_tpm"))
                if c == anatomy.resting_mammary_compartment and len(compartments) == 1
                else c_rec.get("max_tpm")
            )
            if v is not None:
                vals.append(v)
        return float(max(vals)) if vals else float("nan")

    dev_peri_comps = {
        *(c for c in ("embryo", "placenta") if c in anatomy.core_reproductive_compartments),
        anatomy.lactating_mammary_compartment,
    }
    male_adult_set = set(anatomy.male_adult_protected_compartments)
    female_adult_set = set(anatomy.female_adult_protected_compartments)

    rows = []
    for r in ra.itertuples():
        eid = r.entity_id
        fs_all = bool(f_all.at[eid, "host_status"] == "eligible")
        ms_all = bool(m_all.at[eid, "host_status"] == "eligible")
        fs_sex = bool(f_sex.at[eid, "host_status"] == "eligible")
        ms_sex = bool(m_sex.at[eid, "host_status"] == "eligible")
        if fem_proteome_only and (fs_all or fs_sex):
            rec_eid = exposures.get(eid, {})
            if any(
                rec_eid.get(pc, {}).get("protein_status") in {"positive", "unresolved"}
                for pc in fem_proteome_only
            ):
                fs_all = False
                fs_sex = False
        qraw = getattr(r, "reproductive_qualifying_compartments", "")
        q_comps = (
            {c.strip() for c in str(qraw).split("|") if c.strip()}
            if pd.notna(qraw) and str(qraw).strip()
            else set()
        )
        if fs_all and not ms_all:
            sex_class = "Male-restricted"
            code = "CTA-M" if r.is_cta else "RA-M-only"
        elif ms_all and not fs_all:
            sex_class = "Female-restricted"
            code = "CTA-F" if r.is_cta else "RA-F-only"
        elif fs_all and ms_all:
            if not q_comps:
                dev_mx = max_comp_tpm(eid, tuple(dev_peri_comps))
                male_mx = max_comp_tpm(eid, anatomy.male_adult_protected_compartments)
                female_mx = max_comp_tpm(eid, anatomy.female_adult_protected_compartments)
                has_dev = np.isfinite(dev_mx) and dev_mx >= 1.0
                has_male = np.isfinite(male_mx) and male_mx >= 1.0
                has_female = np.isfinite(female_mx) and female_mx >= 1.0
                if not has_dev and (has_male or has_female):
                    if has_male and not has_female:
                        sex_class = "Male-restricted"
                        code = "CTA-M" if r.is_cta else "RA-M-only"
                    elif has_female and not has_male:
                        sex_class = "Female-restricted"
                        code = "CTA-F" if r.is_cta else "RA-F-only"
                    else:
                        sex_class = "Shared male & female"
                        code = "CTA-MF" if r.is_cta else "RA-MF-only"
                else:
                    sex_class = "Pregnancy / peripartum-only"
                    code = "CTA-P" if r.is_cta else "RA-P-only"
            elif not (q_comps & dev_peri_comps):
                if q_comps <= male_adult_set:
                    sex_class = "Male-restricted"
                    code = "CTA-M" if r.is_cta else "RA-M-only"
                elif q_comps <= female_adult_set:
                    sex_class = "Female-restricted"
                    code = "CTA-F" if r.is_cta else "RA-F-only"
                else:
                    sex_class = "Shared male & female"
                    code = "CTA-MF" if r.is_cta else "RA-MF-only"
            else:
                sex_class = "Pregnancy / peripartum-only"
                code = "CTA-P" if r.is_cta else "RA-P-only"
        else:
            sex_class = "Shared male & female"
            code = "CTA-MF" if r.is_cta else "RA-MF-only"
        rows.append(
            {
                "entity_id": eid,
                "protein_group_label": r.protein_group_label,
                "classification": r.classification,
                **{c: getattr(r, c) for c in release_fields},
                "is_cta": bool(r.is_cta),
                "sex_restriction_class": sex_class,
                "sex_restriction_code": code,
                "female_all_adult_eligible": fs_all,
                "male_all_adult_eligible": ms_all,
                "female_sex_organ_only_eligible": fs_sex,
                "male_sex_organ_only_eligible": ms_sex,
                "male_sex_organ_max_tpm": max_comp_tpm(eid, anatomy.male_sex_compartments),
                "female_sex_organ_max_tpm": max_comp_tpm(eid, anatomy.female_sex_compartments),
                "resting_breast_max_tpm": max_comp_tpm(
                    eid,
                    (anatomy.resting_mammary_compartment,),
                    prefer_sex_key="male_max_tpm"
                    if sex_class == "Female-restricted"
                    else "female_max_tpm",
                ),
                "tumor_max_tpm": getattr(r, "tumor_max_tpm", np.nan),
                "tumor_top_cancer_code": getattr(r, "tumor_top_cancer_code", ""),
                "reproductive_qualifying_compartments": getattr(
                    r, "reproductive_qualifying_compartments", ""
                ),
            }
        )
    out = pd.DataFrame(rows, columns=cols).sort_values(
        ["is_cta", "sex_restriction_class", "tumor_max_tpm", "protein_group_label"],
        ascending=[False, True, False, True],
    )
    out.attrs["taxon_id"] = resolved.taxon_id
    out.attrs["species"] = resolved.name
    return out.reset_index(drop=True)


def peripartum_antigen_ids(
    table: pd.DataFrame | None = None,
    *,
    species: Species | str | int = "human",
    host_evidence: dict | None = None,
    max_tpm: float = 8.0,
    max_ntpm: float = 8.0,
    negative_ihc_multiplier: float | None = None,
) -> frozenset[str]:
    """Return entity_ids of Reproductive Antigens active in placenta or lactating mammary.

    Whereas the mutually exclusive 4-way host-physiology partition (``RA-M``, ``RA-F``,
    ``RA-P``, ``RA-MF`` / ``CTA-M``, ``CTA-F``, ``CTA-P``, ``CTA-MF``) assigns ``RA-P`` /
    ``CTA-P`` strictly to antigens silent across all non-pregnant, non-lactating adult
    organs, ``peripartum_antigen_ids()`` returns every RA that qualifies ``>=10x`` or
    exceeds the calibrated ``HostContext`` ceiling in ``placenta`` or
    ``lactating_mammary`` (``lactating_breast``), including dual-compartment members in
    ``CTA-M`` (e.g. ``PLAC1``, ``XAGE3``) or ``CTA-F`` (e.g. ``LALBA``, ``CSN2``).
    """
    from . import host_context

    if table is None:
        resolved = resolve_species(species)
        frame = packaged_species_results(resolved)
    else:
        frame = table.copy()
        inferred = frame.attrs.get(
            "species",
            str(frame["species"].iloc[0]) if "species" in frame and len(frame) else species,
        )
        resolved = resolve_species(inferred)

    ref_host = host_context.HostContext(
        max_tpm=max_tpm,
        max_ntpm=max_ntpm,
        negative_ihc_multiplier=negative_ihc_multiplier,
        species=resolved.name,
    )
    ra = frame[frame.is_reproductive_antigen.astype(bool)]
    if ra.empty:
        return frozenset()

    anatomy = anatomy_for_species(resolved)
    p_comps = anatomy.peripartum_compartments
    p_set = set(p_comps)
    exposures = (
        _packaged_species_host_exposure_ref(resolved) if host_evidence is None else host_evidence
    )
    eff_ihc_mult = (
        1.0 if ref_host.negative_ihc_multiplier is None else float(ref_host.negative_ihc_multiplier)
    )

    matched: set[str] = set()
    for r in ra.itertuples():
        eid = str(r.entity_id)
        qraw = getattr(r, "reproductive_qualifying_compartments", "")
        q_comps = (
            {c.strip() for c in str(qraw).split("|") if c.strip()}
            if pd.notna(qraw) and str(qraw).strip()
            else set()
        )
        if q_comps & p_set:
            matched.add(eid)
            continue
        rec = exposures.get(eid, {})
        for comp in p_comps:
            item = rec.get(comp)
            if not isinstance(item, dict) or item.get("coverage") != "measured":
                continue
            mult = eff_ihc_mult if item.get("protein_status") == "not_detected" else 1.0
            val = item.get("max_tpm")
            ntpm = item.get("max_ntpm")
            tpm_hit = (
                not isinstance(val, bool)
                and isinstance(val, (int, float))
                and np.isfinite(val)
                and float(val) >= ref_host.max_tpm * mult
            )
            ntpm_hit = (
                not isinstance(ntpm, bool)
                and isinstance(ntpm, (int, float))
                and np.isfinite(ntpm)
                and float(ntpm) >= ref_host.max_ntpm * mult
            )
            if tpm_hit or ntpm_hit or item.get("protein_status") == "positive":
                matched.add(eid)
                break
    return frozenset(matched)


def developmental_umi_admissible(dev_umi: pd.DataFrame, criteria: AntigenCriteria) -> pd.Series:
    """Rows of one protein's developmental UMI-CPM evidence admissible under ``criteria``.

    Parameters
    ----------
    dev_umi
        Developmental UMI-CPM rows with ``detection_pct``, ``n_replicates_at_10x``,
        ``compartment``, and ``anatomical_compartment`` columns.
    criteria
        Criteria supplying the detection/replicate minima and allowed reproductive tissues.

    Returns
    -------
    pandas.Series
        Boolean mask aligned to ``dev_umi.index``. Missing detection or replicate values
        are never admissible.
    """
    ok = pd.to_numeric(dev_umi["detection_pct"], errors="coerce").ge(
        criteria.dev_umi_min_detection_pct
    ) & pd.to_numeric(dev_umi["n_replicates_at_10x"], errors="coerce").ge(
        criteria.dev_umi_min_replicates
    )
    if criteria.reproductive_tissues is not None:
        allowed = [
            criteria.allows_reproductive_tissue(clean_text(anat) or clean_text(comp))
            for anat, comp in zip(dev_umi["anatomical_compartment"], dev_umi["compartment"])
        ]
        ok = ok & pd.Series(allowed, index=dev_umi.index, dtype=bool)
    return ok


def _check_tissue_safety_violations(
    criteria: AntigenCriteria,
    *,
    normal_df: pd.DataFrame | None = None,
    host_exp: dict[str, dict] | None = None,
    dev_umi_df: pd.DataFrame | None = None,
    normal_contexts_json: str | None = None,
    unit: str = "TPM",
) -> list[str]:
    """Return tissue-level safety violations triggered by ``protected_tissues`` or ``tissue_max_tpm``."""
    if not criteria.protected_tissues and not criteria.tissue_limits:
        return []
    violations: list[str] = []
    limits = criteria.tissue_limits
    protected = criteria.protected_tissues
    floor = float(criteria.detection_floor)

    def _check_val(tok: str, val: float, val_unit: str) -> None:
        # An explicit tissue_max_tpm is an inclusive maximum for every tissue, protected or
        # not; only protected tissues without a limit fall back to the detection floor.
        if tok in limits:
            if val > limits[tok]:
                violations.append(
                    f"Tissue {tok} ({val:.2f} {val_unit}) exceeds tissue_max_tpm ({limits[tok]:g})"
                )
        elif tok in protected and val >= floor:
            violations.append(f"Expressed in protected tissue: {tok}")

    if normal_df is not None and not normal_df.empty:
        valid_n = normal_df[
            normal_df["qc_pass"].astype(bool)
            & normal_df["identity_resolved"].astype(bool)
            & pd.to_numeric(normal_df["value"], errors="coerce").notna()
        ]
        for row in valid_n.itertuples(index=False):
            val = float(row.value)
            toks = {
                normalize_tissue_name(str(x))
                for x in (getattr(row, "context_id", ""), getattr(row, "tissue", ""))
                if x and str(x).strip()
            }
            for tok in sorted(toks):
                _check_val(tok, val, unit)

    if host_exp:
        for comp, item in sorted(host_exp.items()):
            if not isinstance(item, dict):
                continue
            toks = {normalize_tissue_name(comp)}
            raw_anat = item.get("anatomical_compartment")
            if raw_anat and str(raw_anat).strip():
                toks.add(normalize_tissue_name(str(raw_anat)))
            for a in item.get("anatomical_compartments") or ():
                if a and str(a).strip():
                    toks.add(normalize_tissue_name(str(a)))
            toks.discard("")
            max_tpm = item.get("max_tpm")
            max_umi = item.get("max_umi_cpm")
            max_ntpm = item.get("max_ntpm")
            prot_pos = item.get("protein_status") == "positive"
            for tok in sorted(toks):
                if max_tpm is not None and pd.notna(max_tpm):
                    _check_val(tok, float(max_tpm), unit)
                if max_umi is not None and pd.notna(max_umi):
                    _check_val(tok, float(max_umi), "UMI-CPM")
                if max_ntpm is not None and pd.notna(max_ntpm):
                    _check_val(tok, float(max_ntpm), "nTPM")
                if prot_pos and tok in protected:
                    violations.append(f"Expressed in protected tissue: {tok}")

    if dev_umi_df is not None and not dev_umi_df.empty:
        for row in dev_umi_df.itertuples(index=False):
            uval = pd.to_numeric(getattr(row, "value", np.nan), errors="coerce")
            if pd.isna(uval):
                continue
            toks = {
                normalize_tissue_name(str(x))
                for x in (
                    getattr(row, "compartment", ""),
                    getattr(row, "anatomical_compartment", ""),
                )
                if x and str(x).strip()
            }
            for tok in sorted(toks):
                _check_val(tok, float(uval), "UMI-CPM")

    if normal_contexts_json and str(normal_contexts_json).strip() not in ("", "[]"):
        try:
            recs = json.loads(str(normal_contexts_json))
        except (TypeError, ValueError):
            recs = []
        if isinstance(recs, list):
            for rec in recs:
                if not isinstance(rec, dict):
                    continue
                val = pd.to_numeric(rec.get("value"), errors="coerce")
                if pd.isna(val):
                    continue
                toks = {
                    normalize_tissue_name(str(x))
                    for x in (rec.get("tissue", ""), rec.get("context_id", ""))
                    if x and str(x).strip()
                }
                for tok in sorted(toks):
                    _check_val(tok, float(val), unit)

    return list(dict.fromkeys(violations))


@dataclass(frozen=True)
class SpeciesScreeningSpec:
    """Complete, source-pluggable specification for running target selection in a species."""

    species: Species
    reference: ReferenceIdentity
    policy_id: str = target_selection.POLICY_ID
    comparison_id: str = ""
    comparability_reference: str = ""
    comparison_unit: str = "TPM"
    required_normal_contexts: frozenset[str] = frozenset()
    anatomy: SpeciesAnatomyProfile | None = None
    rare_cell_provenance_resolver: Callable[[str, str], tuple[str, str]] | None = None
    disposable_cap: float = target_selection.DISPOSABLE_CAP
    enrichment_fold: float = target_selection.ENRICHMENT_FOLD
    detection_floor: float = target_selection.DETECTION_FLOOR
    criteria: AntigenCriteria | None = None
    notes: tuple[str, ...] = field(default_factory=tuple)

    def __post_init__(self):
        resolved = resolve_species(self.species)
        object.__setattr__(self, "species", resolved)
        if self.reference.taxon_id != resolved.taxon_id:
            raise ValueError("SpeciesScreeningSpec reference taxon_id disagrees with species")
        if self.comparison_unit not in COMPARATIVE_COMPARISON_UNITS:
            raise ValueError(
                f"comparison_unit must be one of {COMPARATIVE_COMPARISON_UNITS}, got {self.comparison_unit!r}"
            )
        if self.anatomy is None:
            object.__setattr__(self, "anatomy", anatomy_for_species(resolved))
        elif self.anatomy.taxon_id != resolved.taxon_id:
            raise ValueError("SpeciesAnatomyProfile taxon_id disagrees with species")
        if self.rare_cell_provenance_resolver is None and resolved.taxon_id != 9606:
            object.__setattr__(
                self, "rare_cell_provenance_resolver", _default_nonhuman_rare_cell_provenance
            )
        if self.criteria is None:
            crit = AntigenCriteria(
                enrichment_fold=float(self.enrichment_fold),
                detection_floor=float(self.detection_floor),
                disposable_max_tpm=float(self.disposable_cap),
            )
            object.__setattr__(self, "criteria", crit)
        else:
            crit = self.criteria
            object.__setattr__(self, "enrichment_fold", float(crit.enrichment_fold))
            object.__setattr__(self, "detection_floor", float(crit.detection_floor))
            object.__setattr__(self, "disposable_cap", float(crit.disposable_max_tpm))
        if not crit.is_default() and self.policy_id == target_selection.POLICY_ID:
            object.__setattr__(self, "policy_id", crit.policy_id_for(self.policy_id))

    @property
    def disposable_max_tpm(self) -> float:
        """Preferred alias for the Disposable-tissue ceiling (``disposable_cap``)."""
        return float(self.disposable_cap)


@dataclass(frozen=True)
class SpeciesScreeningResult:
    """Evaluated species catalog, host-exposure ledger, sequence table and provenance."""

    spec: SpeciesScreeningSpec
    catalog: pd.DataFrame
    host_exposure: dict[str, dict[str, dict]]
    sequences: pd.DataFrame
    summary: dict

    def sex_restricted_antigens(self) -> pd.DataFrame:
        """Partition this species' evaluated RAs and CTAs into RA-M/F/P/MF and CTA-M/F/P/MF."""
        return classify_sex_restriction(
            self.catalog,
            species=self.spec.species,
            host_evidence=self.host_exposure,
        )

    def select(self, group: str = "CTA", *, mode: str = "all", host=None, **overrides):
        """Enter the shared AntigenSelection / TargetFilter / PeptideIndex workflow."""
        from . import antigen_sets

        return antigen_sets.select(
            group,
            mode=mode,
            host=host,
            table=self.catalog,
            host_evidence=self.host_exposure,
            species=self.spec.species,
            sequences_table=self.sequences,
            **overrides,
        )


def evaluate_species_catalog(
    spec: SpeciesScreeningSpec,
    proteins: pd.DataFrame,
    *,
    sequences: pd.DataFrame | None = None,
    normal_gates: pd.DataFrame | None = None,
    rare_cell_counts: pd.DataFrame | None = None,
    mapping_risk: pd.DataFrame | None = None,
    confirmed_rare_cell_organs: dict[str, set[str]] | None = None,
    literature_rare_cell_organs: dict[str, set[str]] | None = None,
    comparison_normals: pd.DataFrame | None = None,
    comparison_tumors: pd.DataFrame | None = None,
    comparison_reproductive: pd.DataFrame | None = None,
    comparison_cell_lines: pd.DataFrame | None = None,
    comparison_developmental_umi_cpm: pd.DataFrame | None = None,
) -> SpeciesScreeningResult:
    """Run the 3-stage OncoRef target-selection process for any species."""
    required_cols = {
        "entity_id",
        "protein_group_label",
        "member_gene_ids",
        "identity_translation_pass",
    }
    if missing := required_cols - set(proteins):
        raise ValueError(f"proteins missing required columns: {sorted(missing)}")
    if not proteins.entity_id.is_unique:
        raise ValueError("proteins must have unique entity_id rows")

    d = proteins.copy(deep=True).reset_index(drop=True)
    d["taxon_id"] = spec.species.taxon_id
    d["species"] = spec.species.name
    d["reference_id"] = spec.reference.reference_id
    if "representative_gene_id" not in d:
        d["representative_gene_id"] = d.member_gene_ids.map(lambda s: json.loads(s)[0])
    if "member_count" not in d:
        d["member_count"] = d.member_gene_ids.map(lambda s: len(json.loads(s)))
    if "representative_sequence_sha256s" not in d:
        d["representative_sequence_sha256s"] = "[]"
    if "home_tissue" not in d:
        d["home_tissue"] = ""
    d["home_tissue"] = d["home_tissue"].fillna("").astype(str)
    anatomy = spec.anatomy
    assert anatomy is not None
    if "home_tissue_unmeasured" in d:
        d["home_tissue_unmeasured"] = d["home_tissue_unmeasured"].fillna(False).astype(bool)
    else:
        unmeasured_homes = anatomy.unmeasured_home_tissues
        d["home_tissue_unmeasured"] = d["home_tissue"].map(
            lambda text: any(
                part.strip() in unmeasured_homes
                for chunk in text.split(";")
                for part in chunk.split("|")
                if part.strip()
            )
        )

    criteria = spec.criteria if spec.criteria is not None else DEFAULT_CRITERIA
    gate_unsafe = pd.Series(False, index=d.index)
    gate_hold = pd.Series(False, index=d.index)
    unsafe_reasons_by_entity: dict[str, list[str]] = {eid: [] for eid in d.entity_id}
    hold_reasons_by_entity: dict[str, list[str]] = {eid: [] for eid in d.entity_id}
    if normal_gates is not None and not normal_gates.empty:
        need_gate = {"entity_id", "layer", "unsafe", "hold"}
        if missing := need_gate - set(normal_gates):
            raise ValueError(f"normal_gates missing columns: {sorted(missing)}")
        has_gate_tissue = "tissue" in normal_gates.columns or "organ" in normal_gates.columns
        for row in normal_gates.itertuples(index=False):
            eid_str = str(row.entity_id)
            if eid_str not in unsafe_reasons_by_entity:
                continue
            if criteria.exempt_tissues and has_gate_tissue:
                g_toks = {
                    normalize_tissue_name(str(x))
                    for x in (getattr(row, "tissue", ""), getattr(row, "organ", ""))
                    if x and str(x).strip()
                }
                if g_toks and g_toks <= criteria.exempt_tissues:
                    continue
            label = str(getattr(row, "reason", "") or row.layer)
            if bool(row.unsafe):
                unsafe_reasons_by_entity[eid_str].append(label)
            elif bool(row.hold):
                hold_reasons_by_entity[eid_str].append(label)
        gate_unsafe = d.entity_id.map(lambda e: bool(unsafe_reasons_by_entity[e]))
        gate_hold = d.entity_id.map(lambda e: bool(hold_reasons_by_entity[e]))

    rare_graded_live = rare_cell_counts is not None and not rare_cell_counts.empty
    if "rare_cell_status" in d.columns and not rare_graded_live:
        rare_status = d["rare_cell_status"].fillna("unassessed").astype(str)
    else:
        rare_status = pd.Series("unassessed", index=d.index)
    if "rare_cell_action" in d.columns and not rare_graded_live:
        rare_action = d["rare_cell_action"].fillna("none").astype(str)
    else:
        rare_action = pd.Series("none", index=d.index)
    if "rare_cell_basis" in d.columns and not rare_graded_live:
        rare_basis = d["rare_cell_basis"].fillna("").astype(str)
    else:
        rare_basis = pd.Series("", index=d.index)
    if rare_graded_live:
        assert rare_cell_counts is not None
        by_gene = dict(iter(rare_cell_counts.groupby("gene_id")))
        risk_by_gene = (
            mapping_risk.set_index("gene_id")["mapping_risk"].astype(bool).to_dict()
            if mapping_risk is not None and not mapping_risk.empty
            else {}
        )
        confirmed_map = confirmed_rare_cell_organs or {}
        lit_map = literature_rare_cell_organs or {}
        resolver = spec.rare_cell_provenance_resolver
        rank = {
            "established": 0,
            "unresolved": 1,
            "dismissed": 2,
            "below_screen": 3,
            "unassessed": 4,
        }
        for idx, row in enumerate(d.itertuples(index=False)):
            receipts = []
            for gid in json.loads(row.member_gene_ids):
                sub = by_gene.get(gid)
                if sub is None:
                    continue
                rec = target_selection.assess_rare_cell_rna(
                    sub,
                    mapping_risk=bool(risk_by_gene.get(gid, False)),
                    confirmed_tissues=confirmed_map.get(row.entity_id, set()),
                    literature_tissues=lit_map.get(row.entity_id, set()),
                    provenance_resolver=resolver,
                    detection_pct=criteria.rare_cell_detection_pct,
                    min_cells=criteria.rare_cell_min_cells,
                    replicate_studies=criteria.rare_cell_replicate_studies,
                    replicate_donors=criteria.rare_cell_replicate_donors,
                    single_study_pct=criteria.rare_cell_single_study_pct,
                    protected_factor=criteria.rare_cell_protected_factor,
                    policy_id=spec.policy_id,
                )
                if rec["status"] == "unassessed":
                    rec["status"] = "below_screen"
                receipts.append(rec)
            if receipts:
                receipts.sort(
                    key=lambda r: (rank[r["status"]], -(r["max_multi_molecule_pct"] or 0))
                )
                top = receipts[0]
                rare_status.iloc[idx] = top["status"]
                rare_action.iloc[idx] = top["action"]
                if top["findings"]:
                    rare_basis.iloc[idx] = top["findings"][0]["basis"]
                if top["action"] == "unsafe":
                    unsafe_reasons_by_entity[row.entity_id].append(
                        "Established rare normal-cell RNA"
                    )
                elif top["action"] == "review":
                    hold_reasons_by_entity[row.entity_id].append("Unresolved rare normal-cell RNA")

    d["rare_cell_status"] = rare_status
    d["rare_cell_action"] = rare_action
    d["rare_cell_basis"] = rare_basis
    live_rare_unsafe = (
        rare_action.eq("unsafe") if rare_graded_live else pd.Series(False, index=d.index)
    )
    live_rare_review = (
        rare_action.eq("review") if rare_graded_live else pd.Series(False, index=d.index)
    )
    d["unsafe"] = gate_unsafe | live_rare_unsafe
    d["Unsafe_reasons"] = d.entity_id.map(
        lambda e: " | ".join(dict.fromkeys(unsafe_reasons_by_entity[e]))
    )
    d["normal_screen_pass"] = ~d["unsafe"] & ~gate_hold & ~live_rare_review

    seq_df = (
        sequences.copy()
        if sequences is not None
        else pd.DataFrame(
            columns=[
                "entity_id",
                "gene_id",
                "transcript_id",
                "protein_id",
                "transcript_biotype",
                "sequence",
                "sequence_sha256",
                "matches_representative_sequence",
            ]
        )
    )
    if not seq_df.empty:
        seqs_by_entity = seq_df.groupby("entity_id")["sequence"].agg(set).to_dict()
        # All-isoform AA21 k-mer extraction matching human cta_sequence_overlap (#837):
        # never bridge ambiguity/stop characters while retaining selenocysteine (U).
        ninemers = [
            cta_sequence_overlap.sequence_ninemers(seqs_by_entity.get(eid, ()))
            for eid in d.entity_id
        ]
        overlap_fn = cta_sequence_overlap.unsafe_overlap(ninemers, d.index)
        d["unsafe_sequence_overlap_pct"] = (100.0 * overlap_fn(d["unsafe"])).round(2)
    else:
        if "unsafe_sequence_overlap_pct" not in d:
            d["unsafe_sequence_overlap_pct"] = np.nan
        else:
            d["unsafe_sequence_overlap_pct"] = pd.to_numeric(
                d["unsafe_sequence_overlap_pct"], errors="coerce"
            )

    nested = d["nested_unqualified"].astype(bool) if "nested_unqualified" in d else False
    readthrough = d["readthrough_locus"].astype(bool) if "readthrough_locus" in d else False
    contained = (
        d["unsafe_sequence_overlap_pct"].fillna(0.0).ge(criteria.sequence_overlap_unsafe_pct)
        & ~d["unsafe"]
    )
    d["sequence_pass"] = ~(nested | readthrough | contained)
    d["evidence_resolved"] = (
        ~d["unresolved_evidence"].astype(bool) if "unresolved_evidence" in d else True
    )

    if comparison_developmental_umi_cpm is not None and not comparison_developmental_umi_cpm.empty:
        missing_umi_cols = sorted(
            set(DEV_UMI_REQUIRED_COLUMNS) - set(comparison_developmental_umi_cpm.columns)
        )
        if missing_umi_cols:
            raise ValueError(
                "comparison_developmental_umi_cpm requires explicit support columns: "
                f"missing {missing_umi_cols}"
            )

    effective_required_contexts = set(spec.required_normal_contexts)
    norm_panel = comparison_normals.copy() if comparison_normals is not None else None
    if criteria.exempt_tissues:
        effective_required_contexts = {
            c
            for c in effective_required_contexts
            if normalize_tissue_name(c) not in criteria.exempt_tissues
        }
        if norm_panel is not None and not norm_panel.empty:
            ctx_norm = norm_panel["context_id"].map(normalize_tissue_name)
            tis_norm = (
                norm_panel["tissue"].map(normalize_tissue_name)
                if "tissue" in norm_panel.columns
                else pd.Series("", index=norm_panel.index)
            )
            is_summary_ctx = norm_panel["context_id"].eq("peripheral_normal_reference")
            keep_mask = ~(
                ctx_norm.isin(criteria.exempt_tissues)
                | (~is_summary_ctx & tis_norm.isin(criteria.exempt_tissues))
            )
            norm_panel = norm_panel[keep_mask].copy()
    if criteria.disposable_tissues is not None and norm_panel is not None and not norm_panel.empty:
        ctx_norm = norm_panel["context_id"].map(normalize_tissue_name)
        tis_norm = (
            norm_panel["tissue"].map(normalize_tissue_name)
            if "tissue" in norm_panel.columns
            else pd.Series("", index=norm_panel.index)
        )
        is_disp = ctx_norm.isin(criteria.disposable_tissues) | tis_norm.isin(
            criteria.disposable_tissues
        )
        re_scopeable = norm_panel["scope"].isin(["normal", "disposable"])
        norm_panel.loc[re_scopeable & is_disp, "scope"] = "disposable"
        norm_panel.loc[re_scopeable & ~is_disp, "scope"] = "normal"
        disp_contexts = set(norm_panel.loc[norm_panel["scope"].eq("disposable"), "context_id"])
        effective_required_contexts = effective_required_contexts - disp_contexts

    has_panel = (
        bool(effective_required_contexts)
        and bool(spec.comparison_id.strip())
        and norm_panel is not None
        and not norm_panel.empty
    )
    norm_by_entity = (
        dict(iter(norm_panel.groupby("entity_id")))
        if norm_panel is not None and not norm_panel.empty
        else {}
    )
    tum_by_entity = (
        dict(iter(comparison_tumors.groupby("entity_id")))
        if comparison_tumors is not None and not comparison_tumors.empty
        else {}
    )
    rep_by_entity = (
        dict(iter(comparison_reproductive.groupby("entity_id")))
        if comparison_reproductive is not None and not comparison_reproductive.empty
        else {}
    )
    cl_by_entity = (
        dict(iter(comparison_cell_lines.groupby("entity_id")))
        if comparison_cell_lines is not None and not comparison_cell_lines.empty
        else {}
    )
    dev_umi_by_entity = (
        dict(iter(comparison_developmental_umi_cpm.groupby("entity_id")))
        if comparison_developmental_umi_cpm is not None
        and not comparison_developmental_umi_cpm.empty
        else {}
    )

    empty_tumor = pd.DataFrame(
        columns=[
            "entity_id",
            "source_id",
            "sample_id",
            "participant_id",
            "value",
            "comparison_id",
            "unit",
            "qc_pass",
            "identity_resolved",
        ]
    )
    empty_repro = empty_tumor.assign(scope=pd.Series(dtype=str))

    req_cov = []
    ca_status, ra_status = [], []
    norm_ref, disp_max = [], []
    norm_contexts_json = []
    tum_max, tum_top_code, tum_fold, samples_10x, patients_10x, patient_folds_json = (
        [],
        [],
        [],
        [],
        [],
        [],
    )
    tum_qual_codes_by_eid: dict[str, set[str]] = {}
    cl_max_tpm, cl_top_model, cl_qual_models = [], [], []
    rep_max, rep_supp, rep_fold, rep_qual_comps = [], [], [], []
    rep_unit, rep_umi_cpm = [], []
    rep_qual_route, rep_qual_source, rep_supp_ctx = [], [], []
    custom_safety_unsafe: list[bool] = []
    custom_safety_reason: list[str] = []
    bounds_pass = []
    host_exposure: dict[str, dict[str, dict]] = {}

    ca_fold = criteria.effective_cancer_fold
    ra_fold = criteria.effective_reproductive_fold
    det_floor = criteria.detection_floor
    disp_cap = criteria.disposable_max_tpm

    for row in d.itertuples(index=False):
        eid = row.entity_id
        host_exposure[eid] = {}
        n_df = norm_by_entity.get(eid)
        eligible_for_comparison = (
            not row.unsafe
            and row.normal_screen_pass
            and bool(row.identity_translation_pass)
            and row.evidence_resolved
            and row.sequence_pass
        )
        explicit_cov = (
            bool(row.required_coverage_complete)
            if hasattr(row, "required_coverage_complete")
            and pd.notna(row.required_coverage_complete)
            else None
        )
        if not has_panel or n_df is None:
            panel_complete = (
                bool(explicit_cov)
                if (has_panel and explicit_cov is not None and not eligible_for_comparison)
                else False
            )
            req_cov.append(panel_complete)
            ca_status.append("unassessed")
            ra_status.append("unassessed")
            norm_ref.append(np.nan)
            disp_max.append(np.nan)
            norm_contexts_json.append("[]")
            tum_max.append(np.nan)
            tum_top_code.append("")
            tum_fold.append(np.nan)
            samples_10x.append(0)
            patients_10x.append(0)
            patient_folds_json.append("[]")
            cl_max_tpm.append(np.nan)
            cl_top_model.append("")
            cl_qual_models.append("")
            rep_max.append(np.nan)
            rep_supp.append(np.nan)
            rep_fold.append(np.nan)
            rep_qual_comps.append("")
            rep_unit.append("")
            rep_umi_cpm.append(np.nan)
            rep_qual_route.append("")
            rep_qual_source.append("")
            rep_supp_ctx.append("")
            custom_safety_unsafe.append(False)
            custom_safety_reason.append("")
            bounds_pass.append(True)
            continue

        valid_norm = n_df[
            n_df.scope.eq("normal") & n_df.qc_pass & n_df.identity_resolved & n_df.value.notna()
        ]
        covered = set(valid_norm.context_id)
        panel_complete = effective_required_contexts <= covered
        req_cov.append(panel_complete)
        if not panel_complete or not eligible_for_comparison:
            ca_status.append("unassessed")
            ra_status.append("unassessed")
            norm_ref.append(np.nan)
            disp_max.append(np.nan)
            norm_contexts_json.append("[]")
            tum_max.append(np.nan)
            tum_top_code.append("")
            tum_fold.append(np.nan)
            samples_10x.append(0)
            patients_10x.append(0)
            patient_folds_json.append("[]")
            cl_max_tpm.append(np.nan)
            cl_top_model.append("")
            cl_qual_models.append("")
            rep_max.append(np.nan)
            rep_supp.append(np.nan)
            rep_fold.append(np.nan)
            rep_qual_comps.append("")
            rep_unit.append("")
            rep_umi_cpm.append(np.nan)
            rep_qual_route.append("")
            rep_qual_source.append("")
            rep_supp_ctx.append("")
            custom_safety_unsafe.append(False)
            custom_safety_reason.append("")
            bounds_pass.append(True)
            continue

        t_df = tum_by_entity.get(eid, empty_tumor.assign(entity_id=eid))
        if t_df.empty:
            t_df = pd.DataFrame(
                [
                    {
                        "entity_id": eid,
                        "source_id": "none",
                        "sample_id": "none",
                        "participant_id": "",
                        "value": np.nan,
                        "comparison_id": spec.comparison_id,
                        "unit": spec.comparison_unit,
                        "qc_pass": False,
                        "identity_resolved": False,
                    }
                ]
            )
        ca_rec = target_selection.assess_cancer_rna(
            t_df,
            n_df,
            required_normal_contexts=effective_required_contexts,
            comparison_id=spec.comparison_id,
            comparability_reference=spec.comparability_reference or spec.comparison_id,
            unit=spec.comparison_unit,
            enrichment_fold=ca_fold,
            detection_floor=det_floor,
            min_samples=1,
            min_patients=0,
            policy_id=spec.policy_id,
        )
        r_df = rep_by_entity.get(eid, empty_repro)
        if not r_df.empty and criteria.reproductive_tissues is not None:
            if "anatomical_compartment" in r_df.columns:
                r_target_names = [
                    (str(a).strip() if pd.notna(a) and str(a).strip() else str(c).strip())
                    for a, c in zip(r_df["anatomical_compartment"], r_df.get("compartment", ""))
                ]
            elif "compartment" in r_df.columns:
                r_target_names = [
                    str(c).strip() if pd.notna(c) else "" for c in r_df["compartment"]
                ]
            else:
                r_target_names = [""] * len(r_df)
            r_allow_mask = [criteria.allows_reproductive_tissue(t) for t in r_target_names]
            r_allowed = r_df.loc[r_allow_mask]
        else:
            r_allowed = r_df
        if r_allowed.empty:
            r_eval = pd.DataFrame(
                [
                    {
                        "entity_id": eid,
                        "source_id": "none",
                        "sample_id": "none",
                        "participant_id": "",
                        "scope": "reproductive",
                        "value": np.nan,
                        "comparison_id": spec.comparison_id,
                        "unit": spec.comparison_unit,
                        "qc_pass": False,
                        "identity_resolved": False,
                    }
                ]
            )
        else:
            r_eval = r_allowed
        ra_rec = target_selection.assess_reproductive_rna(
            r_eval,
            n_df,
            required_normal_contexts=effective_required_contexts,
            comparison_id=spec.comparison_id,
            comparability_reference=spec.comparability_reference or spec.comparison_id,
            unit=spec.comparison_unit,
            enrichment_fold=ra_fold,
            detection_floor=det_floor,
            policy_id=spec.policy_id,
        )

        n_max = float(ca_rec["normal_maximum"])
        d_max = float(ca_rec["disposable_maximum"])
        denom = max(n_max, d_max, det_floor)

        valid_t = t_df[t_df.qc_pass & t_df.identity_resolved & t_df.value.notna()]
        t_peak = float(valid_t.value.max()) if not valid_t.empty else np.nan
        t_code = (
            str(valid_t.sort_values("value", ascending=False).iloc[0].get("cancer_code", ""))
            .split("|")[0]
            .strip()
            if not valid_t.empty
            else ""
        )
        t_ratio = t_peak / denom if pd.notna(t_peak) else np.nan
        t_threshold = ca_fold * denom
        s_10x_val = int(ca_rec["samples_at_tenfold"])
        p_10x_val = int(ca_rec["independent_participants_at_tenfold"])
        if not valid_t.empty:
            passing_t = valid_t[valid_t["value"] >= t_threshold]
            if not passing_t.empty:
                if "witness_samples_at_tenfold" in passing_t.columns:
                    ws = pd.to_numeric(
                        passing_t["witness_samples_at_tenfold"], errors="coerce"
                    ).dropna()
                    if not ws.empty:
                        s_10x_val = max(s_10x_val, int(ws.max()))
                if "witness_patients_at_tenfold" in passing_t.columns:
                    wp = pd.to_numeric(
                        passing_t["witness_patients_at_tenfold"], errors="coerce"
                    ).dropna()
                    if not wp.empty:
                        p_10x_val = max(p_10x_val, int(wp.max()))
        ca_qual = (
            ca_rec["status"] == "qualifies"
            and s_10x_val >= criteria.min_tumor_samples
            and p_10x_val >= criteria.min_tumor_patients
        )
        if not valid_t.empty and "cancer_code" in valid_t.columns:
            qual_codes_eid: set[str] = set()
            for raw_cc in valid_t.loc[valid_t["value"] >= t_threshold, "cancer_code"]:
                if pd.notna(raw_cc):
                    for part in str(raw_cc).split("|"):
                        if part.strip():
                            qual_codes_eid.add(part.strip())
            if "qualifying_cancer_codes" in valid_t.columns:
                for raw_qcc in valid_t.loc[
                    valid_t["value"] >= t_threshold, "qualifying_cancer_codes"
                ]:
                    if pd.notna(raw_qcc):
                        for part in str(raw_qcc).split("|"):
                            if part.strip():
                                qual_codes_eid.add(part.strip())
            tum_qual_codes_by_eid[eid] = qual_codes_eid

        cl_peak = np.nan
        cl_top = ""
        cl_quals_str = ""
        cl_df = cl_by_entity.get(eid)
        if cl_df is not None and not cl_df.empty:
            valid_cl = cl_df[cl_df.qc_pass & cl_df.identity_resolved & cl_df.value.notna()]
            if not valid_cl.empty:
                cl_peak = float(valid_cl.value.max())
                m_col = "model_id" if "model_id" in valid_cl.columns else "cancer_code"
                top_cl_row = valid_cl.sort_values(
                    ["value", "sample_id"], ascending=[False, True]
                ).iloc[0]
                cl_top = str(top_cl_row.get(m_col, "") or "")
                qual_cls = (
                    sorted(
                        {
                            str(m).strip()
                            for m in valid_cl.loc[valid_cl["value"] >= t_threshold, m_col]
                            if pd.notna(m) and str(m).strip()
                        }
                    )
                    if m_col in valid_cl.columns
                    else []
                )
                cl_quals_str = " | ".join(qual_cls)

        valid_r_all = (
            r_df[r_df.qc_pass & r_df.identity_resolved & r_df.value.notna()]
            if not r_df.empty
            else r_df
        )
        valid_r = (
            r_allowed[r_allowed.qc_pass & r_allowed.identity_resolved & r_allowed.value.notna()]
            if not r_allowed.empty
            else r_allowed
        )
        r_peak = float(valid_r.value.max()) if not valid_r.empty else np.nan
        r_supp = ra_rec["supported_maximum"]
        r_ratio = float(r_supp) / denom if r_supp is not None and pd.notna(r_supp) else np.nan

        qual_comps: list[str] = []
        r_threshold = ra_fold * denom
        if not valid_r_all.empty and "compartment" in valid_r_all:
            for comp, cgroup in valid_r_all.groupby("compartment", sort=True):
                if not str(comp).strip():
                    continue
                cmax = float(cgroup.value.max())
                is_dev = cgroup.scope.eq("developmental").any()
                ntpm_vals = (
                    cgroup["max_ntpm"].dropna()
                    if "max_ntpm" in cgroup.columns
                    else pd.Series(dtype=float)
                )
                c_ntpm = float(ntpm_vals.max()) if not ntpm_vals.empty else None
                c_prot = (
                    str(cgroup["protein_status"].dropna().iloc[0])
                    if "protein_status" in cgroup.columns
                    and not cgroup["protein_status"].dropna().empty
                    else "not_assessed"
                )
                c_scope = (
                    bool(cgroup["scope_complete"].dropna().all())
                    if "scope_complete" in cgroup.columns
                    and not cgroup["scope_complete"].dropna().empty
                    else (not is_dev)
                )
                supp_vals = (
                    cgroup["compartment_qualifying_value"].dropna()
                    if "compartment_qualifying_value" in cgroup.columns
                    else pd.Series(dtype=float)
                )
                qual_val = float(supp_vals.max()) if not supp_vals.empty else cmax
                he_max_tpm = (
                    float(cgroup["host_max_tpm"].dropna().max())
                    if "host_max_tpm" in cgroup.columns
                    and not cgroup["host_max_tpm"].dropna().empty
                    else cmax
                )
                he_entry: dict[str, object] = {
                    "coverage": "measured",
                    "max_tpm": he_max_tpm,
                    "max_ntpm": c_ntpm,
                    "protein_status": c_prot,
                    "scope_complete": c_scope,
                }
                for sex_key in (
                    "female_max_tpm",
                    "male_max_tpm",
                    "female_max_ntpm",
                    "male_max_ntpm",
                ):
                    if sex_key in cgroup.columns:
                        s_vals = cgroup[sex_key].dropna()
                        if not s_vals.empty:
                            he_entry[sex_key] = float(s_vals.max())
                host_exposure[eid][str(comp)] = he_entry
                if criteria.allows_reproductive_tissue(str(comp)) and (
                    qual_val >= r_threshold
                    or (
                        criteria.allow_protamine_diluted_germline_tf
                        and "germline_protamine_diluted_qualified" in cgroup.columns
                        and bool(cgroup["germline_protamine_diluted_qualified"].fillna(False).any())
                        and n_max <= criteria.protamine_diluted_max_normal_tpm
                        and cmax >= criteria.protamine_diluted_min_reproductive_tpm
                    )
                ):
                    qual_comps.append(str(comp))

        germ_vals = (
            valid_r.loc[
                valid_r["germline_protamine_diluted_qualified"].fillna(False).astype(bool),
                "value",
            ].dropna()
            if not valid_r.empty and "germline_protamine_diluted_qualified" in valid_r.columns
            else pd.Series(dtype=float)
        )
        germ_peak = float(germ_vals.max()) if not germ_vals.empty else np.nan
        germline_diluted_ok = (
            criteria.allow_protamine_diluted_germline_tf
            and not germ_vals.empty
            and n_max <= criteria.protamine_diluted_max_normal_tpm
            and pd.notna(germ_peak)
            and germ_peak >= criteria.protamine_diluted_min_reproductive_tpm
        )
        if germline_diluted_ok and (r_supp is None or pd.isna(r_supp) or float(r_supp) < germ_peak):
            r_supp = germ_peak
            r_ratio = float(r_supp) / denom

        # Separate cell-supported 3'-UMI developmental/placental track (never mixed into TPM columns)
        raw_dev_umi_df = dev_umi_by_entity.get(eid)
        dev_umi_df = raw_dev_umi_df if criteria.allow_developmental_umi_cpm else None
        dev_umi_cpm_ok = False
        dev_umi_peak = np.nan
        dev_umi_best_row: dict[str, object] | None = None
        if dev_umi_df is not None and not dev_umi_df.empty:
            u_thr = r_threshold
            u_vals = pd.to_numeric(dev_umi_df["value"], errors="coerce")
            u_det = pd.to_numeric(dev_umi_df["detection_pct"], errors="coerce")
            u_reps = pd.to_numeric(dev_umi_df["n_replicates_at_10x"], errors="coerce")
            u_supp = dev_umi_df["qualifies_cell_supported"].map(
                lambda v: isinstance(v, (bool, np.bool_)) and bool(v)
            )
            u_unit = dev_umi_df["unit"].map(
                lambda v: isinstance(v, str) and v.strip() in DEV_UMI_ALLOWED_UNITS
            )
            u_src = dev_umi_df["source_id"].map(lambda v: isinstance(v, str) and bool(v.strip()))
            u_comp = dev_umi_df["compartment"].map(lambda v: isinstance(v, str) and bool(v.strip()))
            if criteria.reproductive_tissues is not None:
                u_anats = (
                    dev_umi_df["anatomical_compartment"]
                    if "anatomical_compartment" in dev_umi_df.columns
                    else dev_umi_df["compartment"]
                )
                u_tissue_ok = pd.Series(
                    [
                        criteria.allows_reproductive_tissue(
                            str(a).strip() if pd.notna(a) and str(a).strip() else str(c).strip()
                        )
                        for a, c in zip(u_anats, dev_umi_df["compartment"])
                    ],
                    index=dev_umi_df.index,
                )
            else:
                u_tissue_ok = pd.Series(True, index=dev_umi_df.index)
            u_pass = dev_umi_df[
                u_supp
                & u_unit
                & u_src
                & u_comp
                & u_tissue_ok
                & u_vals.ge(u_thr)
                & u_det.ge(criteria.dev_umi_min_detection_pct)
                & u_reps.ge(criteria.dev_umi_min_replicates)
            ]
            if not u_pass.empty:
                dev_umi_cpm_ok = True
                u_pass_sorted = u_pass.assign(
                    _uval=pd.to_numeric(u_pass["value"], errors="coerce")
                ).sort_values("_uval", ascending=False)
                dev_umi_best_row = u_pass_sorted.iloc[0].to_dict()
                dev_umi_peak = float(u_pass_sorted["_uval"].iloc[0])
                for ur in u_pass.itertuples(index=False):
                    ucomp = str(ur.compartment).strip()
                    if ucomp and ucomp not in qual_comps:
                        qual_comps.append(ucomp)
                    uval = float(ur.value)
                    if ucomp and ucomp not in host_exposure[eid]:
                        host_exposure[eid][ucomp] = {
                            "coverage": "measured",
                            "max_tpm": None,
                            "max_umi_cpm": round(uval, 3),
                            "unit": "UMI-CPM",
                            "max_ntpm": None,
                            "protein_status": "not_assessed",
                            "scope_complete": False,
                        }
                    elif ucomp and ucomp in host_exposure[eid]:
                        prev_umi = host_exposure[eid][ucomp].get("max_umi_cpm")
                        if prev_umi is None or uval > float(prev_umi):
                            host_exposure[eid][ucomp]["max_umi_cpm"] = round(uval, 3)

        # Evaluate user-configured global bulk ceiling, protected_tissues, and tissue_max_tpm
        safety_violations: list[str] = []
        if criteria.normal_max_tpm is not None and n_max > float(criteria.normal_max_tpm):
            safety_violations.append(
                f"Normal bulk {n_max:.2f} {spec.comparison_unit} exceeds normal_max_tpm ({criteria.normal_max_tpm:g})"
            )
        if criteria.protected_tissues or criteria.tissue_limits:
            safety_violations.extend(
                _check_tissue_safety_violations(
                    criteria,
                    normal_df=n_df,
                    host_exp=host_exposure[eid],
                    dev_umi_df=raw_dev_umi_df,
                    unit=spec.comparison_unit,
                )
            )
        if safety_violations:
            ca_status.append("unassessed")
            ra_status.append("unassessed")
            norm_ref.append(n_max)
            disp_max.append(d_max)
            norm_contexts_json.append(
                json.dumps(
                    [
                        {
                            "tissue": r.get("tissue", r["context_id"]),
                            "context_id": r["context_id"],
                            "value": r["value"],
                        }
                        for r in ca_rec["normal_maximum_observations"]
                    ]
                )
            )
            tum_max.append(np.nan)
            tum_top_code.append("")
            tum_fold.append(np.nan)
            samples_10x.append(0)
            patients_10x.append(0)
            patient_folds_json.append("[]")
            cl_max_tpm.append(np.nan)
            cl_top_model.append("")
            cl_qual_models.append("")
            rep_max.append(np.nan)
            rep_supp.append(np.nan)
            rep_fold.append(np.nan)
            rep_qual_comps.append("")
            rep_unit.append("")
            rep_umi_cpm.append(np.nan)
            rep_qual_route.append("")
            rep_qual_source.append("")
            rep_supp_ctx.append("")
            custom_safety_unsafe.append(True)
            custom_safety_reason.append(" | ".join(dict.fromkeys(safety_violations)))
            bounds_pass.append(True)
            continue
        custom_safety_unsafe.append(False)
        custom_safety_reason.append("")

        dev_mean = getattr(row, "developmental_mean_tpm", np.nan)
        peaks = [
            v
            for v in (t_peak, r_supp, dev_mean, dev_umi_peak if dev_umi_cpm_ok else np.nan)
            if v is not None and pd.notna(v)
        ]
        target_peak = max(peaks) if peaks else 0.0
        d_ntpm = getattr(row, "disposable_max_ntpm", np.nan)
        ntpm_ok = pd.isna(d_ntpm) or float(d_ntpm) <= disp_cap
        ra_native_ok = ra_rec["status"] == "qualifies"
        ra_tpm_qual = ra_native_ok or germline_diluted_ok
        ra_qual = ra_tpm_qual or dev_umi_cpm_ok
        b_ok = (
            d_max <= disp_cap
            and ntpm_ok
            and (
                (not ca_qual and not ra_qual)
                or (target_peak >= det_floor and target_peak > max(n_max, d_max))
            )
        )

        # Determine exact qualifying route, source, and context directly from evaluated evidence
        q_route = ""
        q_source = ""
        q_ctx = ""
        if ra_native_ok:
            q_route = "native_tpm_enrichment"
            supp_obs = list(ra_rec.get("supported_maximum_observations") or [])
            if supp_obs:
                # Deterministic tie-breaking across Python/pandas versions: prefer specific
                # named developmental/germline sources over generic panel summaries, then sort
                # lexicographically by (source_id, sample_id).
                supp_obs.sort(
                    key=lambda o: (
                        0 if bool(o.get("pregraded_summary")) else 1,
                        str(o.get("source_id") or ""),
                        str(o.get("sample_id") or ""),
                    )
                )
                top_ro = supp_obs[0]
                q_source = str(top_ro.get("source_id") or "")
                top_ctx = str(
                    top_ro.get("top_context")
                    or top_ro.get("source_context")
                    or top_ro.get("compartment")
                    or ""
                )
                top_comp = str(top_ro.get("compartment") or "")
                if top_ro.get("pregraded_summary") and q_source:
                    q_ctx = (
                        f"{top_comp}: {top_ctx} ({q_source})"
                        if top_comp and top_ctx and top_ctx != top_comp
                        else f"{top_ctx or top_comp} ({q_source})"
                    )
                else:
                    q_ctx = top_ctx or top_comp
        elif germline_diluted_ok:
            q_route = "germline_tf_protamine_diluted"
            germ_rows = valid_r[
                valid_r["germline_protamine_diluted_qualified"].fillna(False).astype(bool)
            ].sort_values("value", ascending=False)
            if not germ_rows.empty:
                g_top = germ_rows.iloc[0]
                q_source = str(g_top.get("source_id") or "")
                q_ctx = str(g_top.get("source_context") or g_top.get("compartment") or "testis")
        elif dev_umi_cpm_ok and dev_umi_best_row is not None:
            q_route = "developmental_umi_cpm"
            q_source = str(dev_umi_best_row.get("source_id") or "")
            u_comp_lbl = str(
                dev_umi_best_row.get("anatomical_compartment")
                or dev_umi_best_row.get("compartment")
                or ""
            )
            u_top_ctx = str(dev_umi_best_row.get("top_context") or "")
            if u_top_ctx:
                q_ctx = f"{u_comp_lbl}: {u_top_ctx} ({q_source}, {dev_umi_peak:,.1f} UMI-CPM)"
            else:
                q_ctx = f"{u_comp_lbl} ({q_source}, {dev_umi_peak:,.1f} UMI-CPM)"

        ca_status.append(
            "qualifies"
            if ca_qual
            else (
                "unassessed" if valid_t.empty and comparison_tumors is None else "does_not_qualify"
            )
        )
        ra_status.append(
            "qualifies"
            if ra_qual
            else (
                "unassessed"
                if valid_r.empty and comparison_reproductive is None
                else "does_not_qualify"
            )
        )
        norm_ref.append(n_max)
        disp_max.append(d_max)
        norm_contexts_json.append(
            json.dumps(
                [
                    {
                        "tissue": r.get("tissue", r["context_id"]),
                        "context_id": r["context_id"],
                        "value": r["value"],
                    }
                    for r in ca_rec["normal_maximum_observations"]
                ]
            )
        )
        tum_max.append(t_peak)
        tum_top_code.append(t_code)
        tum_fold.append(t_ratio)
        samples_10x.append(s_10x_val)
        patients_10x.append(p_10x_val)
        patient_folds_json.append(json.dumps(ca_rec["independent_participant_folds"]))
        cl_max_tpm.append(cl_peak)
        cl_top_model.append(cl_top)
        cl_qual_models.append(cl_quals_str)
        rep_max.append(r_peak)
        rep_supp.append(r_supp if r_supp is not None else np.nan)
        rep_fold.append(r_ratio)
        rep_qual_comps.append(
            " | ".join(c for c in anatomy.reproductive_compartments if c in qual_comps)
            or " | ".join(sorted(set(qual_comps)))
        )
        rep_unit.append(
            spec.comparison_unit if ra_tpm_qual else ("UMI-CPM" if dev_umi_cpm_ok else "")
        )
        rep_umi_cpm.append(dev_umi_peak)
        rep_qual_route.append(q_route)
        rep_qual_source.append(q_source)
        rep_supp_ctx.append(q_ctx)
        bounds_pass.append(bool(b_ok))

    if any(custom_safety_unsafe):
        cap_mask = pd.Series(custom_safety_unsafe, index=d.index)
        d["unsafe"] = d["unsafe"] | cap_mask
        d["normal_screen_pass"] = d["normal_screen_pass"] & ~cap_mask
        d["Unsafe_reasons"] = [
            " | ".join(filter(None, [prev, add]))
            for prev, add in zip(d["Unsafe_reasons"], custom_safety_reason)
        ]

    d["required_coverage_complete"] = req_cov
    d["expression_bounds_pass"] = bounds_pass
    d["cancer_evidence"] = ca_status
    d["reproductive_evidence"] = ra_status
    d["normal_reference_tpm"] = norm_ref
    d["normal_reference_contexts"] = norm_contexts_json
    d["disposable_max_tpm"] = disp_max
    d["tumor_max_tpm"] = tum_max
    d["tumor_top_cancer_code"] = tum_top_code
    d["tumor_fold"] = tum_fold
    d["samples_at_tenfold"] = samples_10x
    d["independent_patients_at_tenfold"] = patients_10x
    d["independent_patient_tumor_folds"] = patient_folds_json
    d["cell_line_max_tpm"] = cl_max_tpm
    d["cell_line_top_model"] = cl_top_model
    d["qualifying_cell_lines"] = cl_qual_models
    d["reproductive_max_sample_tpm"] = rep_max
    d["reproductive_supported_tpm"] = rep_supp
    d["reproductive_fold"] = rep_fold
    d["reproductive_qualifying_compartments"] = rep_qual_comps
    d["reproductive_unit"] = rep_unit
    d["reproductive_umi_cpm"] = rep_umi_cpm
    d["reproductive_qualifying_route"] = rep_qual_route
    d["reproductive_qualifying_source"] = rep_qual_source
    d["reproductive_supported_context"] = rep_supp_ctx

    classified = target_selection.classify(d)
    classified["policy"] = spec.policy_id
    classified["target_policy_id"] = spec.policy_id
    # Synthesize clear, exact decision_reason directly from evaluated routes & safety gates
    eval_reasons: list[str] = []
    ca_lbl = f"{ca_fold:g}x"
    ra_lbl = f"{ra_fold:g}x"
    for r in classified.itertuples(index=False):
        cat_v = str(r.category)
        cls_v = str(r.classification)
        q_rt = str(getattr(r, "reproductive_qualifying_route", "") or "")
        q_ctx_v = str(getattr(r, "reproductive_supported_context", "") or "")
        r_f = getattr(r, "reproductive_fold", np.nan)
        if cat_v == "Unsafe":
            ur = str(getattr(r, "Unsafe_reasons", "") or "")
            eval_reasons.append(ur if ur else "Normal-tissue exclusion")
        elif cat_v == "CTA":
            if q_rt == "germline_tf_protamine_diluted":
                f_str = f"{float(r_f):.2f}x" if pd.notna(r_f) else ""
                eval_reasons.append(
                    f"Qualifies cancer {ca_lbl} route; reproductive germline qualified via documented protamine-diluted testis TF exception ({f_str} whole-testis TPM)"
                )
            elif q_rt == "developmental_umi_cpm":
                eval_reasons.append(
                    f"Qualifies cancer {ca_lbl} route; developmental RA qualified via replicated fetal UMI-CPM ({q_ctx_v})"
                )
            elif q_rt == "native_tpm_enrichment" and "(" in q_ctx_v and ")" in q_ctx_v:
                eval_reasons.append(
                    f"Qualifies both cancer {ca_lbl} and native-TPM developmental/germline {ra_lbl} routes ({q_ctx_v})"
                )
            else:
                eval_reasons.append(
                    f"Qualifies both cancer {ca_lbl} and reproductive/developmental {ra_lbl} native-TPM routes"
                )
        elif cat_v == "Cancer Antigen only":
            eval_reasons.append(f"Qualifies cancer {ca_lbl} route; reproductive below {ra_lbl}")
        elif cat_v == "Reproductive Antigen only":
            if q_rt == "germline_tf_protamine_diluted":
                eval_reasons.append(
                    "Reproductive germline qualified via documented protamine-diluted testis TF exception; cancer below threshold"
                )
            elif q_rt == "developmental_umi_cpm":
                eval_reasons.append(
                    f"Developmental RA qualified via replicated fetal UMI-CPM ({q_ctx_v}); cancer below threshold"
                )
            else:
                eval_reasons.append(
                    f"Qualifies reproductive/developmental {ra_lbl} route; cancer below {ca_lbl}"
                )
        elif cls_v == "Other:Unscreened tissue":
            ht = str(getattr(r, "home_tissue", "") or "unscreened home tissue")
            eval_reasons.append(f"Unmeasured normal home tissue ({ht})")
        elif cls_v == "Other:Sequence":
            eval_reasons.append("Excluded by sequence/isoform overlap gate")
        elif cls_v == "Other:Review":
            hr = hold_reasons_by_entity.get(str(r.entity_id), [])
            eval_reasons.append(" | ".join(dict.fromkeys(hr)) if hr else "Held for manual review")
        else:
            eval_reasons.append(
                f"Safe in normal tissues; tumor and reproductive expression below {ca_lbl}/{ra_lbl}"
            )
    classified["decision_reason"] = eval_reasons
    classified["tumor_activation_mode"] = [
        classify_tumor_activation_mode(
            is_cancer_antigen=bool(r.is_cancer_antigen),
            qualifying_cancer_codes=tum_qual_codes_by_eid.get(r.entity_id, set()),
            reproductive_qualifying_compartments=str(r.reproductive_qualifying_compartments or ""),
            home_tissue=str(r.home_tissue or ""),
        )
        for r in classified.itertuples(index=False)
    ]
    classified["tumor_support"] = [
        classify_tumor_support(
            is_cancer_antigen=bool(r.is_cancer_antigen),
            samples_at_tenfold=getattr(r, "samples_at_tenfold", 0),
            independent_patients_at_tenfold=getattr(r, "independent_patients_at_tenfold", 0),
        )
        for r in classified.itertuples(index=False)
    ]

    core_set = set(anatomy.core_reproductive_compartments)
    ext_set = set(anatomy.extended_reproductive_compartments)
    tiers = []
    for row in classified.itertuples(index=False):
        if not row.is_cta:
            tiers.append("")
            continue
        comps = {c for c in str(row.reproductive_qualifying_compartments).split(" | ") if c}
        has_core = bool(comps & core_set)
        ext_max = max(
            (
                host_exposure[str(row.entity_id)].get(c, {}).get("max_tpm", 0.0) or 0.0
                for c in ext_set
            ),
            default=0.0,
        )
        if not has_core:
            tiers.append("extended_only")
        elif ext_max > spec.disposable_cap or (
            pd.notna(row.tumor_max_tpm)
            and ext_max > _to_float(row.tumor_max_tpm) / spec.enrichment_fold
        ):
            tiers.append("core_with_extended_exposure")
        else:
            tiers.append("core")
    classified["cta_tier"] = tiers

    classified.attrs.update(
        taxon_id=spec.species.taxon_id,
        species=spec.species.name,
        reference_id=spec.reference.reference_id,
        policy_id=spec.policy_id,
        comparison_id=spec.comparison_id,
        comparison_unit=spec.comparison_unit,
    )
    sex_df = classify_sex_restriction(classified, species=spec.species, host_evidence=host_exposure)
    sex_class_by_eid = (
        sex_df.set_index("entity_id")["sex_restriction_class"].to_dict() if not sex_df.empty else {}
    )
    sex_code_by_eid = (
        sex_df.set_index("entity_id")["sex_restriction_code"].to_dict() if not sex_df.empty else {}
    )
    classified["sex_restriction_class"] = [
        sex_class_by_eid.get(eid, "") for eid in classified["entity_id"]
    ]
    classified["sex_restriction_code"] = [
        sex_code_by_eid.get(eid, "") for eid in classified["entity_id"]
    ]

    if not seq_df.empty:
        cat_by_eid = classified.set_index("entity_id")["category"].to_dict()
        seq_df["catalog_category"] = [cat_by_eid.get(eid, "") for eid in seq_df["entity_id"]]
        seq_df["selection_category"] = seq_df["catalog_category"]
        seq_df["set"] = seq_df["catalog_category"]
        seq_df["background_reason"] = ""
    seq_df.attrs.update(
        policy_id=spec.policy_id,
        taxon_id=spec.species.taxon_id,
        species=spec.species.name,
        reference=spec.reference.reference_id,
        missing_gene_ids=sorted(
            {
                g
                for r in classified.itertuples(index=False)
                for g in json.loads(str(r.member_gene_ids))
                if g not in set(seq_df["gene_id"])
            }
        ),
        sequence_scope="all annotated protein translations",
    )

    classified.attrs["species"] = spec.species.name
    classified.attrs["taxon_id"] = spec.species.taxon_id
    classified.attrs["policy_id"] = spec.policy_id
    classified.attrs["criteria_cancer_fold"] = float(criteria.effective_cancer_fold)
    classified.attrs["criteria_reproductive_fold"] = float(criteria.effective_reproductive_fold)
    classified.attrs["criteria_detection_floor"] = float(criteria.detection_floor)
    summary = {
        "taxon_id": spec.species.taxon_id,
        "species": spec.species.name,
        "reference_id": spec.reference.reference_id,
        "policy_id": spec.policy_id,
        "comparison_id": spec.comparison_id,
        "comparison_unit": spec.comparison_unit,
        "antigen_criteria": criteria.to_dict(),
        "custom_criteria_overrides": criteria.diff_from_default(),
        "proteins": len(classified),
        "categories": classified.category.value_counts().to_dict(),
        "classifications": classified.classification.value_counts().to_dict(),
        "sex_restriction_codes": (
            classified.loc[classified.sex_restriction_code.ne(""), "sex_restriction_code"]
            .value_counts()
            .to_dict()
        ),
        "cta_activation_modes": (
            classified.loc[classified.is_cta, "tumor_activation_mode"].value_counts().to_dict()
        ),
    }
    return SpeciesScreeningResult(
        spec=spec,
        catalog=classified,
        host_exposure=deepcopy(host_exposure),
        sequences=seq_df,
        summary=summary,
    )


def re_evaluate_packaged_species(
    species: str | int | Species,
    *,
    criteria: AntigenCriteria | None = None,
    _packaged_cache: dict[str, Any] | None = None,
) -> SpeciesScreeningResult:
    """Re-evaluate any packaged species catalog (dog, mouse, or human) under custom ``AntigenCriteria``.

    Re-applies configured fold-enrichment thresholds (``enrichment_fold``,
    ``cancer_enrichment_fold``, ``reproductive_enrichment_fold``), denominator
    ``detection_floor``, ``disposable_max_tpm``, ``min_tumor_samples``,
    ``min_tumor_patients``, ``normal_max_tpm``, ``sequence_overlap_unsafe_pct``,
    tissue sets (``reproductive_tissues``, ``protected_tissues``, ``tissue_max_tpm``),
    and alternate-route flags directly over the packaged measurements without
    requiring raw bulk downloads.
    """
    from .species_policies import species_policy

    resolved = resolve_species(species)
    crit = DEFAULT_CRITERIA if criteria is None else criteria
    pol = species_policy(resolved)
    cache: dict[str, Any] = _packaged_cache if _packaged_cache is not None else {}
    if "meta" not in cache:
        cache["meta"] = packaged_species_metadata(resolved) or {}
    meta: dict[str, Any] = cache["meta"]
    ref = (
        ReferenceIdentity.from_dict(meta["reference"])
        if "reference" in meta
        else pol.primary_reference
    )
    base_pid = str(meta.get("policy_id") or target_selection.POLICY_ID)
    eff_pid = crit.policy_id_for(base_pid)
    comp_id = str(meta.get("comparison_id") or "")
    if not crit.is_default() and comp_id:
        comp_id = f"{comp_id}+custom.{crit.fingerprint()}"
    spec = SpeciesScreeningSpec(
        species=resolved,
        reference=ref,
        policy_id=eff_pid,
        comparison_id=comp_id,
        comparison_unit=str(meta.get("comparison_unit") or "TPM"),
        anatomy=pol.anatomy,
        criteria=crit,
    )
    if "pkg" not in cache:
        cache["pkg"] = packaged_species_results(resolved)
    if "he" not in cache:
        cache["he"] = packaged_species_host_exposure(resolved)
    pkg: pd.DataFrame = cache["pkg"].copy()
    he: dict[str, dict[str, dict]] = cache["he"]
    if crit.is_default():
        pkg.attrs["species"] = resolved.name
        pkg.attrs["taxon_id"] = resolved.taxon_id
        pkg.attrs["policy_id"] = spec.policy_id
        pkg.attrs["criteria_cancer_fold"] = float(crit.effective_cancer_fold)
        pkg.attrs["criteria_reproductive_fold"] = float(crit.effective_reproductive_fold)
        pkg.attrs["criteria_detection_floor"] = float(crit.detection_floor)
        summary = {
            "taxon_id": resolved.taxon_id,
            "species": resolved.name,
            "reference_id": ref.reference_id,
            "policy_id": spec.policy_id,
            "comparison_id": spec.comparison_id,
            "comparison_unit": spec.comparison_unit,
            "antigen_criteria": crit.to_dict(),
            "custom_criteria_overrides": {},
            "proteins": len(pkg),
            "categories": pkg["category"].value_counts().to_dict(),
            "classifications": pkg["classification"].value_counts().to_dict(),
        }
        return SpeciesScreeningResult(
            spec=spec,
            catalog=pkg,
            host_exposure=he,
            sequences=pd.DataFrame(),
            summary=summary,
        )

    unsupported: list[str] = []
    if crit.exempt_tissues:
        unsupported.append("exempt_tissues")
    if crit.disposable_tissues is not None:
        unsupported.append("disposable_tissues")
    for rc_field in (
        "rare_cell_detection_pct",
        "rare_cell_min_cells",
        "rare_cell_multi_molecules",
        "rare_cell_replicate_studies",
        "rare_cell_replicate_donors",
        "rare_cell_single_study_pct",
        "rare_cell_protected_factor",
    ):
        if getattr(crit, rc_field) != getattr(DEFAULT_CRITERIA, rc_field):
            unsupported.append(rc_field)
    if unsupported:
        raise NotImplementedError(
            f"Custom AntigenCriteria field(s) {unsupported} are not supported by packaged "
            f"{resolved.name!r} re-evaluation (they require raw normal/rare-cell tables, "
            "currently available for full human rebuilds only)."
        )

    dev_umi_by_eid: dict[str, pd.DataFrame] = {}
    dev_tpm_by_eid: dict[str, pd.DataFrame] = {}
    need_dev_ev = (
        crit.reproductive_tissues is not None
        or bool(crit.protected_tissues)
        or bool(crit.tissue_limits)
        or crit.dev_umi_min_detection_pct != DEFAULT_CRITERIA.dev_umi_min_detection_pct
        or crit.dev_umi_min_replicates != DEFAULT_CRITERIA.dev_umi_min_replicates
    )
    if need_dev_ev:
        if "dev_umi_by_eid" not in cache or "dev_tpm_by_eid" not in cache:
            from . import developmental

            dev_ev = developmental.developmental_evidence(
                species=resolved.name, qualifying_only=True
            )
            u_map: dict[str, pd.DataFrame] = {}
            t_map: dict[str, pd.DataFrame] = {}
            if not dev_ev.empty:
                dev_u = dev_ev[dev_ev["unit"].isin(["UMI-CPM", "CPM"])].copy()
                if not dev_u.empty:
                    dev_u = dev_u.rename(
                        columns={
                            "max_value": "value",
                            "n_embryos_at_10x": "n_replicates_at_10x",
                        }
                    )
                    dev_u["compartment"] = dev_u["anatomical_compartment"].map(
                        lambda c: (
                            c if c in {"placenta", "testis", "ovary", "epididymis"} else "embryo"
                        )
                    )
                    u_map = dict(iter(dev_u.groupby("entity_id")))
                dev_t = dev_ev[dev_ev["unit"].eq("TPM")].copy()
                if not dev_t.empty:
                    dev_t["compartment"] = dev_t["anatomical_compartment"].map(
                        lambda c: (
                            c if c in {"placenta", "testis", "ovary", "epididymis"} else "embryo"
                        )
                    )
                    t_map = dict(iter(dev_t.groupby("entity_id")))
            cache["dev_umi_by_eid"] = u_map
            cache["dev_tpm_by_eid"] = t_map
        dev_umi_by_eid = cache["dev_umi_by_eid"]
        dev_tpm_by_eid = cache["dev_tpm_by_eid"]

    d = pkg.copy()
    ca_fold = crit.effective_cancer_fold
    ra_fold = crit.effective_reproductive_fold
    det_floor = crit.detection_floor
    disp_cap = crit.disposable_max_tpm

    n_ref = pd.to_numeric(d.get("normal_reference_tpm"), errors="coerce")
    d_max = pd.to_numeric(d.get("disposable_max_tpm"), errors="coerce").fillna(0.0)
    d_ntpm = (
        pd.to_numeric(d["disposable_max_ntpm"], errors="coerce")
        if "disposable_max_ntpm" in d.columns
        else pd.Series(np.nan, index=d.index)
    )
    denom = pd.concat([n_ref.fillna(0.0), d_max, pd.Series(det_floor, index=d.index)], axis=1).max(
        axis=1
    )
    base_denom = pd.concat(
        [n_ref.fillna(0.0), d_max, pd.Series(target_selection.DETECTION_FLOOR, index=d.index)],
        axis=1,
    ).max(axis=1)

    unsafe = d["category"].eq("Unsafe").copy()
    normal_pass = d["normal_screen_pass"].fillna(False).astype(bool).copy()
    overlap = (
        pd.to_numeric(d["unsafe_sequence_overlap_pct"], errors="coerce").fillna(0.0)
        if "unsafe_sequence_overlap_pct" in d.columns
        else pd.Series(0.0, index=d.index)
    )
    seq_pass = d["sequence_pass"].fillna(True).astype(bool).copy()
    seq_pass = seq_pass & ~(overlap.ge(crit.sequence_overlap_unsafe_pct) & ~unsafe)

    eligible_base = (
        ~unsafe
        & normal_pass
        & d["required_coverage_complete"].fillna(False).astype(bool)
        & d["identity_translation_pass"].fillna(False).astype(bool)
        & d["evidence_resolved"].fillna(False).astype(bool)
        & seq_pass
    )

    extra_unsafe_reasons = [""] * len(d)
    if crit.normal_max_tpm is not None:
        cap_hit = eligible_base & n_ref.notna() & n_ref.gt(float(crit.normal_max_tpm))
        unsafe = unsafe | cap_hit
        normal_pass = normal_pass & ~cap_hit
        for idx in np.flatnonzero(cap_hit.to_numpy()):
            extra_unsafe_reasons[idx] = (
                f"Normal bulk {float(n_ref.iloc[idx]):.2f} {spec.comparison_unit} "
                f"exceeds normal_max_tpm ({crit.normal_max_tpm:g})"
            )

    if crit.protected_tissues or crit.tissue_limits:
        norm_ctx_col = (
            d["normal_reference_contexts"].fillna("[]").astype(str)
            if "normal_reference_contexts" in d.columns
            else pd.Series("[]", index=d.index)
        )
        tissue_hit = np.zeros(len(d), dtype=bool)
        elig_arr = eligible_base.to_numpy(dtype=bool)
        for idx in np.flatnonzero(elig_arr):
            eid_s = str(d["entity_id"].iloc[idx])
            nctx_v = str(norm_ctx_col.iloc[idx])
            viols = _check_tissue_safety_violations(
                crit,
                host_exp=he.get(eid_s),
                dev_umi_df=dev_umi_by_eid.get(eid_s),
                normal_contexts_json=nctx_v,
                unit=spec.comparison_unit,
            )
            if viols:
                tissue_hit[idx] = True
                extra_unsafe_reasons[idx] = " | ".join(
                    filter(None, [extra_unsafe_reasons[idx], *viols])
                )
        if tissue_hit.any():
            hit_series = pd.Series(tissue_hit, index=d.index)
            unsafe = unsafe | hit_series
            normal_pass = normal_pass & ~hit_series

    if any(extra_unsafe_reasons):
        prev_ur = (
            d["Unsafe_reasons"].fillna("").astype(str)
            if "Unsafe_reasons" in d.columns
            else pd.Series("", index=d.index)
        )
        d["Unsafe_reasons"] = [
            " | ".join(filter(None, [p, a])) for p, a in zip(prev_ur, extra_unsafe_reasons)
        ]

    eligible_pre = eligible_base & ~unsafe & normal_pass

    t_max = pd.to_numeric(d.get("tumor_max_tpm"), errors="coerce")
    r_supp = pd.to_numeric(d.get("reproductive_supported_tpm"), errors="coerce")
    r_umi = (
        pd.to_numeric(d["reproductive_umi_cpm"], errors="coerce")
        if "reproductive_umi_cpm" in d.columns
        else pd.Series(np.nan, index=d.index)
    )

    if need_dev_ev and dev_umi_by_eid:
        r_umi_adj = r_umi.to_numpy(dtype=float, copy=True)
        for idx, eid_v in enumerate(d["entity_id"]):
            du = dev_umi_by_eid.get(str(eid_v))
            if du is None or du.empty:
                continue
            ok = developmental_umi_admissible(du, crit)
            sub_u = pd.to_numeric(du.loc[ok, "value"], errors="coerce").dropna()
            r_umi_adj[idx] = float(sub_u.max()) if not sub_u.empty else np.nan
        r_umi = pd.Series(r_umi_adj, index=d.index)

    if crit.reproductive_tissues is not None:
        r_supp_filtered = np.full(len(d), np.nan, dtype=float)
        r_umi_filtered = r_umi.to_numpy(dtype=float, copy=True)
        filtered_comps: list[str] = []
        r_thr_arr = (ra_fold * denom).to_numpy(dtype=float)
        orig_qcomps_col = (
            d["reproductive_qualifying_compartments"].fillna("").astype(str)
            if "reproductive_qualifying_compartments" in d.columns
            else pd.Series("", index=d.index)
        )
        orig_qroute_col = (
            d["reproductive_qualifying_route"].fillna("").astype(str)
            if "reproductive_qualifying_route" in d.columns
            else pd.Series("", index=d.index)
        )
        for idx, eid_v in enumerate(d["entity_id"]):
            eid_s = str(eid_v)
            he_e = he.get(eid_s, {})
            orig_s = r_supp.iloc[idx]
            orig_qcomps = [
                c.strip() for c in str(orig_qcomps_col.iloc[idx]).split("|") if c.strip()
            ]
            all_orig_allowed = (
                bool(orig_qcomps)
                and str(orig_qroute_col.iloc[idx]) != "developmental_umi_cpm"
                and all(crit.allows_reproductive_tissue(c) for c in orig_qcomps)
            )
            allowed_tpms: list[float] = []
            allowed_umis: list[float] = []
            qual_c: list[str] = []
            for comp, item in he_e.items():
                if not isinstance(item, dict):
                    continue
                anat = str(item.get("anatomical_compartment") or "").strip()
                if not crit.allows_reproductive_tissue(anat or str(comp)):
                    continue
                mtpm = item.get("max_tpm")
                mumi = item.get("max_umi_cpm")
                if mtpm is not None and pd.notna(mtpm):
                    v = float(mtpm)
                    allowed_tpms.append(v)
                    if v >= r_thr_arr[idx]:
                        qual_c.append(str(comp))
                if mumi is not None and pd.notna(mumi) and eid_s not in dev_umi_by_eid:
                    v = float(mumi)
                    allowed_umis.append(v)
                    if v >= r_thr_arr[idx] and str(comp) not in qual_c:
                        qual_c.append(str(comp))
            dt_df = dev_tpm_by_eid.get(eid_s)
            if dt_df is not None and not dt_df.empty:
                for dt_row in dt_df.itertuples(index=False):
                    dt_anat = str(getattr(dt_row, "anatomical_compartment", "") or "").strip()
                    dt_comp = str(getattr(dt_row, "compartment", "") or "").strip()
                    if not crit.allows_reproductive_tissue(dt_anat or dt_comp):
                        continue
                    dt_val = pd.to_numeric(getattr(dt_row, "max_value", np.nan), errors="coerce")
                    if pd.notna(dt_val):
                        v = float(dt_val)
                        allowed_tpms.append(v)
                        if v >= r_thr_arr[idx] and dt_comp and dt_comp not in qual_c:
                            qual_c.append(dt_comp)
            if all_orig_allowed and pd.notna(orig_s):
                r_supp_filtered[idx] = float(orig_s)
                if float(orig_s) >= r_thr_arr[idx]:
                    for oc in orig_qcomps:
                        if oc not in qual_c:
                            qual_c.append(oc)
            elif allowed_tpms:
                mx_t = max(allowed_tpms)
                r_supp_filtered[idx] = min(float(orig_s), mx_t) if pd.notna(orig_s) else mx_t
            if eid_s not in dev_umi_by_eid:
                orig_u = r_umi.iloc[idx]
                if allowed_umis:
                    mx_u = max(allowed_umis)
                    r_umi_filtered[idx] = min(float(orig_u), mx_u) if pd.notna(orig_u) else mx_u
                else:
                    r_umi_filtered[idx] = np.nan
            elif pd.notna(r_umi_filtered[idx]) and r_umi_filtered[idx] >= r_thr_arr[idx]:
                # Credit only the compartments whose own UMI rows qualify, not every
                # compartment that happens to have developmental UMI observations.
                du = dev_umi_by_eid[eid_s]
                qualifying = developmental_umi_admissible(du, crit) & pd.to_numeric(
                    du["value"], errors="coerce"
                ).ge(r_thr_arr[idx])
                for ucomp in du.loc[qualifying, "compartment"].dropna().unique():
                    if str(ucomp) not in qual_c:
                        qual_c.append(str(ucomp))
            filtered_comps.append(
                " | ".join(c for c in pol.anatomy.reproductive_compartments if c in qual_c)
                or " | ".join(sorted(set(qual_c)))
            )
        r_supp = pd.Series(r_supp_filtered, index=d.index)
        r_umi = pd.Series(r_umi_filtered, index=d.index)
        d["reproductive_supported_tpm"] = r_supp
        d["reproductive_qualifying_compartments"] = filtered_comps

    t_fold_new = t_max / denom
    r_fold_new = r_supp / denom

    samples_col: pd.Series = (
        pd.to_numeric(d["samples_at_tenfold"], errors="coerce").fillna(0.0)
        if "samples_at_tenfold" in d.columns
        else pd.Series(0.0, index=d.index, dtype=float)
    )
    patients_col: pd.Series = (
        pd.to_numeric(d["independent_patients_at_tenfold"], errors="coerce").fillna(0.0)
        if "independent_patients_at_tenfold" in d.columns
        else pd.Series(0.0, index=d.index, dtype=float)
    )
    eff_thr_arr = (ca_fold * denom).to_numpy(dtype=float)
    base_thr_arr = (target_selection.ENRICHMENT_FOLD * base_denom).to_numpy(dtype=float)
    if (
        ca_fold != target_selection.ENRICHMENT_FOLD or det_floor != target_selection.DETECTION_FLOOR
    ) and "independent_patient_tumor_folds" in d.columns:
        eff_samples = samples_col.to_numpy(dtype=float, copy=True)
        eff_patients = patients_col.to_numpy(dtype=float, copy=True)
        folds_col = d["independent_patient_tumor_folds"].fillna("[]").astype(str)
        b_denom_arr = base_denom.to_numpy(dtype=float)
        t_max_arr = t_max.fillna(-1.0).to_numpy(dtype=float)
        for idx, (f_str, et, bt, bd, tm) in enumerate(
            zip(folds_col, eff_thr_arr, base_thr_arr, b_denom_arr, t_max_arr)
        ):
            if abs(et - bt) < 1e-6:
                continue
            if et > bt:
                if f_str.strip() not in ("", "[]"):
                    try:
                        f_vals = json.loads(f_str)
                    except (TypeError, ValueError):
                        f_vals = []
                    n_pat = sum(1 for fv in f_vals if float(fv) * bd >= et)
                    eff_patients[idx] = n_pat
                    eff_samples[idx] = max(n_pat, 1 if tm >= et else 0)
                else:
                    eff_patients[idx] = 0
                    eff_samples[idx] = 1 if tm >= et else 0
            else:
                eff_samples[idx] = max(eff_samples[idx], 1 if tm >= et else 0)
        samples_col = pd.Series(eff_samples, index=d.index, dtype=float)
        patients_col = pd.Series(eff_patients, index=d.index, dtype=float)

    ca_qual = (
        eligible_pre
        & t_max.notna()
        & t_max.ge(ca_fold * denom)
        & (samples_col >= float(crit.min_tumor_samples))
        & (patients_col >= float(crit.min_tumor_patients))
    )

    ra_native = eligible_pre & r_supp.notna() & r_supp.ge(ra_fold * denom)
    is_prot_tf = (
        d["assay_boundary_768_disposition"].fillna("").eq("germline_tf_protamine_diluted_qualified")
        if "assay_boundary_768_disposition" in d.columns
        else pd.Series(False, index=d.index)
    )
    r_max_sample = (
        pd.to_numeric(d["reproductive_max_sample_tpm"], errors="coerce")
        if "reproductive_max_sample_tpm" in d.columns
        else pd.Series(np.nan, index=d.index)
    )
    r_prot_val = pd.concat([r_supp.fillna(0.0), r_max_sample.fillna(0.0)], axis=1).max(axis=1)
    ra_prot = (
        eligible_pre
        & bool(crit.allow_protamine_diluted_germline_tf)
        & is_prot_tf
        & (crit.allows_reproductive_tissue("testis"))
        & n_ref.fillna(0.0).le(crit.protamine_diluted_max_normal_tpm)
        & r_prot_val.ge(crit.protamine_diluted_min_reproductive_tpm)
    )
    ra_umi = (
        eligible_pre
        & bool(crit.allow_developmental_umi_cpm)
        & r_umi.notna()
        & r_umi.ge(ra_fold * denom)
    )
    ra_qual = ra_native | ra_prot | ra_umi

    ca_ev = np.where(
        ~eligible_pre, "unassessed", np.where(ca_qual, "qualifies", "does_not_qualify")
    )
    ra_ev = np.where(
        ~eligible_pre, "unassessed", np.where(ra_qual, "qualifies", "does_not_qualify")
    )
    ntpm_ok = d_ntpm.isna() | d_ntpm.le(disp_cap)
    peak = pd.concat(
        [t_max.fillna(0.0), r_supp.fillna(0.0), r_umi.where(ra_umi, 0.0).fillna(0.0)], axis=1
    ).max(axis=1)
    bounds_ok = (
        d_max.le(disp_cap)
        & ntpm_ok
        & (
            (~ca_qual & ~ra_qual)
            | (
                peak.ge(det_floor)
                & peak.gt(pd.concat([n_ref.fillna(0.0), d_max], axis=1).max(axis=1))
            )
        )
    )

    d["unsafe"] = unsafe
    d["normal_screen_pass"] = normal_pass
    d["sequence_pass"] = seq_pass
    d["expression_bounds_pass"] = bounds_ok
    d["cancer_evidence"] = ca_ev
    d["reproductive_evidence"] = ra_ev
    d["tumor_fold"] = t_fold_new
    d["reproductive_fold"] = r_fold_new
    if "home_tissue_unmeasured" not in d.columns:
        d["home_tissue_unmeasured"] = pkg["classification"].eq("Other:Unscreened tissue") | (
            pkg["classification"].eq("Reproductive Antigen only")
            & pkg["cancer_evidence"].eq("qualifies")
        )

    classified = target_selection.classify(d)
    classified["policy"] = spec.policy_id
    classified["target_policy_id"] = spec.policy_id
    ca_lbl = f"{ca_fold:g}x"
    ra_lbl = f"{ra_fold:g}x"
    prev_reasons = classified.get("decision_reason", pd.Series("", index=classified.index))
    prev_cats = pkg["category"].astype(str)
    refreshed_reasons: list[str] = []
    for cat_v, prev_cat, prev_r, add_u in zip(
        classified["category"], prev_cats, prev_reasons, extra_unsafe_reasons
    ):
        if cat_v == "Unsafe" and add_u:
            refreshed_reasons.append(add_u)
        elif cat_v != prev_cat:
            if cat_v == "Cancer Antigen only":
                refreshed_reasons.append(
                    f"Qualifies cancer {ca_lbl} route; reproductive below {ra_lbl}"
                )
            elif cat_v == "Reproductive Antigen only":
                refreshed_reasons.append(
                    f"Qualifies reproductive/developmental {ra_lbl} route; cancer below {ca_lbl}"
                )
            elif cat_v == "CTA":
                refreshed_reasons.append(
                    f"Qualifies both cancer {ca_lbl} and reproductive/developmental {ra_lbl} routes"
                )
            elif cat_v == "Other":
                refreshed_reasons.append(
                    f"Safe in normal tissues; tumor and reproductive expression below {ca_lbl}/{ra_lbl}"
                )
            else:
                refreshed_reasons.append(str(prev_r))
        else:
            refreshed_reasons.append(str(prev_r))
    classified["decision_reason"] = refreshed_reasons
    classified.attrs.update(
        taxon_id=resolved.taxon_id,
        species=resolved.name,
        reference_id=ref.reference_id,
        policy_id=spec.policy_id,
        comparison_id=spec.comparison_id,
        comparison_unit=spec.comparison_unit,
    )
    sex_df = classify_sex_restriction(classified, species=resolved, host_evidence=he)
    sex_class_by_eid = (
        sex_df.set_index("entity_id")["sex_restriction_class"].to_dict() if not sex_df.empty else {}
    )
    sex_code_by_eid = (
        sex_df.set_index("entity_id")["sex_restriction_code"].to_dict() if not sex_df.empty else {}
    )
    classified["sex_restriction_class"] = [
        sex_class_by_eid.get(eid, "") for eid in classified["entity_id"]
    ]
    classified["sex_restriction_code"] = [
        sex_code_by_eid.get(eid, "") for eid in classified["entity_id"]
    ]
    classified.attrs["species"] = resolved.name
    classified.attrs["taxon_id"] = resolved.taxon_id
    classified.attrs["policy_id"] = spec.policy_id
    classified.attrs["criteria_cancer_fold"] = float(crit.effective_cancer_fold)
    classified.attrs["criteria_reproductive_fold"] = float(crit.effective_reproductive_fold)
    classified.attrs["criteria_detection_floor"] = float(crit.detection_floor)
    summary = {
        "taxon_id": resolved.taxon_id,
        "species": resolved.name,
        "reference_id": ref.reference_id,
        "policy_id": spec.policy_id,
        "comparison_id": spec.comparison_id,
        "comparison_unit": spec.comparison_unit,
        "antigen_criteria": crit.to_dict(),
        "custom_criteria_overrides": crit.diff_from_default(),
        "proteins": len(classified),
        "categories": classified["category"].value_counts().to_dict(),
        "classifications": classified["classification"].value_counts().to_dict(),
    }
    return SpeciesScreeningResult(
        spec=spec,
        catalog=classified,
        host_exposure=he,
        sequences=pd.DataFrame(),
        summary=summary,
    )


@lru_cache(maxsize=8)
def _load_packaged_species_metadata_cached(species_name: str) -> dict | None:
    from importlib.resources import files

    meta_path = files("oncoref").joinpath(f"data/species/{species_name}/target-selection.json")
    if not meta_path.is_file():
        return None
    return json.loads(meta_path.read_text(encoding="utf-8"))


_register_derived_cache(_load_packaged_species_metadata_cached.cache_clear)


def packaged_species_metadata(species: Species | str | int = "human") -> dict | None:
    """Return packaged target-selection metadata for an evaluated species, or None if unassessed."""
    resolved = resolve_species(species)
    cached = _load_packaged_species_metadata_cached(resolved.name)
    return dict(cached) if cached is not None else None


def _resolve_packaged_species_asset(
    resolved_name: str,
    meta: dict,
    path_key: str,
    default_stem: str,
    *,
    allow_download: bool = True,
):
    from importlib.resources import files
    from pathlib import Path

    from . import reference_data

    rel = meta.get(path_key)
    if rel:
        direct = Path(str(files("oncoref").joinpath("data").joinpath(rel)))
        if direct.is_file():
            return direct
        return reference_data.bundled_or_managed_path(
            Path(rel).name.removesuffix(".csv.gz"), allow_download=allow_download
        )
    return reference_data.bundled_or_managed_path(default_stem, allow_download=allow_download)


def _derive_representative_transcripts_column(
    df: pd.DataFrame,
    resolved: Species,
    meta: dict,
    *,
    allow_download: bool = True,
) -> list[str]:
    """Populate deterministic ``representative_transcripts`` JSON arrays (#791).

    Uses the wheel-bundled ``species/<name>/representative-transcripts.json.gz``
    sidecar when SHA-256-matched to ``meta['data_sha256']`` (fast, offline), or
    derives one deterministic transcript per member gene from
    ``packaged_species_sequences(resolved)`` ``matches_representative_sequence``.
    """
    import gzip
    from importlib.resources import files

    from . import reference_data

    sidecar = files("oncoref").joinpath(
        f"data/species/{resolved.name}/representative-transcripts.json.gz"
    )
    if sidecar.is_file():
        doc = json.loads(gzip.decompress(sidecar.read_bytes()).decode("utf-8"))
        rows_list = doc.get("rows")
        if (
            doc.get("catalog_data_sha256") == meta.get("data_sha256")
            and isinstance(rows_list, list)
            and len(rows_list) == len(df)
        ):
            return [json.dumps(tids) for tids in rows_list]

    try:
        seq_df = packaged_species_sequences(resolved, allow_download=allow_download)
    except (FileNotFoundError, reference_data.ReferenceDataError):
        return ["[]"] * len(df)

    if seq_df.empty or "matches_representative_sequence" not in seq_df.columns:
        return ["[]"] * len(df)
    matched = seq_df[seq_df["matches_representative_sequence"].fillna(False).astype(bool)].copy()
    if matched.empty:
        return ["[]"] * len(df)
    matched["transcript_id"] = matched["transcript_id"].fillna("").astype(str)
    if "protein_id" in matched.columns:
        matched["protein_id"] = matched["protein_id"].fillna("").astype(str)
        matched = matched.sort_values(["entity_id", "gene_id", "transcript_id", "protein_id"])
    else:
        matched = matched.sort_values(["entity_id", "gene_id", "transcript_id"])
    best_per_gene = matched.drop_duplicates(["entity_id", "gene_id"], keep="first")
    tx_by_eid = (
        best_per_gene.groupby("entity_id")["transcript_id"]
        .apply(lambda s: sorted({t for t in s if t}))
        .to_dict()
    )
    return [json.dumps(tx_by_eid.get(str(eid), [])) for eid in df["entity_id"]]


def _load_packaged_species_catalog_cached(
    species_name: str, *, allow_download: bool = True
) -> pd.DataFrame:
    from . import reference_data

    resolved = resolve_species(species_name)
    meta = packaged_species_metadata(resolved)
    if meta is None:
        raise FileNotFoundError(f"No packaged target-selection metadata for {resolved.name!r}")
    path = _resolve_packaged_species_asset(
        resolved.name,
        meta,
        "data_path",
        f"{resolved.name}-target-selection",
        allow_download=allow_download,
    )
    if reference_data._sha256(path) != meta["data_sha256"]:
        raise ValueError(
            f"{resolved.name} target-selection CSV does not match its metadata SHA-256"
        )
    df = pd.read_csv(path, low_memory=False)
    if "species" not in df.columns:
        df.insert(0, "species", resolved.name)
    if "taxon_id" not in df.columns:
        df.insert(0, "taxon_id", resolved.taxon_id)
    if "policy" not in df.columns:
        df["policy"] = meta["policy_id"]
    if "target_policy_id" not in df.columns:
        df["target_policy_id"] = meta["policy_id"]
    if "classification" in df.columns:
        df["assessment_status"] = np.where(
            df["classification"].eq("Other:Review"), "review_required", "screened"
        )
    for str_col in (
        "home_tissue",
        "Unsafe_reasons",
        "decision_reason",
        "reproductive_qualifying_compartments",
        "sex_restriction_class",
        "sex_restriction_code",
        "tumor_activation_mode",
        "tumor_support",
        "qualifying_cancer_codes",
        "cell_line_top_model",
        "qualifying_cell_lines",
        "cta_tier",
        "tumor_top_sample",
        "tumor_top_cancer_code",
        "rare_cell_basis",
        "subtype",
        "clinical_clearance_scope",
        "clinical_cleared_organs",
        "clinical_cleared_epitopes",
        "clinical_hla_alleles",
        "clinical_cleared_transcripts",
        "clinical_unverified_isoforms",
        "clinical_trial_source_ids",
        "closed_homolog_family_id",
        "co_silenced_coding_sibling_ids",
        "closed_self_paralog_ids",
        "representative_transcripts",
    ):
        if str_col in df.columns:
            df[str_col] = df[str_col].astype("object").fillna("").astype(str)
    if "protein_group_id" not in df.columns and "protein_group_label" in df.columns:
        from .protein_equivalence import readable_group_ids

        insert_pos = list(df.columns).index("protein_group_label") + 1
        df.insert(
            insert_pos,
            "protein_group_id",
            readable_group_ids(df["protein_group_label"], df["member_gene_ids"]),
        )
    if "representative_transcripts" not in df.columns:
        df["representative_transcripts"] = _derive_representative_transcripts_column(
            df, resolved, meta, allow_download=allow_download
        )
    for bool_col in (
        "identity_translation_pass",
        "home_tissue_unmeasured",
        "unsafe",
        "normal_screen_pass",
        "sequence_pass",
        "evidence_resolved",
        "required_coverage_complete",
        "expression_bounds_pass",
        "is_cancer_antigen",
        "is_reproductive_antigen",
        "is_cta",
        "is_target_candidate",
        "published_nomination",
    ):
        if bool_col in df.columns:
            df[bool_col] = df[bool_col].fillna(False).astype(bool)
    if "tumor_support" not in df.columns and "is_cancer_antigen" in df.columns:
        df["tumor_support"] = [
            classify_tumor_support(
                is_cancer_antigen=bool(ca_flag),
                samples_at_tenfold=s_cnt,
                independent_patients_at_tenfold=p_cnt,
            )
            for ca_flag, s_cnt, p_cnt in zip(
                df["is_cancer_antigen"],
                df.get("samples_at_tenfold", pd.Series(0, index=df.index)),
                df.get("independent_patients_at_tenfold", pd.Series(0, index=df.index)),
            )
        ]
    # Fallback only for older un-materialized CSVs lacking pre-baked columns
    if "clinical_clearance_scope" not in df.columns:
        from . import (
            assay_boundary_adjudications,
            clinical_organ_clearance,
            repeat_family_equivalence,
        )

        has_human_clearances = resolved.name == "human"
        df = clinical_organ_clearance.annotate_catalog(df, enabled=has_human_clearances)
        df = repeat_family_equivalence.annotate_catalog(df, enabled=has_human_clearances)
        df = assay_boundary_adjudications.annotate_catalog(df, enabled=has_human_clearances)
    if (
        "sex_restriction_code" not in df.columns or not df["sex_restriction_code"].ne("").any()
    ) and df.get("is_reproductive_antigen", pd.Series(False, index=df.index)).any():
        try:
            he_ref = _packaged_species_host_exposure_ref(resolved, allow_download=allow_download)
            if he_ref:
                sex_df = classify_sex_restriction(df, species=resolved, host_evidence=he_ref)
                sclass_map = sex_df.set_index("entity_id")["sex_restriction_class"].to_dict()
                scode_map = sex_df.set_index("entity_id")["sex_restriction_code"].to_dict()
                df["sex_restriction_class"] = [
                    sclass_map.get(str(eid), "") for eid in df["entity_id"]
                ]
                df["sex_restriction_code"] = [
                    scode_map.get(str(eid), "") for eid in df["entity_id"]
                ]
        except (FileNotFoundError, reference_data.ReferenceDataError):
            pass
    df.attrs.update(
        taxon_id=resolved.taxon_id,
        species=resolved.name,
        reference_id=meta["reference"]["reference_id"],
        policy_id=meta["policy_id"],
        comparison_id=meta["comparison_id"],
        comparison_unit=meta["comparison_unit"],
    )
    from .cta_nomination_ledger import annotate_release

    return annotate_release(df, resolved.name)


_SPECIES_CATALOG_CACHE: dict[str, pd.DataFrame] = {}
_SPECIES_HOST_EXPOSURE_CACHE: dict[str, dict] = {}
_SPECIES_SEQUENCES_CACHE: dict[str, pd.DataFrame] = {}
_SPECIES_SYMBOL_INDEX_CACHE: dict[str, dict[str, tuple[str, ...]]] = {}


def _clear_species_target_caches() -> None:
    _SPECIES_CATALOG_CACHE.clear()
    _SPECIES_HOST_EXPOSURE_CACHE.clear()
    _SPECIES_SEQUENCES_CACHE.clear()
    _SPECIES_SYMBOL_INDEX_CACHE.clear()


from .load_dataset import _register_derived_cache as _register_species_cache  # noqa: E402

_register_species_cache(_clear_species_target_caches)


def _symbol_index_for_species(species_name: str, dataset_name: str) -> dict[str, tuple[str, ...]]:
    cached = _SPECIES_SYMBOL_INDEX_CACHE.get(species_name)
    if cached is None:
        from importlib.resources import files

        from .gene_ids import unversioned
        from .load_dataset import get_data

        if dataset_name.endswith((".csv", ".csv.gz")):
            from importlib.resources import as_file

            with as_file(files("oncoref").joinpath("data").joinpath(dataset_name)) as path:
                cat = pd.read_csv(path)
        else:
            cat = get_data(dataset_name, copy=False)
        gid_col = "ensembl_gene_id" if "ensembl_gene_id" in cat.columns else "gene_id"
        grouped: dict[str, list[str]] = {}
        for sym, gid in zip(cat["symbol"].tolist(), cat[gid_col].tolist()):
            if type(sym) is str and sym and type(gid) is str and gid:
                bucket = grouped.get(sym)
                g_unv = unversioned(gid)
                if bucket is None:
                    grouped[sym] = [g_unv]
                else:
                    bucket.append(g_unv)
        cached = {k: tuple(dict.fromkeys(v)) for k, v in grouped.items()}
        _SPECIES_SYMBOL_INDEX_CACHE[species_name] = cached
    return cached


def _packaged_species_host_exposure_ref(
    species: Species | str | int = "human",
    *,
    allow_download: bool = True,
) -> dict:
    from importlib.resources import files

    from . import host_context, reference_data

    resolved = resolve_species(species)
    meta = packaged_species_metadata(resolved)
    if meta is None:
        return {}
    cached = _SPECIES_HOST_EXPOSURE_CACHE.get(resolved.name)
    if cached is None:
        path = _resolve_packaged_species_asset(
            resolved.name,
            meta,
            "host_exposure_path",
            f"{resolved.name}-host-exposure",
            allow_download=allow_download,
        )
        actual_sha = reference_data._sha256(path)
        if actual_sha != meta["host_exposure_sha256"]:
            raise ValueError(
                f"{resolved.name} host-exposure table does not match its metadata SHA-256"
            )
        if receipt_rel := meta.get("host_exposure_receipt_path"):
            receipt = json.loads(
                files("oncoref").joinpath("data").joinpath(receipt_rel).read_text(encoding="utf-8")
            )
            if (
                receipt["policy_id"] != host_context.POLICY_ID
                or receipt["catalog_policy_id"] != meta["policy_id"]
            ):
                raise ValueError("Host exposure belongs to another policy")
            if receipt.get("catalog_data_sha256") != meta["data_sha256"]:
                raise ValueError("Host exposure belongs to another catalog snapshot")
            if receipt["sha256"] != actual_sha:
                raise ValueError("Host exposure does not match its receipt")
        cached = (
            pd.read_csv(path, keep_default_na=False)
            .set_index("entity_id")
            .exposures.map(json.loads)
            .to_dict()
        )
        _SPECIES_HOST_EXPOSURE_CACHE[resolved.name] = cached
    return cached


def packaged_species_host_exposure(
    species: Species | str | int = "human",
    *,
    allow_download: bool = True,
) -> dict:
    """Return detached per-compartment host exposure observations for ``species``."""
    return deepcopy(_packaged_species_host_exposure_ref(species, allow_download=allow_download))


def packaged_species_sequences(
    species: Species | str | int = "human",
    *,
    allow_download: bool = True,
) -> pd.DataFrame:
    """Return all verified reference proteome translations for an evaluated species."""
    from . import antigen_sets, reference_data

    resolved = resolve_species(species)
    meta = packaged_species_metadata(resolved)
    if meta is None:
        raise FileNotFoundError(f"No packaged proteome sequence table for {resolved.name!r}")
    if meta.get("sequence_provider") == "sequence_bundle":
        if not allow_download:
            from . import sequence_bundle

            if not sequence_bundle.is_cached():
                raise reference_data.ReferenceDataError(
                    "sequence_bundle is not cached locally and allow_download=False; "
                    "run `oncoref data fetch sequence_bundle`"
                )
        return antigen_sets._load_bundle_sequences_table()
    cached = _SPECIES_SEQUENCES_CACHE.get(resolved.name)
    if cached is None:
        path = reference_data.bundled_or_managed_path(
            f"{resolved.name}-proteome-sequences", allow_download=allow_download
        )
        if reference_data._sha256(path) != meta["sequences_sha256"]:
            raise ValueError(
                f"{resolved.name} proteome sequence table does not match its metadata SHA-256"
            )
        seq_df = pd.read_csv(path, low_memory=False)
        seq_df["matches_representative_sequence"] = seq_df[
            "matches_representative_sequence"
        ].astype("boolean")
        seq_df.attrs.update(
            taxon_id=resolved.taxon_id,
            species=resolved.name,
            reference_id=meta["reference"]["reference_id"],
            reference=meta["reference"]["reference_id"],
            sequence_source="packaged_proteome",
        )
        _SPECIES_SEQUENCES_CACHE[resolved.name] = seq_df
        cached = seq_df
    out = cached.copy()
    out.attrs.update(cached.attrs)
    return out


SCREENING_SOURCE_COLUMNS: tuple[str, ...] = (
    "source_id",
    "pillar",
    "filename",
    "unit",
    "strain",
    "bytes",
    "sha256",
)

TUMOR_COHORT_METADATA_COLUMNS: tuple[str, ...] = (
    "library_selection",
    "strandedness",
    "preservation",
    "quantifier",
    "source_pmid",
)

VALID_LIBRARY_SELECTIONS: frozenset[str] = frozenset(
    {
        "polyA",
        "ribo_depleted",
        "exome_capture",
        "3prime_tag",
        "mixed",
        "microarray",
        "scrna_pseudobulk",
        "unknown",
    }
)

VALID_STRANDEDNESS: frozenset[str] = frozenset(
    {"stranded", "unstranded", "mixed", "not_applicable", "unknown"}
)

VALID_PRESERVATIONS: frozenset[str] = frozenset(
    {"fresh_frozen", "ffpe", "fresh_cell_line", "mixed", "unknown"}
)

VALID_QUANTIFIERS: frozenset[str] = frozenset(
    {
        "STAR_RSEM",
        "STAR_GeneCounts",
        "STAR_counts",
        "HTSeq",
        "featureCounts",
        "Cufflinks",
        "HISAT2_StringTie",
        "HISAT2_counts",
        "Kallisto",
        "Salmon",
        "Strand_NGS",
        "RNA_SeQC",
        "CLC_Genomics",
        "recount3",
        "microarray",
        "other",
    }
)


def _infer_human_cohort_assay_metadata(
    cohort_id: str,
    assay: str,
    provenance: str,
    registry_pmid: str,
) -> tuple[str, str, str, str, str]:
    """Derive structured ``(library_selection, strandedness, preservation, quantifier, source_pmid)``."""
    cid = str(cohort_id or "")
    comb = f"{cid} {assay} {provenance}".lower()
    # library_selection
    if "microarray" in comb:
        lib = "microarray"
    elif "pseudobulk" in comb or "scrna" in comb or "eccite" in comb:
        lib = "scrna_pseudobulk"
    elif "ribod" in comb or "ribodeplet" in comb or "ribo-zero" in comb or "ribozero" in comb:
        lib = "ribo_depleted"
    elif "polya" in comb or "poly-a" in comb or "poly(a)" in comb or "tcga" in comb:
        lib = "polyA"
    elif "openpbta" in comb:
        lib = "mixed"
    else:
        lib = "unknown"
    # strandedness
    if lib == "microarray":
        strand = "not_applicable"
    elif "unstranded" in comb or "non-stranded" in comb:
        strand = "unstranded"
    elif "poly-a and stranded" in comb:
        strand = "mixed"
    elif "stranded" in comb:
        strand = "stranded"
    elif "treehouse_polya" in comb or "tcga" in comb:
        strand = "mixed"
    else:
        strand = "unknown"
    # preservation
    if "ffpe" in comb and ("frozen" in comb or "fresh" in comb):
        pres = "mixed"
    elif "ffpe" in comb:
        pres = "ffpe"
    elif (
        "frozen" in comb
        or "fresh" in comb
        or "tcga" in comb
        or "target" in comb
        or "beataml" in comb
        or "mmrf" in comb
        or "cgci" in comb
        or "openpbta" in comb
        or "treehouse" in comb
    ):
        pres = "fresh_frozen"
    else:
        pres = "unknown"
    # quantifier
    if "microarray" in comb:
        quant = "microarray"
    elif "rsem" in comb or "treehouse" in comb:
        quant = "STAR_RSEM"
    elif "recount3" in comb:
        quant = "recount3"
    elif "rna-seqc" in comb:
        quant = "RNA_SeQC"
    elif "htseq" in comb:
        quant = "HTSeq"
    elif "featurecounts" in comb:
        quant = "featureCounts"
    elif "star-counts" in comb or "star - counts" in comb or "star_counts" in comb:
        quant = "STAR_GeneCounts"
    elif "kallisto" in comb:
        quant = "Kallisto"
    elif "salmon" in comb:
        quant = "Salmon"
    elif "cufflinks" in comb:
        quant = "Cufflinks"
    else:
        quant = "other"
    # source_pmid
    import re

    pmids: list[str] = []
    for tok in str(registry_pmid or "").replace(",", ";").split(";"):
        t = tok.strip().removeprefix("PMID:").strip()
        if t and t.lower() != "nan" and t not in pmids:
            pmids.append(t)
    for m in re.findall(r"PMID[:\s]+(\d+)", str(provenance or ""), flags=re.IGNORECASE):
        if m not in pmids:
            pmids.append(m)
    return lib, strand, pres, quant, ";".join(pmids)


def packaged_species_screening_sources(species: Species | str | int = "mouse") -> pd.DataFrame:
    """Return the SHA-256-pinned primary input manifest for an evaluated species."""
    from importlib.resources import files

    resolved = resolve_species(species)
    path = files("oncoref").joinpath(f"data/species/{resolved.name}/screening-sources.csv")
    if path.is_file():
        with path.open("rb") as handle:
            df = pd.read_csv(handle)
        if "cohort" in df.columns and "strain" in df.columns:
            df["strain"] = df["strain"].fillna(df["cohort"])
            df = df.drop(columns=["cohort"])
        return df

    if resolved.taxon_id == 9606:
        rr_path = files("oncoref").joinpath("data/reference-releases.json")
        if rr_path.is_file():
            payload = json.loads(rr_path.read_text(encoding="utf-8"))
            rows: list[dict[str, object]] = []
            for source_id, spec in sorted((payload.get("sources") or {}).items()):
                default_ver = spec.get("default_version")
                versions = spec.get("versions") or {}
                vspec = versions.get(default_ver, {}) if default_ver else {}
                tax = spec.get("taxonomy_id", vspec.get("taxon_id"))
                if tax != 9606:
                    continue
                sha = str(vspec.get("sha256") or vspec.get("archive_sha256") or "").strip()
                nbytes = int(vspec.get("bytes") or 0)
                if len(sha) != 64 or nbytes <= 0:
                    continue
                filename = str(spec.get("filename") or "").strip()
                if not filename:
                    url = str(vspec.get("url") or "")
                    filename = url.rsplit("/", 1)[-1] if "/" in url else source_id
                pillar = str(spec.get("category") or spec.get("kind") or "reference")
                unit = str(vspec.get("unit") or spec.get("unit") or "source-native")
                rows.append(
                    {
                        "source_id": str(source_id),
                        "pillar": pillar,
                        "filename": filename,
                        "unit": unit,
                        "strain": "Homo sapiens",
                        "bytes": nbytes,
                        "sha256": sha,
                    }
                )
            return pd.DataFrame(rows, columns=list(SCREENING_SOURCE_COLUMNS))

    return pd.DataFrame(columns=list(SCREENING_SOURCE_COLUMNS))


def packaged_species_tumor_cohorts(species: Species | str | int = "mouse") -> pd.DataFrame:
    """Return the tumor cohort registry for an evaluated species (human, dog, or mouse)."""
    from importlib.resources import files

    resolved = resolve_species(species)
    path = files("oncoref").joinpath(f"data/species/{resolved.name}/tumor-cohorts.csv")
    if path.is_file():
        with path.open("rb") as handle:
            return pd.read_csv(handle, keep_default_na=False)

    if resolved.taxon_id == 9606:
        data_root = files("oncoref").joinpath("data")
        inv_path = data_root.joinpath("antigen-source-inventory.csv")
        sm_path = data_root.joinpath("source-matrices.csv")
        add_path = data_root.joinpath("human-737-tumor-observations.json")
        ctr_path = data_root.joinpath("cancer-type-registry.csv")
        cr_path = data_root.joinpath("cohort-registry.csv")
        if inv_path.is_file() and sm_path.is_file():
            with inv_path.open("rb") as fh:
                inv = pd.read_csv(fh)
            baseline = set(
                inv.loc[inv["role"].eq("tumor expression"), "dataset"]
                .astype(str)
                .str.removeprefix("per-sample:")
            )
            if add_path.is_file():
                additions = json.loads(add_path.read_text(encoding="utf-8"))
                baseline |= {str(c["cancer_code"]) for c in additions.get("cohorts", [])}
            with sm_path.open("rb") as fh:
                sm = pd.read_csv(fh)
            sm = (
                sm[sm["cancer_code"].isin(baseline)]
                .sort_values("cancer_code")
                .reset_index(drop=True)
            )
            ctr_name: dict[str, str] = {}
            ctr_pmid: dict[str, str] = {}
            if ctr_path.is_file():
                with ctr_path.open("rb") as fh:
                    ctr = pd.read_csv(fh)
                for code_raw, name_raw, pm_raw in zip(
                    ctr["code"],
                    ctr["name"],
                    ctr["source_pmid"] if "source_pmid" in ctr.columns else [""] * len(ctr),
                    strict=False,
                ):
                    code_s = str(code_raw or "").strip()
                    if code_s and code_s.lower() != "nan":
                        name_s = str(name_raw or code_s).strip()
                        ctr_name[code_s] = code_s if name_s.lower() == "nan" else name_s
                        ctr_pmid[code_s] = "" if pd.isna(pm_raw) else str(pm_raw).strip()
            cr_assay: dict[str, str] = {}
            cr_prov: dict[str, str] = {}
            if cr_path.is_file():
                with cr_path.open("rb") as fh:
                    cr = pd.read_csv(fh)
                for cid_raw, assay_raw, prov_raw in zip(
                    cr["cohort_id"],
                    cr["assay"],
                    cr["provenance"],
                    strict=False,
                ):
                    cid_s = str(cid_raw or "").strip()
                    if cid_s and cid_s.lower() != "nan":
                        cr_assay[cid_s] = "" if pd.isna(assay_raw) else str(assay_raw).strip()
                        cr_prov[cid_s] = "" if pd.isna(prov_raw) else str(prov_raw).strip()

            libs, strands, press, quants, pmids, labels = [], [], [], [], [], []
            for code_s, sc_s in zip(
                sm["cancer_code"].astype(str), sm["source_cohort"].astype(str), strict=False
            ):
                labels.append(ctr_name.get(code_s, code_s))
                lib, strand, pres, quant, pmid = _infer_human_cohort_assay_metadata(
                    sc_s,
                    cr_assay.get(sc_s, ""),
                    cr_prov.get(sc_s, ""),
                    ctr_pmid.get(code_s, ""),
                )
                libs.append(lib)
                strands.append(strand)
                press.append(pres)
                quants.append(quant)
                pmids.append(pmid)
            return pd.DataFrame(
                {
                    "cancer_code": sm["cancer_code"].astype(str),
                    "label": labels,
                    "model_kind": "human_patient_tumor",
                    "strain": "Homo sapiens",
                    "mhc_haplotype": "polymorphic HLA",
                    "source_accession": sm["source_cohort"].astype(str),
                    "n_samples": sm["n_samples"].astype(int),
                    "native_feature_space": "GRCh38 Ensembl 115",
                    "quantification": "TPM",
                    "library_selection": libs,
                    "strandedness": strands,
                    "preservation": press,
                    "quantifier": quants,
                    "source_pmid": pmids,
                }
            )

    return pd.DataFrame(
        columns=[
            "cancer_code",
            "label",
            "model_kind",
            "strain",
            "mhc_haplotype",
            "source_accession",
            "n_samples",
            "native_feature_space",
            "quantification",
            *TUMOR_COHORT_METADATA_COLUMNS,
        ]
    )


def packaged_species_cell_lines(species: Species | str | int = "mouse") -> pd.DataFrame:
    """Return the pure in-vitro cancer cell-line model registry for an evaluated species."""
    from importlib.resources import files

    resolved = resolve_species(species)
    path = files("oncoref").joinpath(f"data/species/{resolved.name}/cell-lines.csv")
    if not path.is_file():
        return pd.DataFrame(
            columns=[
                "model_id",
                "cancer_code",
                "label",
                "strain",
                "mhc_haplotype",
                "source_accession",
                "n_samples",
                "native_feature_space",
                "quantification",
                *TUMOR_COHORT_METADATA_COLUMNS,
            ]
        )
    with path.open("rb") as handle:
        return pd.read_csv(handle, keep_default_na=False)


def packaged_species_results(
    species: Species | str | int = "human",
    gene: str | None = None,
    *,
    category: str | None = None,
    allow_download: bool = True,
    copy: bool = True,
) -> pd.DataFrame:
    """Return the packaged target-selection catalog for human, dog or mouse."""
    from .species_antigens import cta_snapshot

    resolved = resolve_species(species)
    if category is not None and category not in target_selection.CATEGORIES:
        raise ValueError(
            f"Unknown category {category!r}; expected one of {target_selection.CATEGORIES}"
        )
    meta = packaged_species_metadata(resolved)
    if meta is not None:
        cached = _SPECIES_CATALOG_CACHE.get(resolved.name)
        if cached is None:
            cached = _load_packaged_species_catalog_cached(
                resolved.name, allow_download=allow_download
            )
            _SPECIES_CATALOG_CACHE[resolved.name] = cached
        if gene is not None:
            from . import protein_groups

            row_idxs = protein_groups.resolve_row_indices(resolved.name, gene)
            evaluated = cached.iloc[row_idxs].copy()
        elif category is None and not copy:
            return cached
        else:
            evaluated = cached.copy()
        if category is not None:
            evaluated = evaluated[evaluated.category.eq(category)]
        out = evaluated.reset_index(drop=True)
        out.attrs.update(cached.attrs)
        return out

    snapshot = cta_snapshot(resolved)
    native = snapshot.as_dict()
    ref_dict = native["references"][0]["identity"]
    reference = ReferenceIdentity.from_dict(ref_dict)
    rows = []
    for cand in snapshot.candidates():
        gids = list(cand["gene_ids"])
        mapping = cand["mapping"]
        complete_id = mapping["status"] == "unique" and bool(mapping["complete"]) and bool(gids)
        rows.append(
            {
                "entity_id": f"nomination:{resolved.taxon_id}:{cand['id']}",
                "protein_group_label": cand["label"],
                "representative_gene_id": gids[0] if gids else cand["id"],
                "member_gene_ids": json.dumps(gids),
                "member_count": len(gids),
                "identity_translation_pass": complete_id,
                "home_tissue": "",
                "decision_reason": "; ".join(cand["evidence_coverage"]["missing"]),
                "published_nomination": cand["nomination_kind"] == "published_nomination",
            }
        )
    spec = SpeciesScreeningSpec(
        species=resolved,
        reference=reference,
        notes=tuple(snapshot.coverage["limitations"]),
    )
    evaluated = evaluate_species_catalog(spec, pd.DataFrame(rows)).catalog
    if gene is not None:
        evaluated = evaluated[
            evaluated.protein_group_label.eq(gene)
            | evaluated.entity_id.eq(gene)
            | evaluated.entity_id.str.endswith(f":{gene}")
            | evaluated.member_gene_ids.map(lambda ids: gene in json.loads(str(ids)))
        ]
    if category is not None:
        evaluated = evaluated[evaluated.category.eq(category)]
    return evaluated.reset_index(drop=True)


def packaged_species_coverage(
    species: Species | str | int = "human",
    *,
    allow_download: bool = True,
) -> dict:
    """Structured readiness, policy parameters, anatomy and category counts."""
    from .expression_registry import expression_sources
    from .species_antigens import cta_snapshot
    from .species_assets import registered_references
    from .species_policies import species_policy

    resolved = resolve_species(species)
    anatomy = anatomy_for_species(resolved)
    pol = species_policy(resolved)
    try:
        refs = [r["id"] for r in registered_references(resolved)]
    except FileNotFoundError:
        refs = []
    if not refs:
        refs = list(pol.registered_reference_aliases)
    pkg_meta = packaged_species_metadata(resolved)
    if pkg_meta is not None:
        return {
            "taxon_id": resolved.taxon_id,
            "species": resolved.name,
            "selection_status": pkg_meta["selection_status"],
            "policy_id": pkg_meta["policy_id"],
            "comparison_id": pkg_meta["comparison_id"],
            "comparison_unit": pkg_meta["comparison_unit"],
            "registered_references": refs,
            "reference": pkg_meta["reference"],
            "anatomy": anatomy.as_dict(),
            "thresholds": asdict(pol.thresholds),
            "counts": pkg_meta["summary"]["categories"],
            "sex_restricted_counts": pkg_meta["summary"].get("sex_restriction_codes", {}),
            "populated_inputs": [b.role for b in pol.datasets if b.status == "active_in_catalog"],
            "missing_inputs": [
                f"{b.role}: {b.source_id} ({b.status})"
                for b in pol.datasets
                if b.status != "active_in_catalog"
            ],
        }

    snap = cta_snapshot(resolved)
    cat = packaged_species_results(resolved, allow_download=allow_download)
    expr = expression_sources(species=resolved)
    ready_expr = [s.id for s in expr if s.acquisition_status == "available"]
    pending_expr = [s.id for s in expr if s.acquisition_status != "available"]
    missing = [
        f"{b.role}: {b.source_id} ({b.status})"
        for b in pol.datasets
        if b.status != "active_in_catalog"
    ]
    return {
        "taxon_id": resolved.taxon_id,
        "species": resolved.name,
        "selection_status": "pending_reconciled_panels",
        "policy_id": pol.policy_id,
        "registered_references": refs,
        "reference": snap.as_dict()["references"][0]["identity"],
        "anatomy": anatomy.as_dict(),
        "thresholds": asdict(pol.thresholds),
        "counts": {c: int(cat.category.eq(c).sum()) for c in target_selection.CATEGORIES},
        "sex_restricted_counts": {},
        "populated_inputs": [
            f"registered_references ({', '.join(refs)})",
            f"curated_cta_nominations ({len(cat)})",
            *([f"native_expression_matrices ({', '.join(ready_expr)})"] if ready_expr else []),
            *(
                [f"metadata_or_blocked_expression ({', '.join(pending_expr)})"]
                if pending_expr
                else []
            ),
        ],
        "missing_inputs": missing,
    }
