# Licensed under the Apache License, Version 2.0.
"""Shared oncoref-native data, proteoform, peptide, and clinical-factor helpers."""

from __future__ import annotations

import gzip
import hashlib
import json
import os
import re
import warnings
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

import oncoref
from oncoref import (
    antigen_sets,
    apd1,
    cancer_types,
    coverage,
    expression,
    peptide_subtraction,
    proteoforms,
    source_matrices,
    target_selection,
    tmb,
)
from oncoref.load_dataset import get_data
from oncoref.species_assets import ensure_asset, species_asset

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "tmp" / "cta-landscape"
DEFAULT_CACHE = DEFAULT_OUT / "_cache"

# Historical exclusion retained solely to reproduce the dated 10,796-specimen
# preprint baseline, which predates the UNC_NUTM1 source-v5.22.17 rebuild (#604, #945, #950).
HISTORICAL_PREPRINT_EXCLUDED_COHORTS: dict[str, dict[str, str]] = {
    "NUTM": {
        "source": "UNC_NUTM1",
        "reason": "Excluded from the dated 10,796-specimen manuscript baseline prior to the source-v5.22.17 rebuild.",
        "issue": "https://github.com/pirl-unc/oncoref/issues/950",
    },
}
HISTORICAL_PREPRINT_SAMPLE_QC: str = "all"

# Active expression exclusions for current landscape defaults.
# UNC_NUTM1 (NUTM) was rebuilt on linear Salmon TPM in source-v5.22.17 (#604, #945, #950).
EXCLUDED_EXPRESSION_COHORTS: dict[str, dict[str, str]] = {}
DEFAULT_SAMPLE_QC: str = "pass"

# Literature display aliases matching pirlygenes/gene_names.py
DISPLAY_ALIASES: dict[str, str] = {
    "MAGEA1": "MAGE-A1",
    "MAGEA2": "MAGE-A2",
    "MAGEA3": "MAGE-A3",
    "MAGEA4": "MAGE-A4",
    "MAGEA5": "MAGE-A5",
    "MAGEA6": "MAGE-A6",
    "MAGEA10": "MAGE-A10",
    "MAGEA12": "MAGE-A12",
    "PMEL": "gp100",
    "CD276": "B7-H3",
    "VTCN1": "B7-H4",
    "PDCD1LG2": "PD-L2",
    "CD274": "PD-L1",
    "MS4A1": "CD20",
    "FLT1": "VEGFR-1",
    "KDR": "VEGFR-2",
    "FLT4": "VEGFR-3",
    "TNFRSF8": "CD30",
    "TACSTD2": "TROP2",
    "FOLH1": "PSMA",
    "TNFRSF17": "BCMA",
    "PDCD1": "PD-1",
    "TNFRSF4": "OX40",
    "TNFRSF18": "GITR",
    "TNFSF4": "OX40L",
    "CYBB": "NOX2",
    "HAVCR2": "TIM-3",
    "VSIR": "VISTA",
    "POU1F1": "POUF1",
    "ATP5F1E": "ATP5E",
    "CTAG1B": "NY-ESO-1",
    "TP53": "p53",
    "FOLR1": "FRα",
    "FCRL5": "FCRH5",
}

PROTEOFORM_DISPLAY_ALIASES: dict[str, str] = {
    "CTAG1A/B": "NY-ESO-1",
    "CT47A1/2/3/4/5/6/7/8/9/10/11/12": "CT47A",
}

# Curated anti-PD-1 exclusion signatures (Mariathasan 2018 PMID:29443960,
# Spranger 2015 PMID:25970248, Lu 2025, Holtzhausen 2015 PMID:26041736).
CURATED_EXCLUSION_SIGNATURES: dict[str, list[str]] = {
    "aPD1_exclusion_TGFb_response": ["TGFB2"],
    "aPD1_exclusion_Wnt": ["WNT11", "DKK1"],
    "aPD1_exclusion_Wnt_target": [
        "AXIN2",
        "LGR5",
        "NKD1",
        "RNF43",
        "NOTUM",
        "SP5",
        "TBX3",
        "LECT2",
    ],
    "aPD1_exclusion_angiogenesis": ["VEGFA", "KDR", "ANGPT2", "PECAM1", "ESM1"],
    "aPD1_exclusion_adenosine": ["ENTPD1", "NT5E", "ADORA2A", "ADORA2B"],
}

SECRETED_INHIBITORY_GENES: list[str] = ["TGFB1", "WNT5A", "WNT11", "IL10"]
GYN_COLD: list[str] = ["OV", "BRCA_Basal", "UCEC_CNL", "UCEC_CNH"]
_UCEC_SUBTYPE_CODES = ("UCEC_POLE", "UCEC_MSI", "UCEC_CNL", "UCEC_CNH")
_BULK_DROP_IF_SUBTYPES = {"HNSC": ("HNSC_HPVpos", "HNSC_HPVneg")}
_VIRAL_SCORE = {"defining": 1.0, "subset": 0.5, "none": 0.0}

CTA_ON_TPM = 6.0
CTA_FACTOR_METRICS: list[tuple[str, str]] = [
    ("CTA coverage p90", "cta_coverage_p90"),
    ("CTA coverage p95", "cta_coverage_p95"),
    ("CTA load p90", "cta_count_p90"),
    ("CTA load p95", "cta_count_p95"),
    ("CTA 9mer load p90", "cta_9mer_load_p90"),
    ("CTA 9mer load p95", "cta_9mer_load_p95"),
]

APD1_MIN_N_DEFAULT = 20.0
_ALPHA_FLOOR, _ALPHA_N_MIN, _ALPHA_N_FULL = 0.28, 10.0, 200.0


def display_label(name: str) -> str:
    s = str(name)
    if s in DISPLAY_ALIASES:
        return DISPLAY_ALIASES[s]
    return PROTEOFORM_DISPLAY_ALIASES.get(s, s)


def _natural_key(s: str) -> list[int | str]:
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", str(s))]


def proteoform_id(member_symbols) -> str | None:
    """Factor a shared prefix out of >=2 member symbols (CTAG1A+CTAG1B -> CTAG1A/B)."""
    syms: list[str] = []
    for raw in member_symbols:
        s = str(raw).strip()
        if s and s.lower() != "nan" and s not in syms:
            syms.append(s)
    if not syms:
        return None
    syms.sort(key=_natural_key)
    if len(syms) == 1:
        return syms[0]
    stem = os.path.commonprefix(syms)
    if (
        stem
        and stem[-1].isdigit()
        and any(len(s) > len(stem) and s[len(stem)].isdigit() for s in syms)
    ):
        stem = stem.rstrip("0123456789")
    suffixes = [s[len(stem) :] for s in syms]
    if stem and all(suffixes):
        return stem + "/".join(suffixes)
    return "/".join(syms)


@lru_cache(maxsize=1)
def cdna_member_to_canonical() -> dict[str, str]:
    """``{member_ensg: canonical_ensg}`` matching pirlygenes cDNA + CT47A override collapse."""
    df = expression.cdna_identical_groups()
    mapping = dict(
        zip(
            df["ensembl_gene_id"].astype(str),
            df["group_canonical_ensembl_gene_id"].astype(str),
        )
    )
    overrides = set(
        expression.proteoform_collapse_overrides()["group_canonical_ensembl_gene_id"].astype(str)
    )
    if overrides:
        pg = proteoforms.proteoform_groups()
        canon_pids = set(
            pg.loc[pg["member_gene_id"].astype(str).isin(overrides), "proteoform_id"].astype(str)
        )
        for pid in canon_pids:
            sub = pg.loc[pg["proteoform_id"].astype(str) == pid]
            members = sub["member_gene_id"].astype(str).tolist()
            canon = next((m for m in members if m in overrides), members[0])
            for m in members:
                mapping[m] = canon
    return mapping


@lru_cache(maxsize=1)
def cdna_canonical_to_symbol() -> dict[str, str]:
    """``{canonical_ensg: compact_proteoform_symbol}`` for all collapsed cDNA groups."""
    df = expression.cdna_identical_groups()
    member_sym: dict[str, str] = {
        str(gid): str(sym).strip()
        for gid, sym in zip(df["ensembl_gene_id"], df["symbol"])
        if pd.notna(sym) and str(sym).strip()
    }
    pg = proteoforms.proteoform_groups()
    for gid, sym in zip(pg["member_gene_id"], pg["member_symbol"]):
        if pd.notna(sym) and str(sym).strip():
            member_sym.setdefault(str(gid), str(sym).strip())

    m2c = cdna_member_to_canonical()
    grouped: dict[str, list[str]] = {}
    for member, canon in m2c.items():
        sym = member_sym.get(member)
        if sym:
            grouped.setdefault(canon, []).append(sym)
    out: dict[str, str] = {}
    for canon, syms in grouped.items():
        pid = proteoform_id(syms)
        if pid:
            out[canon] = pid
    return out


@lru_cache(maxsize=1)
def symbol_to_cdna_canonical() -> dict[str, str]:
    """``{member_symbol_upper: compact_proteoform_symbol}`` including display aliases."""
    df = expression.cdna_identical_groups()
    member_sym: dict[str, str] = {
        str(gid): str(sym).strip()
        for gid, sym in zip(df["ensembl_gene_id"], df["symbol"])
        if pd.notna(sym) and str(sym).strip()
    }
    pg = proteoforms.proteoform_groups()
    for gid, sym in zip(pg["member_gene_id"], pg["member_symbol"]):
        if pd.notna(sym) and str(sym).strip():
            member_sym.setdefault(str(gid), str(sym).strip())

    m2c = cdna_member_to_canonical()
    c2s = cdna_canonical_to_symbol()
    out: dict[str, str] = {}
    for member, canon in m2c.items():
        sym = member_sym.get(member)
        target = c2s.get(canon)
        if sym and target:
            out[sym.strip().upper()] = target
    # Also map proteoform_groups slash-style IDs (e.g. CTAG1A/CTAG1B -> CTAG1A/B)
    for pid, sub in pg.groupby("proteoform_id"):
        members = sub["member_gene_id"].astype(str).tolist()
        canons = {m2c.get(m) for m in members if m in m2c}
        if len(canons) == 1:
            only = next(iter(canons))
            if only and only in c2s:
                out[str(pid).strip().upper()] = c2s[only]
    for official, disp in DISPLAY_ALIASES.items():
        off_u = official.strip().upper()
        if off_u in out:
            out.setdefault(disp.strip().upper(), out[off_u])
    return out


def fold_to_cdna_canonical_symbol(genes) -> list[str]:
    """Fold gene symbols into the cDNA-collapsed proteoform symbol space."""
    s2c = symbol_to_cdna_canonical()
    seen: set[str] = set()
    out: list[str] = []
    for g in genes:
        s = str(g).strip()
        if not s:
            continue
        mapped = s2c.get(s.upper(), s)
        if mapped not in seen:
            seen.add(mapped)
            out.append(mapped)
    return out


def fold_specific_9mer_weights(weights: dict[str, float]) -> dict[str, float]:
    """Use the largest member weight once per cDNA-identical proteoform."""
    s2c = symbol_to_cdna_canonical()
    folded: dict[str, float] = {}
    for sym, weight in weights.items():
        key = str(sym).strip().upper()
        group = str(s2c.get(key, key)).upper()
        folded[group] = max(folded.get(group, 0.0), float(weight))
    return folded


def eligible_expression_codes(codes=None, *, excluded_cohorts=None) -> list[str]:
    if codes is None:
        codes = cancer_types.cancer_type_registry()["code"].astype(str)
    elif isinstance(codes, str):
        codes = [codes]
    excluded = EXCLUDED_EXPRESSION_COHORTS if excluded_cohorts is None else excluded_cohorts
    return [
        str(c)
        for c in codes
        if cancer_types.resolve_cancer_type(str(c), strict=False) not in excluded
    ]


def filter_expression_rows(frame: pd.DataFrame, *, excluded_cohorts=None) -> pd.DataFrame:
    excluded = EXCLUDED_EXPRESSION_COHORTS if excluded_cohorts is None else excluded_cohorts
    if excluded and "cancer_code" in frame.columns:
        return frame.loc[~frame["cancer_code"].isin(excluded)].copy()
    return frame


def write_exclusion_policy(
    run_dir: Path,
    *,
    excluded_cohorts: dict[str, dict[str, str]] | None = None,
    sample_qc: str = DEFAULT_SAMPLE_QC,
) -> dict[str, object]:
    active = (
        dict(EXCLUDED_EXPRESSION_COHORTS) if excluded_cohorts is None else dict(excluded_cohorts)
    )
    if active:
        note = "Explicit expression cohort exclusions applied for this run (see expression_exclusions)."
    else:
        note = (
            "No expression cohorts excluded by default; UNC_NUTM1 (NUTM) was rebuilt on linear "
            f"Salmon TPM in source-v{source_matrices.SOURCE_MATRIX_VERSION} and evaluated with "
            f"sample_qc={sample_qc!r} (oncoref #604, #945, #950)."
        )
    payload = {
        "expression_exclusions": active,
        "sample_qc": sample_qc,
        "source_matrix_version": source_matrices.SOURCE_MATRIX_VERSION,
        "note": note,
        "scope": "Expression analyses only; independently curated clinical response data remain eligible.",
    }
    (run_dir / "data-exclusions.json").write_text(
        json.dumps(payload, indent=2) + "\n", encoding="utf-8"
    )
    return payload


def zscore(s: pd.Series) -> pd.Series:
    return (s - s.mean()) / s.std(ddof=0)


def measured_response_matrix(mat: pd.DataFrame, response: dict[str, float]) -> pd.DataFrame:
    return mat.loc[[c for c in mat.index if np.isfinite(response.get(c, np.nan))]]


def signature_score(mat: pd.DataFrame, genes) -> pd.Series:
    present = [g for g in fold_to_cdna_canonical_symbol(genes) if g in mat.columns]
    if not present:
        return pd.Series(np.nan, index=mat.index)
    return mat[present].apply(zscore).mean(axis=1)


# ── Colorectal pooling ───────────────────────────────────────────────────────
@lru_cache(maxsize=1)
def _crc_maps() -> tuple[dict[str, list[str]], dict[str, str], dict[str, str]]:
    tier_members = {
        f"CRC_{grp}": [
            m for m in cancer_types.cancer_subtype_group(grp, under="CRC") if m != f"CRC_{grp}"
        ]
        for grp in ("MSI", "MSS")
    }
    colorectal_pool = {member: tier for tier, members in tier_members.items() for member in members}
    crc_pool = {**colorectal_pool, "COAD": "CRC", "READ": "CRC"}
    return tier_members, colorectal_pool, crc_pool


def crc_pool() -> dict[str, str]:
    return _crc_maps()[2]


def _crc_tiers() -> set[str]:
    return set(_crc_maps()[1].values()) | {"CRC"}


def pool_colorectal_axis(d: dict, *, keep_source_codes: bool) -> dict:
    """Pool COAD/READ rows into CRC / CRC_MSI / CRC_MSS tiers."""
    pool = crc_pool()
    out = dict(d)
    groups: dict[str, list[float]] = {}
    for src, tgt in pool.items():
        if src in out and pd.notna(out[src]):
            groups.setdefault(tgt, []).append(float(out[src]))
    for tgt, vals in groups.items():
        out[tgt] = sum(vals) / len(vals)
    if not keep_source_codes:
        for src in pool:
            out.pop(src, None)
    return out


def pool_colorectal_n(n_map: dict[str, float]) -> dict[str, float]:
    """Pool COAD/READ trial patient counts into CRC tiers by MAX (one trial)."""
    pool = crc_pool()
    out = dict(n_map)
    groups: dict[str, list[float]] = {}
    for src, tgt in pool.items():
        if src in out and pd.notna(out[src]):
            groups.setdefault(tgt, []).append(float(out[src]))
    for tgt, vals in groups.items():
        out[tgt] = max(vals)
    for src in pool:
        out.pop(src, None)
    return out


def apd1_map() -> dict[str, float]:
    df = apd1.cancer_apd1_response_df()
    raw = {str(c): float(v) for c, v in zip(df["cancer_code"], df["apd1_orr_pct"]) if pd.notna(v)}
    return pool_colorectal_axis(raw, keep_source_codes=False)


@lru_cache(maxsize=1)
def apd1_evidence_n() -> dict[str, float]:
    df = apd1.cancer_apd1_response_df()
    out: dict[str, float] = {}
    for code, den, src_n in zip(df["cancer_code"], df["response_denominator"], df["source_n"]):
        n = den if pd.notna(den) else src_n
        if pd.notna(n):
            out[str(code)] = float(n)
    return out


def apd1_alpha(
    n: float | None,
    *,
    floor: float = _ALPHA_FLOOR,
    n_min: float = _ALPHA_N_MIN,
    n_full: float = _ALPHA_N_FULL,
) -> float:
    if n is None or not pd.notna(n) or float(n) <= 0:
        return floor
    nf = float(n)
    if nf <= n_min:
        return floor
    if nf >= n_full:
        return 1.0
    frac = np.log(nf / n_min) / np.log(n_full / n_min)
    return float(floor + (1.0 - floor) * frac)


def alpha_legend_levels(*, floor: float = _ALPHA_FLOOR) -> list[tuple[float | None, float, str]]:
    return [
        (n, apd1_alpha(n, floor=floor), lab)
        for n, lab in (
            (None, "no n curated"),
            (10, "n = 10"),
            (40, "n = 40"),
            (200, "n ≥ 200"),
        )
    ]


@lru_cache(maxsize=1)
def _registry_parent_map() -> dict[str, str | None]:
    reg = cancer_types.cancer_type_registry()
    out: dict[str, str | None] = {}
    for c, p in zip(reg["code"], reg["parent_code"]):
        ps = str(p).strip() if pd.notna(p) else ""
        out[str(c)] = ps.split(";")[0].split(",")[0].strip() if ps else None
    return out


def code_ancestors(code: str) -> list[str]:
    parents = _registry_parent_map()
    if code in _crc_tiers() and code != "CRC":
        chain, cur = ["CRC"], parents.get("CRC")
    else:
        chain, cur = [], parents.get(code)
    while cur and cur not in chain:
        chain.append(cur)
        cur = parents.get(cur)
    return chain


def drop_underpowered(
    values: dict[str, float],
    *,
    min_n: float = APD1_MIN_N_DEFAULT,
    n_map: dict[str, float] | None = None,
) -> tuple[dict[str, float], dict[str, float | None], dict[str, float | None]]:
    if not min_n or min_n <= 0:
        return dict(values), {}, {}
    nmap = pool_colorectal_n(apd1_evidence_n()) if n_map is None else n_map
    small = {
        c: nmap.get(c)
        for c in values
        if not pd.notna(nmap.get(c, np.nan)) or float(nmap.get(c, 0)) < min_n
    }
    dropped: dict[str, float | None] = {}
    retained: dict[str, float | None] = {}
    for code in sorted(values, key=lambda c: len(code_ancestors(c))):
        if code not in small:
            continue
        covered = any(a in values and a not in dropped for a in code_ancestors(code))
        (dropped if covered else retained)[code] = small[code]
    kept = {c: v for c, v in values.items() if c not in dropped}
    return kept, dropped, retained


def axis_population_note(code: str) -> str:
    bits: list[str] = []
    try:
        resp = apd1.cancer_apd1_response_df().set_index("cancer_code")
        if code in resp.index:
            row = resp.loc[code]
            pop = str(row.get("source_population_label") or "").strip()
            trial = str(row.get("trial_name") or "").strip()
            if pop:
                bits.append(
                    f"response axis = {pop}" + (f" [{trial}]" if trial and trial not in pop else "")
                )
    except Exception:
        pass
    try:
        tdf = get_data("cancer-tmb").set_index("cancer_code")
        if code in tdf.index:
            src = str(tdf.loc[code].get("source") or "").strip()
            if src:
                bits.append(f"TMB/expression axes = {src}")
    except Exception:
        pass
    if not bits:
        return ""
    return (
        f"{code} provenance — "
        + "; ".join(bits)
        + ". These are different populations: check the definition "
        "(IHC vs transcriptional subtype) and the setting "
        "(metastatic/pretreated vs primary) before reading the point as one cohort."
    )


def with_parent(d: dict, code: str, default=None):
    for k in (code, code.split("_")[0]):
        if k in d and pd.notna(d[k]):
            return d[k]
    return default


def tmb_map() -> dict[str, float]:
    """Use reported colorectal tier estimates. Subsite medians cannot be averaged."""
    subsites = crc_pool()
    return {
        str(k): float(v) for k, v in tmb.cancer_tmb().items() if k not in subsites and pd.notna(v)
    }


def indel_map() -> dict[str, float]:
    df = get_data("cancer-frameshift-burden")
    raw = dict(zip(df["cancer_code"].astype(str), df["indel_score"].astype(float)))
    return pool_colorectal_axis(raw, keep_source_codes=False)


def viral_score(code: str, reg: pd.DataFrame) -> float:
    for k in (code, code.split("_")[0]):
        if k in reg.index:
            return _VIRAL_SCORE.get(str(reg.loc[k, "viral_etiology"]), 0.0)
    return 0.0


def curated_signatures() -> dict[str, list[str]]:
    return {k: list(v) for k, v in CURATED_EXCLUSION_SIGNATURES.items()}


def curated_exclusion_genes() -> dict[str, list[str]]:
    return {
        k.removeprefix("aPD1_exclusion_"): list(v) for k, v in CURATED_EXCLUSION_SIGNATURES.items()
    }


# ── Exact CTA 9-mer background subtraction ───────────────────────────────────
def _fasta_records(path: Path):
    gene: str | None = None
    pieces: list[str] = []
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        for line in stream:
            if line.startswith(">"):
                if gene is not None:
                    yield gene, "".join(pieces)
                match = re.search(r"\bgene:(ENSG\d+)(?:\.\d+)?\b", line)
                if match is None:
                    raise ValueError("Peptide FASTA record lacks an Ensembl gene ID")
                gene, pieces = match.group(1), []
            else:
                pieces.append(line.strip())
    if gene is not None:
        yield gene, "".join(pieces)


def cta_specific_9mer_counts(
    *, k: int = 9, cache_dir: Path | None = None, refresh: bool = False
) -> pd.DataFrame:
    """Exact background-subtracted CTA 9-mer counts against Unsafe|Other + unclassified loci."""
    asset = species_asset("ensembl115-protein", species="human")
    names = coverage.cta_gene_id_to_name()
    expected = {
        "target_symbols_sha256": hashlib.sha256(
            json.dumps(names, sort_keys=True).encode()
        ).hexdigest(),
        "method": "current-cta-exact-background-subtraction-v1",
        "oncoref": oncoref.__version__,
        "policy": target_selection.metadata().get("policy_id", ""),
        "catalog_sha256": target_selection.metadata()["data_sha256"],
        "protein_fasta_sha256": asset.sha256,
        "k": k,
    }
    root = cache_dir or DEFAULT_CACHE
    root.mkdir(parents=True, exist_ok=True)
    key = hashlib.sha256(json.dumps(expected, sort_keys=True).encode()).hexdigest()[:16]
    csv_path = root / f"cta_peptide_counts_{key}.csv"
    receipt_path = root / f"cta_peptide_counts_{key}.json"
    if not refresh and csv_path.is_file() and receipt_path.is_file():
        meta = json.loads(receipt_path.read_text(encoding="utf-8"))
        if (
            all(meta.get(ek) == ev for ek, ev in expected.items())
            and meta.get("sha256") == hashlib.sha256(csv_path.read_bytes()).hexdigest()
        ):
            table = pd.read_csv(csv_path, keep_default_na=False)
            if set(table["Ensembl_Gene_ID"]) == set(names):
                return table.sort_values("n_specific_9mers", ascending=False)

    fasta = ensure_asset(asset, offline=True)
    candidates = antigen_sets.gene_ids("CA|RA")
    peptides: dict[str, set[str]] = {gene: set() for gene in names}
    observed: set[str] = set()
    for gene, seq in _fasta_records(fasta):
        observed.add(gene)
        if gene in peptides:
            peptides[gene].update(p for p, _, _ in peptide_subtraction.kmers(seq, (k,)))
    missing = set(names) - observed
    if missing:
        raise RuntimeError(f"Current CTA genes absent from peptide reference: {sorted(missing)}")
    query = set().union(*peptides.values())
    excluded: set[str] = set()
    for gene, seq in _fasta_records(fasta):
        if gene not in candidates:
            excluded.update(p for p, _, _ in peptide_subtraction.kmers(seq, (k,)) if p in query)
    rows = [
        {
            "Ensembl_Gene_ID": gene,
            "Symbol": names[gene],
            "n_9mers": len(vals),
            "n_specific_9mers": len(vals - excluded),
        }
        for gene, vals in sorted(peptides.items())
    ]
    table = pd.DataFrame(rows).sort_values("n_specific_9mers", ascending=False)
    table.to_csv(csv_path, index=False)
    receipt_path.write_text(
        json.dumps(
            {
                **expected,
                "sha256": hashlib.sha256(csv_path.read_bytes()).hexdigest(),
                "reference_gene_loci": len(observed),
                "cta_gene_loci": len(table),
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    return table


# ── Cached cohort x gene log10(TPM+1) matrix ─────────────────────────────────
def _ucec_subtypes_cached() -> bool:
    return all(source_matrices.is_cached(c) for c in _UCEC_SUBTYPE_CODES)


def _ucec_subtype_tpm() -> pd.DataFrame | None:
    if not _ucec_subtypes_cached():
        return None
    out: dict[str, pd.Series] = {}
    for code in _UCEC_SUBTYPE_CODES:
        mat = pd.read_parquet(source_matrices.local_path(code))
        sample_cols = [c for c in mat.columns if c not in {"Ensembl_Gene_ID", "Symbol"}]
        out[code] = mat.set_index("Symbol")[sample_cols].median(axis=1)
    return pd.DataFrame(out).T


def _normalize_ref_symbol_column(df: pd.DataFrame) -> pd.DataFrame:
    """Map oncoref collapsed symbols (e.g. CTAG1A/CTAG1B) to pirlygenes compact proteoform IDs."""
    s2c = symbol_to_cdna_canonical()
    if "Symbol" in df.columns:
        df = df.copy()
        df["Symbol"] = df["Symbol"].astype(str).map(lambda s: s2c.get(s.upper(), s))
    return df


def cached_reference_expression(
    *, cache_dir: Path | None = None, excluded_cohorts=None, **kwargs
) -> pd.DataFrame:
    root = cache_dir or DEFAULT_CACHE
    root.mkdir(parents=True, exist_ok=True)
    kwargs = dict(kwargs)
    excluded = EXCLUDED_EXPRESSION_COHORTS if excluded_cohorts is None else excluded_cohorts
    kwargs["cancer_types"] = eligible_expression_codes(
        kwargs.get("cancer_types"), excluded_cohorts=excluded
    )
    key_bits = [
        f"{k}={','.join(sorted(map(str, v))) if isinstance(v, (list, tuple, set, frozenset)) else v}"
        for k, v in sorted(kwargs.items())
    ]
    key_bits.extend(
        [
            f"excluded={','.join(sorted(map(str, excluded)))}",
            f"oncoref={oncoref.__version__}",
            f"source={source_matrices.SOURCE_MATRIX_VERSION}",
            f"data={expression.DATA_VERSION}",
        ]
    )
    digest = hashlib.sha256("|".join(key_bits).encode()).hexdigest()[:16]
    path = root / f"reference_expression_{digest}.parquet"
    if path.is_file():
        return pd.read_parquet(path)
    df = filter_expression_rows(
        expression.cancer_reference_expression(**kwargs), excluded_cohorts=excluded
    )
    df = _normalize_ref_symbol_column(df)
    df.to_parquet(path)
    return df


def cohort_gene_matrix(
    codes,
    *,
    ucec_subtypes: bool = True,
    cache_dir: Path | None = None,
    refresh: bool = False,
    excluded_cohorts=None,
) -> pd.DataFrame:
    """Cohort x gene log10(TPM+1) matrix (richest RNA-seq source wins, CRC pooled)."""
    root = cache_dir or DEFAULT_CACHE
    root.mkdir(parents=True, exist_ok=True)
    excluded = EXCLUDED_EXPRESSION_COHORTS if excluded_cohorts is None else excluded_cohorts
    elig = eligible_expression_codes(codes, excluded_cohorts=excluded)
    key = "|".join(
        [
            ",".join(sorted(map(str, elig))),
            f"excluded={','.join(sorted(map(str, excluded)))}",
            f"ucec={ucec_subtypes}",
            f"ucec_cached={ucec_subtypes and _ucec_subtypes_cached()}",
            f"oncoref={oncoref.__version__}",
            f"source={source_matrices.SOURCE_MATRIX_VERSION}",
            f"data={expression.DATA_VERSION}",
        ]
    )
    digest = hashlib.sha256(key.encode()).hexdigest()[:16]
    path = root / f"cohort_gene_matrix_{digest}.parquet"
    if not refresh and path.is_file():
        return pd.read_parquet(path)

    tier_members, colorectal_pool, _ = _crc_maps()
    crc_tiers = _crc_tiers()
    crc_sources = [
        member for tier, members in tier_members.items() if tier in elig for member in members
    ]
    fetch = list(
        dict.fromkeys([c for c in elig if c not in crc_tiers] + crc_sources + ["UCEC", "UCS"])
    )
    long = expression.cancer_reference_expression(
        cancer_types=fetch,
        normalize="tpm_clean",
        collapse_cdna_identical=True,
    )
    long = filter_expression_rows(long, excluded_cohorts=excluded)
    long = _normalize_ref_symbol_column(long)
    if "processing_pipeline" in long.columns:
        long = long[
            ~long["processing_pipeline"].astype(str).str.contains("microarray_tpm_proxy", na=False)
        ]
    src_n = long.groupby(["cancer_code", "source_cohort"])["n_samples"].max().reset_index()
    best = src_n.sort_values("n_samples").groupby("cancer_code").tail(1)
    keep = set(zip(best["cancer_code"], best["source_cohort"]))
    long = long[[(c, s) in keep for c, s in zip(long["cancer_code"], long["source_cohort"])]]
    wide = long.pivot_table(
        index="cancer_code", columns="Symbol", values="expression", aggfunc="max"
    )
    sub = _ucec_subtype_tpm() if ucec_subtypes else None
    if sub is not None:
        s2c = symbol_to_cdna_canonical()
        sub = sub.rename(columns=lambda s: s2c.get(str(s).upper(), str(s)))
        sub = sub.T.groupby(level=0).sum(min_count=1).T
        wide = wide.drop(index="UCEC", errors="ignore")
        wide = pd.concat([wide, sub.reindex(columns=wide.columns)])
    pooled_idx = [colorectal_pool.get(str(c), str(c)) for c in wide.index]
    wide = wide.groupby(pooled_idx).mean()
    for bulk, subs in _BULK_DROP_IF_SUBTYPES.items():
        if bulk in wide.index and all(s in wide.index for s in subs):
            wide = wide.drop(index=bulk)
    logged = np.log10(wide.astype(float) + 1.0)
    logged.to_parquet(path)
    return logged


def cohort_sizes(codes, *, cache_dir: Path | None = None) -> pd.Series:
    """Per-cohort RNA-seq sample counts for point sizing (pooled across CRC tiers)."""
    tier_members, colorectal_pool, _ = _crc_maps()
    crc_tiers = _crc_tiers()
    fetch = list(
        dict.fromkeys(
            [c for c in codes if c not in crc_tiers]
            + [m for ms in tier_members.values() for m in ms]
            + ["UCEC", "UCS"]
        )
    )
    avail = expression.cancer_reference_expression_availability()
    if "cancer_code" in avail.columns and "n_samples" in avail.columns:
        sub = avail[avail["cancer_code"].isin(fetch)].copy()
        if "processing_pipeline" in sub.columns:
            sub = sub[
                ~sub["processing_pipeline"]
                .astype(str)
                .str.contains("microarray_tpm_proxy", na=False)
            ]
        sizes = sub.groupby("cancer_code")["n_samples"].max().to_dict()
    else:
        sizes = {}
    for code in _UCEC_SUBTYPE_CODES:
        try:
            info = source_matrices.cohort_info(code)
            if info.get("n_samples"):
                sizes[code] = float(info["n_samples"])
        except Exception:
            pass
    pooled: dict[str, float] = {}
    for code, n in sizes.items():
        tgt = colorectal_pool.get(str(code), str(code))
        pooled[tgt] = pooled.get(tgt, 0.0) + float(n)
    return pd.Series({c: pooled.get(c, np.nan) for c in codes}, dtype=float)


def cta_metric_table(run_dir: Path, *, cache_dir: Path | None = None) -> pd.DataFrame:
    """Per-cohort CTA coverage, active count, and specific 9-mer load from run tables."""
    union_path = run_dir / "cta_union_counts.csv"
    counts_path = run_dir / "cta_patient_counts.csv"
    out = pd.DataFrame()
    if union_path.is_file():
        u = filter_expression_rows(pd.read_csv(union_path))
        u = u[u["n_samples"].astype(float) > 0].copy()
        u["cancer_code"] = u["cancer_code"].astype(str)
        out = out.reindex(u["cancer_code"])
        for q in (90, 95):
            out[f"cta_coverage_p{q}"] = (
                100.0
                * u[f"n_any_p{q}"].astype(float).to_numpy()
                / u["n_samples"].astype(float).to_numpy()
            )
    if not counts_path.is_file():
        return out
    counts = filter_expression_rows(pd.read_csv(counts_path))
    if counts.empty:
        return out
    counts["cancer_code"] = counts["cancer_code"].astype(str)
    n_samples = counts.groupby("cancer_code")["n_samples"].first().astype(float)
    out = out.reindex(out.index.union(n_samples.index))
    for q in (90, 95):
        col = f"n_p{q}"
        if col in counts.columns:
            out[f"cta_count_p{q}"] = (
                counts.groupby("cancer_code")[col].sum().astype(float) / n_samples
            )

    try:
        spec = cta_specific_9mer_counts(cache_dir=cache_dir)
    except Exception as exc:
        warnings.warn(f"Skipping CTA-specific 9-mer factors: {exc}", RuntimeWarning, stacklevel=2)
        return out
    sym2spec = fold_specific_9mer_weights(
        dict(zip(spec["Symbol"].astype(str), spec["n_specific_9mers"].astype(float)))
    )
    counts = counts.assign(
        _specific_9mers=counts["Symbol"].astype(str).str.upper().map(sym2spec).fillna(0.0)
    )
    for q in (90, 95):
        col = f"n_p{q}"
        if col in counts.columns:
            weighted = (
                counts.assign(
                    _weighted=counts[col].astype(float) * counts["_specific_9mers"].astype(float)
                )
                .groupby("cancer_code")["_weighted"]
                .sum()
            )
            out[f"cta_9mer_load_p{q}"] = weighted / n_samples
    return out


def available_cta_metric_columns(
    cta: pd.DataFrame, index: pd.Index, *, min_n: int = 4
) -> tuple[dict[str, pd.Series], list[str]]:
    cols: dict[str, pd.Series] = {}
    skipped: list[str] = []
    for label, source_col in CTA_FACTOR_METRICS:
        if source_col not in cta.columns:
            skipped.append(label)
            continue
        series = cta[source_col].reindex(index)
        if series.notna().sum() < min_n:
            skipped.append(label)
            continue
        cols[label] = series
    return cols, skipped


def cta_burden(mat: pd.DataFrame, run_dir: Path) -> pd.Series:
    """% of patients with >=1 CTA at >=95th within-sample percentile (from run_dir)."""
    union_path = run_dir / "cta_union_counts.csv"
    if union_path.is_file():
        df = filter_expression_rows(pd.read_csv(union_path))
        cov = {
            str(c): 100.0 * float(a) / float(n)
            for c, a, n in zip(df["cancer_code"], df["n_any_p95"], df["n_samples"])
            if float(n) > 0
        }
        result = pd.Series({c: cov.get(str(c), np.nan) for c in mat.index})
        result.attrs["axis_label"] = "Patients with ≥1 CTA at ≥95th within-sample percentile (%)"
        return result
    return pd.Series(np.nan, index=mat.index)
