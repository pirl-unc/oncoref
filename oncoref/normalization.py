# Licensed under the Apache License, Version 2.0 (the "License");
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

"""Expression normalization — putting per-cohort RNA-seq in a comparable space.

The headline transform is **clean TPM** (:func:`clean_tpm`): a **multi-compartment**
renormalization. Each non-biological compartment is pinned, per sample, to a fixed
fraction of the 1e6 budget — **ribosomal proteins → 16%** (:data:`RIBOSOMAL_PROTEIN_FRACTION`),
**other-technical → 9%** (:data:`OTHER_TECHNICAL_FRACTION`; mtDNA, NUMT, rRNA + pseudogenes,
polyA-bias lncRNA, and protocol-sensitive structural ncRNA), **biology → 75%**
(:data:`BIOLOGICAL_FRACTION`). The variable, pipeline-driven other-technical/ribosomal
fractions no longer inflate real genes, so biological clean TPM is directly comparable
across samples and sources.

**Calibration.** The fractions are the *fresh-frozen polyA* median, measured on TCGA
LUAD/SKCM raw TPM (ribosomal ~16%, technical ~9%); pinning each compartment to its
clean-prep typical nudges a degraded / different-prep / different-depletion sample back
toward that reference (and giving ribosomal proteins their own budget means high rRNA in
one sample can't squeeze them). **Biology-neutrality:** the split is biology-neutral up to
a constant — biology excludes both censored compartments and is pinned to a fixed fraction
regardless of how the censored budget is internally divided — so it does not change
biological comparability; it keeps the censored compartments themselves comparable and the
budget empirically interpretable. (Verified: LUAD clean TPM lands at exactly 16/9/75 per
sample.)

**Curated membership and reference composition.** Which genes are
technical/ribosomal is a *curated, biology-defined* global list, with compartment
assignment and clean-PolyA reference TPM taken from ``clean-tpm-censored-genes.csv``:
``category == "ribosomal_protein"`` gets the 16% budget and ``category == "technical"``
gets the 9% budget (see :mod:`oncoref.gene_families`). Within each censored
compartment, every assay is replaced by the same Treehouse 25.01 PolyA median gene
composition. Never define censoring from expression variance or abundance:
cancer-testis antigens are high-variance *by definition* (that's what makes them
targets), so a variance-based rule would censor the very antigens this library exists
to find. Use data only to calibrate budgets/reference composition and validate
completeness of the curated list.

**Single definition.** :func:`clean_tpm` is the one and only clean-TPM implementation; every
consumer routes through it (the per-sample matrix loader, :func:`normalize_expression`'s
reference path, and ``scripts/rebuild_expression_artifacts``). Never inline a compartment
split anywhere; read the budgets from the public fraction constants, not magic numbers.

Plus the supporting helpers: drop technical genes for a biology-only view,
housekeeping/log/rank transforms. Censored-gene and gene-family lists come from
:mod:`oncoref.gene_families`.
"""

from __future__ import annotations

import warnings

import numpy as np
import pandas as pd

from . import gene_families, gene_ids
from .expression_engine import sample_columns, validate_nonnegative_expression
from .scalars import is_missing


def _value_cols(df: pd.DataFrame, value_cols=None) -> list[str]:
    if value_cols is not None:
        return list(value_cols)
    return sample_columns(df)


def _unversioned(series: pd.Series) -> pd.Series:
    return series.map(gene_ids.unversioned)


def _censored_mask(gene_table: pd.DataFrame, *, exclude_ribosomal_proteins: bool) -> pd.Series:
    """Boolean (row-aligned to ``gene_table``) for the clean-TPM censored genes."""
    if "Ensembl_Gene_ID" not in gene_table.columns:
        raise ValueError("clean TPM needs an 'Ensembl_Gene_ID' column (censoring is ENSG-keyed)")
    ids = gene_families.clean_tpm_censored_gene_ids(
        include_ribosomal_proteins=exclude_ribosomal_proteins
    )
    return _unversioned(gene_table["Ensembl_Gene_ID"]).isin(ids)


# clean-TPM compartment budgets — the fraction of the 1e6 per-sample budget each
# non-biological compartment is pinned to. CALIBRATED to the fresh-frozen-polyA median
# (measured on TCGA LUAD/SKCM: ribosomal-protein category ~16%, other technical
# genes ~9%); biology gets the remainder. Public so a consumer reads the applied value
# instead of re-hardcoding the magic number, and the value survives future re-calibration.
#: Clean-TPM budget for the ribosomal-protein compartment
#: (``clean-tpm-censored-genes.csv:category == "ribosomal_protein"``).
RIBOSOMAL_PROTEIN_FRACTION = 0.16
#: Clean-TPM budget for the **other-technical** compartment (mtDNA, NUMT, rRNA +
#: pseudogenes, polyA-bias lncRNA;
#: ``clean-tpm-censored-genes.csv:category == "technical"``).
OTHER_TECHNICAL_FRACTION = 0.09
#: Combined censored budget (ribosomal + other-technical = 25%). The two compartments are
#: pinned separately, but this is the total non-biological fraction — matches pirlygenes'
#: ``TECHNICAL_FRACTION`` semantics (the constant is the *combined* 25%; the per-compartment
#: splits are RIBOSOMAL_PROTEIN_FRACTION / OTHER_TECHNICAL_FRACTION).
TECHNICAL_FRACTION = round(RIBOSOMAL_PROTEIN_FRACTION + OTHER_TECHNICAL_FRACTION, 10)  # 0.25
#: Clean-TPM budget for the biological compartment (everything else) — the remainder.
BIOLOGICAL_FRACTION = round(1.0 - TECHNICAL_FRACTION, 10)  # 0.75
HOUSEKEEPING_NORMALIZATION_METHOD = "median_of_ratios"
HOUSEKEEPING_REFERENCE_PROFILE_VERSION = "clean_tpm_biological_hpa_v23_mean_tpm_v1"
HOUSEKEEPING_REFERENCE_PROFILE_SOURCE = "hpa_v23_rna_consensus_mean_tpm"


def _compartment_masks(
    gene_table: pd.DataFrame, *, exclude_ribosomal_proteins: bool
) -> tuple[pd.Series, pd.Series]:
    """``(ribosomal_mask, technical_mask)`` row-aligned to ``gene_table`` — the two
    non-biological clean-TPM compartments (biology is everything in neither).

    ``ribosomal`` is every row in ``clean-tpm-censored-genes.csv`` with
    ``category == "ribosomal_protein"``; ``technical`` is every row with
    ``category == "technical"``. The category-specific censored table is the contract,
    not the broad ribosomal-family table: a ribosomal-family CTA deliberately absent from
    the censored table (RPL10L / ENSG00000165496) stays biology. With
    ``exclude_ribosomal_proteins=False`` the ribosomal proteins join biology (empty
    ribosomal mask) and only the technical-RNA set is censored (the legacy view)."""
    if "Ensembl_Gene_ID" not in gene_table.columns:
        raise ValueError("clean TPM needs an 'Ensembl_Gene_ID' column (censoring is ENSG-keyed)")
    ids = _unversioned(gene_table["Ensembl_Gene_ID"])
    if exclude_ribosomal_proteins:
        ribosomal = ids.isin(gene_families.clean_tpm_ribosomal_gene_ids())
        technical = ids.isin(gene_families.clean_tpm_other_technical_gene_ids())
    else:
        ribosomal = pd.Series(False, index=gene_table.index)
        technical = ids.isin(
            gene_families.clean_tpm_censored_gene_ids(include_ribosomal_proteins=False)
        )
    return ribosomal, technical


def _scale_clean_compartment(
    values: pd.DataFrame,
    fraction: float,
    compartment: str,
    *,
    stacklevel: int = 3,
    emit_warning: bool = True,
    unfilled_out: dict[str, tuple[str, ...]] | None = None,
) -> pd.DataFrame:
    """Scale in float64 with the same reduction layout for every column.

    Convert before summation (float32 input otherwise loses precision), and keep
    each column contiguous so adding/reordering companion columns cannot change
    its reduction. NumPy arithmetic also avoids pandas' optional expression engines.
    """
    array = np.array(values.to_numpy(dtype=float, na_value=np.nan), order="F", copy=True)
    totals = np.nansum(array, axis=0)
    positive = totals > 0
    if not positive.all():
        missing = values.columns[~positive].tolist()
        if unfilled_out is not None:
            unfilled_out[compartment] = tuple(str(col) for col in missing)
        if emit_warning:
            warnings.warn(
                f"clean_tpm cannot fill the {compartment} compartment "
                f"({fraction:.0%} of 1e6) in {len(missing)} column(s): {missing[:5]!r}. "
                "No positive measured mass/reference weight is available; the unfilled "
                "budget is not redistributed. Normalize the complete gene matrix before subsetting.",
                RuntimeWarning,
                stacklevel=stacklevel,
            )
    scale = np.zeros_like(totals)
    np.divide(fraction * 1_000_000.0, totals, out=scale, where=positive)
    array *= scale
    if not np.allclose(
        np.nansum(array, axis=0)[positive], fraction * 1_000_000.0, rtol=1e-10, atol=1e-6
    ):
        raise ValueError(f"clean_tpm failed to preserve the {compartment} compartment budget")
    return pd.DataFrame(array, index=values.index, columns=values.columns)


def _poly_a_reference_compartment(
    values: pd.DataFrame,
    gene_ids: pd.Series,
    mask: np.ndarray,
    fraction: float,
    compartment: str,
    *,
    emit_warning: bool = True,
    unfilled_out: dict[str, tuple[str, ...]] | None = None,
) -> pd.DataFrame:
    """Fixed PolyA composition for one censored compartment.

    Missing input measurements stay missing. Measured rows receive their reference
    weight even when the assay reported zero, because the censored output represents
    clean-PolyA technical composition rather than the assay's technical signal.
    """
    selected = values.loc[mask]
    reference = gene_ids.loc[mask].map(gene_families.clean_tpm_censored_reference_tpm()).fillna(0.0)
    weights = pd.DataFrame(
        np.broadcast_to(reference.to_numpy()[:, None], selected.shape),
        index=selected.index,
        columns=selected.columns,
    ).where(selected.notna())
    return _scale_clean_compartment(
        weights,
        fraction,
        compartment,
        stacklevel=4,
        emit_warning=emit_warning,
        unfilled_out=unfilled_out,
    )


def clean_tpm(
    values: pd.DataFrame,
    gene_table: pd.DataFrame | None = None,
    *,
    exclude_ribosomal_proteins: bool = True,
    ribosomal_protein_fraction: float = RIBOSOMAL_PROTEIN_FRACTION,
    other_technical_fraction: float = OTHER_TECHNICAL_FRACTION,
    on_empty_compartment: str = "warn",
) -> pd.DataFrame:
    """Multi-compartment **clean TPM** on a gene×sample matrix.

    ``values`` is genes (rows) × samples (cols); ``gene_table`` (``Ensembl_Gene_ID``
    row-aligned to ``values``) assigns each gene to a compartment. Each non-biological
    compartment is assigned, **per sample**, a fixed fraction of the 1e6 budget and
    the fixed gene composition measured in clean Treehouse PolyA libraries:

      - **ribosomal proteins** (``category == "ribosomal_protein"`` in the censored list)
        → ``ribosomal_protein_fraction`` (16%);
      - **other-technical** (``category == "technical"`` in the censored list)
        → ``other_technical_fraction`` (9%);
      - **biology** (everything else) → the remainder (75%).

    **Why two censored compartments, not one.** The fractions and per-gene reference
    weights are calibrated to the
    *fresh-frozen polyA* median (TCGA LUAD/SKCM: ribosomal ~16%, technical ~9%). Pinning
    each compartment to its clean-prep fraction and composition replaces a degraded /
    different-prep / different-depletion sample's technical signal with that reference,
    so biological clean TPM is comparable across preps. Giving
    ribosomal proteins their **own** budget (rather than lumping them with contamination)
    means high rRNA in one sample can't squeeze them, and vice-versa — each is pinned
    independently. (The split is biology-neutral up to a constant — biology excludes both
    compartments and is pinned to a fixed fraction regardless — but it keeps the censored
    compartments themselves comparable and the budget empirically interpretable.)

    A censored compartment with measured rows receives its reference composition even
    when the assay reported zero; it contributes 0 only when none of its measured genes
    has a positive reference weight.
    Missing source values remain ``NaN``: an unmeasured gene is not evidence of
    measured zero expression.
    A compartment without positive measured biological mass or censored reference
    weight emits ``RuntimeWarning`` and leaves its budget unfilled; the other
    compartments do not absorb it. A partial gene matrix is normalized over its
    supplied rows, not an inferred whole transcriptome. It sums to 1e6 only when
    all three compartments can be filled. To retain whole-matrix values for a
    gene panel, normalize before selecting the panel.
    The public clean-TPM contract is deliberately singular: 16% ribosomal proteins,
    9% other technical RNA, and 75% biological genes. Use separately named helpers
    such as :func:`drop_technical_rna` / :func:`filter_technical_rna` for biology-only
    or technical-drop views, not alternate clean-TPM definitions."""
    validate_nonnegative_expression(values, context="clean_tpm: linear TPM")
    if not exclude_ribosomal_proteins:
        raise ValueError(
            "clean_tpm has one canonical 16/9/75 contract and always censors "
            "ribosomal proteins; use drop_technical_rna(..., "
            "exclude_ribosomal_proteins=False) or filter_technical_rna for "
            "non-clean-TPM biology-only/drop views"
        )
    if (
        ribosomal_protein_fraction != RIBOSOMAL_PROTEIN_FRACTION
        or other_technical_fraction != OTHER_TECHNICAL_FRACTION
    ):
        raise ValueError(
            "clean_tpm fraction knobs are deprecated: clean_tpm always uses the "
            "canonical 16% ribosomal / 9% other-technical / 75% biological budget"
        )
    for name, frac in (
        ("ribosomal_protein_fraction", ribosomal_protein_fraction),
        ("other_technical_fraction", other_technical_fraction),
    ):
        if not 0.0 <= frac < 1.0:
            raise ValueError(f"{name} must be in [0, 1)")
    if ribosomal_protein_fraction + other_technical_fraction >= 1.0:
        raise ValueError(
            "ribosomal_protein_fraction + other_technical_fraction must be < 1 (biology needs a budget)"
        )
    if on_empty_compartment not in {"warn", "record"}:
        raise ValueError("on_empty_compartment must be 'warn' or 'record'")
    if gene_table is None:
        raise ValueError(
            "clean_tpm needs a gene_table with 'Ensembl_Gene_ID' to assign compartments"
        )

    ribosomal, technical = _compartment_masks(
        gene_table, exclude_ribosomal_proteins=exclude_ribosomal_proteins
    )
    rm, tm = ribosomal.to_numpy(), technical.to_numpy()
    bm = ~(rm | tm)
    bio_fraction = 1.0 - ribosomal_protein_fraction - other_technical_fraction

    emit_warning = on_empty_compartment == "warn"
    unfilled: dict[str, tuple[str, ...]] = {}
    clean = values.astype(float).copy()
    gene_ids = _unversioned(gene_table["Ensembl_Gene_ID"])
    for mask, fraction, compartment in (
        (rm, ribosomal_protein_fraction, "ribosomal"),
        (tm, other_technical_fraction, "technical"),
    ):
        clean.loc[mask] = _poly_a_reference_compartment(
            values,
            gene_ids,
            mask,
            fraction,
            compartment,
            emit_warning=emit_warning,
            unfilled_out=unfilled,
        )
    clean.loc[bm] = _scale_clean_compartment(
        values.loc[bm],
        bio_fraction,
        "biological",
        emit_warning=emit_warning,
        unfilled_out=unfilled,
    )
    if unfilled:
        clean.attrs["unfilled_compartments"] = unfilled
    return clean


def drop_technical_rna(
    df: pd.DataFrame, *, exclude_ribosomal_proteins: bool = True
) -> pd.DataFrame:
    """Biology-only view: drop the clean-TPM censored rows (technical RNA, and by
    default ribosomal proteins). Row order preserved."""
    mask = _censored_mask(df, exclude_ribosomal_proteins=exclude_ribosomal_proteins)
    return df.loc[~mask].reset_index(drop=True)


def filter_technical_rna(df: pd.DataFrame) -> pd.DataFrame:
    """Drop the one global technical-RNA set used for every assay.

    This includes mtDNA, NUMT, rRNA, nuclear-retained lncRNA, and the structural
    ncRNAs susceptible to large library-preparation effects. It is a lighter view
    than :func:`drop_technical_rna` because it keeps ribosomal proteins. Row order
    is preserved.
    """
    mask = _unversioned(df["Ensembl_Gene_ID"]).isin(gene_families.technical_rna_gene_ids())
    return df.loc[~mask].reset_index(drop=True)


def housekeeping_reference_profile(
    *,
    panel_ids=None,
    primary_only: bool = True,
) -> pd.DataFrame:
    """Fixed per-gene reference profile for median-of-ratios HK normalization.

    The default profile is the HPA v23-derived, clean-TPM biological housekeeping
    panel. ``reference_tpm`` is the curated per-gene mean TPM from the HPA-stable
    panel table; it is versioned by
    :data:`HOUSEKEEPING_REFERENCE_PROFILE_VERSION`. Callers with custom panels should
    pass an explicit matching reference profile to
    :func:`tpm_to_housekeeping_normalized`.

    Median-of-ratios uses this profile as the denominator for each housekeeping gene:
    ``size_factor(sample) = median(sample_tpm[g] / reference_tpm[g])``. The normalized
    expression values are the original values divided by that sample-level size
    factor.
    """
    profile = gene_families.clean_tpm_biological_housekeeping_genes(primary_only=primary_only)
    if panel_ids is not None:
        wanted = {str(g).split(".")[0] for g in panel_ids}
        profile = profile[_unversioned(profile["Ensembl_Gene_ID"]).isin(wanted)]
    out = profile[["Symbol", "Ensembl_Gene_ID", "mean_tpm"]].copy()
    out = out.rename(columns={"mean_tpm": "reference_tpm"})
    out["reference_source"] = HOUSEKEEPING_REFERENCE_PROFILE_SOURCE
    out["profile_version"] = HOUSEKEEPING_REFERENCE_PROFILE_VERSION
    return out.reset_index(drop=True)


def _housekeeping_reference_map(
    reference_profile,
    *,
    reference_id_col: str,
    reference_value_col: str,
) -> dict[str, float]:
    if reference_profile is None:
        reference_profile = housekeeping_reference_profile()
    if isinstance(reference_profile, pd.Series):
        raw_pairs = list(reference_profile.items())
    elif isinstance(reference_profile, pd.DataFrame):
        if reference_id_col not in reference_profile.columns:
            raise ValueError(f"reference profile needs {reference_id_col!r}")
        if reference_value_col not in reference_profile.columns:
            raise ValueError(f"reference profile needs {reference_value_col!r}")
        raw_pairs = list(
            zip(reference_profile[reference_id_col], reference_profile[reference_value_col])
        )
    else:
        raw_pairs = list(reference_profile.items())

    out: dict[str, float] = {}
    for raw_id, raw_val in raw_pairs:
        gid = gene_ids.unversioned(raw_id)
        if not gid or is_missing(raw_val) or isinstance(raw_val, bool):
            continue
        try:
            fval = float(str(raw_val).strip())
        except ValueError:
            continue
        if not np.isfinite(fval) or fval <= 0.0:
            continue
        prev = out.get(gid)
        if prev is not None and not np.isclose(prev, fval, rtol=1e-9, atol=1e-12):
            raise ValueError(
                f"Conflicting housekeeping reference values for {gid!r}: {prev!r} vs {fval!r}"
            )
        out[gid] = fval
    return out


def normalize_to_housekeeping(
    df: pd.DataFrame,
    value_cols=None,
    *,
    panel_ids=None,
    panel_name: str | None = None,
    pseudocount: float = 0.1,
    method: str = HOUSEKEEPING_NORMALIZATION_METHOD,
    reference_profile=None,
    reference_id_col: str = "Ensembl_Gene_ID",
    reference_value_col: str = "reference_tpm",
    min_panel_detected: int | None = None,
    drop_zero_panel_values: bool = False,
    errors: str = "raise",
) -> pd.DataFrame:
    """Rescale each value column by a housekeeping-derived sample size factor.

    This is the df-only convenience over :func:`tpm_to_housekeeping_normalized`
    (the canonical normalizer, which also returns per-column diagnostics). By default
    both use median-of-ratios against the fixed clean-TPM biological reference profile:
    compute ``sample_tpm[g] / reference_tpm[g]`` for each usable housekeeping gene,
    take the median ratio as the sample size factor, then divide every gene in that
    sample by the factor. A column with no measurable panel gene or no matching
    reference profile becomes NaN rather than silently staying on the input scale.

    ``value_cols`` defaults to every per-sample value column (not just named-TPM
    columns), so a plain ``genes × samples`` frame normalizes as expected.

    Use ``panel_ids`` / ``min_panel_detected`` / ``drop_zero_panel_values`` to apply
    the same panel and reliability policy as the low-level normalizer.

    ``errors="raise"`` (default) raises when any requested value column cannot be put
    on the housekeeping ratio scale. ``errors="nan"`` blanks failed requested value
    columns to ``NaN`` and returns the frame. ``errors="ignore"`` preserves the
    lower-level passthrough behavior for explicit diagnostic/migration callers. Call
    :func:`tpm_to_housekeeping_normalized` directly when the per-column record is
    needed."""
    if errors not in {"raise", "nan", "ignore"}:
        raise ValueError("errors must be 'raise', 'nan', or 'ignore'")
    cols = _value_cols(df, value_cols)
    out, record = tpm_to_housekeeping_normalized(
        df,
        value_cols=cols,
        panel_ids=panel_ids,
        panel_name=panel_name,
        pseudocount=pseudocount,
        method=method,
        reference_profile=reference_profile,
        reference_id_col=reference_id_col,
        reference_value_col=reference_value_col,
        min_panel_detected=min_panel_detected,
        drop_zero_panel_values=drop_zero_panel_values,
    )
    failed = _housekeeping_failed_columns(cols, record)
    if failed and errors == "raise":
        reason = record.get("reason") or "housekeeping normalization was not applied"
        formatted = ", ".join(failed)
        raise ValueError(
            f"housekeeping normalization failed for requested value columns: {formatted}; {reason}"
        )
    if failed and errors == "nan":
        assert out is not None
        out = out.copy()
        for col in failed:
            if col in out.columns:
                out[col] = np.nan
    assert out is not None
    return out


def _housekeeping_failed_columns(value_cols: list[str], record: dict) -> list[str]:
    cols = [str(c) for c in value_cols]
    if not cols:
        return ["<none>"]
    col_records = record.get("columns") or {}
    failed: list[str] = []
    for col in cols:
        info = col_records.get(col)
        denom = info.get("denominator") if info else None
        if not info or denom is None or not np.isfinite(float(denom)) or float(denom) <= 0.0:
            failed.append(col)
    return failed


def log2_transform(df: pd.DataFrame, value_cols=None, *, pseudocount: float = 1.0) -> pd.DataFrame:
    """``log2(x + pseudocount)`` over the value columns."""
    cols = _value_cols(df, value_cols)
    out = df.copy()
    out[cols] = np.log2(df[cols].to_numpy(dtype=float) + pseudocount)
    return out


def log1p_transform(df: pd.DataFrame, value_cols=None) -> pd.DataFrame:
    """``log1p(x)`` over the value columns."""
    cols = _value_cols(df, value_cols)
    out = df.copy()
    out[cols] = np.log1p(df[cols].to_numpy(dtype=float))
    return out


def percentile_rank(df: pd.DataFrame, value_cols=None) -> pd.DataFrame:
    """Within-sample percentile rank (0–100) per gene — each value column ranked
    independently. Pipeline-robust (rank is preserved across quantifiers where
    absolute TPM is not)."""
    cols = _value_cols(df, value_cols)
    out = df.copy()
    out[cols] = df[cols].rank(axis=0, pct=True) * 100.0
    return out


# ---------- TPM-scale rescaling (FPKM->TPM, renormalize to 1e6) ----------

#: Column-name conventions for "an expression value column" — exact scalar TPM/
#: nTPM/FPKM labels, source-style FPKM columns, and entity-first measurement
#: suffixes. Excludes legacy unit-first ``TPM_<entity>`` / ``nTPM_<entity>`` public
#: names and ``_raw`` provenance copies that must never be rescaled.
_VALUE_COL_EXACT = ("TPM", "nTPM", "FPKM")
_VALUE_COL_PREFIXES = ("FPKM_",)
_VALUE_COL_SUFFIXES = (
    "_TPM",
    "_nTPM",
    "_FPKM",
    "_TPM_log1p",
    "_nTPM_log1p",
    "_TPM_clean",
    "_nTPM_clean",
    "_TPM_clean_log1p",
    "_nTPM_clean_log1p",
    "_TPM_hk",
    "_nTPM_hk",
    "_TPM_percentile",
    "_nTPM_percentile",
)
_RAW_VALUE_COL_PREFIXES = ("TPM_raw_", "nTPM_raw_")
_RAW_VALUE_COL_SUFFIXES = ("_TPM_raw", "_nTPM_raw")


def is_expression_value_col(col: object) -> bool:
    """True if ``col`` names an expression value column (TPM/nTPM/FPKM-named),
    excluding the ``_raw`` provenance copies."""
    name = str(col)
    return (
        name in _VALUE_COL_EXACT
        or name.startswith(_VALUE_COL_PREFIXES)
        or name.endswith(_VALUE_COL_SUFFIXES)
    ) and not (name.startswith(_RAW_VALUE_COL_PREFIXES) or name.endswith(_RAW_VALUE_COL_SUFFIXES))


def renormalize_to_million(df: pd.DataFrame, *, value_cols=None) -> tuple[pd.DataFrame, dict]:
    """Rescale each expression column so its finite sum is exactly 1e6 (the TPM
    convention). Drops nothing — a bare utility, e.g. after :func:`clean_tpm` /
    technical-gene removal if you also want the post-filter total pinned at 1e6.

    Returns ``(rescaled_df, stats)`` where ``stats`` records, per column, the input
    sum and applied scale (a column whose sum is ≤ 0 is left untouched, scale 1.0).
    ``value_cols`` defaults to the TPM/nTPM/FPKM-named columns
    (:func:`is_expression_value_col`)."""
    out = df.copy()
    if value_cols is None:
        value_cols = [c for c in out.columns if is_expression_value_col(c)]
    value_cols = [str(c) for c in value_cols if str(c) in out.columns]
    columns: dict[str, dict] = {}
    any_applied = False
    for col in value_cols:
        vals = pd.to_numeric(out[col], errors="coerce")
        arr = vals.to_numpy(dtype=float, na_value=np.nan)
        n_inf = int(np.isinf(arr).sum())
        if n_inf > 0:
            raise ValueError(
                f"renormalize_to_million: column {col!r} contains {n_inf} non-finite "
                "(±inf) value(s); repair or filter non-finite inputs before rescaling."
            )
        col_sum = float(np.nansum(arr))
        if not np.isfinite(col_sum):
            raise ValueError(
                f"renormalize_to_million: column {col!r} sum is non-finite ({col_sum!r})."
            )
        columns[col] = {"input_sum": col_sum}
        if col_sum <= 0:
            columns[col]["scale"] = 1.0
            continue
        scale = 1e6 / col_sum
        scaled = vals * scale
        output_sum = float(np.nansum(scaled.to_numpy(dtype=float, na_value=np.nan)))
        if not np.isfinite(output_sum) or not np.isclose(output_sum, 1e6, rtol=1e-6, atol=1e-6):
            raise ValueError(
                f"renormalize_to_million: column {col!r} post-scale sum verification "
                f"failed (got {output_sum!r}, expected 1e6)."
            )
        out[col] = scaled
        columns[col]["scale"] = scale
        columns[col]["output_sum"] = output_sum
        any_applied = True
    stats = {"applied": any_applied, "columns": columns, "value_cols": value_cols}
    return out, stats


def fpkm_to_tpm(df: pd.DataFrame, *, value_cols=None) -> tuple[pd.DataFrame, dict]:
    """Convert FPKM-scale expression columns to TPM by per-column rescaling:
    ``TPM_i = FPKM_i / sum(FPKM_j) * 1e6`` over finite rows. Mathematically the same
    as :func:`renormalize_to_million` (FPKM and TPM share the same per-sample
    normalization), but a self-documenting entry point for the quantifier→TPM step.
    Returns ``(df, stats)``."""
    return renormalize_to_million(df, value_cols=value_cols)


# ---------- technical-RNA normalization (the comparable biology view) ----------

#: QC groups removed by default in the legacy zero-and-renormalize path — the
#: technical-RNA set. Single source of truth lives in :mod:`oncoref.gene_qc`.
from .gene_qc import TECHNICAL_RNA_GROUPS as _TECHNICAL_RNA_GROUPS  # noqa: E402


def _technical_mask(df, *, label_col, id_col, remove_groups) -> pd.Series:
    """Boolean (row-aligned) for rows whose QC group is in ``remove_groups``,
    classified ENSG-first via :func:`oncoref.gene_qc.classify_gene_qc`."""
    from .gene_qc import classify_gene_qc

    labels = df[label_col].fillna("").astype(str).str.strip()
    if id_col and id_col in df.columns:
        ids = df[id_col].fillna("").astype(str).str.split(".").str[0].str.strip()
        groups = [classify_gene_qc(s, ensembl_id=e).group for s, e in zip(labels, ids)]
    else:
        groups = [classify_gene_qc(s).group for s in labels]
    return pd.Series([g in remove_groups for g in groups], index=df.index, dtype=bool)


def _zero_and_renormalize(out, idx, value_cols, removable, records) -> bool:
    """Zero the removable rows in ``value_cols`` over positional rows ``idx`` and
    rescale the kept rows so each column's total mass is preserved. Assumes ``out``
    has a unique RangeIndex; mutates ``out`` in place; records per-column stats;
    returns whether anything was applied."""
    idx = list(idx)
    grp_removable = removable.iloc[idx]
    applied = False
    for col in value_cols:
        vals = pd.to_numeric(out.iloc[idx][col], errors="coerce")
        arr = vals.to_numpy(dtype=float, na_value=np.nan)
        n_inf = int(np.isinf(arr).sum())
        if n_inf > 0:
            raise ValueError(
                f"normalize_expression: column {col!r} contains {n_inf} non-finite "
                "(±inf) value(s); repair or filter non-finite inputs before normalization."
            )
        valid = vals.notna()
        removable_valid = grp_removable & valid
        raw_sum = float(np.nansum(arr))
        removed = float(np.nansum(arr[removable_valid.to_numpy()]))
        remaining = raw_sum - removed
        records[col] = {
            "input_sum": raw_sum,
            "removed_tpm": removed,
            "removed_fraction": removed / raw_sum if raw_sum > 0 else 0.0,
            "removed_gene_count": int(grp_removable.sum()),
            "renormalization_factor": (
                raw_sum / remaining if raw_sum > 0 and remaining > 0 else 1.0
            ),
        }
        if raw_sum <= 0 or removed <= 0:
            continue
        if not pd.api.types.is_float_dtype(out[col].dtype):
            out[col] = pd.to_numeric(out[col], errors="coerce").astype(float)
        remove_idx = removable_valid[removable_valid].index.tolist()
        out.loc[remove_idx, col] = 0.0
        if remaining <= 0:
            applied = True
            continue
        keep_valid = (~grp_removable) & valid
        keep_idx = keep_valid[keep_valid].index.tolist()
        out.loc[keep_idx, col] = vals.loc[keep_idx] * (raw_sum / remaining)
        applied = True
    return applied


def normalize_expression(
    df,
    *,
    label_col: str = "Symbol",
    id_col: str | None = "Ensembl_Gene_ID",
    value_cols=None,
    group_cols=None,
    censored_fill: str = "zero",
    ribosomal_protein_fraction: float = RIBOSOMAL_PROTEIN_FRACTION,
    other_technical_fraction: float = OTHER_TECHNICAL_FRACTION,
    exclude_ribosomal_proteins: bool = True,
    remove_groups=_TECHNICAL_RNA_GROUPS,
) -> tuple[pd.DataFrame | None, dict]:
    """Censor technical-RNA features and rescale each column's mass — the comparable
    biology view used after QC. Returns ``(normalized_df, stats)``.

    ``censored_fill``:
      - ``"zero"`` (default, legacy) — zero the technical-RNA rows
        (:func:`oncoref.gene_qc.classify_gene_qc` group in ``remove_groups``:
        mtDNA / NUMT-like / rRNA-like / polyA-bias lncRNA) and rescale the kept rows
        so each column's **original total** is preserved. With ``group_cols``,
        normalizes within each group independently (e.g. per cohort in a long table).
      - any other value — apply the canonical :func:`clean_tpm` 16/9/75 transform
        over the value columns instead (the basis the packaged references ship on).
        When ``group_cols`` is provided, applies :func:`clean_tpm` independently
        within each group. Historical budget knobs remain in the signature only to
        reject noncanonical transition uses; they do not define alternate clean-TPM modes.

    Classification is ENSG-first when ``id_col`` is present, else symbol-only.
    Preserves the input row order and original DataFrame index (including repeated labels).
    """
    if df is None:
        return None, {"applied": False, "reason": "no table", "columns": {}}
    if label_col not in df.columns:
        return df.copy(), {"applied": False, "reason": f"label column {label_col!r} not present"}
    orig_index = df.index
    out = df.reset_index(drop=True).copy()
    if value_cols is None:
        value_cols = [c for c in out.columns if is_expression_value_col(c)]
    value_cols = [str(c) for c in value_cols if str(c) in out.columns]
    if not value_cols:
        out.index = orig_index
        return out, {"applied": False, "reason": "no expression value columns", "columns": {}}

    if censored_fill != "zero":
        gene_table = pd.DataFrame(
            {
                "Ensembl_Gene_ID": out[id_col] if id_col and id_col in out.columns else "",
                "Symbol": out[label_col],
            }
        )
        if group_cols is None:
            clean = clean_tpm(
                out[value_cols],
                gene_table=gene_table,
                exclude_ribosomal_proteins=exclude_ribosomal_proteins,
                ribosomal_protein_fraction=ribosomal_protein_fraction,
                other_technical_fraction=other_technical_fraction,
            )
            out[value_cols] = clean
            group_keys_applied: list[str] = []
        else:
            raw_group_cols = [group_cols] if isinstance(group_cols, str) else list(group_cols)
            valid_group_cols = [str(c) for c in raw_group_cols if str(c) in out.columns]
            if not valid_group_cols:
                out.index = orig_index
                return out, {
                    "applied": False,
                    "reason": "missing grouping columns",
                    "columns": {},
                }
            if out.empty:
                clean = clean_tpm(
                    out[value_cols],
                    gene_table=gene_table,
                    exclude_ribosomal_proteins=exclude_ribosomal_proteins,
                    ribosomal_protein_fraction=ribosomal_protein_fraction,
                    other_technical_fraction=other_technical_fraction,
                )
                out[value_cols] = clean
                group_keys_applied = []
            else:
                cleaned = pd.DataFrame(index=out.index, columns=value_cols, dtype=float)
                group_keys_applied = []
                for key, idx in out.groupby(
                    valid_group_cols, dropna=False, sort=False, observed=True
                ).groups.items():
                    pos = list(idx)
                    sub_vals = out.iloc[pos][value_cols].reset_index(drop=True)
                    sub_genes = gene_table.iloc[pos].reset_index(drop=True)
                    sub_clean = clean_tpm(
                        sub_vals,
                        gene_table=sub_genes,
                        exclude_ribosomal_proteins=exclude_ribosomal_proteins,
                        ribosomal_protein_fraction=ribosomal_protein_fraction,
                        other_technical_fraction=other_technical_fraction,
                    )
                    cleaned.iloc[pos] = sub_clean.to_numpy(dtype=float)
                    key_label = "|".join(
                        str(p) for p in (key if isinstance(key, tuple) else (key,))
                    )
                    group_keys_applied.append(key_label)
                out[value_cols] = cleaned
        out.index = orig_index
        # Stamp the *applied* compartment budgets into the metadata (#446-analog) so a
        # consumer reads the values actually used, surviving future re-calibration.
        stats = {
            "applied": True,
            "reason": "clean_tpm (multi-compartment)",
            "mode": censored_fill,
            "ribosomal_protein_fraction": ribosomal_protein_fraction,
            "other_technical_fraction": other_technical_fraction,
            "biological_fraction": 1.0 - ribosomal_protein_fraction - other_technical_fraction,
            "exclude_ribosomal_proteins": bool(exclude_ribosomal_proteins),
        }
        if group_cols is not None:
            stats["groups"] = group_keys_applied
        return out, stats

    removable = _technical_mask(
        out, label_col=label_col, id_col=id_col, remove_groups={str(g) for g in remove_groups}
    )
    column_records: dict = {}
    group_records: dict = {}
    if group_cols is None:
        applied = _zero_and_renormalize(out, out.index, value_cols, removable, column_records)
    else:
        raw_group_cols = [group_cols] if isinstance(group_cols, str) else list(group_cols)
        valid_group_cols = [str(c) for c in raw_group_cols if str(c) in out.columns]
        if not valid_group_cols:
            out.index = orig_index
            return out, {"applied": False, "reason": "missing grouping columns", "columns": {}}
        applied = False
        for key, idx in out.groupby(
            valid_group_cols, dropna=False, sort=False, observed=True
        ).groups.items():
            key_label = "|".join(str(p) for p in (key if isinstance(key, tuple) else (key,)))
            group_records[key_label] = {}
            applied = (
                _zero_and_renormalize(out, idx, value_cols, removable, group_records[key_label])
                or applied
            )
    out.index = orig_index
    return out, {
        "applied": applied,
        "reason": "technical RNA zeroed and remaining expression renormalized"
        if applied
        else "no removable technical burden",
        "columns": column_records,
        "groups": group_records,
        "value_cols": value_cols,
        "removed_technical_gene_count": int(removable.sum()),
    }


def normalize_technical_rna_columns(
    df,
    *,
    label_col: str = "Symbol",
    value_cols=None,
    censored_fill: str = "zero",
    other_technical_fraction: float = OTHER_TECHNICAL_FRACTION,
) -> tuple[pd.DataFrame | None, dict]:
    """Technical-RNA normalization over a wide gene×sample frame — thin wrapper on
    :func:`normalize_expression` (no grouping, no noncoding removal)."""
    return normalize_expression(
        df,
        label_col=label_col,
        value_cols=value_cols,
        censored_fill=censored_fill,
        other_technical_fraction=other_technical_fraction,
    )


def normalize_technical_rna_long_table(
    df,
    *,
    label_col: str = "symbol",
    group_cols=("cancer_code", "subtype"),
    value_cols=("tumor_tpm_median", "tumor_tpm_q1", "tumor_tpm_q3"),
    censored_fill: str = "zero",
    other_technical_fraction: float = OTHER_TECHNICAL_FRACTION,
) -> tuple[pd.DataFrame | None, dict]:
    """Technical-RNA normalization applied **within each long-table cohort group** —
    thin wrapper on :func:`normalize_expression` with ``group_cols``."""
    return normalize_expression(
        df,
        label_col=label_col,
        group_cols=group_cols,
        value_cols=value_cols,
        censored_fill=censored_fill,
        other_technical_fraction=other_technical_fraction,
    )


def tpm_to_housekeeping_normalized(
    df,
    *,
    label_col: str = "Symbol",
    id_col: str | None = "Ensembl_Gene_ID",
    value_cols=None,
    panel_ids=None,
    panel_name: str | None = None,
    pseudocount: float = 0.1,
    method: str = HOUSEKEEPING_NORMALIZATION_METHOD,
    reference_profile=None,
    reference_id_col: str = "Ensembl_Gene_ID",
    reference_value_col: str = "reference_tpm",
    min_panel_detected: int | None = None,
    drop_zero_panel_values: bool = False,
    warn_on_unreliable: bool = False,
) -> tuple[pd.DataFrame | None, dict]:
    """Divide each expression column by a housekeeping-panel size factor.

    The single, canonical housekeeping normalizer — the method behind
    ``per_sample_expression(normalize="tpm_clean_hk")`` and the df-only convenience
    :func:`normalize_to_housekeeping`. The default method is ``"median_of_ratios"``:
    for each column, compute ``sample_tpm[g] / reference_tpm[g]`` over the usable
    housekeeping genes, take the median ratio as that sample's size factor, and divide
    all genes in the sample by the factor. The default reference profile is the HPA
    v23-derived clean-TPM biological housekeeping profile from
    :func:`housekeeping_reference_profile`.

    ``method="legacy_geomean"`` preserves the old geNorm-style denominator for
    explicit audits of historical outputs. It is intentionally named as a legacy path;
    new callers should use median-of-ratios, log1p clean TPM, or percentile ranks.

    With ``method="median_of_ratios"``, ``panel_ids`` defaults to the ids present in
    the reference profile. With ``method="legacy_geomean"``, it defaults to oncoref's
    legacy qPCR/reference housekeeping gene set
    (:func:`oncoref.gene_families.housekeeping_gene_ids`), matched by Ensembl id.
    Because HK-normalized values are ratios to this panel, numerical thresholds are
    panel-dependent; prefer clean TPM, log1p(clean TPM), or percentile-rank clean TPM
    when the analysis needs an absolute, compressed, or rank-only expression space.
    ``value_cols`` defaults to the **named-TPM** columns (:func:`is_expression_value_col`)
    — for a plain ``genes × samples`` frame whose columns aren't ``*_TPM``, pass them
    explicitly or use :func:`normalize_to_housekeeping` (which defaults to all sample
    columns). Returns ``(normalized_df, stats)`` with per-column denominator + panel
    coverage; a column with no measurable panel gene is blanked to NaN (never left on
    the input scale beside normalized siblings).

    For source matrices where literal zeros may represent sample/source sparsity rather
    than credible absence, callers can set ``drop_zero_panel_values=True`` and require a
    minimum number of nonzero panel genes via ``min_panel_detected``. Columns that fail
    that reliability gate are blanked to NaN and optionally warn."""
    if method not in {"median_of_ratios", "legacy_geomean"}:
        raise ValueError("method must be 'median_of_ratios' or 'legacy_geomean'")
    if df is None:
        return None, {"applied": False, "reason": "no table", "columns": {}}
    out = df.copy()
    if value_cols is None:
        value_cols = [c for c in out.columns if is_expression_value_col(c)]
    value_cols = [str(c) for c in value_cols if str(c) in out.columns]
    if not value_cols:
        return out, {"applied": False, "reason": "no expression value columns", "columns": {}}

    reference_map: dict[str, float] = {}
    if method == "median_of_ratios":
        reference_map = _housekeeping_reference_map(
            reference_profile,
            reference_id_col=reference_id_col,
            reference_value_col=reference_value_col,
        )
    if panel_ids is None and method == "median_of_ratios":
        panel = set(reference_map)
        panel_name = panel_name or "clean_tpm_biological_housekeeping"
    elif panel_ids is None:
        panel = set(gene_families.housekeeping_gene_ids())
        panel_name = panel_name or "legacy_qpcr_housekeeping"
    else:
        panel = set(panel_ids)
        panel_name = panel_name or "custom"
    if not (id_col and id_col in out.columns):
        return out, {
            "applied": False,
            "reason": "no id column for housekeeping panel",
            "panel": panel_name,
            "columns": {},
        }
    row_ids = _unversioned(out[id_col])
    panel_unversioned = {gene_ids.unversioned(g) for g in panel} - {""}
    if method == "median_of_ratios":
        panel_unversioned &= set(reference_map)
    panel_rows = row_ids.isin(panel_unversioned)
    panel_row_ids = row_ids.loc[panel_rows]
    n_panel = int(panel_row_ids.nunique())
    if n_panel == 0:
        return out, {
            "applied": False,
            "reason": "no housekeeping panel genes present with reference profile"
            if method == "median_of_ratios"
            else "no housekeeping panel genes present",
            "panel": panel_name,
            "method": method,
            "columns": {},
        }

    columns: dict = {}
    applied = False
    for col in value_cols:
        col_numeric = pd.to_numeric(out[col], errors="coerce")
        col_arr = col_numeric.to_numpy(dtype=float, na_value=np.nan)
        n_inf = int(np.isinf(col_arr).sum())
        if n_inf > 0:
            raise ValueError(
                f"tpm_to_housekeeping_normalized: column {col!r} contains {n_inf} non-finite "
                "(±inf) value(s); repair or filter non-finite inputs before normalization."
            )
        # Resolve repeated sample rows per distinct normalized panel gene ID so one
        # repeated gene cannot inflate n_detected or receive extra weight in the median.
        distinct_vals: dict[str, float] = {}
        for gid, val in zip(panel_row_ids.tolist(), col_numeric.loc[panel_rows].tolist()):
            if pd.isna(val):
                continue
            fval = float(val)
            prev = distinct_vals.get(gid)
            if prev is not None and not np.isclose(prev, fval, rtol=1e-9, atol=1e-12):
                raise ValueError(
                    f"tpm_to_housekeeping_normalized: conflicting duplicate sample measurements "
                    f"for housekeeping gene {gid!r} in column {col!r}: {prev!r} vs {fval!r}"
                )
            distinct_vals[gid] = fval
        if method == "median_of_ratios":
            distinct_vals = {
                gid: fval
                for gid, fval in distinct_vals.items()
                if gid in reference_map
                and np.isfinite(reference_map[gid])
                and reference_map[gid] > 0
            }
        vals = pd.Series(distinct_vals, dtype=float)
        refs = (
            pd.Series({gid: reference_map[gid] for gid in distinct_vals}, dtype=float)
            if method == "median_of_ratios"
            else None
        )
        detected = vals[vals > 0]
        denominator_mask = vals > 0 if drop_zero_panel_values else pd.Series(True, index=vals.index)
        denominator_vals = vals[denominator_mask]
        denominator_refs = refs[denominator_mask] if refs is not None else None
        n_detected = len(detected)
        n_zero = int((vals == 0).sum())
        reliable = min_panel_detected is None or n_detected >= int(min_panel_detected)
        if not reliable or len(denominator_vals) == 0:
            denom = 0.0
        elif method == "median_of_ratios" and denominator_refs is not None:
            ratios = denominator_vals.to_numpy(dtype=float) / denominator_refs.to_numpy(dtype=float)
            ratios = ratios[np.isfinite(ratios)]
            denom = float(np.median(ratios)) if len(ratios) else 0.0
        else:
            shifted = denominator_vals.to_numpy(dtype=float) + pseudocount
            if (shifted <= 0).any():
                denom = 0.0
            else:
                denom = float(np.exp(np.log(shifted).mean()))
        if not np.isfinite(denom) or denom <= 0:
            denom = 0.0
        reason = (
            "divided by housekeeping median-of-ratios size factor"
            if denom > 0 and method == "median_of_ratios"
            else "divided by legacy housekeeping geometric mean"
            if denom > 0
            else (
                f"only {n_detected} nonzero housekeeping panel genes"
                if not reliable
                else "panel denominator <= 0"
            )
        )
        columns[col] = {
            "denominator": denom,
            "method": method,
            "panel_genes_present": n_panel,
            "panel_genes_measured": len(vals),
            "panel_genes_detected": n_detected,
            "panel_genes_zero": n_zero,
            "min_panel_detected": min_panel_detected,
            "drop_zero_panel_values": bool(drop_zero_panel_values),
            "reference_profile_version": HOUSEKEEPING_REFERENCE_PROFILE_VERSION
            if method == "median_of_ratios"
            else "",
            "reference_profile_source": HOUSEKEEPING_REFERENCE_PROFILE_SOURCE
            if method == "median_of_ratios"
            else "",
            "reason": reason,
        }
        if np.isfinite(denom) and denom > 0:
            out[col] = col_numeric / denom
            applied = True
        else:
            # No measurable panel genes in this column -> it can't be put on the
            # ratio-to-baseline scale. Blank it to NaN rather than silently leaving
            # it on the raw-TPM scale alongside normalized siblings (the scale-mixing
            # trap).
            out[col] = np.nan
            if warn_on_unreliable and not reliable:
                warnings.warn(
                    f"{col}: housekeeping normalization skipped; only {n_detected} "
                    f"nonzero genes in {panel_name} panel (minimum {min_panel_detected})",
                    RuntimeWarning,
                    stacklevel=2,
                )
    return out, {
        "applied": applied,
        "reason": "divided by housekeeping median-of-ratios size factor"
        if applied and method == "median_of_ratios"
        else "divided by legacy housekeeping geometric mean"
        if applied
        else "panel denominator <= 0",
        "panel": panel_name,
        "method": method,
        "reference_profile_version": HOUSEKEEPING_REFERENCE_PROFILE_VERSION
        if method == "median_of_ratios"
        else "",
        "reference_profile_source": HOUSEKEEPING_REFERENCE_PROFILE_SOURCE
        if method == "median_of_ratios"
        else "",
        "columns": columns,
        "value_cols": value_cols,
        "panel_genes_present": n_panel,
    }
