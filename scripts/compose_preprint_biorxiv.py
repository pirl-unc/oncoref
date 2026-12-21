#!/usr/bin/env python3
# Licensed under the Apache License, Version 2.0.
"""BioRxiv-style composite main figure generator and manuscript renderer for OncoRef."""

from __future__ import annotations

import contextlib
import json
import re
from dataclasses import dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image
from scipy.stats import rankdata, spearmanr

from oncoref import canine, human, ici_response, mouse, target_selection, tmb
from oncoref import version as oncoref_version


def _fmt_ratio(v: float) -> str:
    """Format somatic proxy breach ratios with uniform half-up precision."""
    if v <= 0:
        return "0×"
    if v >= 100:
        return f"{int(v + 0.5):,}×"
    if v >= 10:
        return f"{int(v * 10 + 0.5) / 10:.1f}×"
    if v >= 0.1:
        return f"{int(v * 100 + 0.5) / 100:.2f}×"
    return f"{int(v * 1000 + 0.5) / 1000:.3f}×"


MIN_ICI_PATIENTS = 20
BOOTSTRAP_RESAMPLES = 2_000


@dataclass(frozen=True, slots=True)
class RankAssociation:
    """Spearman estimate and paired bootstrap interval across cancer types."""

    n: int
    rho: float
    low: float
    high: float

    @property
    def interval(self) -> str:
        return f"{self.low:.2f} to {self.high:.2f}".replace("-", "−")

    def __str__(self) -> str:
        return f"ρ = {self.rho:.3f}, 95% CI {self.interval}, n = {self.n}"


def rank_association(rows: pd.DataFrame, feature: str, outcome: str) -> RankAssociation:
    """Resample paired cancer types, recomputing tied ranks within every draw."""
    pairs = rows[[feature, outcome]].to_numpy(dtype=float)
    if (
        len(rows) < 2
        or not np.isfinite(pairs).all()
        or (feature == "tmb" and (pairs[:, 0] <= 0).any())
        or rows["cancer_code"].duplicated().any()
        or rows[["cancer_code", "lineage"]].isna().any().any()
    ):
        raise ValueError(f"Invalid or duplicate cancer types in the {outcome} panel")
    rng = np.random.default_rng(42)
    draws = rng.integers(len(pairs), size=(BOOTSTRAP_RESAMPLES, len(pairs)))
    ranks = rankdata(pairs[draws], axis=1)
    ranks -= ranks.mean(axis=1, keepdims=True)
    norms = np.linalg.norm(ranks, axis=1)
    if (norms == 0).any():
        raise ValueError(f"Undefined bootstrap correlation for {outcome}")
    x, y = (ranks / norms[:, None, :]).transpose(2, 0, 1)
    low, high = np.quantile((x * y).sum(axis=1), [0.025, 0.975])
    return RankAssociation(len(rows), float(spearmanr(*pairs.T).statistic), low, high)


def checkpoint_inputs(data_dir: Path) -> pd.DataFrame:
    """Reconcile the saved pairs against exact-code TMB and response sources."""
    a = pd.read_csv(data_dir / "preprint-fig5a-tmb-ici.csv")
    b = pd.read_csv(data_dir / "preprint-fig5b-cta-tmb.csv")
    if not (a.n_patients.gt(0) & a.n_patients.mod(1).eq(0)).all():
        raise ValueError("Each ICI response needs a positive integer patient denominator")
    if not b.cta_coverage_p90.between(0, 100).all():
        raise ValueError("Invalid p90 coverage")
    rows = a.merge(b, how="outer", on=["cancer_code", "lineage", "tmb"], validate="one_to_one")
    if rows.cancer_code.duplicated().any() or rows[["cancer_code", "lineage"]].isna().any().any():
        raise ValueError("Conflicting or duplicate Figure S1 cancer types")
    evidence = ici_response.ici_response_estimates_df()
    primary_orr = evidence.loc[evidence.metric.eq("ORR") & evidence.role.eq("primary")]
    sources = []
    for row in rows.itertuples():
        code = row.cancer_code
        record = tmb.cancer_tmb_record(code, inherit=False)
        if (
            not record
            or record["resolved_cancer_code"] != code
            or record["tmb_mut_mb"] != row.tmb
            or not record["tmb_assay"]
        ):
            raise ValueError(f"Figure S1 TMB source mismatch for {code}")
        source = {
            key: record[key]
            for key in (
                "tmb_statistic",
                "tmb_assay",
                "estimate_type",
                "source_scope",
                "source_review_status",
                "reference",
                "source_locator",
                "n_samples",
            )
        }
        if pd.notna(row.n_patients):
            response = ici_response.best_available_ici_response_record(code, inherit=False)
            if not response or response["resolved_cancer_code"] != code:
                raise ValueError(f"Figure S1 ORR source mismatch for {code}")
            candidates = primary_orr.loc[primary_orr.cancer_code.eq(code)]
            if response["source_scope"] == "pending_endpoint_verification":
                # The frozen sensitivity analysis retained candidate estimates
                # that are now withheld from representative clinical lookups.
                candidates = candidates.loc[
                    candidates.ref.eq(response["pmid_doi"])
                    & candidates.source_locator_status.eq("source_section")
                ]
            else:
                if (
                    response["orr_pct"] != row.ici_orr
                    or not response["response_value_matches_anchor"]
                ):
                    raise ValueError(f"Figure S1 ORR source mismatch for {code}")
                candidates = candidates.loc[
                    candidates.estimate_id.eq(response["source_estimate_id"])
                ]
            if len(candidates) != 1:
                raise ValueError(f"Figure S1 ORR source mismatch for {code}")
            endpoint = candidates.iloc[0]
            if (
                endpoint.value != row.ici_orr
                or endpoint.metric_n != row.n_patients
                or (endpoint.regimen == "PD-1") != pd.notna(row.strict_apd1_orr)
                or (pd.notna(row.strict_apd1_orr) and row.strict_apd1_orr != row.ici_orr)
            ):
                raise ValueError(f"Figure S1 ORR source mismatch for {code}")
            source.update(
                regimen=endpoint.regimen,
                response_id=endpoint.estimate_id,
                response_ref=endpoint.ref,
                response_population=endpoint.setting,
                response_locator=endpoint.source_locator,
                response_status=endpoint.source_locator_status,
            )
        sources.append(source)
    rows = rows.join(pd.DataFrame(sources))
    rows["checked_median"] = rows.tmb_statistic.eq("median") & rows.source_review_status.eq(
        "source_checked"
    )
    rows["panel_a"] = (
        rows.checked_median
        & rows.n_patients.ge(MIN_ICI_PATIENTS)
        & rows.response_status.eq("verified")
    )
    rows["panel_b"] = rows.checked_median & rows.cta_coverage_p90.notna()
    rows["panel_c"] = rows.panel_a & rows.panel_b
    return rows


def checkpoint_estimates(rows: pd.DataFrame) -> dict[tuple[str, str, str], RankAssociation]:
    """Use one pair of cancer-type sets for all primary, matched and sensitivity estimates."""
    a = rows.n_patients.ge(MIN_ICI_PATIENTS)
    b = rows.cta_coverage_p90.notna()
    median = rows.tmb_statistic.eq("median")
    verified = rows.response_status.eq("verified")
    sets = {
        "primary": rows.panel_a,
        "include_pending_orr": a & rows.checked_median,
        "include_proxy_medians": a & median & verified,
        "all_medians_including_pending_orr": a & median,
        "include_small_series": rows.checked_median & verified,
        "all_statistics_and_pending_orr": a,
        "all_pairs": rows.ici_orr.notna(),
    }
    estimates = {
        (name, "tmb", "ici_orr"): rank_association(rows[mask], "tmb", "ici_orr")
        for name, mask in sets.items()
    }
    for name, mask in (
        ("primary", rows.panel_b),
        ("include_proxy_medians", b & median),
        ("all_pairs", b),
    ):
        estimates[name, "tmb", "cta_coverage_p90"] = rank_association(
            rows[mask], "tmb", "cta_coverage_p90"
        )
    for outcome in ("strict_apd1_orr", "ici_orr"):
        matched = rows[rows.panel_c & rows[outcome].notna()]
        for feature in ("tmb", "cta_coverage_p90"):
            estimates["matched", feature, outcome] = rank_association(matched, feature, outcome)
    return estimates


def checkpoint_tables(data_dir: Path) -> dict[str, str]:
    """Return the membership ledger and all estimates, including those omitted from the plots."""
    rows = checkpoint_inputs(data_dir)
    results = [
        {
            "analysis": name,
            "feature": feature,
            "outcome": outcome,
            "n": r.n,
            "rho": r.rho,
            "low": r.low,
            "high": r.high,
        }
        for (name, feature, outcome), r in checkpoint_estimates(rows).items()
    ]
    return {
        "checkpoint-sources.csv": rows.to_csv(index=False),
        "checkpoint-estimates.csv": pd.DataFrame(results).to_csv(index=False, float_format="%.8f"),
    }


def tmb_limits(rows: pd.DataFrame) -> tuple[float, float]:
    """Pad both ends of the log axis so even extreme observations are visible."""
    return rows["tmb"].min() / 1.5, rows["tmb"].max() * 1.5


def _render_preprint_fig4_and_fig5_panels(fig_dir: Path) -> None:
    """Render legible, publication-sized preprint panels for Figures S3a–b and S1a–c."""
    data_dir = fig_dir.parent / "data"
    f4_csv = data_dir / "preprint-fig4-us-burden.csv"
    rows = checkpoint_inputs(data_dir)

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )

    # Figures S3a and S3b show the top 20 CTAs.
    if f4_csv.is_file():
        df4 = pd.read_csv(f4_csv)
        bmax = max(int(df4["breadth"].max()), 1)
        cmap = matplotlib.colormaps["viridis"]
        norm = matplotlib.colors.Normalize(vmin=1, vmax=bmax)

        cat_pretty = {
            "uterus_endometrium": "endometrial",
            "head_and_neck": "head & neck",
            "non_hodgkin_lymphoma": "NHL",
            "soft_tissue": "sarcoma",
        }

        def _short_cats(raw: object) -> str:
            s = str(raw or "").strip()
            if not s or s == "nan":
                return ""
            parts = [p.strip() for p in s.split(",") if p.strip()]
            clean = [cat_pretty.get(p, p.replace("_", " ")) for p in parts]
            if len(clean) <= 2:
                return ", ".join(clean)
            base = clean[:2]
            extra = len(clean) - 2
            if parts[-1].startswith("+"):
                with contextlib.suppress(ValueError):
                    extra = int(parts[-1].split()[0].lstrip("+")) + (len(parts) - 3)
            return f"{', '.join(base)}, +{extra}"

        for mkey, stem, blabel, title_lbl in (
            (
                "us_mortality",
                "fig13-cta-addressable-us-mortality",
                "Mortality-weighted RNA coverage (%)",
                "CTA RNA coverage by US cancer mortality (≥p90)",
            ),
            (
                "us_incidence",
                "fig14-cta-addressable-us-incidence",
                "Incidence-weighted RNA coverage (%)",
                "CTA RNA coverage by US cancer incidence (≥p90)",
            ),
        ):
            sub = df4[df4["metric"].eq(mkey)].head(20).iloc[::-1].copy()
            union_val = float(sub["union_pct"].iloc[0])
            fig, ax = plt.subplots(figsize=(6.4, 6.2), facecolor="white")
            y = np.arange(len(sub))
            cols = [cmap(norm(int(b))) for b in sub["breadth"]]
            ax.barh(y, sub["addressable"], color=cols, height=0.72, edgecolor="#1e293b", lw=0.35)
            for yi, val, lab in zip(y, sub["addressable"], sub["label"]):
                short = _short_cats(lab)
                ax.text(
                    float(val) + 0.45,
                    yi,
                    f"{float(val):.1f}%  {short}" if yi >= len(sub) - 5 else f"{float(val):.1f}%",
                    va="center",
                    fontsize=7.6 if yi >= len(sub) - 5 else 7.3,
                    color="#1e293b" if yi >= len(sub) - 5 else "#475569",
                    fontweight="bold" if yi >= len(sub) - 2 else "normal",
                )
            uy = len(sub) + 0.85
            ax.barh(uy, union_val, color="#d97706", edgecolor="#0f172a", lw=0.8, height=0.86)
            ax.text(
                union_val + 0.6,
                uy,
                f"All 335 CTAs ({union_val:.1f}%)",
                va="center",
                fontsize=8.6,
                fontweight="bold",
                color="#92400e",
            )
            ax.set_yticks([*y, uy])
            ax.set_yticklabels(
                [*sub["clean_symbol"].astype(str).tolist(), "All CTAs"],
                fontsize=8.6,
                fontweight="bold",
            )
            ax.set_xlim(0, max(union_val * 1.38, 48.0))
            ax.set_xlabel(blabel, fontsize=9.0)
            ax.set_title(title_lbl, loc="left", fontsize=10.0, fontweight="bold", pad=8)
            ax.grid(axis="x", linestyle=":", alpha=0.38)
            sm = matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap)
            sm.set_array([])
            cb = fig.colorbar(sm, ax=ax, shrink=0.45, pad=0.02, aspect=18)
            cb.set_label("# cancer categories", fontsize=7.8)
            cb.ax.tick_params(labelsize=7.5)
            fig.tight_layout()
            _save_composite(fig, fig_dir, stem)

    # Figure S1 uses a common palette and a separate key for each scatterplot.
    lin_palette = {
        "Epithelial": "#2563eb",
        "Sarcoma": "#d97706",
        "Embryonal": "#059669",
        "Heme": "#dc2626",
        "Neuroendocrine": "#db2777",
        "CNS": "#7c3aed",
        "Melanoma": "#0891b2",
        "Germ cell": "#65a30d",
    }

    def render_ici_response() -> None:
        df5a = rows[rows.panel_a]
        r5a = rank_association(df5a, "tmb", "ici_orr")
        fig, ax = plt.subplots(figsize=(5.9, 5.0), facecolor="white")
        for lin_grp, gdf in df5a.groupby("lineage"):
            ax.scatter(
                gdf["tmb"],
                gdf["ici_orr"],
                s=46,
                alpha=0.86,
                color=lin_palette[str(lin_grp)],
                edgecolors="#0f172a",
                lw=0.45,
                label=str(lin_grp),
            )
        # Display the log-linear trend only within the observed TMB range.
        lx = np.log10(df5a["tmb"].to_numpy())
        ly = df5a["ici_orr"].to_numpy()
        coef = np.polyfit(lx, ly, 1)
        xs_fit = np.logspace(np.log10(df5a["tmb"].min()), np.log10(df5a["tmb"].max()), 100)
        ys_fit = coef[0] * np.log10(xs_fit) + coef[1]
        ax.plot(xs_fit, ys_fit, color="#1e293b", ls="--", lw=1.2, alpha=0.75)

        callouts_5a = {
            "SKCM": (-6, 5),
            "CSCC": (-6, 6),
            "MCC": (-6, -6),
            "CRC_MSI": (-6, 5),
            "UCEC_MSI": (-6, -8),
            "LUSC": (6, 4),
            "LUAD": (6, -6),
            "BLCA": (5, 9),
            "KIRC": (-6, 6),
            "OV": (10, 9),
            "PRAD": (6, -6),
            "PAAD": (6, 5),
            "SCLC": (6, -6),
        }
        for r in df5a.itertuples(index=False):
            code = str(r.cancer_code)
            if code in callouts_5a:
                dx, dy = callouts_5a[code]
                ha = "left" if dx >= 0 else "right"
                ax.annotate(
                    code,
                    (float(r.tmb), float(r.ici_orr)),
                    xytext=(dx, dy),
                    textcoords="offset points",
                    fontsize=7.3,
                    fontweight="bold",
                    color="#0f172a",
                    ha=ha,
                    va="center",
                    arrowprops={"arrowstyle": "-", "lw": 0.45, "color": "#94a3b8"},
                )
        ax.set_xscale("log")
        ax.set_xlim(*tmb_limits(df5a))
        ax.set_ylim(-3, max(72, df5a["ici_orr"].max() + 5))
        ax.set_xlabel("Median TMB (mutations / Mb, log scale)", fontsize=9.0)
        ax.set_ylabel("Selected ICI response rate (%)", fontsize=9.0)
        ax.set_title(
            f"TMB vs. ICI response (≥{MIN_ICI_PATIENTS} patients per type)\nSpearman {r5a}",
            loc="left",
            fontsize=9.3,
            fontweight="bold",
            pad=9,
        )
        ax.grid(True, linestyle=":", alpha=0.35)
        ax.legend(
            loc="upper center",
            bbox_to_anchor=(0.5, -0.145),
            ncol=4,
            fontsize=7.8,
            columnspacing=1.0,
            handletextpad=0.3,
            frameon=False,
        )
        fig.tight_layout()
        _save_composite(fig, fig_dir, "fig16-tmb-vs-ici-recapitulation")

    def render_cta_coverage() -> None:
        df5b = rows[rows.panel_b]
        r5b = rank_association(df5b, "tmb", "cta_coverage_p90")
        xmin, xmax = tmb_limits(df5b)
        fig, ax = plt.subplots(figsize=(5.9, 5.0), facecolor="white")
        # Highlight upper-left high-CTA, low-TMB quadrant
        ax.axvspan(xmin, 3.0, ymin=43.0 / 111.0, ymax=1.0, color="#ecfdf5", alpha=0.85, zorder=0)
        ax.axvline(3.0, color="#0f766e", ls=":", lw=1.0, alpha=0.7)
        ax.axhline(40.0, color="#0f766e", ls=":", lw=1.0, alpha=0.7)
        ax.text(
            xmin * 1.1,
            41.5,
            "High coverage, low TMB",
            fontsize=7.6,
            fontweight="bold",
            color="#065f46",
            va="bottom",
        )
        for lin_grp, gdf in df5b.groupby("lineage"):
            ax.scatter(
                gdf["tmb"],
                gdf["cta_coverage_p90"],
                s=46,
                alpha=0.86,
                color=lin_palette[str(lin_grp)],
                edgecolors="#0f172a",
                lw=0.45,
                label=str(lin_grp),
            )
        callouts_5b = {
            "ATRT": (7, -6),
            "SARC_CHOR": (-10, -15),
            "SARC_SYN": (4, -23),
            "SARC_RMS_ERMS": (7, 5),
            "MBL_G3": (7, 5),
            "UVM": (-4, 9),
            "OV": (7, -4),
            "BRCA_TNBC": (-7, 6),
            "TGCT": (-7, -4),
            "SKCM": (-7, -6),
            "LUSC": (7, 5),
            "LUAD": (16, -13),
            "BLCA": (7, 5),
            "PAAD": (14, 0),
            "PRAD": (7, 5),
        }
        for r in df5b.itertuples(index=False):
            code = str(r.cancer_code)
            if code in callouts_5b:
                dx, dy = callouts_5b[code]
                ha = "left" if dx >= 0 else "right"
                ax.annotate(
                    code,
                    (float(r.tmb), float(r.cta_coverage_p90)),
                    xytext=(dx, dy),
                    textcoords="offset points",
                    fontsize=7.1,
                    fontweight="bold",
                    color="#0f172a",
                    ha=ha,
                    va="center",
                    arrowprops={"arrowstyle": "-", "lw": 0.45, "color": "#94a3b8"},
                )
        ax.set_xscale("log")
        ax.set_xlim(xmin, xmax)
        ax.set_ylim(-3, 108)
        ax.set_xlabel("Median TMB (mutations / Mb, log scale)", fontsize=9.0)
        ax.set_ylabel("Samples expressing ≥1 CTA at ≥p90 (%)", fontsize=9.0)
        ax.set_title(
            f"CTA coverage vs. TMB\nSpearman {r5b}",
            loc="left",
            fontsize=9.3,
            fontweight="bold",
            pad=9,
        )
        ax.grid(True, linestyle=":", alpha=0.35)
        ax.legend(
            loc="upper center",
            bbox_to_anchor=(0.5, -0.145),
            ncol=4,
            fontsize=7.8,
            columnspacing=1.0,
            handletextpad=0.3,
            frameon=False,
        )
        fig.tight_layout()
        _save_composite(fig, fig_dir, "fig17-cta-coverage-vs-tmb")

    def render_factors() -> None:
        estimates = checkpoint_estimates(rows)
        fig, ax = plt.subplots(figsize=(11.2, 2.85), facecolor="white")
        for index, (feature, label) in enumerate(
            (("tmb", "Median TMB"), ("cta_coverage_p90", "CTA coverage at p90"))
        ):
            for j, (outcome, name, color) in enumerate(
                (
                    ("strict_apd1_orr", "Anti-PD-1 monotherapy", "#1b6ca8"),
                    ("ici_orr", "Prioritized ICI regimen", "#a65100"),
                )
            ):
                r = estimates["matched", feature, outcome]
                y = 3 - index * 2 - j
                ax.errorbar(
                    r.rho,
                    y,
                    xerr=[[r.rho - r.low], [r.high - r.rho]],
                    fmt="o",
                    color=color,
                    lw=1.8,
                    capsize=4,
                )
                ax.text(
                    -1.05,
                    y,
                    f"{label}   ·   {name}",
                    va="center",
                    ha="right",
                    fontsize=10,
                    color=color,
                )
                ax.text(
                    1.05,
                    y,
                    f"{r.rho:.3f}  ({r.interval})     {r.n}",
                    va="center",
                    fontsize=10,
                    color=color,
                )
        ax.text(1.05, 3.83, "ρ  (95% CI)             n", fontweight="bold", fontsize=10)
        ax.axvline(0, color="#475569", ls="--", lw=1)
        ax.axhline(1.5, color="#cbd5e1", lw=0.8)
        ax.set(yticks=[], xlim=(-1, 1), ylim=(-0.55, 3.6), xticks=np.linspace(-1, 1, 5))
        ax.spines["left"].set_visible(False)
        ax.set_xlabel("Spearman ρ with objective response rate", fontsize=10)
        ax.set_title(
            "Matched cancer types within each regimen", fontweight="bold", fontsize=11, pad=10
        )
        fig.subplots_adjust(left=0.365, right=0.768, bottom=0.22, top=0.83)
        _save_composite(fig, fig_dir, "fig18-matched-checkpoint-response")

    render_ici_response()
    render_cta_coverage()
    render_factors()


def _load_trimmed_image(path: Path, pad_px: int = 8) -> np.ndarray:
    """Load a PNG and lightly trim excess outer pure-white border while keeping crisp padding."""
    with Image.open(path) as im:
        rgb = im.convert("RGB")
        arr = np.asarray(rgb)
    non_white = np.any(arr < 250, axis=2)
    if not non_white.any():
        return arr
    ys, xs = np.where(non_white)
    h, w = arr.shape[:2]
    y0 = max(0, int(ys.min()) - pad_px)
    y1 = min(h, int(ys.max()) + pad_px + 1)
    x0 = max(0, int(xs.min()) - pad_px)
    x1 = min(w, int(xs.max()) + pad_px + 1)
    return arr[y0:y1, x0:x1]


def _save_composite(fig: plt.Figure, fig_dir: Path, stem: str) -> None:
    fig.savefig(fig_dir / f"{stem}.png", dpi=260, bbox_inches="tight", facecolor="white")
    fig.savefig(fig_dir / f"{stem}.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def render_cohort_figures(fig_dir: Path) -> None:
    """Separate lineage patterns in the paired cohorts and show named mouse models."""
    tables = fig_dir.parent / "tables"
    paired = pd.read_csv(tables / "definition-coverage.csv")
    gains = (
        paired.loc[paired.cutoff.eq("p90") & paired.cancer_code.ne("ALL")]
        .sort_values(["gained", "cancer_code"], ascending=[False, True])
        .head(8)
    )
    labels = {
        "PRAD": "Prostate adenocarcinoma",
        "SARC_CHOR": "Chordoma",
        "LIHC": "Liver carcinoma",
        "BRCA": "Breast carcinoma",
        "TGCT": "Testicular germ cell tumor",
        "KIRP": "Papillary renal carcinoma",
        "MBL": "Medulloblastoma",
        "BLCA": "Bladder carcinoma",
    }
    fig, ax = plt.subplots(figsize=(7.55, 3.5))
    positions = np.arange(len(gains))
    left = np.zeros(len(gains))
    for field, color, label in [
        ("ectopic_only", "#164D66", "Ectopic only"),
        ("both", "#69B8AA", "Both"),
        ("lineage_only", "#E69B39", "Lineage only"),
    ]:
        share = 100 * gains[field].to_numpy() / gains.specimens.to_numpy()
        ax.barh(positions, share, left=left, height=0.57, color=color, label=label)
        left += share
    ax.set_yticks(positions, [labels[x] for x in gains.cancer_code])
    ax.invert_yaxis()
    ax.set_axisbelow(True)
    ax.set_xlim(0, 100)
    ax.set_xticks(np.arange(0, 101, 20))
    ax.grid(axis="x", color="#DFE6E9", lw=0.6)
    ax.set_xlabel("Specimens with at least one candidate at p90 (%)", fontsize=10)
    ax.tick_params(labelsize=9, length=0, pad=4)
    ax.spines[:].set_visible(False)
    for pos, row in enumerate(gains.itertuples()):
        for x, text, color in [
            (1.16, f"{row.all_ctas:,} / {row.specimens:,}", "#1B3544"),
            (1.43, f"{row.lineage_only}", "#985511"),
        ]:
            ax.text(
                x,
                pos,
                text,
                transform=ax.get_yaxis_transform(),
                va="center",
                ha="right",
                color=color,
                fontsize=9,
            )
    for x, label in [(1.16, "Total / n"), (1.43, "Lineage only")]:
        ax.text(
            x,
            1.02,
            label,
            transform=ax.transAxes,
            ha="right",
            fontsize=9,
            weight="bold",
            color="#1B3544",
        )
    ax.legend(loc="lower center", bbox_to_anchor=(0.4, 1.04), ncol=3, frameon=False, fontsize=9)
    fig.subplots_adjust(left=0.27, right=0.77, bottom=0.16, top=0.85)
    _save_composite(fig, fig_dir, "fig-definition-gains")

    codes = ["MC38", "CT26", "B16F10", "LLC", "GL261_TUMOR", "CT2A_TUMOR", "SB28_TUMOR"]
    models = ["MC38", "CT26", "B16-F10", "LLC", "GL261", "CT-2A", "SB28"]
    counts = pd.read_csv(tables / "mouse-tumor-support.csv").set_index("protein_group_label")[codes]
    sizes = mouse.tumor_cohorts().set_index("cancer_code").n_samples.loc[codes]
    counts = counts.loc[counts.ge(2).any(axis=1)].sort_index().sort_values(codes, ascending=False)
    ratios = counts.div(sizes, axis="columns")
    from matplotlib.colors import LinearSegmentedColormap

    cmap = LinearSegmentedColormap.from_list(
        "support", ["#F1F5F7", "#9CDAD1", "#2A928D", "#14516A"]
    )
    fig, ax = plt.subplots(figsize=(6.7, 7.85))
    ax.imshow(ratios.to_numpy(), cmap=cmap, vmin=0, vmax=1, aspect="auto")
    ax.set_yticks(range(len(ratios)), ratios.index, fontstyle="italic", fontsize=9)
    ax.set_xticks(
        range(len(codes)),
        [f"{model}\nn = {n}" for model, n in zip(models, sizes, strict=True)],
        fontsize=9,
    )
    ax.xaxis.tick_top()
    ax.set_xticks(np.arange(len(codes) + 1) - 0.5, minor=True)
    ax.set_yticks(np.arange(len(ratios) + 1) - 0.5, minor=True)
    ax.grid(which="minor", color="white", linewidth=1.2)
    ax.tick_params(which="both", length=0, pad=5)
    ax.spines[:].set_visible(False)
    for (i, j), n in np.ndenumerate(counts.to_numpy()):
        ax.text(
            j,
            i,
            str(n) if n else "–",
            ha="center",
            va="center",
            fontsize=9,
            color=("white" if ratios.iat[i, j] >= 0.62 else "#163949" if n else "#95A9B0"),
        )
    _save_composite(fig, fig_dir, "fig-mouse-models")


def _draw_panel(ax: plt.Axes, img: np.ndarray, label: str) -> None:
    ax.imshow(img)
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.text(
        -0.015,
        1.03,
        label,
        transform=ax.transAxes,
        fontsize=13,
        fontweight="bold",
        fontfamily="sans-serif",
        color="#0f172a",
        ha="left",
        va="bottom",
    )


def _compose_vertical_pair(
    fig_dir: Path,
    stem: str,
    top_png: str,
    bot_png: str,
    width_in: float = 10.5,
) -> None:
    im_a = _load_trimmed_image(fig_dir / f"{top_png}.png")
    im_b = _load_trimmed_image(fig_dir / f"{bot_png}.png")
    ha = width_in * (im_a.shape[0] / max(im_a.shape[1], 1))
    hb = width_in * (im_b.shape[0] / max(im_b.shape[1], 1))
    total_h = ha + hb + 0.55
    fig = plt.figure(figsize=(width_in, total_h), facecolor="white")
    gs = gridspec.GridSpec(2, 1, height_ratios=[ha, hb], hspace=0.14)
    _draw_panel(fig.add_subplot(gs[0, 0]), im_a, "a")
    _draw_panel(fig.add_subplot(gs[1, 0]), im_b, "b")
    _save_composite(fig, fig_dir, stem)


def _compose_vertical_trio(
    fig_dir: Path,
    stem: str,
    top_png: str,
    mid_png: str,
    bot_png: str,
    width_in: float = 10.5,
) -> None:
    im_a = _load_trimmed_image(fig_dir / f"{top_png}.png")
    im_b = _load_trimmed_image(fig_dir / f"{mid_png}.png")
    im_c = _load_trimmed_image(fig_dir / f"{bot_png}.png")
    ha = width_in * (im_a.shape[0] / max(im_a.shape[1], 1))
    hb = width_in * (im_b.shape[0] / max(im_b.shape[1], 1))
    hc = width_in * (im_c.shape[0] / max(im_c.shape[1], 1))
    total_h = ha + hb + hc + 0.85
    fig = plt.figure(figsize=(width_in, total_h), facecolor="white")
    gs = gridspec.GridSpec(3, 1, height_ratios=[ha, hb, hc], hspace=0.14)
    _draw_panel(fig.add_subplot(gs[0, 0]), im_a, "a")
    _draw_panel(fig.add_subplot(gs[1, 0]), im_b, "b")
    _draw_panel(fig.add_subplot(gs[2, 0]), im_c, "c")
    _save_composite(fig, fig_dir, stem)


def compose_main_figures(fig_dir: Path) -> list[str]:
    """Compose 7 cohesive multi-panel bioRxiv main figures from rendered single panels."""
    _render_preprint_fig4_and_fig5_panels(fig_dir)
    stems: list[str] = []

    # Fig 1: Framework & human proteome partition
    _compose_vertical_pair(
        fig_dir,
        "fig-main-1-framework-and-partition",
        "fig1-pipeline-architecture",
        "fig2-human-proteome-partition",
    )
    stems.append("fig-main-1-framework-and-partition")

    # Fig 2: Published literature audit & sex-restriction asymmetry
    _compose_vertical_pair(
        fig_dir,
        "fig-main-2-literature-and-sex-asymmetry",
        "fig6-published-cta-nominations",
        "fig7-sex-restriction-asymmetry",
    )
    stems.append("fig-main-2-literature-and-sex-asymmetry")

    # Fig 3: Retrospective clinical comparison and malignant cell-line expression.
    _compose_vertical_trio(
        fig_dir,
        "fig-main-3-clinical-tcr-benchmark",
        "fig9-clinical-tcr-proxy-ratios",
        "fig10-clinical-tcr-concordance",
        "fig19-malignant-cell-line-purity",
    )
    stems.append("fig-main-3-clinical-tcr-benchmark")

    # Fig 4: US population mortality + incidence (side by side) over top-20 greedy coverage
    im4a = _load_trimmed_image(fig_dir / "fig13-cta-addressable-us-mortality.png")
    im4b = _load_trimmed_image(fig_dir / "fig14-cta-addressable-us-incidence.png")
    im4c = _load_trimmed_image(fig_dir / "fig15-cta-stacked-coverage-top20.png")
    w4 = 10.8
    h_top = (w4 / 2.05) * max(im4a.shape[0] / im4a.shape[1], im4b.shape[0] / im4b.shape[1])
    h_bot = w4 * (im4c.shape[0] / im4c.shape[1])
    fig4 = plt.figure(figsize=(w4, h_top + h_bot + 0.6), facecolor="white")
    gs4 = gridspec.GridSpec(2, 2, height_ratios=[h_top, h_bot], hspace=0.14, wspace=0.06)
    _draw_panel(fig4.add_subplot(gs4[0, 0]), im4a, "a")
    _draw_panel(fig4.add_subplot(gs4[0, 1]), im4b, "b")
    _draw_panel(fig4.add_subplot(gs4[1, :]), im4c, "c")
    _save_composite(fig4, fig_dir, "fig-main-4-population-reach")
    stems.append("fig-main-4-population-reach")

    # Figure S1 uses the standalone vector panels rendered above.

    # Fig 6: Subcellular modality routing, surface ectodomain map & paralog-aware peptide subtraction
    _compose_vertical_trio(
        fig_dir,
        "fig-main-6-modality-routing",
        "fig11-cancer-antigen-localization",
        "fig12-surface-ectodomain-map",
        "fig20-peptide-subtraction-landscape",
    )
    stems.append("fig-main-6-modality-routing")

    # Fig 7: Multi-species candidate counts & mammalian CTA orthology
    _compose_vertical_pair(
        fig_dir,
        "fig-main-7-mammalian-orthology",
        "fig3-multispecies-candidate-counts",
        "fig5-mammalian-cta-orthology",
    )
    stems.append("fig-main-7-mammalian-orthology")

    return stems


def _md_table(headers: list[str], rows: list[list[object]]) -> str:
    def _c(v: object) -> str:
        if v is None or (isinstance(v, float) and pd.isna(v)) or v == "":
            return "—"
        return str(v).replace("|", " / ").replace("\n", " ")

    out = [
        "| " + " | ".join(headers) + " |",
        "| " + " | ".join(["---"] * len(headers)) + " |",
    ]
    for row in rows:
        out.append("| " + " | ".join(_c(x) for x in row) + " |")
    return "\n".join(out)


def _tex_esc(val: object) -> str:
    if val is None or (isinstance(val, float) and pd.isna(val)) or val == "":
        return "---"
    s = str(val)
    repl = [
        ("\\", r"\textbackslash{}"),
        ("&", r"\&"),
        ("%", r"\%"),
        ("$", r"\$"),
        ("#", r"\#"),
        ("_", r"\_"),
        ("{", r"\{"),
        ("}", r"\}"),
        ("~", r"\textasciitilde{}"),
        ("^", r"\textasciicircum{}"),
        ("≥", r"$\ge$"),
        ("≤", r"$\le$"),
        ("×10⁻¹⁰", r"$\times 10^{-10}$"),
        ("×10⁻⁸", r"$\times 10^{-8}$"),
        ("×10⁻⁹", r"$\times 10^{-9}$"),
        ("×", r"$\times$"),
        ("∩", r"$\cap$"),
        ("∪", r"$\cup$"),
        ("→", r"$\rightarrow$"),
        ("↔", r"$\leftrightarrow$"),
        ("—", "---"),
        ("–", "--"),
        ("ρ", r"$\rho$"),
        ("α", r"$\alpha$"),
        ("β", r"$\beta$"),
        ("γ", r"$\gamma$"),
        ("₀", r"$_0$"),
        ("²", r"$^2$"),
        ("†", r"\textdagger{}"),
        ("‡", r"\textdaggerdbl{}"),
        ("§", r"\S{}"),
        ("−", r"$-$"),
    ]
    for a, b in repl:
        s = s.replace(a, b)
    return s.replace(
        "oncoref.target-selection.", r"oncoref.\allowbreak{}target-\allowbreak{}selection."
    )


def _tex_table(
    headers: list[str],
    rows: list[list[object]],
    col_spec: str,
    caption: str,
    label: str,
    size_cmd: str = r"\scriptsize",
) -> str:
    lines = [
        r"\begin{table}[!htbp]",
        r"\centering",
        size_cmd,
        r"\sffamily\raggedright",
        r"\renewcommand{\arraystretch}{1.20}",
        r"\setlength{\tabcolsep}{3.2pt}",
        f"\\caption{{{_md_to_tex_inline(caption)}}}",
        f"\\label{{{label}}}",
        f"\\begin{{tabularx}}{{\\textwidth}}{{{col_spec}}}",
        r"\toprule",
        " & ".join(f"\\textbf{{{_tex_esc(h)}}}" for h in headers) + r" \\",
        r"\midrule",
    ]
    for row in rows:
        lines.append(" & ".join(_tex_esc(x) for x in row) + r" \\ \addlinespace[1.5pt]")
    lines.extend([r"\bottomrule", r"\end{tabularx}", r"\end{table}"])
    return "\n".join(lines)


def _md_to_tex_inline(text: str) -> str:
    """Convert clean bioRxiv Markdown inline emphasis/math/code to LaTeX cleanly."""
    # Protect inline math $...$ first
    math_slots: list[str] = []

    def _hold_math(m: re.Match[str]) -> str:
        math_slots.append(m.group(0))
        return f"@@MATH{len(math_slots) - 1}@@"

    s = re.sub(r"\$[^$]+\$", _hold_math, text)

    # Protect markdown links [label](url)
    link_slots: list[str] = []

    def _hold_link(m: re.Match[str]) -> str:
        lbl = _tex_esc(m.group(1))
        url = m.group(2)
        if url.startswith("http"):
            link_slots.append(f"\\href{{{url}}}{{{lbl}}}")
        else:
            link_slots.append(lbl)
        return f"@@LINK{len(link_slots) - 1}@@"

    s = re.sub(r"\[([^\]]+)\]\(([^)]+)\)", _hold_link, s)

    # Protect inline code `...`
    code_slots: list[str] = []

    def _hold_code(m: re.Match[str]) -> str:
        code_slots.append(f"\\texttt{{{_tex_esc(m.group(1))}}}")
        return f"@@CODE{len(code_slots) - 1}@@"

    s = re.sub(r"`([^`]+)`", _hold_code, s)

    # Protect bold **...** and italic *...*
    bold_slots: list[str] = []

    def _hold_bold(m: re.Match[str]) -> str:
        inner = m.group(1)
        # Allow nested italics inside bold
        inner_i = re.sub(
            r"(?<!\w)\*(?!\s)([^*]+?)(?<!\s)\*(?!\w)",
            lambda im: f"\\emph{{{_tex_esc(im.group(1))}}}",
            inner,
        )
        if inner_i == inner:
            inner_i = _tex_esc(inner)
        bold_slots.append(f"\\textbf{{{inner_i}}}")
        return f"@@BOLD{len(bold_slots) - 1}@@"

    s = re.sub(r"\*\*([^*]+)\*\*", _hold_bold, s)

    ital_slots: list[str] = []

    def _hold_ital(m: re.Match[str]) -> str:
        ital_slots.append(f"\\emph{{{_tex_esc(m.group(1))}}}")
        return f"@@ITAL{len(ital_slots) - 1}@@"

    s = re.sub(r"(?<!\w)\*(?!\s)([^*]+?)(?<!\s)\*(?!\w)", _hold_ital, s)

    s = _tex_esc(s)
    for i, val in enumerate(ital_slots):
        s = s.replace(f"@@ITAL{i}@@", val)
    for i, val in enumerate(bold_slots):
        s = s.replace(f"@@BOLD{i}@@", val)
    for i, val in enumerate(code_slots):
        s = s.replace(f"@@CODE{i}@@", val)
    for i, val in enumerate(link_slots):
        s = s.replace(f"@@LINK{i}@@", val)
    for i, val in enumerate(math_slots):
        s = s.replace(f"@@MATH{i}@@", val)
    return s


# Concise bioRxiv-ready clinical toxicity summaries keyed by exact benchmark_id
_CONCISE_TCR_TOXICITY: dict[str, str] = {
    "ny_eso_1_1g4_c259": "CRS and cytopenias. No attributed solid-organ destruction",
    "ctag2_lete_cel_c259": "CRS and cytopenias. No attributed lung or bladder injury",
    "magea4_afami_cel": "CRS and cytopenias. No MAGEA4-directed organ injury",
    "prame_ima203": "Mostly grade 1–2 CRS, one reversible grade 4 transaminitis",
    "magea10_adp_a2m10": "CRS (27%). No MAGEA10-directed solid-organ toxicity",
    "ny_eso_1_tbi1301": "1 steroid-responsive grade 3 lung infiltrate (capillary leak vs. peptide)",
    "ceacam5_nci_tcr": "Severe colitis in 3/3 patients (grade 2–3 diarrhea)",
    "mlana_dmf5_tcr": "Severe skin rash, ocular uveitis, and grade 3 hearing loss",
    "pmel_gp100_tcr_imm": "Skin rash (15/16), uveitis (4/16), and grade 3 hearing loss",
    "tyr_til1383i_tcr": "On-target melanocyte destruction (vitiligo). No serious events",
    "magea3_a2_neuro": "2/9 fatal CNS events, causal peptide unresolved [50]",
    "magea3_a1_titin": "2/2 fatal cardiogenic shock days 4–5 (cardiac TTN)",
    "magea3_dp4_6f9": "Transient CRS. No neuro- or cardiotoxicity (MHC-II CD4+)",
    "afp_adp_a2afp": "Manageable CRS. No primary autoimmune hepatitis",
    "wt1_ttcr_c4": "No WT1-attributed toxicity (prophylactic post-HCT AML)",
    "magea1_ima202": "Cytopenias and CRS. No objective responses",
    "ct83_kklc1_phase1": "Phase 1 clinical readout pending",
}


REFERENCES: list[tuple[str, str]] = [
    (
        "D'Angelo SP, Araujo DM, Abdul Razak AR, et al.",
        "Afamitresgene autoleucel for advanced synovial sarcoma and myxoid round cell liposarcoma (SPEARHEAD-1): an international, open-label, phase 2 trial. *Lancet* 403, 1460–1471 (2024).",
    ),
    (
        "Robbins PF, Kassim SH, Tran TLN, et al.",
        "A pilot trial using lymphocytes genetically engineered with an NY-ESO-1-reactive T-cell receptor: long-term follow-up and correlates with response. *Clin. Cancer Res.* 21, 1019–1027 (2015).",
    ),
    (
        "D'Angelo SP, Melchiori L, Merchant MS, et al.",
        "Antitumor activity associated with prolonged persistence of adoptively transferred NY-ESO-1 c259T cells in synovial sarcoma. *Cancer Discov.* 8, 944–957 (2018).",
    ),
    (
        "Wermke M, Araujo DM, Chatterjee M, et al.",
        "Autologous T cell therapy for PRAME+ advanced solid tumors in HLA-A*02+ patients: a phase 1 trial. *Nat. Med.* 31, 2365–2374 (2025).",
    ),
    (
        "D'Angelo SP, Druta M, Van Tine BA, et al.",
        "Letetresgene autoleucel in advanced/metastatic myxoid/round cell liposarcoma. *J. Clin. Oncol.* 43, 1777–1788 (2025).",
    ),
    (
        "Morgan RA, Chinnasamy N, Abate-Daga D, et al.",
        "Cancer regression and neurological toxicity following anti-MAGE-A3 TCR gene therapy. *J. Immunother.* 36, 133–151 (2013).",
    ),
    (
        "Linette GP, Stadtmauer EA, Maus MV, et al.",
        "Cardiovascular toxicity and titin cross-reactivity of affinity-enhanced T cells in myeloma and melanoma. *Blood* 122, 863–871 (2013).",
    ),
    (
        "Parkhurst MR, Yang JC, Langan RC, et al.",
        "T cells targeting carcinoembryonic antigen can mediate regression of metastatic colorectal cancer but induce severe transient colitis. *Mol. Ther.* 19, 620–626 (2011).",
    ),
    (
        "Johnson LA, Morgan RA, Dudley ME, et al.",
        "Gene therapy with human and mouse T-cell receptors mediates cancer regression and targets normal tissues expressing cognate antigen. *Blood* 114, 535–546 (2009).",
    ),
    (
        "van der Bruggen P, Traversari C, Chomez P, et al.",
        "A gene encoding an antigen recognized by cytolytic T lymphocytes on a human melanoma. *Science* 254, 1643–1647 (1991).",
    ),
    (
        "Almeida LG, Sakabe NJ, deOliveira AR, et al.",
        "CTdatabase: a knowledge-base of high-throughput and curated data on cancer-testis antigens. *Nucleic Acids Res.* 37, D816–D819 (2009).",
    ),
    (
        "Wang C, Gu Y, Zhang K, et al.",
        "Systematic identification of genes with a cancer-testis expression pattern in 19 cancer types. *Nat. Commun.* 7, 10499 (2016).",
    ),
    (
        "Bruggeman JW, Koster J, Lodder P, Repping S, Hamer G.",
        "Massive expression of germ cell-specific genes is a hallmark of cancer and a potential target for novel treatment development. *Oncogene* 37, 5694–5700 (2018).",
    ),
    (
        "Carter JA, Matta B, Battaglia J, et al.",
        "Identification of pan-cancer/testis genes and validation of therapeutic targeting in triple-negative breast cancer: Lin28a-based and Siglece-based vaccination induces antitumor immunity and inhibits metastasis. *J. Immunother. Cancer* 11, e007935 (2023).",
    ),
    (
        "GTEx Consortium.",
        "The GTEx Consortium atlas of genetic regulatory effects across human tissues. *Science* 369, 1318–1330 (2020).",
    ),
    (
        "Uhlén M, Fagerberg L, Hallström BM, et al.",
        "Tissue-based map of the human proteome. *Science* 347, 1260419 (2015).",
    ),
    (
        "Karlsson M, Zhang C, Méar L, et al.",
        "A single-cell type transcriptomics map of human tissues. *Sci. Adv.* 7, eabh2169 (2021).",
    ),
    (
        "Tabula Sapiens Consortium.",
        "The Tabula Sapiens: a multiple-organ, single-cell transcriptomic atlas of humans. *Science* 376, eabl4896 (2022).",
    ),
    (
        "Schmiedel BJ, Singh D, Madrigal A, et al.",
        "Impact of genetic polymorphisms on human immune cell gene expression. *Cell* 175, 1701–1715 (2018).",
    ),
    (
        "Monaco G, Lee B, Xu W, et al.",
        "RNA-seq signatures normalized by mRNA abundance allow absolute deconvolution of human immune cell types. *Cell Rep.* 26, 1627–1640 (2019).",
    ),
    (
        "Cancer Genome Atlas Research Network.",
        "The Cancer Genome Atlas Pan-Cancer analysis project. *Nat. Genet.* 45, 1113–1120 (2013).",
    ),
    (
        "Ghandi M, Huang FW, Jané-Valbuena J, et al.",
        "Next-generation characterization of the Cancer Cell Line Encyclopedia. *Nature* 569, 503–508 (2019).",
    ),
    (
        "Yan L, Yang M, Guo H, et al.",
        "Single-cell RNA-seq profiling of human preimplantation embryos and embryonic stem cells. *Nat. Struct. Mol. Biol.* 20, 1131–1139 (2013).",
    ),
    (
        "Xue Z, Huang K, Cai C, et al.",
        "Genetic programs in human and mouse early embryos revealed by single-cell RNA sequencing. *Nature* 500, 593–597 (2013).",
    ),
    (
        "Wang M, Liu X, Chang G, et al.",
        "Single-cell RNA sequencing analysis reveals sequential cell fate transition during human spermatogenesis. *Cell Stem Cell* 23, 599–614 (2018).",
    ),
    (
        "Gonzalez TL, Wertheimer S, Flowers AE, et al.",
        "High-throughput mRNA-seq atlas of human placenta shows vast transcriptome remodeling from first to third trimester. *Biol. Reprod.* 110, 936–949 (2024).",
    ),
    (
        "Mackensen A, Haanen JBAG, Koenecke C, et al.",
        "CLDN6-specific CAR-T cells plus amplifying RNA vaccine in relapsed or refractory solid tumors: the phase 1 BNT211-01 trial. *Nat. Med.* 29, 2844–2853 (2023).",
    ),
    (
        "Chapuis AG, Egan DN, Bar M, et al.",
        "T cell receptor gene therapy targeting WT1 prevents acute myeloid leukemia relapse post-transplant. *Nat. Med.* 25, 1064–1072 (2019).",
    ),
    (
        "Lu YC, Parker LL, Lu T, et al.",
        "Treatment of patients with metastatic cancer using a major histocompatibility complex class II-restricted T-cell receptor targeting the cancer germline antigen MAGE-A3. *J. Clin. Oncol.* 35, 3322–3329 (2017).",
    ),
    (
        "Marcinkowski B, Stevanović S, Helman SR, et al.",
        "Cancer targeting by TCR gene-engineered T cells directed against Kita-Kyushu lung cancer antigen-1. *J. Immunother. Cancer* 7, 229 (2019).",
    ),
    (
        "Ishihara M, Kitano S, Kageyama S, et al.",
        "NY-ESO-1-specific redirected T cells with endogenous TCR knockdown mediate tumor response and cytokine release syndrome. *J. Immunother. Cancer* 10, e003811 (2022).",
    ),
    (
        "Yarchoan M, Hopkins A, Jaffee EM.",
        "Tumor mutational burden and response rate to PD-1 inhibition. *N. Engl. J. Med.* 377, 2500–2501 (2017).",
    ),
    (
        "Kim YS, Lee SH, Park AH, et al.",
        "BTN1A1 is a novel immune checkpoint mutually exclusive to PD-L1. *J. Immunother. Cancer* 12, e008303 (2024).",
    ),
    (
        "Bastian FB, Roux J, Niknejad A, et al.",
        "The Bgee suite: integrated curated expression atlas and comparative transcriptomics in animals. *Nucleic Acids Res.* 49, D831–D847 (2021).",
    ),
    (
        "Megquier K, Genereux DP, Hekman J, et al.",
        "BarkBase: epigenomic annotation of canine genomes. *Genes* 10, 433 (2019).",
    ),
    (
        "Tabula Muris Consortium.",
        "Single-cell transcriptomics of 20 mouse organs creates a Tabula Muris. *Nature* 562, 367–372 (2018).",
    ),
    (
        "Yoshida H, Lareau CA, Ramirez RN, et al.",
        "The cis-regulatory atlas of the mouse immune system. *Cell* 176, 897–912 (2019).",
    ),
    (
        "Van den Eynde B, Lethé B, Van Pel A, De Plaen E, Boon T.",
        "The gene coding for a major tumor rejection antigen of tumor P815 is identical to the normal gene of syngeneic DBA/2 mice. *J. Exp. Med.* 173, 1373–1384 (1991).",
    ),
    (
        "Sarma S, Guo Y, Guilloux Y, Lee C, Bai XF, Liu Y.",
        "Cytotoxic T lymphocytes to an unmutated tumor rejection antigen P1A: normal development but restrained effector function in vivo. *J. Exp. Med.* 189, 811–820 (1999).",
    ),
    (
        "Marchingo JM, Spinelli L, Pathak S, Cantrell DA.",
        "PIM kinase control of CD8 T cell protein synthesis and cell trafficking. *eLife* 13, RP98622 (2025).",
    ),
    (
        "Chow L, Wheat W, Ramirez D, Impastato R, Dow S.",
        "Direct comparison of canine and human immune responses using transcriptomic and functional analyses. *Sci. Rep.* 14, 2207 (2024).",
    ),
    (
        "UniProt Consortium.",
        "UniProt: the universal protein knowledgebase in 2025. *Nucleic Acids Res.* 53, D609–D617 (2025).",
    ),
    (
        "da Silva VL, Fonseca AF, Fonseca M, et al.",
        "Genome-wide identification of cancer/testis genes and their association with prognosis in a pan-cancer analysis. *Oncotarget* 8, 92966–92977 (2017).",
    ),
    (
        "Loriot A, Devis J, Gatto L, De Smet C.",
        "A survey of human cancer-germline genes: Linking X chromosome localization, DNA methylation and sex-biased expression in early embryos. *PLOS Genet.* 21, e1011734 (2025).",
    ),
    (
        "Zhang G, Chitkushev L, Olsen LR, Keskin DB, Brusic V.",
        "TANTIGEN 2.0: a knowledge base of tumor T cell antigens and epitopes. *BMC Bioinformatics* 22(Suppl 8), 40 (2021).",
    ),
    (
        "Marcu A, Bichmann L, Kuchenbecker L, et al.",
        "HLA Ligand Atlas: a benign reference of HLA-presented peptides to improve T-cell-based cancer immunotherapy. *J. Immunother. Cancer* 9, e002071 (2021).",
    ),
    (
        "Ouspenskaia T, Law T, Clauser KR, et al.",
        "Unannotated proteins expand the MHC-I-restricted immunopeptidome in cancer. *Nat. Biotechnol.* 40, 209–217 (2022).",
    ),
    (
        "Parker KR, Migliorini D, Perkey E, et al.",
        "Single-cell analyses identify brain mural cells expressing CD19 as potential off-tumor targets for CAR-T immunotherapies. *Cell* 183, 126–142 (2020).",
    ),
    (
        "Dannenfelser R, Allen GM, VanderSluis B, et al.",
        "Discriminatory power of combinatorial antigen recognition in cancer T cell therapies. *Cell Syst.* 11, 215–228 (2020).",
    ),
    (
        "Martin AD, Wang X, Sandberg ML, et al.",
        "Re-examination of MAGE-A3 as a T-cell therapeutic target. *J. Immunother.* 44, 95–105 (2021).",
    ),
    (
        "Lopez-Bujanda ZA, Obradovic A, Nirschl TR, et al.",
        "TGM4: an immunogenic prostate-restricted antigen. *J. Immunother. Cancer* 9, e001649 (2021).",
    ),
    (
        "Vujovic S, Henderson S, Presneau N, et al.",
        "Brachyury, a crucial regulator of notochordal development, is a novel biomarker for chordomas. *J. Pathol.* 209, 157–165 (2006).",
    ),
    (
        "Cao JW, Lake J, Impastato R, et al.",
        "Targeting osteosarcoma with canine B7-H3 CAR T cells and impact of CXCR2 co-expression on functional activity. *Cancer Immunol. Immunother.* 73, 77 (2024).",
    ),
    (
        "Petropoulos S, Edsgärd D, Reinius B, et al.",
        "Single-cell RNA-seq reveals lineage and X chromosome dynamics in human preimplantation embryos. *Cell* 165, 1012–1026 (2016).",
    ),
    (
        "Tyser RCV, Mahammadov E, Nakanoh S, Vallier L, Scialdone A, Srinivas S.",
        "Single-cell transcriptomic characterization of a gastrulating human embryo. *Nature* 600, 285–289 (2021).",
    ),
    (
        "Xu Y, Zhang T, Zhou Q, et al.",
        "A single-cell transcriptome atlas profiles early organogenesis in human embryos. *Nat. Cell Biol.* 25, 604–615 (2023).",
    ),
    (
        "Alghadeer A, Hanson-Drury S, Patni AP, et al.",
        "Single-cell census of human tooth development enables generation of human enamel. *Dev. Cell* 58, 2163–2180 (2023).",
    ),
    (
        "Hermann BP, Cheng K, Singh A, et al.",
        "The mammalian spermatogenesis single-cell transcriptome, from spermatogonial stem cells to spermatids. *Cell Rep.* 25, 1650–1667 (2018).",
    ),
    (
        "Pijuan-Sala B, Griffiths JA, Guibentif C, et al.",
        "A single-cell molecular map of mouse gastrulation and early organogenesis. *Nature* 566, 490–495 (2019).",
    ),
    (
        "U.S. Food and Drug Administration.",
        "FDA grants accelerated approval to afamitresgene autoleucel for unresectable or metastatic synovial sarcoma. 2 August 2024.",
    ),
    (
        "Blumenschein GR, Devarakonda S, Johnson M, et al.",
        "Phase I clinical trial evaluating the safety and efficacy of ADP-A2M10 SPEAR T cells in patients with MAGE-A10+ advanced non-small cell lung cancer. *J. Immunother. Cancer* 10, e003581 (2022).",
    ),
    (
        "Moore T, Wagner CR, Scurti GM, et al.",
        "Clinical and immunologic evaluation of three metastatic melanoma patients treated with autologous melanoma-reactive TCR-transduced T cells. *Cancer Immunol. Immunother.* 67, 311–325 (2018).",
    ),
    (
        "Meyer T, Finn RS, Borad M, et al.",
        "Phase I trial of ADP-A2AFP TCR T-cell therapy in patients with advanced hepatocellular or gastric hepatoid carcinoma. *J. Hepatol.* 84, 113–121 (2026).",
    ),
    (
        "Wermke M, Holderried TAW, Luke JJ, et al.",
        "First-in-human dose escalation trial to evaluate the clinical safety and efficacy of an anti-MAGEA1 autologous TCR-transgenic T cell therapy in relapsed and refractory solid tumors. *J. Immunother. Cancer* 12, e008668 (2024).",
    ),
]


def format_hla_restriction(raw: str) -> str:
    """Render every declared HLA allele compactly without dropping secondary restrictions."""
    alleles = [token.strip() for token in str(raw).split(";") if token.strip()]
    if not alleles:
        raise ValueError("Missing HLA restriction")
    first = alleles[0]
    rest = [allele.removeprefix("HLA-") for allele in alleles[1:]]
    return ", ".join([first, *rest])


def cell_line_support(ctas: pd.DataFrame) -> pd.Series:
    """Identify CTAs with a qualifying cell line, checking the independent peak measurement."""
    listed = ctas["qualifying_cell_lines"].fillna("").str.strip().ne("")
    peaks = ctas["cell_line_max_tpm"]
    thresholds = ctas["single_tumor_threshold_tpm"]
    mismatch = thresholds.isna() | (listed != (peaks.notna() & peaks.ge(thresholds)))
    if mismatch.any():
        labels = ", ".join(ctas.loc[mismatch, "protein_group_label"])
        raise ValueError(f"Inconsistent cell-line evidence for {labels}")
    return listed


def tumor_counts(row) -> tuple[int, int, int]:
    """Return raw samples, deduplicated observations and identified patients at tenfold."""
    samples = int(row.samples_at_tenfold)
    observations = int(row.patient_or_sample_witnesses_at_tenfold)
    patients = int(row.independent_patients_at_tenfold)
    anonymous = int(row.anonymous_samples_at_tenfold)
    if observations != patients + anonymous or not 0 <= patients <= observations <= samples:
        raise ValueError(f"Inconsistent tumor counts for {row.protein_group_label}")
    return samples, observations, patients


def build_biorxiv_preprint_texts(
    root: Path,
    data_dir: Path,
    h_ts: pd.DataFrame,
    d_ts: pd.DataFrame,
    m_ts: pd.DataFrame,
    ca_rev: pd.DataFrame,
    gs_eval: pd.DataFrame,
    topo_df: pd.DataFrame,
    uniprot_sha: str,
    landscape_summary: dict | None = None,
) -> tuple[str, str]:
    """Build bioRxiv-grade Markdown (index.md) and LaTeX (.tex) manuscripts."""
    _ = (ca_rev, uniprot_sha)
    h_cl = human.cell_lines()
    h_n_lines = len(h_cl)
    h_ctas_all = h_ts[h_ts["is_cta"].astype(bool)]
    h_cta_loci = int(h_ctas_all["member_gene_ids"].map(json.loads).map(len).sum())
    h_cta_cl_qual = cell_line_support(h_ctas_all)
    h_cta_rep_mask = h_ctas_all["tumor_support"].eq("replicated")
    h_cta_single_mask = h_ctas_all["tumor_support"].eq("single_sample")
    h_cta_rep_n = int(h_cta_rep_mask.sum())
    h_cta_rep_in_cl_n = int((h_cta_rep_mask & h_cta_cl_qual).sum())
    h_cta_rep_in_cl_pct = 100.0 * h_cta_rep_in_cl_n / max(h_cta_rep_n, 1)
    h_cta_single_n = int(h_cta_single_mask.sum())
    h_cta_single_in_cl_n = int((h_cta_single_mask & h_cta_cl_qual).sum())
    h_cta_single_in_cl_pct = 100.0 * h_cta_single_in_cl_n / max(h_cta_single_n, 1)
    h_cl_purity_ratio = h_cta_rep_in_cl_pct / max(h_cta_single_in_cl_pct, 0.1)

    h_n_cohorts = len(human.tumor_cohorts())
    d_coh = canine.tumor_cohorts()
    d_n_lines = len(canine.cell_lines())
    m_coh = mouse.tumor_cohorts()
    m_cl = mouse.cell_lines()
    d_samples = int(pd.to_numeric(d_coh["n_samples"], errors="coerce").sum())
    d_n_cohorts = len(d_coh)
    m_samples = int(pd.to_numeric(m_coh["n_samples"], errors="coerce").sum())
    m_n_cohorts = len(m_coh)
    m_n_lines = len(m_cl)

    def _species_counts(df: pd.DataFrame) -> dict[str, object]:
        ctas = df[df["is_cta"].astype(bool)]
        n_cta = len(ctas)
        ect_n = int(
            ctas["tumor_activation_mode"].isin(["ectopic", "ectopic_and_lineage_retained"]).sum()
        )
        return {
            "total": len(df),
            "cta": n_cta,
            "rep": int(ctas["tumor_support"].eq("replicated").sum()),
            "ect_pct": 100.0 * ect_n / max(n_cta, 1),
            "m": int(ctas["sex_restriction_code"].eq("CTA-M").sum()),
            "p": int(ctas["sex_restriction_code"].eq("CTA-P").sum()),
            "f": int(ctas["sex_restriction_code"].eq("CTA-F").sum()),
            "mf": int(ctas["sex_restriction_code"].eq("CTA-MF").sum()),
            "ca_only": int(df["category"].eq("Cancer Antigen only").sum()),
            "ra_only": int(df["category"].eq("Reproductive Antigen only").sum()),
            "other": int(df["category"].eq("Other").sum()),
            "unsafe": int(df["category"].eq("Unsafe").sum()),
        }

    hc = _species_counts(h_ts)
    dc = _species_counts(d_ts)
    mc = _species_counts(m_ts)

    trap_row = m_ts.set_index("protein_group_label").loc["Trap1a"]
    trap_cat = trap_row["category"]
    trap_rep_fold = float(trap_row["reproductive_fold"])
    trap_tum_fold = float(trap_row["tumor_fold"])
    trap_cl_tpm = float(trap_row["cell_line_max_tpm"])

    # Live ortholog counts (exact exclusive + inclusive Venn partition)
    orth = pd.read_csv(root / "docs/antigen-whitepaper/cross-species-orthologs.csv")
    orth_total = len(orth)
    orth_h = orth["human_classification"].eq("CTA")
    orth_d = orth["dog_classification"].eq("CTA")
    orth_m = orth["mouse_classification"].eq("CTA")
    orth_3 = int((orth_h & orth_d & orth_m).sum())
    orth_2plus = int(((orth_h.astype(int) + orth_d.astype(int) + orth_m.astype(int)) >= 2).sum())
    orth_hm_only = int((orth_h & orth_m & ~orth_d).sum())
    orth_hd_only = int((orth_h & orth_d & ~orth_m).sum())
    orth_dm_only = int((orth_d & orth_m & ~orth_h).sum())
    orth_hm = orth_hm_only + orth_3
    tri_species_syms = sorted(
        orth.loc[orth_h & orth_d & orth_m, "ortholog_key"].astype(str).tolist()
    )
    dm_only_syms = sorted(orth.loc[orth_d & orth_m & ~orth_h, "ortholog_key"].astype(str).tolist())
    d_ctas_all = d_ts[d_ts["is_cta"].astype(bool)]
    m_ctas_all = m_ts[m_ts["is_cta"].astype(bool)]
    d_unannot_n = int(d_ctas_all["protein_group_label"].astype(str).str.startswith("ENSCAFG").sum())
    m_unannot_n = int(
        m_ctas_all["protein_group_label"].astype(str).str.match(r"^(Gm\d+|ENSMUSG|.*Rik$)").sum()
    )

    # Keep the per-human hierarchy separate from the count of ortholog pairs.
    cdf = pd.read_csv(data_dir / "preprint-compara-human-mouse.csv")
    h_cta_ids = set(h_ts.loc[h_ts["is_cta"].astype(bool), "entity_id"])
    by_h: dict[str, set[str]] = {}
    cta_pairs_set: set[tuple[str, str]] = set()
    one2one_set: set[tuple[str, str]] = set()
    m_cta_set: set[str] = set()
    for r in cdf.itertuples(index=False):
        if r.human_entity_id in h_cta_ids:
            by_h.setdefault(r.human_entity_id, set()).add(str(r.mouse_category))
            if str(r.mouse_category) == "CTA":
                cta_pairs_set.add((str(r.human_entity_id), str(r.mouse_entity_id)))
                m_cta_set.add(str(r.mouse_entity_id))
                if str(r.orthology_type) == "ortholog_one2one":
                    one2one_set.add((str(r.human_entity_id), str(r.mouse_entity_id)))
    comp_h_with_m = len(by_h)
    comp_h_cta_m_cta = sum("CTA" in s for s in by_h.values())
    comp_m_cta_uniq = len(m_cta_set)
    comp_pairs_total = len(cta_pairs_set)
    comp_1to1 = len(one2one_set)
    comp_h_ra_only = sum("CTA" not in s and "Reproductive Antigen only" in s for s in by_h.values())
    comp_h_other = sum(
        "CTA" not in s and "Reproductive Antigen only" not in s for s in by_h.values()
    )
    comp_h_none = len(h_cta_ids) - comp_h_with_m

    # Only the binding analysis uses the additional noncanonical ORF subtraction.
    hdf = pd.read_csv(data_dir / "preprint-cta-hla-binders.csv").set_index(
        "entity_id", verify_integrity=True
    )
    catalog = h_ctas_all.set_index("entity_id", verify_integrity=True)
    if set(hdf.index) != set(catalog.index):
        raise ValueError("HLA predictions do not cover the current human CTA catalog")
    hdf = hdf.loc[catalog.index]
    if not (hdf["safe_2mm_9mers_catalog"] == catalog["safe_2mm_9mers"]).all():
        raise ValueError("Peptide counts in the HLA input differ from the catalog")
    if not hdf["safe_2mm_9mers_with_ncorf"].between(0, hdf["safe_2mm_9mers_catalog"]).all():
        raise ValueError("Invalid noncanonical peptide subtraction")
    changed_peptides = int(hdf["safe_2mm_9mers_with_ncorf"].ne(hdf["safe_2mm_9mers_catalog"]).sum())
    prame = hdf.set_index("protein_group_label").loc["PRAME"]
    hla_any_500 = int((hdf["any_allele_binder_500nM"] > 0).sum())
    hla_any_pres2 = int((hdf["any_allele_pres_2pct"] > 0).sum())
    hla_a02_500 = int((hdf["bind500_A0201"] > 0).sum())
    hla_med_pres2 = int(hdf["any_allele_pres_2pct"].median())
    hrep = hdf[hdf["tumor_support"].eq("replicated")]
    hla_rep_500 = int((hrep["any_allele_binder_500nM"] > 0).sum())
    hla_rep_pres2 = int((hrep["any_allele_pres_2pct"] > 0).sum())

    # Surface topology (live)
    ca_topo = topo_df[topo_df["category"].isin(["CTA", "Cancer Antigen only"])].copy()
    wit_lookup = h_ts.set_index("entity_id")[
        [
            "samples_at_tenfold",
            "anonymous_samples_at_tenfold",
            "patient_or_sample_witnesses_at_tenfold",
            "unsafe_sequence_overlap_pct",
        ]
    ]
    ca_topo = ca_topo.join(wit_lookup, on="entity_id")
    surf_50 = ca_topo[
        ca_topo["localization_class"].eq("Cell-surface ectodomain (>=50 aa)")
    ].sort_values(
        [
            "patient_or_sample_witnesses_at_tenfold",
            "independent_patients_at_tenfold",
            "tumor_max_tpm",
        ],
        ascending=[False, False, False],
    )
    surf_short = ca_topo[
        ca_topo["localization_class"].eq("Cell-surface short ectodomain / loop (15-49 aa)")
    ].sort_values(
        ["patient_or_sample_witnesses_at_tenfold", "tumor_max_tpm"], ascending=[False, False]
    )
    surf_all = pd.concat([surf_50, surf_short], ignore_index=True)
    surf_rep = surf_all[surf_all["patient_or_sample_witnesses_at_tenfold"].fillna(0) >= 2].copy()
    n_intracell = int(
        ca_topo["localization_class"]
        .isin(
            [
                "Intracellular (nuclear / cytoplasmic / cytoskeletal)",
                "Internal organelle / minimal-ECD membrane",
            ]
        )
        .sum()
    )
    n_secreted = int(ca_topo["localization_class"].eq("Secreted / extracellular matrix").sum())
    n_surf_all = len(surf_all)
    h_ca_total_n = int(hc["cta"]) + int(hc["ca_only"])
    intracell_pct = 100.0 * n_intracell / max(h_ca_total_n, 1)
    secreted_pct = 100.0 * n_secreted / max(h_ca_total_n, 1)
    surf_pct = 100.0 * n_surf_all / max(h_ca_total_n, 1)

    # Exact reproductive qualification routes across all three species
    elig_expr = h_ts[
        h_ts["category"].isin(["CTA", "Cancer Antigen only", "Reproductive Antigen only"])
        | h_ts["classification"].eq("Other:Expression")
    ].copy()
    unmeas_home = elig_expr["home_tissue"].fillna("").eq("olfactory epithelium")
    ca_10x = (elig_expr["tumor_fold"].fillna(0) >= 10.0) & (~unmeas_home)
    ra_10x = elig_expr["reproductive_fold"].fillna(0) >= 10.0
    h_cta_df = h_ts[h_ts["category"].eq("CTA")]
    h_routes = h_cta_df["reproductive_qualifying_route"].value_counts()
    cta_10x_direct = int(h_routes.get("native_tpm_enrichment", 0))
    n_protamine_cta = int(h_routes.get("germline_tf_protamine_diluted", 0))
    n_dev_umi_cta = int(h_routes.get("developmental_umi_cpm", 0))
    if (
        cta_10x_direct != int((ca_10x & ra_10x).sum())
        or cta_10x_direct + n_protamine_cta + n_dev_umi_cta != len(h_cta_df)
        or set(
            h_cta_df.loc[
                h_cta_df["reproductive_qualifying_route"].eq("germline_tf_protamine_diluted"),
                "protein_group_label",
            ]
        )
        != {"FOXR2", "PPP4R3C", "SPATA31A3"}
        or set(
            h_cta_df.loc[
                h_cta_df["reproductive_qualifying_route"].eq("developmental_umi_cpm"),
                "protein_group_label",
            ]
        )
        != {"AMELX", "HOXB1"}
    ):
        raise ValueError(
            "Human reproductive qualification routes disagree with the manuscript text"
        )
    h_prostate_ctas = int(
        h_cta_df["reproductive_qualifying_compartments"]
        .fillna("")
        .str.split(" | ", regex=False)
        .map(lambda parts: "prostate" in parts)
        .sum()
    )
    m_routes = m_ctas_all["reproductive_qualifying_route"].value_counts()
    m_direct_n = int(m_routes.get("native_tpm_enrichment", 0))
    m_umi_df = m_ctas_all[m_ctas_all["reproductive_qualifying_route"].eq("developmental_umi_cpm")]
    m_umi_n = len(m_umi_df)
    m_umi_sources = m_umi_df["reproductive_qualifying_source"].value_counts()
    m_testis_umi_n = int(m_umi_sources.get("gse109033_mouse_testis_scrna", 0))
    m_gastr_umi_n = int(m_umi_sources.get("emtab6967_mouse_gastrulation", 0))
    luzp4_row = m_ctas_all.set_index("protein_group_label").loc["Luzp4"]
    luzp4_bulk_fold = float(luzp4_row["reproductive_fold"])
    if (
        m_direct_n + m_umi_n != len(m_ctas_all)
        or m_testis_umi_n + m_gastr_umi_n != m_umi_n
        or str(luzp4_row["reproductive_qualifying_route"]) != "developmental_umi_cpm"
        or str(luzp4_row["reproductive_qualifying_source"]) != "gse109033_mouse_testis_scrna"
        or set(
            m_umi_df.loc[
                m_umi_df["reproductive_qualifying_source"].eq("emtab6967_mouse_gastrulation"),
                "protein_group_label",
            ]
        )
        != {"Gsc"}
    ):
        raise ValueError(
            "Mouse reproductive qualification routes disagree with the manuscript text"
        )
    d_direct_n = int(d_ctas_all["reproductive_qualifying_route"].eq("native_tpm_enrichment").sum())
    if d_direct_n != len(d_ctas_all):
        raise ValueError("Dog reproductive qualification routes disagree with the manuscript text")
    h_cta_wit2 = int(h_cta_df["patient_or_sample_witnesses_at_tenfold"].fillna(0).ge(2).sum())
    h_cta_pts2 = int(h_cta_df["independent_patients_at_tenfold"].fillna(0).ge(2).sum())
    h_m_to_f_ratio = int(hc["m"]) / max(int(hc["f"]), 1)
    h_cta_female_organ_sum = int(hc["m"]) + int(hc["p"])
    h_cta_male_organ_sum = int(hc["f"]) + int(hc["p"])
    from oncoref import antigens as _antigens

    h_cta_female_screen = len(_antigens.table("CTA", species="human", sex="female"))
    h_cta_male_screen = len(_antigens.table("CTA", species="human", sex="male"))
    h_cta_ov_any = int(h_cta_df["unsafe_sequence_overlap_pct"].fillna(0.0).gt(0.0).sum())
    h_cta_ov_20 = int(h_cta_df["unsafe_sequence_overlap_pct"].fillna(0.0).gt(20.0).sum())
    h_cta_med_safe2 = int(h_cta_df["safe_2mm_9mers"].fillna(0.0).median())
    h_pub_df = h_ts[h_ts["published_nomination"].fillna(False).astype(bool)]
    h_pub_n = len(h_pub_df)
    h_pub_unsafe = int(h_pub_df["category"].eq("Unsafe").sum())
    h_pub_unsafe_pct = 100.0 * h_pub_unsafe / max(h_pub_n, 1)
    h_pub_cta = int(h_pub_df["category"].eq("CTA").sum())
    h_unlisted_df = h_cta_df[~h_cta_df["published_nomination"].fillna(False).astype(bool)]
    h_unlisted_cta = len(h_unlisted_df)
    h_unlisted_rep_n = int(h_unlisted_df["tumor_support"].eq("replicated").sum())
    h_unlisted_cl_mask = h_cta_cl_qual.loc[h_unlisted_df.index]
    supported = h_unlisted_df.loc[h_unlisted_cl_mask]
    h_unlisted_rep_cl_n = int(supported["tumor_support"].eq("replicated").sum())
    examples = supported.sort_values(
        ["patient_or_sample_witnesses_at_tenfold", "protein_group_label"],
        ascending=[False, True],
    ).head(3)
    example_names = [
        f"{r.protein_group_label} ({r.cell_line_top_model}, {r.cell_line_max_tpm:,.1f} nTPM)"
        for r in examples.itertuples()
    ]
    line_examples = ", ".join(example_names[:-1]) + " and " + example_names[-1]
    tumor_only = h_unlisted_df.loc[~h_unlisted_cl_mask].set_index("protein_group_label", drop=False)
    khdc = tumor_only.loc["KHDC3L"]
    ervv = tumor_only.loc["ERVV-2"]

    h_cta_tbl = _antigens.table("CTA", species="human")
    h_ped_n = int(h_cta_tbl["pediatric_caution"].sum())
    h_niche_n = int(h_cta_tbl["niche_caution"].sum())
    sweep_csv = root / "docs/antigen-whitepaper/criteria-sensitivity-sweep.csv"
    sweep = pd.read_csv(sweep_csv)
    fold = sweep.loc[sweep["panel"].eq("B_human_fold")].set_index("enrichment_fold")
    sw_cta_5, sw_rep_5 = int(fold.loc[5, "n_cta"]), int(fold.loc[5, "n_cta_replicated"])
    sw_cta_20, sw_rep_20 = int(fold.loc[20, "n_cta"]), int(fold.loc[20, "n_cta_replicated"])

    active_policy_id = target_selection.POLICY_ID
    pkg_ver = oncoref_version.__version__
    tech_report_url = (
        f"https://github.com/pirl-unc/oncoref/blob/v{pkg_ver}/docs/antigen-technical-report.md"
    )

    spotlight_specs = [
        (
            "PRAME",
            "IMA203 confirmed responses in 11/38 patients (28.9%) [4]",
        ),
        ("NY-ESO-1", "1G4 responses in 11/18 synovial sarcomas and 11/20 melanomas [2]"),
        ("MAGEA4", "Afami-cel pooled 19/52 (36.5%) ORR in SPEARHEAD-1 [1]"),
        ("CTAG2", "LAGE-1a shares the NY-ESO-1 epitope targeted by lete-cel [5]"),
        (
            "XAGE1A/B",
            "Highest mortality-weighted RNA coverage at the 95th percentile (10.2%)",
        ),
        (
            "MAGEA6",
            "Shares 71.9% of its nine-residue peptides with MAGEA3",
        ),
        ("MAGEA1", "Early MAGE antigen expressed in SCLC, melanoma, and HNSCC"),
        ("MAGEA10", "Clinical TCR-T target in lung, urothelial, and head-and-neck tumors"),
        ("MAGEC2", "Frequent reactivation in melanoma, lung, and neuroendocrine tumors"),
        ("CSAG1", "Broad Xq28 antigen across thyroid, sarcoma, and melanoma"),
        ("SSX1", "Synovial sarcoma and osteosarcoma cancer-germline target"),
        ("SSX2/B", "SSX2 and SSX2B encode identical proteins"),
        ("PAGE2", "High-abundance neuroblastoma, lung, and multiple myeloma antigen"),
        ("CT83", "Also known as KK-LC-1 [30]"),
        ("PLAC1", "Secreted trophoblast antigen reactivated in Wilms and epithelial tumors"),
        ("TBXT", "Brachyury, a notochord transcription factor in chordoma [52]"),
        ("DUX4", "Early embryonic transcription factor in B-ALL and solid tumors"),
        ("ADAM2", "Cell-surface metalloprotease (512 aa ectodomain) in breast and lung cancer"),
        ("FMR1NB", "Cell-surface ectodomain CTA (94 aa) in myeloma, melanoma, and sarcoma"),
        ("BTN1A1", "Lactation-associated antibody target [33]"),
    ]
    h_by_label = h_ts.set_index("protein_group_label")
    t_spotlight_rows: list[list[object]] = []
    for sym, note in spotlight_specs:
        r = h_by_label.loc[sym]
        pts = (
            int(r["independent_patients_at_tenfold"])
            if pd.notna(r["independent_patients_at_tenfold"])
            else 0
        )
        top_ca = str(r["tumor_top_cancer_code"]) if pd.notna(r["tumor_top_cancer_code"]) else "-"
        max_tpm = float(r["tumor_max_tpm"]) if pd.notna(r["tumor_max_tpm"]) else 0.0
        cl_model = (
            str(r["cell_line_top_model"])
            if pd.notna(r["cell_line_top_model"]) and str(r["cell_line_top_model"]).strip()
            else "-"
        )
        cl_tpm = float(r["cell_line_max_tpm"]) if pd.notna(r["cell_line_max_tpm"]) else 0.0
        cl_str = f"{cl_model} ({cl_tpm:,.0f})" if cl_model != "-" and cl_tpm > 0 else "-"
        t_spotlight_rows.append(
            [
                sym,
                str(r["sex_restriction_code"]),
                f"{pts:,}",
                f"{top_ca} ({max_tpm:,.0f})",
                cl_str,
                note,
            ]
        )

    # Table 2. The peak is the largest signal relative to its assay-specific limit.
    audit_path = root / "docs/antigen-whitepaper/near-cta-literature-audit.csv"
    audit = pd.read_csv(audit_path).set_index("symbol", verify_integrity=True)
    evidence = [
        (
            "IGF2BP1",
            "Kidney collecting ducts (7.0–8.7 nTPM) and bronchus (8.4 nTPM)",
            "Staining and single-cell RNA agree in both organs",
        ),
        (
            "ROPN1",
            "Cardiomyocytes (13.0 nTPM) and salivary cells (32.9 nTPM)",
            "The related protein ROPN1B is also expressed in heart and brain",
        ),
        (
            "CLDN6",
            "Pancreatic duct cells (up to 64.8 nTPM), whole pancreas and basal ganglia",
            "Pancreatic expression exceeds the 8 nTPM limit",
        ),
        (
            "PRSS21",
            "Eosinophils (33.0 nTPM), progenitor cells (10.0 TPM) and lung macrophages",
            "Five assays flag expression in healthy tissues",
        ),
        (
            "WT1",
            "Mesothelial cells (79.3 nTPM), renal podocytes and marrow",
            "Mass spectrometry detected seven peptides in healthy tissue",
        ),
        (
            "DDX43",
            "Lung macrophages, kidney, liver, vascular cells and immune cells",
            "Five assays flag expression despite no detected healthy-tissue peptides",
        ),
        (
            "XAGE2",
            "Type I and II alveolar cells (up to 49.9 nTPM) and whole lung (5.3 nTPM)",
            "Type I cell signal across 39 donors in eight studies",
        ),
        (
            "MAGEA3",
            "Colonic cells (53.1 nTPM). The ratio refers to MAGEA3 alone",
            "The neurologic trial did not establish which peptide caused injury [6, 50]",
        ),
        (
            "LY6K",
            "Conjunctiva, cornea, esophagus (12.0 nTPM) and tongue (106 nTPM)",
            "Nine donors contributed conjunctival evidence",
        ),
        (
            "HORMAD1",
            "Corneal basal cells, tongue, skin and monocytes",
            "Seven donors across three studies contributed ocular evidence",
        ),
        (
            "BIRC5",
            "Colon crypts (199 nTPM), marrow progenitors and cornea",
            "Mass spectrometry detected 12 peptides in healthy tissue",
        ),
        (
            "AFP",
            "Kidney proximal tubules (393 nTPM), cornea and adult liver",
            "Renal expression exceeds the 4 nTPM limit",
        ),
    ]
    unnominated_table2 = {
        symbol
        for symbol, _, _ in evidence
        if not bool(h_by_label.loc[symbol, "published_nomination"])
    }
    if unnominated_table2 != {"AFP", "CLDN6", "WT1", "XAGE2"}:
        raise ValueError(f"Unexpected unnominated rows in Table 2: {sorted(unnominated_table2)}")
    t_near_cta_rows = [
        [
            f"{symbol}†" if symbol in unnominated_table2 else symbol,
            audit.loc[symbol, "peak_breach_ratio"].replace("x", "×"),
            signal,
            note,
        ]
        for symbol, signal, note in evidence
    ]

    # Table 5. Preserve the clinical endpoint and full HLA restrictions for each regimen.
    calibrated_bids = {"prame_ima203", "ctag2_lete_cel_c259"}
    t5_tcr_rows: list[list[object]] = []
    n_tcr_trials = len(gs_eval)
    n_tcr_excl = int(gs_eval["clinical_stratum"].eq("excluded_not_potency_proven").sum())
    n_tcr_evaluable = n_tcr_trials - n_tcr_excl
    tolerated = gs_eval["clinical_stratum"].eq("safe_cta_potency_proven")
    n_tcr_safe_cta = int(tolerated.sum())
    n_retained = int((tolerated & gs_eval["oncoref_category"].eq("CTA")).sum())
    n_tcr_safe_cal = int((tolerated & gs_eval["benchmark_id"].isin(calibrated_bids)).sum())
    n_tcr_uncalibrated = n_tcr_safe_cta - n_tcr_safe_cal
    for r in gs_eval.itertuples(index=False):
        bid = str(getattr(r, "benchmark_id", ""))
        tgt = str(getattr(r, "target_symbol", ""))
        if bid in calibrated_bids:
            tgt = f"{tgt}†"
        cross_s = getattr(r, "cross_recognized_symbols", "")
        if pd.notna(cross_s) and str(cross_s):
            cross_clean = str(cross_s).replace(";", ", ")
            if bid == "magea3_a1_titin":
                cross_clean = f"{cross_clean}*"
            tgt = f"{tgt} → {cross_clean}"
        pts_tr = getattr(r, "patients_treated", np.nan)
        orr_v = getattr(r, "orr_pct", np.nan)
        endpoint = str(getattr(r, "response_endpoint", ""))
        if endpoint == "prophylactic_rfs":
            pot = f"n={int(pts_tr)}, 100% RFS‡"
        elif endpoint == "tumor_regression":
            pot = f"n={int(pts_tr)} (7 measurable), 3 >30% regression§"
        elif endpoint == "orr" and pd.notna(orr_v):
            if float(orr_v) > 0:
                pot = f"n={int(pts_tr)}, {float(orr_v):.1f}% ORR"
            else:
                pot = f"n={int(pts_tr)}, 0% ORR"
            if bid == "ny_eso_1_1g4_c259":
                pot = f"{pot}, synovial sarcoma and melanoma"
            elif bid == "ctag2_lete_cel_c259":
                pot = f"{pot}, MRCLS"
            elif bid == "magea4_afami_cel":
                pot = f"{pot}, pooled SPEARHEAD-1"
            elif bid == "prame_ima203":
                pot = f"{pot} including unconfirmed, 11/38 confirmed (28.9%)"
        elif endpoint == "lethal_in_vivo_cytolysis":
            pot = f"n={int(pts_tr)}, ORR unavailable"
        elif endpoint == "pending":
            pot = "Phase 1 pending"
        else:
            raise ValueError(f"Unhandled response_endpoint {endpoint!r} for {bid}")
        concise_tox = _CONCISE_TCR_TOXICITY.get(
            bid, str(getattr(r, "observed_clinical_toxicities", ""))
        )
        prod_raw = str(getattr(r, "product_name", ""))
        prod_short = {
            "ny_eso_1_1g4_c259": "1G4-a95:LY [2]",
            "ctag2_lete_cel_c259": "lete-cel [5]",
            "magea4_afami_cel": "afami-cel / c1032 [1]",
            "prame_ima203": "IMA203 [4]",
            "magea10_adp_a2m10": "ADP-A2M10 / c796 SPEAR T-cells [61]",
            "ny_eso_1_tbi1301": "TBI-1301 [31]",
            "ceacam5_nci_tcr": "NCI murine anti-CEA(691-699) TCR-T [8]",
            "mlana_dmf5_tcr": "NCI DMF5 anti-MART-1 TCR-T [9]",
            "pmel_gp100_tcr_imm": "gp100 TCR-T [9]",
            "tyr_til1383i_tcr": "TIL1383I CD8-independent anti-tyrosinase TCR-T [62]",
            "magea3_a2_neuro": "NCI murine anti-MAGE-A3(112-120) TCR-T [6, 50]",
            "magea3_a1_titin": "Affinity-enhanced anti-MAGE-A3 a3a TCR-T [7]",
            "magea3_dp4_6f9": "NCI 6F9 patient-Treg-derived CD4+ TCR-T [29]",
            "afp_adp_a2afp": "ADP-A2AFP SPEAR TCR-T [63]",
            "wt1_ttcr_c4": "TTCR-C4 EBV-specific CD8+ TCR-T [28]",
            "magea1_ima202": "IMA202 [64]",
            "ct83_kklc1_phase1": "NCI / Rutgers anti-KK-LC-1 TCR-T [30]",
        }.get(bid, prod_raw.split(" (")[0])
        hla_full = format_hla_restriction(str(getattr(r, "hla_restriction", "")))
        ratio_v = float(getattr(r, "strongest_proxy_ratio", 0.0))
        t5_tcr_rows.append(
            [
                tgt,
                f"{prod_short} ({hla_full})",
                pot,
                concise_tox,
                f"{getattr(r, 'oncoref_classification', '')} ({_fmt_ratio(ratio_v)})",
            ]
        )

    # Table 4. Keep raw specimen counts separate from the replication criterion.
    t4_surface_rows: list[list[object]] = []
    for r in surf_rep.itertuples(index=False):
        samples, observations, patients = tumor_counts(r)
        t4_surface_rows.append(
            [
                r.protein_group_label,
                r.sex_restriction_code or "CA only",
                r.surface_architecture,
                f"{int(r.ecd_max_continuous_aa)} ({int(r.ecd_total_aa)})",
                f"{r.tumor_max_tpm:.1f}",
                samples,
                observations,
                patients,
                f"{int(r.safe_2mm_9mers):,}",
            ]
        )

    # Table S10: Tri-species summary table
    t5_species_rows: list[list[object]] = [
        [
            "Human",
            "GRCh38",
            "19,893 (20,099)",
            f"{h_n_cohorts} cohorts + {h_n_lines:,} lines",
            hc["cta"],
            f"{hc['ca_only']:,}",
            f"{hc['ra_only']:,}",
            f"{hc['other']:,}",
            f"{hc['unsafe']:,}",
        ],
        [
            "Dog",
            "CanFam3.1",
            "20,082 (20,199)",
            f"{d_n_cohorts} cohorts ({d_samples} specimens) + {d_n_lines} lines",
            dc["cta"],
            f"{dc['ca_only']:,}",
            f"{dc['ra_only']:,}",
            f"{dc['other']:,}",
            f"{dc['unsafe']:,}",
        ],
        [
            "Mouse",
            "GRCm39",
            "21,433 (21,760)",
            f"{m_n_cohorts} cohorts ({m_samples} tumors) + {m_n_lines} lines",
            mc["cta"],
            f"{mc['ca_only']:,}",
            f"{mc['ra_only']:,}",
            f"{mc['other']:,}",
            f"{mc['unsafe']:,}",
        ],
    ]

    cta_f_labels = sorted(
        h_ts.loc[h_ts["sex_restriction_code"].eq("CTA-F"), "protein_group_label"]
        .astype(str)
        .tolist()
    )
    cta_f_ital = ", ".join(f"*{s}*" for s in cta_f_labels)
    tri_ital = ", ".join(f"*{s}*" for s in tri_species_syms)
    dm_ital = ", ".join(f"*{s}*" for s in dm_only_syms)

    if landscape_summary is None:
        raise ValueError("Missing CTA landscape summary")
    ls = landscape_summary
    ls_n_cohorts_total = int(ls["n_cohorts"])
    ls_n_samples_total = int(ls["n_patient_samples"])
    ls_n_burden_cohorts = int(ls["us_mortality_p90"]["n_cohorts"])
    ls_n_burden_cats = int(ls["us_mortality_p90"]["n_categories"])
    ls_us_mort_p95 = float(ls["us_mortality_p95"]["all_ctas_pct"])
    ls_us_mort_p90 = float(ls["us_mortality_p90"]["all_ctas_pct"])
    ls_us_mort_p90_nm = float(ls["us_mortality_p90_nomage"]["all_ctas_pct"])
    ls_top_mort_p90_gene = str(ls["us_mortality_p90"]["top_cta"])
    ls_top_mort_p90_pct = float(ls["us_mortality_p90"]["top_cta_pct"])
    ls_top_mort_p95_gene = str(ls["us_mortality_p95"]["top_cta"])
    ls_xage_mort = float(ls["us_mortality_p95"]["top_cta_pct"])
    ls_us_inc_p95 = float(ls["us_incidence_p95"]["all_ctas_pct"])
    ls_us_inc_p90 = float(ls["us_incidence_p90"]["all_ctas_pct"])
    ls_us_inc_p90_nm = float(ls["us_incidence_p90_nomage"]["all_ctas_pct"])
    ls_top_inc_p90_gene = str(ls["us_incidence_p90"]["top_cta"])
    ls_top_inc_p90_pct = float(ls["us_incidence_p90"]["top_cta_pct"])
    estimates = checkpoint_estimates(checkpoint_inputs(data_dir))
    response = estimates["primary", "tmb", "ici_orr"]
    pending = estimates["include_pending_orr", "tmb", "ici_orr"]
    coverage = estimates["primary", "tmb", "cta_coverage_p90"]
    pd1 = estimates["matched", "cta_coverage_p90", "strict_apd1_orr"]
    ici = estimates["matched", "cta_coverage_p90", "ici_orr"]

    t6_related_rows = [
        [
            "CTDatabase [11]",
            "Curated human genes",
            "RT-PCR and expressed sequence tags",
            "Testis expression and published tumor observations",
        ],
        [
            "Wang and da Silva [12, 43]",
            "Human gene surveys",
            "GTEx and TCGA bulk RNA",
            "Testis enrichment and tumor activation",
        ],
        [
            "Bruggeman [13]",
            "Human germ cells",
            "Microdissected germ cells and somatic tissues",
            "Expression during spermatogenesis",
        ],
        [
            "Loriot et al. (CTexploreR) [44]",
            "Human genes",
            "GTEx, HPA, CCLE and TCGA",
            "Cancer-germline gene survey and exploration in R",
        ],
        [
            "TANTIGEN 2.0 [45]",
            "Human epitopes",
            "Published antigen and T-cell studies",
            "Experimentally reported epitopes",
        ],
        [
            "HLA Ligand Atlas and nuORFdb [46, 47]",
            "Human peptides",
            "Mass spectrometry and ribosome profiling",
            "Presented ligands and noncanonical translation products",
        ],
        [
            "Dannenfelser [49]",
            "Human surface proteins",
            "GTEx and HPA",
            "Surface antigen pairs for combinatorial recognition",
        ],
        [
            "OncoRef",
            f"Human ({hc['cta']}), Dog ({dc['cta']}), Mouse ({mc['cta']})",
            "Bulk, single-cell, immune and protein measurements",
            "Healthy tissue expression, recurrence in tumors, anatomy and peptide similarity",
        ],
    ]

    title_str = "Defining cancer–testis antigens and mapping their expression across cancers"
    author_str = "Alex Rubinsteyn"
    affil_str = "Department of Genetics, Computational Medicine Program, and Lineberger Comprehensive Cancer Center, University of North Carolina at Chapel Hill, Chapel Hill, NC, USA"
    from cta_landscape.definition_coverage import definition_panels

    tables = data_dir.parent / "tables"
    paired = pd.read_csv(tables / "definition-coverage.csv")
    p90 = paired.loc[paired.cutoff.eq("p90")].set_index("cancer_code")
    p95 = paired.loc[paired.cutoff.eq("p95")].set_index("cancer_code")
    all90 = p90.loc["ALL"]
    all95 = p95.loc["ALL"]
    prostate = p90.loc["PRAD"]
    chordoma = p90.loc["SARC_CHOR"]
    panel_sizes = definition_panels(h_ts).sum()
    n_testis = int(panel_sizes.testis_supported)
    gains = pd.read_csv(tables / "additional-coverage.csv")
    observed = gains.loc[gains.cutoff.eq("p90")].set_index(["cancer_code", "protein"])
    attribution = observed.gained_specimens
    organ = observed.loc["PRAD"].sort_values("above_cutoff", ascending=False)
    elsewhere = (
        observed.loc["ALL", "above_cutoff"].subtract(organ.above_cutoff, fill_value=0).astype(int)
    )
    sources = pd.read_csv(tables / "nomination-sources.csv")
    modes = h_cta_df.tumor_activation_mode.value_counts()
    unlisted_modes = h_unlisted_df.tumor_activation_mode.value_counts()
    with_citations = h_unlisted_df.paper_source_count.gt(0).sum()
    outside_prostate = h_unlisted_df.qualifying_cancer_codes.str.split(" | ", regex=False).map(
        lambda codes: any(code and code != "PRAD" for code in codes)
    )
    if (
        set(organ.index) != {"RLN1", "TGM4", "SEMG2", "PATE1"}
        or not organ.ectopic.eq(0).all()
        or prostate.gained_lineage_only != prostate.gained
        or all90.gained_both
        or all95.gained_both
        or set(h_unlisted_df.loc[~outside_prostate, "protein_group_label"]) != {"SEMG2"}
    ):
        raise ValueError("Recheck the lineage examples against the tumor cohorts")
    support = pd.read_csv(tables / "mouse-tumor-support.csv").set_index("protein_group_label")
    dog_support = pd.read_csv(tables / "dog-tumor-support.csv").set_index("protein_group_label")
    mice = m_coh.set_index("cancer_code").n_samples
    dogs = d_coh.set_index("cancer_code").n_samples
    if (
        len(support) != mc["cta"]
        or len(dog_support) != dc["cta"]
        or all90.specimens != ls_n_samples_total
    ):
        raise ValueError("Preprint comparison and catalog denominators disagree")
    if not (
        attribution.loc["SARC_CHOR", "TBXT"] == chordoma.gained
        and attribution.loc["SARC_CHOR", "BTN1A1"] == 1
        and all90.gained_tbxt_chordoma_ectopic == all90.gained_ectopic_only - chordoma.gained + 1
        and all95.gained_tbxt_chordoma_ectopic == 20
        and support.B16F10.gt(0).sum() == 1
        and support.at["Luzp4", "B16F10"] == mice.B16F10
    ):
        raise ValueError("Recheck the chordoma and melanoma examples against the updated cohorts")
    unlisted_p = int(h_unlisted_df["sex_restriction_code"].eq("CTA-P").sum())
    abstract_para = (
        "We define a cancer–testis antigen (CTA) as an eligible protein group enriched in both "
        "tumors and reproductive or developmental tissues, relative to a common healthy-tissue "
        "baseline. Eligibility requires adequate measurements, limited expression in other "
        "healthy tissues and acceptable sequence specificity. We apply a default tenfold "
        "threshold within each species, with documented single-cell and protamine-dilution "
        "qualification routes. "
        f"Of {hc['cta']} human CTAs, {modes.ectopic} showed tumor enrichment only outside "
        f"their mapped tissue lineages, {modes.lineage_retained} only within them and "
        f"{modes.ectopic_and_lineage_retained} in both settings. "
        f"Of {h_pub_n:,} protein groups nominated by {len(sources)} sources, {h_pub_cta} qualified. "
        f"Among {all90.specimens:,} tumor specimens, {all90.nominated_ctas:,} expressed at least one "
        "nominated CTA in the top tenth of their RNA expression distribution. "
        f"Adding the {h_unlisted_cta} CTAs outside the nomination set raised this count to {all90.all_ctas:,}. "
        f"Of the {all90.gained} additional specimens, {all90.gained_lineage_only} showed only "
        f"mapped lineage matches (including {prostate.gained} prostate tumors) and "
        f"{all90.gained_ectopic_only} expressed a candidate outside its mapped lineage. "
        f"Treating *TBXT* as a chordoma lineage marker, consistent with its notochordal biology, "
        f"reduced those outside-lineage gains from {all90.gained_ectopic_only} to "
        f"{all90.gained_tbxt_chordoma_ectopic} without changing membership. "
        "We applied the same definition to mouse tumor models and spontaneous cancers in dogs. "
        "Separating CTA membership from tissue lineage distinguishes mapped lineage matches "
        "from ectopic expression without equating a tissue-map match with demonstrated cellular origin."
    )

    # Emit both formats from one sequence of sections, captions and data rows.
    md_lines = [
        f"# {title_str}",
        "",
        f"**{author_str}**",
        "",
        f"*{affil_str}*",
        "",
        "[alex.rubinsteyn@unc.edu](mailto:alex.rubinsteyn@unc.edu)",
        "",
        f"Preprint · 20 December 2026 · OncoRef v{pkg_ver}",
        "",
        "[Download PDF](oncoref-antigen-preprint.pdf) · [LaTeX source](oncoref-antigen-preprint.tex) · "
        "[Technical report](../antigen-technical-report.md) · "
        "[Report PDF](../antigen-whitepaper/oncoref-antigen-technical-report.pdf) · "
        "[Supplementary Table S1](tables/candidate-surface-topology.csv) · "
        "[Table S2](tables/checkpoint-sources.csv) · [Table S3](tables/checkpoint-estimates.csv) · "
        "[Human candidates](tables/human-candidates.csv) · [Paired coverage](tables/definition-coverage.csv) · "
        "[Additional coverage](tables/additional-coverage.csv) · [Mouse models](tables/mouse-tumor-support.csv) · "
        "[Canine cancers](tables/dog-tumor-support.csv) · [Animal cohorts](tables/animal-cohorts.csv) · "
        "[Nomination sources](tables/nomination-sources.csv) · [Species inputs](tables/species-inputs.csv)",
        "",
        "## Abstract",
        "",
        abstract_para,
        "",
    ]
    title_tex = _tex_esc(title_str).replace(" and mapping ", r"\\[2pt]and mapping ")
    tex_lines: list[str] = [
        r"\documentclass[10pt,letterpaper]{article}",
        r"\usepackage[margin=0.82in]{geometry}",
        r"\usepackage{fontspec}",
        r"\setmainfont{Georgia}",
        r"\setsansfont{Helvetica Neue}",
        r"\setmonofont[Scale=0.84]{Menlo}",
        r"\usepackage{amsmath,amssymb}",
        r"\usepackage{graphicx}",
        r"\usepackage{booktabs,tabularx,array}",
        r"\usepackage{xcolor}",
        r"\usepackage[colorlinks=true,linkcolor=NavyBlue,citecolor=NavyBlue,urlcolor=NavyBlue]{hyperref}",
        r"\usepackage{caption}",
        r"\usepackage{titlesec}",
        r"\usepackage{fancyhdr}",
        r"\definecolor{NavyBlue}{HTML}{1B4F72}",
        r"\definecolor{InkGray}{HTML}{334155}",
        r"\usepackage{placeins}",
        r"\newcolumntype{L}[1]{>{\raggedright\arraybackslash}p{#1}}",
        r"\newcolumntype{Y}{>{\raggedright\arraybackslash}X}",
        r"\captionsetup{font=small,labelfont=bf,labelsep=period,skip=6pt,justification=raggedright,singlelinecheck=false}",
        r"\titleformat{\section}{\large\sffamily\bfseries\color{NavyBlue}}{\thesection.}{0.5em}{}",
        r"\titleformat{\subsection}{\normalsize\sffamily\bfseries\color{InkGray}}{\thesubsection}{0.5em}{}",
        r"\pagestyle{fancy}",
        r"\fancyhf{}",
        r"\fancyhead[L]{\footnotesize\sffamily\color{InkGray}Rubinsteyn \enspace / \enspace Defining cancer--testis antigens}",
        rf"\fancyhead[R]{{\footnotesize\sffamily\color{{NavyBlue}}Preprint · 20 December 2026 · OncoRef v{pkg_ver}}}",
        r"\fancyfoot[C]{\footnotesize\sffamily\thepage}",
        r"\renewcommand{\headrulewidth}{0.3pt}",
        r"\setlength{\headheight}{14pt}",
        r"\setlength{\parskip}{5pt}",
        r"\setlength{\parindent}{0pt}",
        r"\setlength{\emergencystretch}{3em}",
        # Avoid splitting short paragraphs while permitting breaks around figures.
        r"\interlinepenalty=250",
        r"\widowpenalty=10000",
        r"\clubpenalty=10000",
        r"\raggedbottom",
        r"\begin{document}",
        r"\begin{center}",
        rf"{{\LARGE\sffamily\bfseries\color{{NavyBlue}} {title_tex}}}\par",
        rf"{{\large\sffamily {author_str}}}\par",
        rf"{{\small {_tex_esc(affil_str)}}}\par",
        r"{\small \href{mailto:alex.rubinsteyn@unc.edu}{alex.rubinsteyn@unc.edu}}",
        r"\end{center}",
        r"\section*{Abstract}",
        _md_to_tex_inline(abstract_para),
    ]

    def section(number: str, heading: str) -> None:
        if number in {"2.3", "2.4", "2.5", "2.6", "2.7", "3"}:
            tex_lines.append(r"\FloatBarrier")
        sub = "." in number
        md_lines.extend([f"### {number} {heading}" if sub else f"## {number}. {heading}", ""])
        command = "subsection" if sub else "section"
        tex_lines.append(rf"\{command}{{{_tex_esc(heading)}}}")

    def paragraph(body: str) -> None:
        md_lines.extend([body, ""])
        tex_lines.append(_md_to_tex_inline(body) + "\n")

    def figure(
        number: int | str, name: str, label: str, title: str, caption: str, *, panel: str = ""
    ) -> None:
        # Tall composites shrink the smallest labels below reading size on a letter page.
        # Use the original vector panels for these figures, with one shared figure number.
        stem = f"figures/{name}" if name.startswith("fig") else f"figures/fig-main-{number}-{name}"
        md_lines.extend(
            [f"![{title}]({stem}.png)", "", f"**Figure {number}{panel} | {title}.** {caption}", ""]
        )
        height = 0.36 if number == 2 else 0.82
        tex_lines.append(r"\begin{figure}[!htbp]")
        prefix = "S" if str(number).startswith("S") else ""
        if panel:
            if panel != "a":
                # A table can intervene between panels, which rules out ContinuedFloat.
                tex_lines.append(r"\addtocounter{figure}{-1}")
            tex_lines.append(rf"\renewcommand{{\thefigure}}{{{prefix}\arabic{{figure}}{panel}}}")
        tex_lines.extend(
            [
                r"\centering",
                rf"\includegraphics[width=\linewidth,height={height}\textheight,keepaspectratio]{{{stem}.pdf}}",
                rf"\caption{{{_md_to_tex_inline(f'**{title}.** {caption}')}}}",
                rf"\label{{fig:{label}{panel}}}",
                r"\end{figure}",
            ]
        )

    def table(
        number: int | str,
        label: str,
        title: str,
        caption: str,
        columns: list[str],
        rows: list[list[object]],
        spec: str,
    ) -> None:
        md_lines.extend(
            [f"**Table {number} | {title}.** {caption}", "", _md_table(columns, rows), ""]
        )
        tex_lines.append(
            _tex_table(
                columns,
                rows,
                spec,
                f"**{title}.** {caption}",
                f"tab:{label}",
                size_cmd=r"\footnotesize",
            )
        )

    section("1", "Introduction")
    paragraph(
        "When a prostate tumor expresses a gene that is abundant in healthy prostate, does "
        "that gene count as a cancer–testis antigen (CTA)? The original concept linked tumors "
        "to germ cells [10–14]. Extending it to pregnancy, lactation and development captures "
        "other restricted expression patterns. It also raises a second question. Does a tumor "
        "express the gene outside its usual lineage, or does it retain a feature of its tissue of origin?"
    )
    paragraph(
        "A tumor antigen can be abundant in cancer and still pose a risk if a small population of "
        "healthy cells expresses it. T cells engineered with a T-cell receptor (TCR-T cells) recognize "
        "peptides displayed by human leukocyte antigen (HLA) molecules. These peptides can come "
        "from intracellular proteins as well as surface proteins."
    )
    paragraph(
        "Trials targeting MAGEA4, NY-ESO-1 and PRAME reported responses in solid tumors [1–5]. "
        "Two MAGEA3-directed trials reported fatal events. In one, the receptor cross-reacted with "
        "a peptide from cardiac titin [7]. In the other, the peptide responsible for neurologic injury "
        "remains unresolved [6, 50]. Trials targeting CEACAM5, MLANA and PMEL also reported injury "
        "to healthy tissues [8, 9]."
    )
    paragraph(
        "Whole-organ RNA measurements can dilute signals from rare cells. For example, single-cell "
        "analysis identified CD19 in cells surrounding brain blood vessels. The finding suggests a "
        "possible mechanism for neurotoxicity after CD19-directed chimeric antigen receptor "
        "(CAR) T-cell therapy [48]."
    )
    paragraph(
        "We separated the rule for membership from the interpretation of expression in each "
        "cancer. We compared the resulting catalog with curated nominations [12–14, 30, 43, 44] "
        "and measured the contribution of lineage retention in the same tumors. We then used "
        "species-specific data to identify mouse models expressing each candidate and to "
        "describe spontaneous cancers in dogs [34–41]."
    )

    tex_lines.append(r"\clearpage")
    section("2", "Results")
    section("2.1", "A quantitative definition of cancer–testis antigens")
    paragraph(
        "**A CTA is an eligible protein group enriched in both tumors and reproductive or "
        "developmental tissues, relative to a common healthy-tissue baseline.** We group genes "
        "encoding identical canonical proteins and sum their RNA measurements within each specimen. "
        "Eligibility requires adequate data, expression below the applicable limits in other "
        "healthy tissues and enough sequence distinct from excluded proteins (Methods)."
    )
    paragraph(
        "Among eligible groups, tumor enrichment defines a cancer antigen (CA). Reproductive "
        "or developmental enrichment defines a reproductive antigen (RA). **CTA = CA ∩ RA.** "
        "Both comparisons use the same healthy baseline (H₀) for that group in that species. "
        "The default threshold is ten times H₀. One qualifying tumor suffices, whereas "
        "a cultured cell line alone cannot establish tumor enrichment. "
        "Healthy prostate is classified as a male accessory reproductive gland alongside seminal "
        f"vesicle and epididymis, so {h_prostate_ctas} human CTAs include prostate among their "
        "qualifying compartments; eligible proteins reaching 10 × H₀ in healthy prostate "
        "(for example, *TGM4*, *SEMG2* and *PATE1*) qualify as RAs without testis or embryonic expression."
    )
    paragraph(
        f"In humans, {h_ts['member_gene_ids'].map(json.loads).map(len).sum():,} protein-coding loci "
        f"formed {len(h_ts):,} groups (Figure 1). For example, CTAG1A and CTAG1B encode the same "
        f"NY-ESO-1 protein. We excluded {hc['unsafe']:,} groups on healthy-tissue evidence "
        "(Unsafe). Passing this step alone cannot establish clinical safety."
    )
    figure(
        1,
        "fig1-pipeline-architecture",
        "framework",
        "A common rule for each species",
        "Each species supplies its own proteome, healthy baseline, reproductive data and "
        "tumors. We apply both expression criteria after the eligibility checks.",
        panel="a",
    )
    paragraph(
        f"The {hc['cta']} human CTAs represent {h_cta_loci} loci. Another {hc['ca_only']} groups "
        f"met only the tumor criterion and {hc['ra_only']} met only the reproductive criterion. "
        f"The remaining {hc['other']:,} groups were ineligible or lacked sufficient evidence for "
        "either designation."
    )
    figure(
        1,
        "fig2-human-proteome-partition",
        "framework",
        "Classification of human proteins",
        "Each group contributes to one category. The horizontal axis is logarithmic.",
        panel="b",
    )
    paragraph(
        f"Of {hc['cta']} human CTAs, {cta_10x_direct} met both tenfold thresholds directly in "
        f"bulk or full-length TPM data. The remaining {n_protamine_cta + n_dev_umi_cta} qualified "
        f"through two documented reproductive routes (Methods, Table S4, Table S12). First, "
        f"{n_protamine_cta} germ-cell candidates (*FOXR2*, *PPP4R3C* and *SPATA31A3*) met the "
        "protamine-dilution rule in bulk testis (5–10 × H₀ with near-zero somatic baseline, "
        "replicated testis donors and germ-cell single-cell RNA support). Second, "
        f"{n_dev_umi_cta} met developmental UMI single-cell pseudobulk criteria: *AMELX* in fetal "
        "tooth ameloblasts across two developmental age groups [57] and *HOXB1* in an "
        "early-organogenesis embryo [56]."
    )
    paragraph(
        "**Where does a CTA appear?** We use **lineage retention** when the cancer arises "
        "in a tissue associated with the protein. We call expression outside the mapped lineage "
        "**ectopic**. "
        f"At the tumor enrichment threshold, {modes.ectopic} CTAs showed ectopic expression only, "
        f"{modes.lineage_retained} showed lineage retention only and "
        f"{modes.ectopic_and_lineage_retained} showed both. These labels describe observations "
        "after classification. Neither pattern changes whether a group qualifies."
    )
    paragraph(
        f"Tier 1 comprises {h_cta_wit2} CTAs with at least two qualifying tumor observations. "
        "We count each identified patient once and each sample without a patient identifier once. "
        f"For {h_cta_pts2} CTAs we could confirm expression in at least two distinct patients. "
        f"For the other {h_cta_wit2 - h_cta_pts2}, the available identifiers do not establish this. "
        f"Tier 2 comprises the {h_cta_single_n} CTAs supported by a single sample."
    )
    paragraph(
        f"Lowering the enrichment threshold to fivefold increased the total to {sw_cta_5}, "
        f"with {sw_rep_5} in Tier 1. Raising it to twentyfold reduced the total to {sw_cta_20}, "
        f"with {sw_rep_20} in Tier 1. At twentyfold, NY-ESO-1 and CTAG2 no longer qualified. "
        "The full sensitivity analysis appears in Appendix G of the technical report."
    )

    section("2.2", "Which nominated proteins meet the definition?")
    paragraph(
        f"The {len(sources)} sources in our comparison nominated {h_pub_n:,} distinct protein groups "
        f"(Table S11). Of these, {h_pub_unsafe:,} ({h_pub_unsafe_pct:.1f}%) exceeded a healthy-tissue "
        f"limit and {h_pub_n - h_pub_unsafe - h_pub_cta} fell outside the definition for other reasons. "
        f"The remaining {h_pub_cta} qualified as CTAs (Figure 2a)."
    )
    figure(
        2,
        "fig6-published-cta-nominations",
        "literature",
        "Classification of nominated protein groups",
        f"Each of the {h_pub_n:,} groups counts once across sources. The {h_unlisted_cta} CTAs "
        "without a nomination fall outside this denominator.",
        panel="a",
    )
    paragraph(
        f"Another {h_unlisted_cta} CTAs had no nomination in this set. OncoRef links {with_citations} "
        "of them to publications in other roles. For example, *TGM4* was already described as "
        "a prostate antigen [51]. We use nomination status solely to define the comparison."
    )
    paragraph(
        f"Of those {h_unlisted_cta} groups, {unlisted_modes.ectopic} showed only ectopic expression, "
        f"{unlisted_modes.ectopic_and_lineage_retained} showed both patterns and "
        f"{unlisted_modes.lineage_retained} showed lineage retention alone. "
        f"In non-prostate tumors, {outside_prostate.sum()} of the {h_unlisted_cta} reached the enrichment threshold. "
        "Only *SEMG2* reached it exclusively in prostate tumors."
    )
    paragraph(
        f"We found repeated tumor observations for {h_unlisted_rep_n} of the {h_unlisted_cta} groups. "
        "We also checked an independent panel of malignant cell lines. "
        f"At least one line reached 10 × H₀ for {len(supported)}/{h_unlisted_cta} candidates, "
        f"including {h_unlisted_rep_cl_n}/{h_unlisted_rep_n} in Tier 1. Among the {len(supported)}, the three with the most "
        f"tumor observations were {line_examples}."
    )
    paragraph(
        "Some candidates showed a different pattern in culture. "
        f"KHDC3L reached the threshold in {tumor_counts(khdc)[2]} patients and ERVV-2 in "
        f"{tumor_counts(ervv)[2]} identified patients. Neither reached its threshold in any cell line."
    )
    paragraph(
        "We grouped candidates by the reproductive tissues in which they were expressed (Figure 2b). "
        f"Male-restricted CTAs (CTA-M, {hc['m']}) outnumbered female-restricted CTAs "
        f"(CTA-F, {hc['f']}) by {h_m_to_f_ratio:.1f} to one. The latter were {cta_f_ital}. "
        f"Another {hc['p']} belonged to the pregnancy or lactation class (CTA-P), and {hc['mf']} "
        "showed reproductive expression in both sexes (CTA-MF)."
    )
    paragraph(
        "The organs present in a given patient determine which normal tissues require review. "
        f"In the model for nonpregnant, nonlactating female adults, {h_cta_female_organ_sum} candidates "
        f"lacked an exposed reproductive organ and {h_cta_female_screen} also met the tenfold margin "
        f"over protected organs. For male adults the corresponding counts were {h_cta_male_organ_sum} "
        f"and {h_cta_male_screen}. Table 1 lists examples across the four classes."
    )
    figure(
        2,
        "fig7-sex-restriction-asymmetry",
        "literature",
        "Reproductive expression classes",
        f"Stacked bars show the counts of human CTAs ({hc['cta']}) and RA-only groups "
        f"({hc['ra_only']}) in each reproductive expression class. The inset summarizes how "
        "many CTAs meet the tenfold margin over protected organs present under each "
        "anatomical assumption.",
        panel="b",
    )
    tex_lines.append(r"\clearpage")
    table(
        1,
        "spotlight",
        "Twenty human CTAs",
        "Patients are distinct identified individuals with a tumor at or above 10 × H₀ "
        "(cohorts without resolved patient identifiers, such as the 20 chordoma specimens "
        "for TBXT, are excluded from this count; Table S4). Peak values show "
        "the highest tumor expression in TPM and the highest cell-line expression in normalized "
        "TPM (nTPM), even when the cell line falls below threshold.",
        ["CTA", "Class", "Patients", "Peak tumor (TPM)", "Top line (nTPM)", "Notes"],
        t_spotlight_rows,
        "L{1.6cm} L{1.25cm} r L{2.35cm} L{2.25cm} Y",
    )
    paragraph(
        "The reasons for exclusion differed by tissue and assay (Table 2, showing eight excluded "
        "proteins from the 11-source CTA nomination set and four widely studied tumor antigens "
        "outside it). For example, pancreatic duct cells expressed CLDN6 at up to 64.8 nTPM, "
        "above the 8 nTPM limit. CLDN6 has also been studied as a CAR T-cell target [27]. "
        "Surface accessibility matters for a CAR, whereas a TCR can recognize a processed peptide "
        "even if the intact protein is inaccessible."
    )
    table(
        2,
        "nearcta",
        "Twelve widely studied candidates that exceeded healthy-tissue limits",
        "Eight proteins appear in the 11-source CTA nomination set (Table S11); † marks four "
        "widely studied tumor antigens outside that set (CLDN6, WT1, XAGE2 and AFP). The ratio "
        "is the highest measured signal divided by the corresponding assay limit; a ratio above "
        "one exceeds that limit. Each row lists selected observations.",
        ["Protein", "Ratio", "Healthy tissue evidence", "Interpretation"],
        t_near_cta_rows,
        "L{1.85cm} r L{6.05cm} Y",
    )
    paragraph(
        "Bulk mass spectrometry and single-cell RNA measurements address different questions. "
        "We found no healthy-tissue peptides from IGF2BP1, CLDN6, ROPN1, DDX43, XAGE2, LY6K, "
        "HORMAD1 or MAGEA3 in the surveyed mass spectrometry data [46]. The RNA criteria flagged "
        "all eight. Rare cell populations may contribute too little material for detection in whole organs."
    )

    section("2.3", "How much tumor expression reflects tissue lineage?")
    paragraph(
        f"We compared protein sets in the same {all90.specimens:,} tumor specimens. We counted "
        "each specimen once if at least one member of a set reached the 90th percentile (p90) "
        "of RNA abundance in that specimen. The tenfold rule measures enrichment over healthy "
        "tissue. The percentile measures abundance relative to other transcripts in a tumor."
    )
    paragraph(
        f"Every specimen expressed at least one of the {h_pub_n:,} nominated groups at p90 (Table 3). "
        f"Excluding groups classified as Unsafe left {panel_sizes.published_after_exclusions} groups "
        f"and {all90.published_after_exclusions:,} specimens. The {h_pub_cta} nominated groups that "
        f"qualified as CTAs reached p90 in {all90.nominated_ctas:,} specimens. The full catalog "
        f"reached p90 in {all90.all_ctas:,} ({100 * all90.all_ctas / all90.specimens:.1f}%)."
    )
    coverage_rows = []
    for key, label in [
        ("published", "All nominated groups"),
        ("published_after_exclusions", "After removing Unsafe groups"),
        ("nominated_ctas", "Nominated groups meeting all criteria"),
        ("all_ctas", "Full CTA catalog"),
        ("testis_supported", "Requiring qualifying testis expression"),
        ("repeated", "Requiring two tumor observations"),
        ("two_patients", "Requiring two identified patients"),
    ]:
        coverage_rows.append(
            [label, f"{panel_sizes[key]:,}"]
            + [f"{row[key]:,} ({100 * row[key] / row.specimens:.1f}%)" for row in [all90, all95]]
        )
    for label, n_groups, counts in [
        (
            "Nominated CTAs, ectopic expression",
            h_pub_cta,
            [r.nominated_ectopic for r in (all90, all95)],
        ),
        (
            "Full catalog, ectopic expression",
            hc["cta"],
            [r.ectopic_only + r.both for r in (all90, all95)],
        ),
        (
            "Full catalog, ectopic (TBXT lineage in chordoma)",
            hc["cta"],
            [r.tbxt_chordoma_ectopic for r in (all90, all95)],
        ),
    ]:
        coverage_rows.append(
            [label, n_groups] + [f"{n:,} ({100 * n / all90.specimens:.1f}%)" for n in counts]
        )
    table(
        3,
        "coverage",
        "RNA coverage under alternative definitions",
        f"All rows use the same {all90.specimens:,} specimens. The first three rows apply "
        "successive restrictions to the nominated groups. The final three rows count specimens "
        "with at least one CTA expressed outside its mapped lineage, including a sensitivity "
        "row treating TBXT in chordoma as a lineage match. Group membership stays fixed.",
        ["Protein set", "Groups", "At p90", "At p95"],
        coverage_rows,
        "Y r r r",
    )
    paragraph(
        f"Among the {all90.all_ctas:,} specimens, {all90.ectopic_only:,} expressed only ectopic "
        f"CTAs at p90, {all90.lineage_only} only lineage-matched CTAs and {all90.both} both types "
        f"(Figure 3). Counting only expression outside the mapped lineage reduced the fraction "
        f"from {100 * all90.all_ctas / all90.specimens:.1f}% to "
        f"{100 * (all90.ectopic_only + all90.both) / all90.specimens:.1f}%."
    )
    paragraph(
        f"The {h_unlisted_cta} CTAs outside the nomination set reached p90 in {all90.additional} "
        f"specimens. Of these, {all90.additional - all90.gained} also expressed a nominated CTA at "
        f"p90. The remaining {all90.gained} comprised {all90.gained_lineage_only} with lineage "
        f"retention alone and {all90.gained_ectopic_only} with ectopic expression alone. At p95, "
        f"the corresponding counts were {all95.gained_lineage_only} and {all95.gained_ectopic_only}."
    )
    figure(
        3,
        "fig-definition-gains",
        "gains",
        "Expression inside and outside the mapped tissue lineage",
        "Bars partition specimens expressing a CTA at p90. A specimen with both patterns "
        "contributes only to the middle segment. Counts at right give all positive specimens "
        "and those with lineage matches alone. We show the eight cohorts with the largest "
        "increases over the nominated CTAs, breaking ties by cancer code (Tables S5 and S6).",
    )
    tex_lines.append(r"\FloatBarrier")
    paragraph(
        f"Prostate adenocarcinoma accounted for {prostate.gained} of the {all90.gained} additional "
        f"specimens. Four genes expressed in healthy prostate accounted for the entire increase "
        f"from {prostate.nominated_ctas} to {prostate.all_ctas} of {prostate.specimens} tumors. "
        "Across the prostate cohort, *RLN1*, *TGM4*, *SEMG2* and *PATE1* reached "
        f"p90 in {organ.at['RLN1', 'above_cutoff']}, {organ.at['TGM4', 'above_cutoff']}, "
        f"{organ.at['SEMG2', 'above_cutoff']} and {organ.at['PATE1', 'above_cutoff']} specimens, respectively. "
        f"In the other {all90.specimens - prostate.specimens:,} tumors the counts were "
        f"{elsewhere.RLN1}, {elsewhere.TGM4}, {elsewhere.SEMG2} and {elsewhere.PATE1}. "
        "Gene counts overlap. *SEMG2* reached p90 outside prostate cancer without meeting "
        "the tenfold enrichment threshold there. Similar sequences complicate assignment of "
        "reads to *RLN1*."
    )
    paragraph(
        f"Outside prostate cancer, {elsewhere.gt(0).sum()} of the {h_unlisted_cta} groups reached "
        f"p90 in at least one tumor. Together they accounted for "
        f"{all90.additional - prostate.additional} specimens, including {all90.gained - prostate.gained} "
        "without a nominated CTA at p90. Excluding candidates with qualifying expression in "
        f"healthy prostate from the {h_unlisted_cta} left {all90.gained_without_prostate_groups} "
        "such specimens. These can include lineage matches in other organs."
    )
    paragraph(
        f"Chordoma accounted for another {chordoma.gained} of the {all90.gained} additional "
        f"specimens, raising coverage from {chordoma.nominated_ctas} to {chordoma.all_ctas} of "
        f"{chordoma.specimens} tumors. All {chordoma.gained} additional chordomas expressed *TBXT* "
        "at p90. The default map labels this pairing ectopic because embryonic expression maps "
        "only to germ cell tumors. Yet *TBXT* encodes brachyury, a regulator of notochord "
        "development and a diagnostic lineage marker of chordoma [52]. In a sensitivity analysis "
        "treating *TBXT* in chordoma as a lineage match, CTA membership "
        f"({hc['cta']}) and total specimen gains ({all90.gained} at p90, {all95.gained} at p95) "
        "did not change, while additional specimens with outside-lineage expression fell from "
        f"{all90.gained_ectopic_only} to {all90.gained_tbxt_chordoma_ectopic} at p90 "
        f"(one of the {chordoma.gained} gained chordomas also expressed *BTN1A1*) and from "
        f"{all95.gained_ectopic_only} to {all95.gained_tbxt_chordoma_ectopic} at p95. "
        "Across all specimens, outside-lineage coverage shifted from "
        f"{all90.ectopic_only + all90.both:,} "
        f"({100 * (all90.ectopic_only + all90.both) / all90.specimens:.1f}%) to "
        f"{all90.tbxt_chordoma_ectopic:,} "
        f"({100 * all90.tbxt_chordoma_ectopic / all90.specimens:.1f}%) at p90 and from "
        f"{all95.ectopic_only + all95.both:,} "
        f"({100 * (all95.ectopic_only + all95.both) / all95.specimens:.1f}%) to "
        f"{all95.tbxt_chordoma_ectopic:,} "
        f"({100 * all95.tbxt_chordoma_ectopic / all95.specimens:.1f}%) at p95 (Table 3, Table S5)."
    )
    paragraph(
        f"Requiring testis evidence retained {n_testis} of {hc['cta']} groups and removed "
        f"{all90.beyond_testis} covered specimens at p90. By contrast, restricting the catalog "
        f"to the {h_cta_pts2} groups supported in at least two identified patients removed "
        f"{all90.all_ctas - all90.two_patients} specimens. Repeated observations therefore made "
        "a large difference to the size of the list and a small difference to its combined coverage."
    )
    paragraph(
        "The counts above give each specimen equal weight. For a population perspective, "
        "we also weighted cancer types by their US burden. Weighting by annual deaths "
        f"gave an estimated RNA coverage of {ls_us_mort_p90:.1f}%. Weighting by incidence gave "
        f"{ls_us_inc_p90:.1f}%. At the 95th percentile (p95), these estimates fell to "
        f"{ls_us_mort_p95:.1f}% and {ls_us_inc_p95:.1f}% (Figure S3). "
        "These estimates precede HLA filtering. They do not measure treatment eligibility or deaths prevented."
    )
    paragraph(
        f"{ls_top_mort_p90_gene} had the highest mortality-weighted coverage at p90 "
        f"({ls_top_mort_p90_pct:.1f}%). {ls_top_inc_p90_gene} also led by incidence "
        f"({ls_top_inc_p90_pct:.1f}%). At p95, {ls_top_mort_p95_gene} led by mortality "
        f"({ls_xage_mort:.1f}%). Excluding all MAGE-A, MAGE-B and MAGE-C genes left p90 coverage "
        f"of {ls_us_mort_p90_nm:.1f}% by mortality and {ls_us_inc_p90_nm:.1f}% by incidence."
    )
    paragraph(
        "We also compared RNA coverage with checkpoint inhibitor response across cancer types "
        "(Supplementary Analysis 1). These cohort comparisons cannot establish which individual "
        "patients might benefit from either treatment."
    )

    section("2.4", "Protein location and peptide similarity narrow the candidate list")
    paragraph(
        f"Of {h_ca_total_n} human cancer antigens, {n_intracell} ({intracell_pct:.1f}%) were "
        f"intracellular or on internal membranes. Another {n_secreted} ({secreted_pct:.1f}%) "
        f"were secreted or associated with the extracellular matrix. Only {n_surf_all} "
        f"({surf_pct:.1f}%) exposed a domain on the cell surface (Figure 4a). All 24 reference "
        "targets for antibodies, CAR T cells or radioligands exceeded at least one healthy-tissue "
        "limit under the TCR criteria."
    )
    paragraph(
        f"Among the {n_surf_all} surface candidates, {len(surf_50)} had a continuous extracellular "
        f"domain of at least 50 amino acids and {len(surf_short)} had shorter segments of 15–49 "
        f"amino acids (Figure 4b). Table 4 lists the {len(surf_rep)} with repeated tumor "
        "observations, including the lactation-associated protein BTN1A1 [33]. "
        "Supplementary Table S1 gives coordinates for all surface candidates."
    )
    figure(
        4,
        "fig11-cancer-antigen-localization",
        "surface",
        "Predicted protein location",
        "Bars separate CTAs from other cancer antigens. Percentages refer to all human "
        "cancer antigens.",
        panel="a",
    )
    figure(
        4,
        "fig12-surface-ectodomain-map",
        "surface",
        "Surface candidates",
        "Circle size reflects the number of identified patients. Diamonds mark reference "
        "targets at a fixed height independent of their expression.",
        panel="b",
    )
    table(
        4,
        "surface",
        "Surface candidates with at least two tumor observations",
        "ECD gives the longest continuous extracellular domain in amino acids, followed by "
        "the total exposed length. Peak is tumor TPM. Samples count all qualifying specimens. "
        "Observations count each identified patient once plus each anonymous sample. "
        "The patient count excludes anonymous samples. The final column counts nine-residue "
        "peptides remaining after the catalog sequence filter (CRIPTO3 clears the <95% exact "
        "overlap limit at 71.1% with TDGF1, leaving 52 exact unique 9-mers, but 0 survive "
        "the ≤2-mismatch filter).",
        [
            "Protein",
            "Class",
            "Architecture",
            "ECD",
            "Peak",
            "Samples",
            "Obs.",
            "Patients",
            "9-mers",
        ],
        t4_surface_rows,
        "L{1.6cm} L{1.2cm} Y L{1.7cm} r r r r r",
    )
    paragraph(
        "Distinct proteins can give rise to the same nine-residue peptide (9-mer). "
        f"Of {hc['cta']} human CTAs, {h_cta_ov_any} shared at least one 9-mer with a protein "
        f"classified as Unsafe. For {h_cta_ov_20}, the overlap exceeded 20%. Removing sequences "
        "that matched a reference peptide with at most two substitutions left a median of "
        f"{h_cta_med_safe2} peptides per CTA (Figure 4c)."
    )
    paragraph(
        f"Adding noncanonical translation products from nuORFdb [47] reduced the counts for "
        f"{changed_peptides} CTAs. For PRAME, the count fell from {int(prame.safe_2mm_9mers_catalog)} "
        f"to {int(prame.safe_2mm_9mers_with_ncorf)}. We used this expanded reference for HLA predictions."
    )
    paragraph(
        f"Across six HLA class I alleles, {hla_any_500}/{hc['cta']} CTAs had at least one "
        f"predicted binder at ≤500 nM, including {hla_rep_500}/{h_cta_wit2} in Tier 1. "
        f"For HLA-A*02:01 alone the count was {hla_a02_500}. Using a separate presentation "
        f"rank cutoff of 2% gave {hla_any_pres2} CTAs, including {hla_rep_pres2} in Tier 1 "
        f"(median {hla_med_pres2} peptides per CTA). These predictions require experimental confirmation."
    )
    figure(
        4,
        "fig20-peptide-subtraction-landscape",
        "surface",
        "Peptides remaining after sequence filtering",
        "The horizontal axis shows the fraction of 9-mers shared with proteins classified as Unsafe. "
        "The vertical axis shows the count remaining after removing matches within two substitutions, "
        "before adding noncanonical sequences. We added one to each count to display zeros.",
        panel="c",
    )

    section("2.5", "Clinical outcomes and evidence from malignant cell lines")
    paragraph(
        f"We compared the classification retrospectively with {n_tcr_trials} clinical examples "
        f"(Figure 5, Table 5). The toxicity analysis included {n_tcr_evaluable} regimens. "
        "We excluded IMA202 [64] because it produced no objective responses and the CT83 trial "
        "because the benchmark had no clinical readout [30]."
    )
    paragraph(
        f"OncoRef retained {n_retained} of {n_tcr_safe_cta} active CTA examples with tolerable toxicity. "
        f"Of these, {n_tcr_safe_cal} informed the criteria. The other {n_tcr_uncalibrated} "
        "targeted NY-ESO-1, MAGEA4 or MAGEA10. This retrospective comparison cannot establish "
        "clinical safety."
    )
    figure(
        5,
        "fig9-clinical-tcr-proxy-ratios",
        "tcr",
        "Healthy-tissue expression by regimen",
        "Each bar shows the highest signal relative to its tissue limit for the target or a "
        "potential cross-reactive protein. The vertical line marks the limit.",
        panel="a",
    )
    figure(
        5,
        "fig10-clinical-tcr-concordance",
        "tcr",
        "Clinical activity and reported toxicity",
        "The objective response rate (ORR) for IMA203 includes unconfirmed responses, and "
        "afami-cel plots pooled SPEARHEAD-1 Cohort 1 (19/52, 36.5% [1]) rather than the "
        "FDA synovial sarcoma analysis (43.2%, n = 44 [60]). Regimens without a supported "
        "RECIST ORR, including TBI-1301 [31] and the pending CT83 trial [30], appear above "
        "the scale. The right panel groups regimens by the classification of their targets.",
        panel="b",
    )
    table(
        5,
        "tcr",
        "Clinical benchmarks by regimen",
        "Arrows indicate known or proposed cross-reactivity. † PRAME and CTAG2 informed calibration. "
        "* We examined titin (TTN) after the cardiac events; MAGEA3 alone exceeded its limit by a factor "
        "of 13.3. ‡ Relapse-free survival (RFS) after transplant. § Ishihara et al. [31] reported >30% "
        "tumor regression in 3 of 7 patients with measurable lesions among 9 treated, without "
        "establishing a RECIST ORR. The afami-cel row reports pooled SPEARHEAD-1 Cohort 1 "
        "(19/52, 36.5% [1]); the FDA accelerated approval evaluated 44 synovial sarcoma patients "
        "separately (43.2% ORR [60]). CRS denotes cytokine release syndrome.",
        ["Target", "Regimen (HLA)", "Activity", "Reported toxicity", "Class (ratio)"],
        t5_tcr_rows,
        "L{2.2cm} L{3.3cm} L{2.75cm} Y L{1.85cm}",
    )
    paragraph(
        "In the MAGEA4 SPEARHEAD-1 trial, afami-cel produced 19/52 objective responses (36.5%) "
        "in pooled Cohort 1 across synovial sarcoma (17/44) and myxoid/round cell liposarcoma "
        "(MRCLS, 2/8) [1]; the subsequent FDA accelerated approval evaluated 44 synovial sarcoma "
        "patients separately and reported a 43.2% ORR [60]. In the PRAME trial, IMA203 produced "
        "21/40 responses including unconfirmed responses (52.5%) and 11/38 confirmed responses "
        "(28.9%) [4]. Lete-cel targets a peptide shared by NY-ESO-1 and the LAGE-1a isoform of CTAG2. "
        "Two cohorts with MRCLS had 2/10 and 4/10 responses [5]. "
        "The combined 6/20 (30.0%) cannot be attributed to CTAG2 alone."
    )
    paragraph(
        "In the NY-ESO-1 trial of 1G4, responses occurred in 11/18 patients with synovial sarcoma "
        "and 11/20 with melanoma (22/38 combined, 57.9%) [2]. A separate c259 study reported 6/12 "
        "confirmed responses in synovial sarcoma [3]. In the TBI-1301 trial, Ishihara et al. "
        "treated 9 patients, 7 with measurable lesions, and observed >30% tumor regression in 3 "
        "without establishing a RECIST ORR [31]; TBI-1301 is therefore plotted outside the ORR "
        "axis in Figure 5b and omitted from ORR-derived response strata."
    )
    paragraph(
        "The criteria flagged CEACAM5, MLANA, PMEL and TYR and both fatal MAGEA3-directed trials. "
        "One patient receiving TBI-1301 developed a steroid-responsive grade 3 lung infiltrate [31]. "
        "If the event was target-related, the criteria flagged six of seven regimens associated with "
        "tissue injury. If it resulted from capillary leak, the criteria flagged all six."
    )
    paragraph(
        "Three other regimens flagged by the criteria caused no reported severe organ failure in "
        "the settings studied. These were prophylactic WT1 therapy after transplantation [28], "
        "low-avidity AFP therapy [63] and a class II-restricted MAGEA3 receptor [29]. For WT1 "
        "the study measured relapse-free survival, so its outcome cannot be compared directly with ORR."
    )
    paragraph(
        f"We used {h_n_lines:,} malignant cell lines [22] to check whether tumor cells could express "
        "the candidates in culture. At least one line reached 10 × H₀ for "
        f"{h_cta_rep_in_cl_n}/{h_cta_rep_n} Tier 1 CTAs ({h_cta_rep_in_cl_pct:.1f}%) and "
        f"{h_cta_single_in_cl_n}/{h_cta_single_n} Tier 2 CTAs ({h_cta_single_in_cl_pct:.1f}%). "
        f"The proportion was {h_cl_purity_ratio:.1f} times as high in Tier 1 (Figure 5c)."
    )
    figure(
        5,
        "fig19-malignant-cell-line-purity",
        "tcr",
        "Expression in malignant cell lines",
        f"The left panel shows the fraction of CTAs that reached 10 × H₀ in at least one "
        f"of {h_n_lines:,} lines. The right panel identifies the highest-expressing line for each "
        "selected antigen.",
        panel="c",
    )

    section("2.6", "Which mouse models express a candidate antigen?")
    paragraph(
        "We used mouse reference tissues, including testis, accessory reproductive tracts and "
        "preimplantation and gastrulating embryos, to classify mouse proteins before examining "
        f"their human orthologs. Of {mc['cta']} mouse CTAs, {m_direct_n} met both tenfold "
        f"thresholds directly in TPM data and {m_umi_n} qualified through single-cell UMI-CPM "
        f"evidence ({m_testis_umi_n} in adult mouse testis scRNA-seq [58] and {m_gastr_umi_n}, "
        "*Gsc*, in mouse gastrulation scRNA-seq [59]; Methods, Table S7, Table S12). "
        f"Of {hc['cta']} human CTAs, {comp_h_with_m} had annotated mouse orthologs and "
        f"{comp_h_cta_m_cta} had one that also met the mouse criteria, mapping onto "
        f"{comp_m_cta_uniq} mouse CTAs across paralogous families (Figure S2). "
        f"We tabulated expression in {m_samples} tumors from {m_n_cohorts} cohorts; "
        f"{mc['rep']} mouse CTAs had repeated tumor observations."
    )
    mc38_all4 = int(support.MC38.eq(mice.MC38).sum())
    paragraph(
        f"Among {mice.MC38} MC38 colon tumors, {support.MC38.gt(0).sum()} CTAs reached "
        f"the tenfold threshold in at least one specimen, and {mc38_all4} (including *Tex13b* "
        f"and *Luzp4*) reached it in all {mice.MC38}/{mice.MC38}. In CT26 colon tumors, "
        f"{support.CT26.gt(0).sum()} CTAs met the threshold. In B16-F10 melanoma, "
        f"only *Luzp4* qualified, in {support.at['Luzp4', 'B16F10']}/{mice.B16F10} specimens "
        f"(Figure 6). Its bulk testis enrichment fell just below the tenfold cutoff "
        f"({luzp4_bulk_fold:.2f}× H₀), and it met the reproductive criterion through mouse "
        "testis single-cell evidence (GSE109033 [58]). These small series describe the "
        "sampled tumors. They do not establish stable expression across passages or laboratories."
    )
    figure(
        6,
        "fig-mouse-models",
        "models",
        "Antigen expression in mouse tumors",
        "Rows show CTAs reaching the threshold in at least two specimens of any one of seven selected graft models. Counts give specimens reaching ten times the mouse healthy baseline out of all "
        "specimens in each cohort. Shading shows the fraction. A dash means no recorded "
        "threshold crossing, which can also reflect incomplete measurement. Table S7 covers all models.",
    )
    shared = support.loc[support.entity_id.isin(m_cta_set), mice.index]
    paragraph(
        f"At least one of the {comp_m_cta_uniq} mouse CTAs with a qualifying human ortholog "
        f"reached the expression threshold in {shared.gt(0).any().sum()} of {m_n_cohorts} cohorts. "
        "For example, *PLAC1* and *Plac1* form a one-to-one ortholog pair. Mouse *Plac1* "
        f"qualified in {support.at['Plac1', 'NB_MYCN']}/{mice.NB_MYCN} neuroblastoma grafts "
        f"and {support.at['Plac1', 'MC38']}/{mice.MC38} MC38 tumors. This observation narrows "
        "the choice of models for an expression study. Peptide presentation requires separate evidence."
    )
    paragraph(
        f"The mouse antigen P1A (*Trap1a*) illustrates why cell lines alone cannot qualify a CTA "
        f"[38, 39]. Reproductive expression reached {trap_rep_fold:,.1f} times baseline. "
        f"The P815 cell line expressed {trap_cl_tpm:,.0f} TPM, but the highest value in the "
        f"{m_n_cohorts} tumor cohorts was only {trap_tum_fold:.2f} times baseline, in CT26. "
        f"None of these cohorts contained a P815 graft. OncoRef therefore classified P1A as "
        f"{trap_cat} in this dataset."
    )

    section("2.7", "Spontaneous cancers in companion dogs")
    paragraph(
        "We used canine tissue atlases, oocytes, placenta, embryonic gonad, prenatal brain and "
        "normal mammary tissue to evaluate spontaneous cancers in dogs. "
        f"Applying the definition to canine tissues and {d_samples} tumor specimens from "
        f"{d_n_cohorts} cohorts identified {dc['cta']} CTAs, all {d_direct_n} meeting both "
        f"tenfold thresholds directly in TPM data (Table S8, Table S12). Of these, {dc['rep']} "
        "had repeated tumor observations. We evaluated cultured lines separately."
    )
    paragraph(
        f"In the largest osteosarcoma cohort, *IGF2BP1* reached the canine threshold in "
        f"{dog_support.at['IGF2BP1', 'OSA_NCI']}/{dogs.OSA_NCI} specimens and *HORMAD1* in "
        f"{dog_support.at['HORMAD1', 'OSA_NCI']}/{dogs.OSA_NCI}. In a mammary tumor cohort, "
        f"*CSN2* reached it in {dog_support.at['CSN2', 'CMT']}/{dogs.CMT} specimens. "
        "The canine mammary tissue reference also showed *CSN2* expression. As in prostate cancer, "
        "a tumor can retain expression associated with its tissue of origin. "
        "Both osteosarcoma candidates exceeded healthy tissue limits in humans (Table 2). "
        "This difference could reflect either biology or differences in tissue sampling. Table S8 reports "
        "specimen counts for each cancer cohort. The same dog may contribute more than one specimen."
    )

    section("3", "Discussion")
    paragraph(
        "The same protein can retain its usual expression in one cancer and appear outside that "
        "lineage in another. *TGM4* illustrates why we classify the tumor and protein together. "
        "The prostate observations fit the expression pattern of the healthy gland. The rare "
        "signals in other tumors warrant independent confirmation. Bulk RNA alone cannot tell "
        "which cells produced the transcript or establish reactivation of a silenced gene."
    )
    paragraph(
        f"Of the {h_unlisted_cta} CTAs outside the comparison set, {unlisted_p} belonged to the "
        "pregnancy or lactation class. The choice of reference tissues and the scope of each "
        "source influence which groups qualify (Table 6). A catalog can expand considerably "
        "while adding few tumors with expression outside the mapped lineage."
    )
    table(
        6,
        "related",
        "Sources of evidence for antigen selection",
        "The comparisons describe the cited studies and resource versions.",
        ["Resource", "Scope", "Evidence", "Main use"],
        t6_related_rows,
        "L{3.25cm} L{3.05cm} L{4.2cm} Y",
    )
    paragraph(
        "The cell line comparison supports prioritizing candidates with repeated tumor "
        "observations. A larger share of Tier 1 candidates also reached the threshold in cultured "
        "malignant cells. Culture conditions and the mix of cancer types represented in cell lines "
        "can influence this comparison. Evidence from additional patients would be particularly "
        "useful for single-sample candidates and cohorts without patient identifiers."
    )
    paragraph(
        "The clinical examples illustrate the limits of a gene-level classification. Three regimens "
        "showed activity without severe organ failure despite a flag for healthy-tissue expression. "
        "Receptor affinity, peptide presentation and the treatment setting all affect the risk of "
        "injury. Surface-directed therapies also depend on antigen density and accessibility [27, 49]. "
        "Prospective validation would require predefined rules and a new set of trials."
    )
    paragraph(
        "A tumor RNA signal alone cannot establish that the relevant HLA molecule presents a peptide. "
        "Mass spectrometry can supply direct evidence of presentation, while single-cell RNA data "
        "can reveal expression in rare healthy populations [46, 48]. Neither assay rules out "
        "cross-reactivity with a more distant sequence, as the cardiac titin case illustrates [7]."
    )
    paragraph(
        "Healthy tissue atlases still sample sensory tissues unevenly. Among human CTAs, "
        f"the catalog flags {h_ped_n} developmental concern (AMELX in developing teeth) and "
        f"{h_niche_n} inner-ear findings (ADAD1 and CIMIP4); additional developmental and "
        "sensory cautions on non-CTA candidates are recorded in the technical report. The organs "
        "sampled also differ across species. A missing ortholog or a negative tumor cohort can "
        "reflect gaps in annotation or sampling."
    )
    paragraph(
        "The same definition has different uses across species. For an experiment, "
        "the relevant evidence is expression in the particular mouse tumor model. For a "
        "spontaneous canine cancer, the question is how often the signal recurs across specimens. "
        "Neither application substitutes for direct evidence in the species being studied."
    )

    tex_lines.append(r"\setlength{\parskip}{3pt}")
    section("4", "Methods")
    paragraph(
        "**Applying the rule across species.** We evaluated eligibility and enrichment within "
        "each species. Table S12 lists the data sources, units and evidence criteria for each "
        "species. Tables S4, S7 and S8 give the reproductive evidence for each CTA."
    )
    paragraph(
        "**Protein groups.** We used Ensembl release 115 for humans (GRCh38) and mice (GRCm39). "
        "For dogs we used release 98 (CanFam3.1) to match the canine tissue and tumor datasets "
        "[34, 35]. Within each species we grouped genes by identical canonical amino acid sequence. "
        "We retained annotated splice isoforms for sequence comparisons."
    )
    paragraph(
        "**Quality control.** We required replication across healthy donors to limit the influence "
        "of isolated sequencing artifacts. We compared bulk RNA, nuclear RNA and protein data to "
        "identify transcriptional readthrough, including at PLAC1 and ZAN. We excluded tumor "
        "libraries in which more than 2.5% of measured olfactory receptor genes were expressed "
        "at 5 TPM or more, a marker of possible genomic DNA contamination."
    )
    paragraph(
        "**Healthy tissues.** We assessed bulk RNA from GTEx, the Human Protein Atlas (HPA), "
        "Bgee and BarkBase [15, 16, 34, 35]. Immune panels included DICE, Monaco and HPA blood "
        "for humans [19, 20], ImmGen and stimulated CD8+ cells for mice [37, 40], and resting "
        "and stimulated blood cells and activated T cells for dogs [41, 53]. We assessed each "
        "assay in its original units."
    )
    paragraph(
        "**Tissue limits.** For humans, baseline RNA limits were 4 TPM for Vital tissues "
        "(including brain and heart) and 8 TPM for Protected tissues (including pancreas and "
        "peripheral nerves). Manageable tissues such as thyroid had a review threshold of 16 TPM "
        "and an Unsafe threshold above 128 TPM. The Disposable tier, which includes hair follicles "
        "and gallbladder, had a 32 TPM cap. We applied the corresponding numerical limits to nTPM "
        "measurements separately."
    )
    paragraph(
        "**Rare cells.** We examined donor-level single-cell data from Tabula Sapiens, CELLxGENE, "
        "Tabula Muris and eight canine atlases [18, 36], alongside HPA clusters [17]. "
        "For human Vital tissues we required at least ten cells per donor and cell type. "
        "At least 1% of cells had to contain two or more unique molecular identifiers in each "
        "of two independent study groups, or at least 5% in one group. Protected tissues used "
        "twice these percentages. We evaluated adult cornea separately at 0.04 counts per 10,000."
    )
    paragraph(
        "**Retrospective calibration.** We used the PRAME trial [4] to calibrate how negative "
        "immunohistochemistry in the corresponding tissue modifies the human RNA limit. "
        "The multiplier depends on HPA antibody reliability (2× for Approved, 4× for Supported "
        "and 8× for Enhanced). For CTAG2, the lung and bladder assessment informed by lete-cel "
        "[5] applies only to LAGE-1a (ENST00000369585). LAGE-1b remains unverified."
    )
    paragraph(
        "**Enrichment.** Within each tissue with at least two donors we used the lower of the "
        "95th percentile and the second-highest biological replicate. We took the maximum across "
        "nondisposable tissues (N) and separately across disposable tissues (D), excluding adult "
        "thymus and reproductive tissues. The healthy baseline H₀ was the largest of N, D and 1 TPM."
    )
    paragraph(
        "For CA status we required at least one qualifying tumor at or above 10 × H₀ "
        f"({h_n_cohorts} human, {d_n_cohorts} canine and {m_n_cohorts} murine cohorts). "
        f"We evaluated {h_n_lines:,} human [22], {d_n_lines} canine and {m_n_lines} murine cell lines "
        "separately. For RA status, the primary route required ≥10 × H₀ in native TPM across "
        "reproductive organs (including testis, ovary, placenta [26], lactating mammary tissue and male "
        "accessory glands such as prostate, seminal vesicle and epididymis) or full-length Smart-seq2 "
        "germ-cell and embryonic datasets [23–25, 54, 55] (for Petropoulos E-MTAB-3929 [54] and "
        "Tyser E-MTAB-9388 [55], requiring ≥20 cells with ≥5 positive and ≥10% positive in one "
        "embryo, or ≥5 cells with ≥50% positive across ≥2 embryos; in mouse preimplantation "
        "GSE66582, ≥2 of 7 developmental stages). Two documented exceptions handle assay dilution "
        "and droplet UMI atlases (Table S12). First, the human protamine-dilution route qualifies "
        "testis candidates with nondisposable somatic baseline N ≤ 0.10 TPM, bulk testis ≥5.0 TPM "
        "and ≥50 × N across ≥2 GTEx donors at ≥3.0 TPM, and HPA reproductive scRNA ≥1.0 nTPM with "
        "0.0 somatic scRNA nTPM (assigned to the testis compartment; 3 human CTAs). Second, the "
        "single-cell UMI-CPM route qualifies clusters with pseudobulk ≥10 × H₀ UMI-CPM and ≥10% "
        "positive cells: in humans, ≥20 cells with ≥1 embryo or developmental age group of ≥10 cells "
        "meeting both cutoffs in GSE157329 [56] or GSE184749 [57] (embryo compartment; 2 CTAs); "
        "in mice, ≥20 cells across ≥2 of 3 replicates (≥10 cells each) in germ or Sertoli/Leydig "
        "stages of adult testis GSE109033 [58] (testis compartment; 12 CTAs, including *Luzp4*), "
        "or ≥2 embryo samples in non-hematopoietic, non-endothelial lineages of gastrulation "
        "E-MTAB-6967 [59] (embryo compartment; 1 CTA, *Gsc*). All 102 canine CTAs qualified by "
        "direct TPM enrichment. The anatomy filter then required a tenfold tumor margin over "
        "protected organs present in the modeled patient."
    )
    paragraph(
        "**Nominations.** We used sources with a recorded antigen nomination for at least one "
        "member gene. We counted identical proteins once across sources. A paper reporting "
        "expression, assay limitations or contrary evidence alone does not constitute a nomination. "
        "Table S11 lists sources and overlapping group counts. This comparison cannot establish priority."
    )
    paragraph(
        "**Lineage assignment.** We matched cancer types to each group’s qualifying reproductive "
        "compartments and annotated tissues of origin. Subtypes inherit the parent cancer mapping. "
        "For example, prostate (classified as a male accessory reproductive gland) maps to prostate "
        "adenocarcinoma, and testis, placenta and embryo map to testicular germ cell tumors. We "
        "call a match lineage retention and any other pairing ectopic. These are operational "
        "labels: a tissue-map match does not establish cellular origin, and the default map cannot "
        "resolve every developmental origin. We therefore ran a sensitivity analysis marking only "
        "*TBXT* in chordoma as a lineage match [52] without altering CTA membership."
    )
    paragraph(
        "For catalog summaries we classified each group across qualifying tumors. For RNA "
        "abundance we applied the same map separately to every group reaching the percentile "
        "cutoff in each specimen. A specimen could show both patterns through different groups. "
        "We checked overlapping diagnoses for consistent lineage assignments."
    )
    paragraph(
        "**Clinical comparisons.** For each target and recorded cross-reactive protein, we "
        "compared the largest healthy-tissue ratio with reported clinical outcomes [1–9, 28–31, 60–64]. "
        "Each benchmark preserves its source endpoint (objective response rate, tumor regression "
        "without RECIST ORR, prophylactic relapse-free survival, lethal in vivo cytolysis or "
        "pending readout); regimens without a "
        "supported RECIST ORR (including TBI-1301 [31]) are omitted from the ORR axis and "
        "ORR-derived response strata. For afami-cel, we plot pooled SPEARHEAD-1 Cohort 1 "
        "(19/52, 36.5% [1]) and report the FDA synovial sarcoma review (43.2%, n = 44 [60]) "
        "separately. We distinguished the two calibration examples and the retrospective titin "
        "comparison, and evaluated the uncertain TBI-1301 lung event under both possible attributions."
    )
    paragraph(
        "**Paired coverage.** We held the tumor matrices and sample-specific cutoffs fixed. "
        f"The {len(p90) - 1} cohorts included tumors from The Cancer Genome Atlas [21] "
        "and overlapping diagnostic groups. We identified specimens "
        "by source collection and sample identifier and counted each once in pooled totals. "
        "We kept the sample set used for the population analysis, which predates the restoration "
        "of the UNC NUT carcinoma cohort. "
        "We calculated p90 and p95 across measured expression features after grouping identical "
        "coding transcripts. For each candidate we summed measured loci encoding the same "
        "canonical protein and compared this sum with the sample cutoff. We did not impute "
        "missing measurements. A group without a measurement could not contribute a hit."
    )
    paragraph(
        f"Between {all90.all_ctas_measured_min} and {all90.all_ctas_measured_max} CTAs were "
        "measured per specimen. For nominated groups this range was "
        f"{all90.published_measured_min:,}–{all90.published_measured_max:,} of {h_pub_n:,}. "
        "A specimen contributed to the increase if a CTA outside the nomination set reached "
        "the cutoff and none of the nominated CTAs did. "
        "We separately restricted the full catalog by qualifying testis expression, repeated "
        "tumor observations or two identified patients. The coverage data contributed to "
        "candidate selection, so these are descriptive estimates within the study."
    )
    paragraph(
        "**Population weighting.** For the US estimates we used the original landscape analysis "
        f"with {ls_n_cohorts_total} reporting groups, including pooled and subtype groups. "
        f"We mapped {ls_n_burden_cohorts} cohorts to {ls_n_burden_cats} US cancer categories "
        "and weighted each category once by annual deaths or new cases."
    )
    paragraph(
        "**Animal cohorts.** We recomputed the healthy baseline and eligibility within each "
        "species. We counted each tumor specimen at or above its protein-specific threshold "
        "once per cohort. Table S9 gives accessions, host strains, model types and denominators. "
        "We checked each protein against the catalog totals for samples, cohorts and peak "
        "expression. Cell lines never contributed to the tumor counts."
    )
    paragraph(
        "**Surface domains and peptides.** We used UniProt topology and signal peptide annotations "
        "[42] to determine exposed domains. We excluded candidates sharing at least 95% of their "
        "9-mers with proteins classified as Unsafe. For retained candidates we removed 9-mers "
        "that differed by zero, one or two residues from any peptide in the reference isoforms."
    )
    paragraph(
        "Before predicting HLA binding, we also filtered against noncanonical open reading frames "
        "from nuORFdb [47]. We scored the remaining canonical peptides with MHCflurry 2 for "
        "HLA-A*02:01, A*01:01, A*03:01, A*24:02, B*07:02 and B*08:01. We evaluated predicted "
        "binding affinity (≤500 nM) and presentation rank (top 2%) separately."
    )
    section("5", "Data and Code Availability")
    paragraph(
        f"The [OncoRef repository](https://github.com/pirl-unc/oncoref/tree/v{pkg_ver}) provides the catalog, "
        f"analysis scripts and Python package (v{pkg_ver}, policy {active_policy_id}). "
        f"The [technical report]({tech_report_url}) includes source accessions, threshold "
        "analyses and individual gene assessments. "
        f"[Table S1](https://github.com/pirl-unc/oncoref/blob/v{pkg_ver}/docs/preprint/tables/candidate-surface-topology.csv) "
        "gives surface topology. "
        f"[Table S2](https://github.com/pirl-unc/oncoref/blob/v{pkg_ver}/docs/preprint/tables/checkpoint-sources.csv) "
        "lists the Figure S1 inputs and "
        f"[Table S3](https://github.com/pirl-unc/oncoref/blob/v{pkg_ver}/docs/preprint/tables/checkpoint-estimates.csv) "
        "reports the correlations. Tables S4–S9 give the human candidates, paired coverage, "
        "candidate contributions, mouse and dog tumor counts and cohort metadata "
        "(Table S10 appears in Supplementary Analysis 2). "
        f"[Table S11](https://github.com/pirl-unc/oncoref/blob/v{pkg_ver}/docs/preprint/tables/nomination-sources.csv) "
        "lists the nomination sources. "
        f"[Table S12](https://github.com/pirl-unc/oncoref/blob/v{pkg_ver}/docs/preprint/tables/species-inputs.csv) "
        "gives the species-specific inputs. "
        f"The [tables directory](https://github.com/pirl-unc/oncoref/tree/v{pkg_ver}/docs/preprint/tables) "
        "contains the downloadable files."
    )
    end_matter = [
        (
            "Author Contributions",
            "A.R. designed the study, curated the datasets and clinical benchmarks, developed OncoRef, performed the analyses and wrote the manuscript.",
        ),
        (
            "Competing Interests",
            "The author declares no competing financial interests beyond academic immunotherapy target-discovery software development at UNC Chapel Hill.",
        ),
        (
            "Funding",
            "This work was supported by the Lineberger Comprehensive Cancer Center and the Department of Genetics at the University of North Carolina at Chapel Hill.",
        ),
        (
            "Acknowledgments",
            "We thank study participants and the contributors to GTEx, the Human Protein Atlas, Tabula Sapiens, CELLxGENE, TCGA, DepMap, CCLE, BarkBase, Bgee, ImmGen, Tabula Muris, UniProt, the HLA Ligand Atlas and nuORFdb.",
        ),
    ]

    for title, body in end_matter:
        paragraph(f"**{title}.** {body}")
    tex_lines.append(r"\setlength{\parskip}{5pt}")
    md_lines.extend(["## References", ""])
    tex_lines.extend([r"\clearpage", r"\interlinepenalty=0"])
    tex_lines.extend(
        [
            r"\section*{References}",
            r"\footnotesize",
            r"\begin{enumerate}",
            r"\setlength{\itemsep}{0.4pt}",
            r"\setlength{\parsep}{0pt}",
        ]
    )
    for number, (authors, citation) in enumerate(REFERENCES, 1):
        entry = f"{authors} {citation}"
        md_lines.append(f"{number}. {entry}")
        tex_lines.append(r"\item " + _md_to_tex_inline(entry))
    md_lines.extend(["", "## Supplementary analyses", ""])
    tex_lines.extend(
        [
            r"\end{enumerate}",
            r"\clearpage",
            r"\normalsize",
            r"\interlinepenalty=250",
            r"\section*{Supplementary analyses}",
            r"\setcounter{figure}{0}",
            r"\renewcommand{\thefigure}{S\arabic{figure}}",
            r"\setcounter{table}{9}",
            r"\renewcommand{\thetable}{S\arabic{table}}",
        ]
    )
    md_lines.extend(["### 1. Checkpoint response across cancer types", ""])
    tex_lines.append(r"\subsection*{1. Checkpoint response across cancer types}")
    paragraph(
        "**Correlations.** We compared tumor mutational burden (TMB) with response across cancer types [32], matching exact registry codes. We included "
        "source-checked TMB medians from exomes, genomes and targeted panels. We excluded "
        "proxy cohorts, means and unspecified statistics. Assay footprints, variant filters "
        "and patient populations differed across studies."
    )
    paragraph(
        "For response analyses we required a verified objective response rate (ORR) source and at least "
        f"{MIN_ICI_PATIENTS} patients in the response denominator. We selected anti-PD-1 first, "
        "then anti-PD-L1, then anti-PD-1 plus anti-CTLA-4. Figure S1c restricts each comparison "
        "to cancer types with both TMB and CTA coverage. The analyses are exploratory. "
        "Some categories include related subtypes."
    )
    paragraph(
        f"We resampled cancer types with replacement {BOOTSTRAP_RESAMPLES:,} times, recomputing "
        "Spearman correlations with tied ranks in each sample. The 2.5th and 97.5th percentiles "
        "give the 95% intervals. Supplementary Tables S2 and S3 list the sources, exclusions "
        "and sensitivity analyses."
    )
    paragraph(
        "Cancer types with higher median tumor mutational burden (TMB) had higher objective "
        f"response rates to immune checkpoint inhibitors (ICIs) ({response}, Figure S1a). "
        "The chordoma response count awaits confirmation in the full report. Including this "
        f"series gave {pending}."
    )
    figure(
        "S1",
        "fig16-tmb-vs-ici-recapitulation",
        "tmb",
        "Median TMB and checkpoint response",
        f"Each point represents a cancer type with at least {MIN_ICI_PATIENTS} patients in the "
        "response denominator. The dashed line shows a linear fit to log-transformed TMB.",
        panel="a",
    )
    paragraph(
        f"CTA RNA coverage showed little association with median TMB ({coverage}, Figure S1b). "
        "The correlation between coverage and response was imprecise for anti-PD-1 monotherapy "
        f"({pd1}, Figure S1c). Adding the combination-therapy cohort gave a similar estimate "
        f"({ici}). Patient-level overlap was not measured."
    )
    figure(
        "S1",
        "fig17-cta-coverage-vs-tmb",
        "tmb",
        "CTA RNA coverage and median TMB",
        "Shading marks cancer types with coverage above 40% and TMB below 3 mutations/Mb.",
        panel="b",
    )
    figure(
        "S1",
        "fig18-matched-checkpoint-response",
        "tmb",
        "Correlations with objective response",
        "Both features use the same cancer types within each analysis. The prioritized ICI "
        "series adds adrenocortical carcinoma treated with nivolumab and ipilimumab to the "
        "anti-PD-1 series. Bars show 95% bootstrap intervals.",
        panel="c",
    )

    tex_lines.extend([r"\clearpage", r"\subsection*{2. Classification across species}"])
    md_lines.extend(["### 2. Classification across species", ""])
    paragraph(
        "**Orthology.** We matched gene symbols across all three species and used Ensembl "
        "Compara 115 for the human–mouse comparison. When a human CTA had multiple mouse "
        "orthologs, we counted it once, prioritizing a CTA match, then RA only, then any other "
        "classification. We counted individual ortholog pairs separately."
    )

    paragraph(
        f"Of {orth_total} groups compared by gene symbol, {orth_2plus} qualified as CTAs in "
        f"at least two species (Figure S2b). Only {orth_3} qualified in all three ({tri_ital}). "
        f"Another {orth_hm_only} qualified in humans and mice, {orth_hd_only} in humans and dogs, "
        f"and {orth_dm_only} in dogs and mice ({dm_ital})."
    )
    paragraph(
        f"Symbol matching can miss orthologs. For example, {d_unannot_n} canine and {m_unannot_n} "
        "murine CTAs carried provisional identifiers. Ensembl Compara identified mouse orthologs "
        f"for {comp_h_with_m} human CTAs. Of these, {comp_h_cta_m_cta} had a mouse ortholog "
        f"that also qualified as a CTA, compared with {orth_hm} by symbol alone. These links "
        f"connected {comp_m_cta_uniq} mouse CTAs through {comp_pairs_total} pairs, of which "
        f"{comp_1to1} were one-to-one."
    )
    paragraph(
        f"Another {comp_h_ra_only} human CTAs had a mouse ortholog classified as RA only and "
        f"{comp_h_other} mapped to other categories. For {comp_h_none}, we found no mouse "
        "ortholog. The human catalog therefore offers limited guidance about which antigens "
        "will reproduce the same expression pattern in a mouse model."
    )

    paragraph(
        "In dogs, stimulated blood cells and activated T cells expressed PDCD1, IFNG and CD70 [41, 53]. "
        "In mice, stimulated CD8+ T cells expressed several granzymes [40]. Single-cell data from "
        "26 mouse organs identified *Sycp1* in cerebellar Purkinje cells."
    )
    figure(
        "S2",
        "fig-main-7-mammalian-orthology",
        "species",
        "Candidate counts and conservation across species",
        "**a**. Protein groups meeting both expression criteria (CTA) or only one (CA only or RA only). "
        "**b**. Shared gene symbols across species (left) and the classifications of mouse orthologs "
        "for each human CTA in Ensembl Compara (right).",
    )
    table(
        "S10",
        "species",
        "Classification of protein groups in each species",
        "Loci appear in parentheses. Only tumor specimens contribute to the tumor criterion. "
        "The five rightmost columns are mutually exclusive.",
        [
            "Species",
            "Assembly",
            "Groups (loci)",
            "Tumors and cell lines",
            "CTA",
            "CA only",
            "RA only",
            "Other",
            "Unsafe",
        ],
        t5_species_rows,
        "l l L{1.55cm} Y r r r r r",
    )
    tex_lines.extend(
        [r"\clearpage", r"\subsection*{3. Population weighting and cumulative coverage}"]
    )
    md_lines.extend(["### 3. Population weighting and cumulative coverage", ""])
    figure(
        "S3",
        "fig13-cta-addressable-us-mortality",
        "mortality",
        "RNA coverage weighted by US cancer mortality",
        "Bars show individual antigens at p90. The union counts a specimen only once.",
        panel="a",
    )
    figure(
        "S3",
        "fig14-cta-addressable-us-incidence",
        "incidence",
        "RNA coverage weighted by US cancer incidence",
        "The denominator weights each cancer category by new cases.",
        panel="b",
    )
    figure(
        "S3",
        "fig15-cta-stacked-coverage-top20",
        "cumulative",
        "Complementary expression across cancer types",
        "Successive segments add specimens without a previous antigen at p90.",
        panel="c",
    )
    tex_lines.append(r"\end{document}")
    # Avoid Markdown emphasis across successive HLA alleles.
    md_text = re.sub(r"(?<=\w)\*(?=\w)", r"\\*", "\n".join(md_lines))
    return md_text.rstrip() + "\n", "\n".join(tex_lines) + "\n"
