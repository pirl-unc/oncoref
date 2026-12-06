# Licensed under the Apache License, Version 2.0.
"""CTA population-addressability plots — identical visual design to pirlygenes.

Generates all 24 addressability horizontal bar charts (US & worldwide incidence &
mortality × p95, p90, >50 TPM × all CTAs & excl. MAGE-A/B/C), plus the burden-category
reference bar chart ``cta_burden_categories.png``.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
import matplotlib.cm as cm
import matplotlib.colors as mcolors
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from oncoref import incidence
from oncoref.figure_export import save_figure

from ._figstyle import apply_style, fs, pct_axis
from ._shared import display_label

TPM_THRESHOLDS = [50]
PERCENTILES = [90, 95]
TOPN = 40

METRICS: dict[str, tuple[str, str]] = {
    "us_incidence": ("us_incidence_pct", "US incidence"),
    "us_mortality": ("us_mortality_pct", "US deaths"),
    "world_incidence": ("world_incidence_pct", "worldwide incidence"),
    "world_mortality": ("world_mortality_pct", "worldwide deaths"),
}


class _Thr:
    def __init__(self, kind: str, value: int) -> None:
        self.kind, self.value = kind, value

    @property
    def count_col(self) -> str:
        return f"n_gt{self.value}" if self.kind == "tpm" else f"n_p{self.value}"

    def union_col(self, drop_mage: bool) -> str:
        base = f"n_any_gt{self.value}" if self.kind == "tpm" else f"n_any_p{self.value}"
        return base + ("_nomage" if drop_mage else "")

    @property
    def slug(self) -> str:
        return f"t{self.value}" if self.kind == "tpm" else f"p{self.value}"

    @property
    def label(self) -> str:
        return (
            f"> {self.value} clean TPM"
            if self.kind == "tpm"
            else f"≥ {self.value}th within-sample percentile"
        )


def _is_mage(sym: object) -> bool:
    return str(sym).upper().startswith(("MAGEA", "MAGEB", "MAGEC"))


def _available_thresholds(counts_path: Path) -> list[_Thr]:
    cols = set(pd.read_csv(counts_path, nrows=1).columns)
    thrs = [_Thr("tpm", t) for t in TPM_THRESHOLDS if f"n_gt{t}" in cols]
    thrs += [_Thr("pctile", q) for q in PERCENTILES if f"n_p{q}" in cols]
    return thrs


def _label(cats) -> str:
    cats = list(cats)
    if len(cats) <= 4:
        return ", ".join(cats)
    return ", ".join(cats[:3]) + f", +{len(cats) - 3} more"


def _prepare(
    counts_path: Path, union_path: Path, *, drop_mage: bool = False
) -> tuple[pd.DataFrame, pd.Series, pd.Series]:
    counts = pd.read_csv(counts_path)
    union = pd.read_csv(union_path)
    cat_n = union.set_index("category")["n_samples"]
    if drop_mage:
        counts = counts[~counts["Symbol"].map(_is_mage)].copy()
    breadth = counts[counts["n_gt25"] > 0].groupby("Symbol")["category"].nunique()
    return counts, cat_n, breadth


def _addressable(
    counts: pd.DataFrame, threshold: _Thr, burden_metric: str
) -> tuple[pd.DataFrame, dict[str, float]]:
    col = threshold.count_col
    available_col = "n_available" if threshold.kind == "tpm" else f"n_available_p{threshold.value}"
    g = counts[["category", "Symbol", col, available_col]].copy()
    g["pooled_frac"] = g[col] / g[available_col].replace(0, np.nan)
    burden = incidence.cancer_burden(metric=burden_metric)
    g["contrib"] = g["category"].map(lambda c: burden.get(c, 0.0)) * g["pooled_frac"]
    per = g.groupby("Symbol")["contrib"].sum(min_count=1).rename("addressable").reset_index()
    per = per.dropna(subset=["addressable"])
    gp = g[g["contrib"] > 0].sort_values(["Symbol", "contrib"], ascending=[True, False])
    lab = gp.groupby("Symbol", sort=False)["category"].apply(_label).rename("label")
    per = per.merge(lab, on="Symbol", how="left").sort_values("addressable", ascending=False)
    per["label"] = per["label"].fillna("")
    return per, burden


def _union_addressable(
    union_path: Path,
    threshold: _Thr,
    burden_metric: str,
    cat_n: pd.Series,
    *,
    drop_mage: bool = False,
) -> float:
    u = pd.read_csv(union_path)
    col = threshold.union_col(drop_mage)
    cat_hits = u.set_index("category")[col]
    burden = incidence.cancer_burden(metric=burden_metric)
    return float(
        sum(
            burden.get(c, 0.0) * (float(h) / float(cat_n[c]))
            for c, h in cat_hits.items()
            if c in cat_n and float(cat_n[c]) > 0
        )
    )


def _render_variant(
    counts_path: Path,
    union_path: Path,
    fig_dir: Path,
    *,
    drop_mage: bool,
    suffix: str,
    title_tag: str,
) -> dict[str, dict[str, float | str]]:
    apply_style()
    counts, cat_n, breadth = _prepare(counts_path, union_path, drop_mage=drop_mage)
    n_cohorts = len(
        {
            code
            for codes in counts["source_cancer_codes"].dropna().unique()
            for code in str(codes).split(";")
            if code
        }
    )
    n_cats = int(counts["category"].nunique())
    bmax = int(breadth.max()) if len(breadth) else 1
    cmap = matplotlib.colormaps["viridis"]
    norm = mcolors.Normalize(vmin=1, vmax=bmax)
    summary: dict[str, dict[str, float | str]] = {}

    for mkey, (bcol, blabel) in METRICS.items():
        burden_map = incidence.cancer_burden(metric=bcol)
        ceiling = float(sum(burden_map.get(c, 0.0) for c in counts["category"].unique()))
        for t in _available_thresholds(counts_path):
            per, _ = _addressable(counts, t, bcol)
            union = _union_addressable(union_path, t, bcol, cat_n, drop_mage=drop_mage)
            top = per.head(TOPN).iloc[::-1]
            colors = [cmap(norm(int(breadth.get(s, 1)))) for s in top["Symbol"]]
            fig, ax = plt.subplots(figsize=(10, max(6, (len(top) + 2) * 0.27)))
            ax.barh(range(len(top)), top["addressable"], color=colors)
            for y, (val, lab) in enumerate(zip(top["addressable"], top["label"])):
                ax.text(val, y, f" {lab}", va="center", fontsize=fs(5), color="0.3")

            uy = len(top) + 0.8
            ax.barh(uy, union, color="#d4a017", edgecolor="black", height=0.9)
            ax.text(
                union,
                uy,
                f"  All CTAs ({union:.0f}%)",
                va="center",
                fontsize=fs(6),
                fontweight="bold",
                color="#7a5c00",
            )
            ax.set_yticks([*range(len(top)), uy])
            ax.set_yticklabels(
                [*[display_label(s) for s in top["Symbol"]], "All CTAs"],
                fontsize=fs(6),
            )
            ax.set_xlabel(f"annual {blabel} addressable")
            pct_axis(ax, "x")
            ax.set_title(
                f"CTA population addressability{title_tag} — {blabel} ({t.label})",
                fontsize=fs(11),
            )
            ax.set_xlim(0, max(float(top["addressable"].max()), union) * 1.22)
            ax.grid(axis="x", alpha=0.3)
            sm = cm.ScalarMappable(norm=norm, cmap=cmap)
            sm.set_array([])
            cb = fig.colorbar(sm, ax=ax, shrink=0.5, pad=0.02)
            cb.set_label("# cancer categories expressed in", fontsize=fs(7))
            ax.text(
                0.99,
                0.01,
                f"{n_cohorts} source cohorts → {n_cats} deduplicated categories; "
                f"{ceiling:.0f}% of {blabel}\n"
                "per-gene rates use measured samples; All CTAs is an observed lower bound",
                transform=ax.transAxes,
                ha="right",
                fontsize=fs(6),
                color="gray",
            )
            fig.tight_layout()
            stem = f"cta_addressable_{mkey}_{t.slug}{suffix}"
            save_figure(fig, fig_dir / f"{stem}.png", dpi=300)
            plt.close(fig)
            summary[stem] = {
                "all_ctas_pct": round(union, 2),
                "top_cta": display_label(str(per.iloc[0]["Symbol"])),
                "top_cta_pct": round(float(per.iloc[0]["addressable"]), 2),
                "ceiling_pct": round(ceiling, 2),
                "n_cohorts": n_cohorts,
                "n_categories": n_cats,
            }
            print(
                f"  {mkey} {t.slug}{suffix}: All CTAs {union:.1f}%, "
                f"top CTA {display_label(str(per.iloc[0]['Symbol']))} "
                f"({per.iloc[0]['addressable']:.1f}% of {blabel}); ceiling {ceiling:.0f}%",
                flush=True,
            )
    return summary


def _burden_category_plot(counts_path: Path, fig_dir: Path) -> None:
    apply_style()
    counts = pd.read_csv(counts_path)
    members = counts.groupby("category")["source_cancer_codes"].first().astype(str).str.split(";")
    inc = incidence.cancer_burden(metric="us_incidence_pct")
    mort = incidence.cancer_burden(metric="us_mortality_pct")
    cats = sorted(members.index, key=lambda c: inc.get(c, 0.0))
    y = np.arange(len(cats))
    h = 0.4
    fig, ax = plt.subplots(figsize=(11, max(6, len(cats) * 0.42)))
    ax.barh(
        y + h / 2, [inc.get(c, 0.0) for c in cats], height=h, color="#4878a8", label="US incidence"
    )
    ax.barh(
        y - h / 2, [mort.get(c, 0.0) for c in cats], height=h, color="#c44e52", label="US deaths"
    )
    ax.set_yticks(y)
    ax.set_yticklabels(cats, fontsize=fs(7))
    for i, c in enumerate(cats):
        n_coh = len(members[c])
        codes = ", ".join(members[c][:6]) + (f", +{n_coh - 6}" if n_coh > 6 else "")
        x = max(inc.get(c, 0.0), mort.get(c, 0.0))
        ax.text(x + 0.15, i, f"{codes}", va="center", fontsize=fs(5), color="0.35")
    ax.set_xlabel("annual US cancer cases / deaths")
    pct_axis(ax, "x")
    ax.set_title("Cancer burden by category (US incidence & deaths)", fontsize=fs(11))
    ax.set_xlim(0, max(max(inc.values()), max(mort.values())) * 1.35)
    ax.legend(loc="lower right", fontsize=fs(8))
    ax.grid(axis="x", alpha=0.3)
    fig.tight_layout()
    save_figure(fig, fig_dir / "cta_burden_categories.png", dpi=300)
    plt.close(fig)


def run(run_dir: Path, *, fig_dir: Path | None = None) -> dict[str, dict[str, float | str]]:
    counts_path = run_dir / "cta_burden_patient_counts.csv"
    union_path = run_dir / "cta_burden_union_counts.csv"
    if not counts_path.is_file() or not union_path.is_file():
        raise FileNotFoundError(
            f"{run_dir} is missing cta_burden_patient_counts.csv / cta_burden_union_counts.csv"
        )
    out = fig_dir or (run_dir / "cta_addressable")
    out.mkdir(parents=True, exist_ok=True)
    s1 = _render_variant(counts_path, union_path, out, drop_mage=False, suffix="", title_tag="")
    s2 = _render_variant(
        counts_path,
        union_path,
        out,
        drop_mage=True,
        suffix="_noMAGE",
        title_tag=" (excl. MAGE-A/B/C)",
    )
    _burden_category_plot(counts_path, out)
    return {**s1, **s2}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", type=Path, required=True)
    ap.add_argument("--fig-dir", type=Path, default=None)
    args = ap.parse_args()
    run(args.run_dir, fig_dir=args.fig_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
