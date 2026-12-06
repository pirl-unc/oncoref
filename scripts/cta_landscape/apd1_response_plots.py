# Licensed under the Apache License, Version 2.0.
"""Immune-checkpoint (ICI & strict anti-PD-1) response vs TMB plots — pirlygenes parity."""

from __future__ import annotations

import argparse
import textwrap
from functools import lru_cache
from math import isfinite
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.legend_handler import HandlerTuple
from matplotlib.lines import Line2D

from oncoref import apd1, cancer_types
from oncoref.figure_export import save_figure

from ._figstyle import (
    Scale,
    add_highlight_args,
    add_style_args,
    apply_style,
    configure_from_args,
    configure_highlight_from_args,
    emphasize_tick_labels,
    fs,
    highlight_codes,
    highlight_display,
    highlight_title_suffix,
    highlighting,
    label_style,
    pct_axis,
    point_style,
    repel_labels,
    row_height,
    scale_axis,
    scale_variants,
)
from ._shared import (
    APD1_MIN_N_DEFAULT,
    alpha_legend_levels,
    apd1_alpha,
    apd1_evidence_n,
    apd1_map,
    axis_population_note,
    drop_underpowered,
    pool_colorectal_n,
    tmb_map,
)

_BARS_PER_PART = 22


@lru_cache(maxsize=1)
def _lineage_map() -> dict[str, str]:
    codes = cancer_types.cancer_type_registry()["code"].astype(str)
    return {c: (cancer_types.cancer_lineage_group(c) or "other") for c in codes}


def _lineage(code: str) -> str:
    m = _lineage_map()
    if code in m:
        return m[code]
    return m.get(code.split("_")[0], "other")


@lru_cache(maxsize=1)
def _lineage_color_map() -> dict[str, tuple]:
    groups = sorted(set(_lineage_map().values()))
    cmap = plt.get_cmap("tab10")
    colors = {g: cmap(i % 10) for i, g in enumerate(groups)}
    colors.setdefault("other", (0.6, 0.6, 0.6, 1.0))
    return colors


def _lineage_handles(codes, colors) -> list[Line2D]:
    groups = sorted({_lineage(c) for c in codes})
    return [
        Line2D([], [], marker="o", linestyle="", markersize=7, color=colors[g], label=g)
        for g in groups
    ]


def _add_family_legend(ax, codes, colors):
    return ax.legend(
        handles=_lineage_handles(codes, colors),
        title="lineage (cell of origin)",
        loc="upper left",
        bbox_to_anchor=(1.01, 1.0),
        fontsize=fs(8),
        title_fontsize=fs(8),
        handletextpad=0.5,
        borderaxespad=0.0,
        ncol=1,
    )


def _footnote(fig, notes) -> None:
    notes = [n for n in notes if n]
    if not notes:
        return
    lines = [ln for n in notes for ln in textwrap.wrap(n, width=104)]
    fig.text(
        0.01,
        -0.015,
        "\n".join(lines),
        fontsize=fs(7.5),
        color="0.35",
        va="top",
        linespacing=1.45,
    )


def _plot_tmb_vs_apd1(
    fig_dir: Path,
    orr: dict[str, float],
    tmb_vals: dict[str, float],
    colors: dict[str, tuple],
    proxy: set[str] | None = None,
    dual: set[str] | None = None,
    *,
    family: str = "apd1_vs_tmb",
    kind: str = "immune-checkpoint (ICI)",
    scale: Scale = Scale("log", "lin"),
    n_map: dict[str, float] | None = None,
    stem: str | None = None,
    caption: str = "",
) -> int:
    apply_style()
    proxy = proxy or set()
    dual = dual or set()
    n_map = {} if n_map is None else n_map
    pts = [(c, tmb_vals[c], orr[c]) for c in orr if c in tmb_vals]
    alpha_of = {c: apd1_alpha(n_map.get(c)) for c, _, _ in pts}

    fig, ax = plt.subplots(figsize=(16, 9))
    texts = []
    for code, x, y in pts:
        fam_color = colors[_lineage(code)]
        a = alpha_of[code]
        col, h_alpha, size, zo, lw, edge = point_style(code, fam_color, size=42)
        a = a * h_alpha if highlighting() else a
        is_proxy, is_dual = code in proxy, code in dual
        if is_proxy:
            ax.scatter(
                x,
                y,
                s=size * 1.3,
                facecolors="none",
                edgecolors=col,
                linewidth=max(1.4, lw),
                marker="o",
                zorder=zo,
                alpha=a,
            )
            suffix = "*"
        elif is_dual:
            ax.scatter(
                x,
                y,
                s=size,
                color=col,
                edgecolor=edge,
                linewidth=0.3,
                marker="o",
                zorder=zo + 1,
                alpha=a,
            )
            ax.scatter(
                x,
                y,
                s=size * 2.9,
                facecolors="none",
                edgecolors=col,
                linewidth=1.1,
                marker="o",
                zorder=zo,
                alpha=a,
            )
            suffix = "+"
        else:
            ax.scatter(
                x,
                y,
                s=size,
                color=col,
                edgecolor=edge,
                linewidth=lw,
                marker="o",
                zorder=zo,
                alpha=a,
            )
            suffix = ""
        l_size, l_color, l_weight, l_alpha = label_style(code)
        eff_alpha = l_alpha if highlighting() else max(0.55, 0.35 + 0.65 * a)
        texts.append(
            ax.text(
                x,
                y,
                f"{highlight_display(code)}{suffix}",
                fontsize=l_size,
                color=l_color,
                fontweight=l_weight,
                alpha=eff_alpha,
                zorder=zo + 2,
            )
        )

    xs = [x for _, x, _ in pts]
    ys = [y for _, _, y in pts]
    x_pad = max(1.0, 0.04 * (max(xs) - min(xs))) if xs else 1.0
    x_note = scale_axis(
        ax,
        "x",
        scale.x,
        xs,
        lin_limits=(min(xs) - x_pad, max(xs) + x_pad) if xs else None,
        unit=" mut/Mb",
    )
    y_note = scale_axis(
        ax,
        "y",
        scale.y,
        ys,
        lin_limits=(-3, max(ys) * 1.08) if ys else None,
        unit="%",
    )
    repel_labels(texts, ax=ax, xs=xs, ys=ys)

    ax.set_xlabel("curated tumor mutational burden (mut/Mb)")
    ax.set_ylabel(f"{kind} objective response rate")
    pct_axis(ax, "y")
    sub = "; ".join(n for n in (x_note, y_note) if n)
    ax.set_title(
        f"Tumor mutational burden vs {kind} response, by cancer type"
        f"{highlight_title_suffix()}" + (f"\n{sub}" if sub else "")
    )
    ax.grid(True, which="both", alpha=0.25)

    seen = {c for c, _, _ in pts}
    mhandles: list[object] = [
        Line2D(
            [],
            [],
            marker="o",
            linestyle="",
            color="0.35",
            alpha=lvl_alpha,
            markersize=7,
        )
        for _, lvl_alpha, _ in alpha_legend_levels()
    ]
    mlabels: list[str] = [lab for _, _, lab in alpha_legend_levels()]
    mnotes: list[str] = []
    if proxy & seen:
        mhandles.append(
            Line2D(
                [],
                [],
                marker="o",
                linestyle="",
                markerfacecolor="none",
                markeredgecolor="0.4",
                markeredgewidth=1.4,
                markersize=8,
            )
        )
        mlabels.append("* PD-L1 proxy")
        mnotes.append("* PD-L1 proxy (no anti-PD-1 monotherapy data)")
    if dual & seen:
        inner = Line2D([], [], marker="o", linestyle="", color="0.5", markersize=6.5)
        outer = Line2D(
            [],
            [],
            marker="o",
            linestyle="",
            markerfacecolor="none",
            markeredgecolor="0.4",
            markeredgewidth=1.2,
            markersize=11,
        )
        mhandles.append((outer, inner))
        mlabels.append("+ dual ipi+nivo")
        mnotes.append("+ dual checkpoint, ipi+nivo (no single-agent data)")
    if mhandles:
        ax.add_artist(
            ax.legend(
                mhandles,
                mlabels,
                loc="lower left",
                bbox_to_anchor=(1.01, 0.0),
                fontsize=fs(8),
                title="estimate evidence",
                title_fontsize=fs(8),
                frameon=False,
                borderaxespad=0.0,
                handler_map={tuple: HandlerTuple(ndivide=1)},
            )
        )
    notes_out = [*mnotes, caption] if caption else list(mnotes)
    for hc in highlight_codes():
        prov = axis_population_note(hc)
        if prov:
            notes_out.append(prov)
    _footnote(fig, notes_out)
    _add_family_legend(ax, [c for c, _, _ in pts], colors)

    out = fig_dir / family
    out.mkdir(parents=True, exist_ok=True)
    save_figure(fig, out / f"{stem or scale.slug}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    return len(pts)


def _sweep_tmb_vs_apd1(fig_dir: Path, orr, tmb_vals, colors, *, sweep=True, suffix="", **kw) -> int:
    n = 0
    for scale in scale_variants(Scale("log", "lin"), sweep):
        n = _plot_tmb_vs_apd1(
            fig_dir,
            orr,
            tmb_vals,
            colors,
            scale=scale,
            stem=f"{scale.slug}{suffix}",
            **kw,
        )
    return n


def _draw_orr_bars(
    items,
    colors,
    *,
    path: Path,
    kind: str,
    x_max: float,
    subtitle: str = "",
    n_map: dict[str, float] | None = None,
    caption: str = "",
) -> None:
    apply_style()
    n_map = {} if n_map is None else n_map
    codes = [c for c, _ in items]
    vals = [v for _, v in items]
    height = max(4.5, row_height() * len(codes))
    fig, ax = plt.subplots(figsize=(10.5, height))
    bar_colors = [point_style(c, colors[_lineage(c)])[0] for c in codes]
    bars = ax.barh(range(len(codes)), vals, color=bar_colors, edgecolor="white")
    for bar, code in zip(bars, codes):
        a = apd1_alpha(n_map.get(code))
        bar.set_alpha(a * point_style(code, "k")[1] if highlighting() else a)
    ax.set_yticks(range(len(codes)))
    ax.set_yticklabels([highlight_display(c) for c in codes], fontsize=fs(7))
    emphasize_tick_labels(ax, "y", codes)
    ax.set_ylim(-0.7, len(codes) - 0.3)
    ax.set_xlim(0, x_max)
    ax.set_xlabel(f"{kind} objective response rate")
    pct_axis(ax, "x")
    ax.set_title(
        f"{kind[0].upper()}{kind[1:]} response rate by cancer type "
        f"(curated){highlight_title_suffix()}{subtitle}"
    )
    ax.grid(axis="x", alpha=0.3)
    _add_family_legend(ax, codes, colors)
    bar_notes = [caption] if caption else []
    for hc in highlight_codes():
        prov = axis_population_note(hc)
        if prov:
            bar_notes.append(prov)
    _footnote(fig, bar_notes)
    path.parent.mkdir(parents=True, exist_ok=True)
    save_figure(fig, path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def _plot_orr_bars(
    fig_dir: Path,
    orr,
    colors,
    *,
    family: str = "apd1_orr_bars",
    kind: str = "immune-checkpoint (ICI)",
    split: bool = True,
    n_map: dict[str, float] | None = None,
    caption: str = "",
) -> None:
    items = sorted(orr.items(), key=lambda kv: kv[1])
    x_max = (max(v for _, v in items) * 1.04) if items else 1.0
    out = fig_dir / family
    _draw_orr_bars(
        items, colors, path=out / "all.png", kind=kind, x_max=x_max, n_map=n_map, caption=caption
    )
    if not split or len(items) <= _BARS_PER_PART:
        return
    parts = [items[i : i + _BARS_PER_PART] for i in range(0, len(items), _BARS_PER_PART)]
    for i, part in enumerate(parts, start=1):
        _draw_orr_bars(
            part,
            colors,
            path=out / f"part{i}of{len(parts)}.png",
            kind=kind,
            x_max=x_max,
            n_map=n_map,
            caption=caption,
            subtitle=f"\npart {i} of {len(parts)}, ascending ORR",
        )


def run(fig_dir: Path, *, sweep: bool = True, min_n: float = APD1_MIN_N_DEFAULT) -> dict[str, int]:
    fig_dir.mkdir(parents=True, exist_ok=True)
    orr_all = apd1_map()
    tmb_all = tmb_map()
    n_map = pool_colorectal_n(apd1_evidence_n())
    rdf = apd1.cancer_apd1_response_df()
    proxy = set(rdf.loc[rdf["drug_target"] == "PD-L1", "cancer_code"].astype(str))
    dual = set(rdf.loc[rdf["drug_target"] == "PD-1+CTLA-4", "cancer_code"].astype(str))
    colors = _lineage_color_map()

    def filter_view(values: dict[str, float], view: str):
        kept, dropped, thin = drop_underpowered(values, min_n=min_n, n_map=n_map)
        caption = (
            f"min-n filter (<{min_n:g} evaluable patients): "
            f"{len(dropped)} cohort(s) dropped where a plotted ancestor "
            f"covers them ({', '.join(sorted(dropped)) or 'none'}); "
            f"{len(thin)} thin cohorts kept because no ancestor ORR is eligible for this view."
            if (dropped or thin)
            else ""
        )
        return kept, dropped, caption

    def emit(kind: str, family_stem: str, orr_a: dict[str, float], tmb_m: dict[str, float], **kw):
        bar_all = {c: v for c, v in orr_a.items() if isfinite(v)}
        scatter_all = {c: v for c, v in bar_all.items() if c in tmb_m and isfinite(tmb_m[c])}
        scatter, dropped, cap = filter_view(scatter_all, f"{family_stem} scatter")
        bars, _, bar_cap = filter_view(bar_all, f"{family_stem} bars")
        n = _sweep_tmb_vs_apd1(
            fig_dir,
            scatter,
            tmb_m,
            colors,
            sweep=sweep,
            family=f"apd1_vs_tmb_{family_stem}",
            kind=kind,
            n_map=n_map,
            caption=cap,
            suffix=f"_minn{min_n:g}" if dropped else "",
            **kw,
        )
        if dropped:
            _sweep_tmb_vs_apd1(
                fig_dir,
                scatter_all,
                tmb_m,
                colors,
                sweep=sweep,
                family=f"apd1_vs_tmb_{family_stem}",
                kind=kind,
                n_map=n_map,
                suffix="_alln",
                caption="no min-n filter: every curated cohort, opacity alone marks thin evidence.",
                **kw,
            )
        _plot_orr_bars(
            fig_dir,
            bars,
            colors,
            family=f"apd1_orr_bars_{family_stem}",
            kind=kind,
            n_map=n_map,
            caption=bar_cap,
        )
        return n, len(bars)

    n_ici, n_bars_ici = emit(
        "immune-checkpoint (ICI)", "ici", orr_all, tmb_all, proxy=proxy, dual=dual
    )
    orr_s = {c: v for c, v in orr_all.items() if c not in proxy and c not in dual}
    tmb_s = {c: tmb_all[c] for c in orr_s if c in tmb_all}
    n_strict, n_bars_strict = emit("anti-PD-1 monotherapy", "strict_pd1", orr_s, tmb_s)
    print(
        f"  apd1_response: ICI ({n_ici} scatter / {n_bars_ici} bars), "
        f"strict PD-1 ({n_strict} scatter / {n_bars_strict} bars) -> {fig_dir}",
        flush=True,
    )
    return {
        "n_ici_scatter": n_ici,
        "n_ici_bars": n_bars_ici,
        "n_strict_scatter": n_strict,
        "n_strict_bars": n_bars_strict,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--no-scale-sweep", action="store_true")
    ap.add_argument("--min-n", type=float, default=APD1_MIN_N_DEFAULT)
    add_style_args(ap)
    add_highlight_args(ap)
    args = ap.parse_args()
    configure_from_args(args)
    configure_highlight_from_args(args)
    run(args.out_dir, sweep=not args.no_scale_sweep, min_n=args.min_n)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
