# Licensed under the Apache License, Version 2.0.
"""Original pirlygenes typography, scale helpers, and spotlight styling for CTA landscape figures."""

from __future__ import annotations

import math
import os
from typing import NamedTuple

import matplotlib

matplotlib.use("Agg")

DEFAULT_FONT_SCALE = 1.0
DEFAULT_FONT_FLOOR = 0.0

_STATE: dict[str, float] = {
    "scale": float(os.environ.get("ONCOREF_FIG_FONT_SCALE", DEFAULT_FONT_SCALE)),
    "floor": float(os.environ.get("ONCOREF_FIG_FONT_FLOOR", DEFAULT_FONT_FLOOR)),
}

_HIGHLIGHT: dict[str, object] = {"codes": (), "label": ""}

MUTED_COLOR = "#c7c7c7"
HIGHLIGHT_EDGE = "#111111"


def font_scale() -> float:
    """Active text-size multiplier."""
    return _STATE["scale"]


def fs(pt: float) -> float:
    """Scale one explicit point size, preserving the relative hierarchy."""
    return round(_STATE["scale"] * max(float(pt), _STATE["floor"]), 1)


def apply_style() -> None:
    """Apply the pirlygenes DejaVu Sans figure baseline (idempotent)."""
    s = _STATE["scale"]
    matplotlib.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "lines.markersize": 6,
            "font.size": fs(10),
            "axes.titlesize": fs(12),
            "axes.labelsize": fs(10),
            "xtick.labelsize": fs(10),
            "ytick.labelsize": fs(10),
            "legend.fontsize": fs(10),
            "legend.title_fontsize": fs(10),
            "figure.titlesize": fs(12),
            "axes.labelpad": 4.0 * s,
            "axes.titlepad": 6.0 * s,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
            "savefig.transparent": False,
            "savefig.bbox": "tight",
            "savefig.pad_inches": 0.08,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def set_font_scale(scale: float | None = None, floor: float | None = None) -> None:
    """Update the active font scale / floor and re-apply rcParams."""
    if scale is not None:
        _STATE["scale"] = float(scale)
    if floor is not None:
        _STATE["floor"] = float(floor)
    apply_style()


def add_style_args(ap) -> None:
    ap.add_argument("--font-scale", type=float, default=None)
    ap.add_argument("--font-floor", type=float, default=None)


def configure_from_args(args) -> None:
    set_font_scale(getattr(args, "font_scale", None), getattr(args, "font_floor", None))


def row_height(base: float = 0.32) -> float:
    """Per-category inches for a horizontal bar chart."""
    return base * (1.0 + 0.72 * (_STATE["scale"] - 1.0))


def pct_axis(ax, which: str, *, decimals: int | None = 0) -> None:
    """Format an axis whose values are 0–100 percentages with a trailing '%'."""
    from matplotlib.ticker import PercentFormatter

    getattr(ax, f"{which}axis").set_major_formatter(PercentFormatter(xmax=100, decimals=decimals))


def repel_labels(texts, ax=None, xs=None, ys=None, **kw) -> bool:
    """Queue deterministic non-overlapping scatter-label placement at save time."""
    if texts:
        from oncoref.figure_export import queue_scatter_labels

        queue_scatter_labels(texts, ax or texts[0].axes)
    return True


def set_highlight(codes, label: str = "") -> None:
    if isinstance(codes, str):
        codes = [c.strip() for c in codes.split(",") if c.strip()]
    code_tuple = tuple(codes or ())
    _HIGHLIGHT["codes"] = code_tuple
    _HIGHLIGHT["label"] = label or ", ".join(code_tuple)


def highlight_codes() -> tuple[str, ...]:
    return tuple(_HIGHLIGHT["codes"])  # type: ignore[arg-type]


def highlight_label() -> str:
    return str(_HIGHLIGHT["label"])


def highlighting() -> bool:
    return bool(_HIGHLIGHT["codes"])


def is_highlighted(code: object) -> bool:
    return str(code) in highlight_codes()


def point_style(code: object, base_color, *, size: float = 40.0):
    if not highlighting():
        return base_color, 0.9, size, 3, 0.4, "white"
    if is_highlighted(code):
        return base_color, 1.0, size * 3.2, 6, 1.6, HIGHLIGHT_EDGE
    return MUTED_COLOR, 0.55, size * 0.8, 2, 0.3, "white"


def label_style(code: object):
    if not highlighting():
        return fs(6), "black", "normal", 0.9
    if is_highlighted(code):
        return fs(9), HIGHLIGHT_EDGE, "bold", 1.0
    return fs(5.5), "0.45", "normal", 0.75


def emphasize_tick_labels(ax, which: str, codes) -> None:
    if not highlighting():
        return
    ticks = ax.get_yticklabels() if which == "y" else ax.get_xticklabels()
    for tick, code in zip(ticks, codes):
        if is_highlighted(code):
            tick.set_color(HIGHLIGHT_EDGE)
            tick.set_fontweight("bold")
            tick.set_fontsize(fs(8.5))
        else:
            tick.set_color("0.45")


def highlight_display(code: object) -> str:
    code_s = str(code)
    lbl = highlight_label()
    if is_highlighted(code_s) and lbl:
        return lbl if lbl == code_s else f"{lbl} ({code_s})"
    return code_s


def highlight_title_suffix() -> str:
    return f" — {highlight_label()} highlighted" if highlighting() else ""


def add_highlight_args(ap) -> None:
    ap.add_argument("--highlight", default=None)
    ap.add_argument("--highlight-label", default=None)
    ap.add_argument("--highlight-subdir", default=None)


def configure_highlight_from_args(args) -> str | None:
    codes = getattr(args, "highlight", None)
    if not codes:
        return None
    set_highlight(codes, getattr(args, "highlight_label", None) or "")
    return getattr(args, "highlight_subdir", None) or None


class Scale(NamedTuple):
    x: str
    y: str

    @property
    def slug(self) -> str:
        return f"x{self.x}_y{self.y}"

    @property
    def note(self) -> str:
        long = {"lin": "linear", "log": "log"}
        return f"{long[self.x]} x, {long[self.y]} y"


SCALE_COMBOS = tuple(Scale(x, y) for x in ("log", "lin") for y in ("lin", "log"))


def scale_variants(default: Scale, sweep: bool = True) -> list[Scale]:
    if not sweep:
        return [default]
    return [default] + [s for s in SCALE_COMBOS if s != default]


def _fmt(v: float) -> str:
    return f"{v:g}"


def _setlim_if_finite(setlim, lin_limits) -> None:
    if lin_limits is None:
        return
    if all(v is not None and math.isfinite(float(v)) for v in lin_limits):
        setlim(*lin_limits)


def scale_axis(
    ax,
    which: str,
    mode: str,
    values,
    *,
    lin_limits=None,
    log_pad: tuple[float, float] = (0.7, 1.5),
    unit: str = "",
) -> str:
    """Set one axis' scale (log with symlog heel when zeros are present, or linear)."""
    setlim = getattr(ax, f"set_{which}lim")
    setscale = getattr(ax, f"set_{which}scale")
    vals = [float(v) for v in values if v is not None and math.isfinite(float(v))]
    if mode != "log":
        _setlim_if_finite(setlim, lin_limits)
        return ""
    if not vals:
        return ""
    pos = [v for v in vals if v > 0]
    if not pos:
        _setlim_if_finite(setlim, lin_limits)
        return ""
    lo, hi = min(pos) * log_pad[0], max(pos) * log_pad[1]
    if len(pos) == len(vals):
        setscale("log")
        setlim(lo, hi)
        return f"log {which}"
    linthresh = min(pos)
    setscale("symlog", linthresh=linthresh, linscale=0.45)
    setlim(min(0.0, min(vals)) - 0.3 * linthresh, hi)
    n_zero = len(vals) - len(pos)
    return (
        f"log {which} — symlog below {_fmt(linthresh)}{unit} so the "
        f"{n_zero} zero values stay on the figure"
    )


apply_style()
