#!/usr/bin/env python3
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
"""Build the standalone Technical Report PDF from ``docs/antigen-technical-report.md``.

Mirrors the classic academic monograph aesthetic used across PIRL technical reports
(Palatino serif justified body, Helvetica Neue headings/kickers/tables, Menlo
inline code, monochrome ink with restrained #1B4F72 accent, framed Abstract,
uppercase section kickers, LaTeX booktabs tables, and figure+caption blocks).
"""

from __future__ import annotations

import argparse
import html
import re
import sys
from functools import partial
from pathlib import Path

from PIL import Image as PILImage
from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER, TA_JUSTIFY
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import inch
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (
    HRFlowable,
    KeepTogether,
    PageBreak,
    Paragraph,
    Preformatted,
    SimpleDocTemplate,
    Spacer,
    Table,
    TableStyle,
)
from reportlab.platypus import (
    Image as RLImage,
)

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from oncoref import audit_archive  # noqa: E402
from oncoref.version import __version__ as VERSION  # noqa: E402

DOCS = ROOT / "docs"
WP_MD = DOCS / "antigen-technical-report.md"
OUT_PDF = DOCS / "antigen-whitepaper" / "oncoref-antigen-technical-report.pdf"
SITE_URL = "https://pirl-unc.github.io/oncoref/"

# Classic academic preprint palette (monochrome ink + restrained academic blue accent)
NAVY = colors.HexColor("#111111")
ACCENT = colors.HexColor("#1B4F72")
INK = colors.HexColor("#141414")
MUTED = colors.HexColor("#525860")
CODE_INK = colors.HexColor("#26323D")
RULE = colors.HexColor("#D2D7DC")
RULE_DARK = colors.HexColor("#1C1C1C")
TINT = colors.HexColor("#F7F8FA")

CAT_COLORS = {
    "cat-cta": "#1D573C",
    "cat-ca": "#1A567B",
    "cat-ra": "#266049",
    "cat-other": "#785416",
    "cat-unsafe": "#8C2D2A",
    "cat-protect": "#8C2D2A",
    "cat-loss": "#785416",
    "cat-absent": "#1F5578",
}

KICKER_BY_HEADING = {
    "graphical abstract": "OVERVIEW",
    "goals and high-level conceptual architecture": "FRAMEWORK",
    "categories": "DEFINITIONS",
    "why bulk rna alone is insufficient": "MULTI-ASSAY SAFETY",
    "retrospective clinical concordance in tcr-t and tcr-bispecific trials": "CLINICAL VALIDATION",
    "decision tree, attrition, and the 10× enrichment rule": "RESULTS",
    "published cta, oncofetal, and placental lists": "LITERATURE BENCHMARK",
    "peak tumor expression and edge cases": "RESULTS",
    "tissue injury tiers, patient profiles, and sex-restricted ctas": "HOST ANATOMY & PROFILES",
    "comparative multi-species framework: human, dog, and mouse": "COMPARATIVE GENOMICS",
    "methods: protein grouping, sources, and thresholds": "METHODS",
    "reproducing the catalog and downloads": "REPRODUCIBILITY",
    "appendices": "APPENDICES",
}

SYS_FONT_DIR = Path("/System/Library/Fonts")

_FONTS_REGISTERED = False
_FONT_NAMES = {
    "serif": "Times-Roman",
    "serif_bold": "Times-Bold",
    "serif_italic": "Times-Italic",
    "sans": "Helvetica",
    "sans_bold": "Helvetica-Bold",
    "sans_medium": "Helvetica-Bold",
    "mono": "Courier",
}


def register_fonts() -> dict[str, str]:
    global _FONTS_REGISTERED
    if _FONTS_REGISTERED:
        return _FONT_NAMES
    pal = SYS_FONT_DIR / "Palatino.ttc"
    hn = SYS_FONT_DIR / "HelveticaNeue.ttc"
    menlo = SYS_FONT_DIR / "Menlo.ttc"
    if pal.is_file() and hn.is_file() and menlo.is_file():
        pdfmetrics.registerFont(TTFont("Serif", str(pal), subfontIndex=0))
        pdfmetrics.registerFont(TTFont("Serif-Italic", str(pal), subfontIndex=1))
        pdfmetrics.registerFont(TTFont("Serif-Bold", str(pal), subfontIndex=2))
        pdfmetrics.registerFont(TTFont("Serif-BoldItalic", str(pal), subfontIndex=3))
        pdfmetrics.registerFontFamily(
            "Serif",
            normal="Serif",
            bold="Serif-Bold",
            italic="Serif-Italic",
            boldItalic="Serif-BoldItalic",
        )
        pdfmetrics.registerFont(TTFont("Sans", str(hn), subfontIndex=0))
        pdfmetrics.registerFont(TTFont("Sans-Bold", str(hn), subfontIndex=1))
        pdfmetrics.registerFont(TTFont("Sans-Italic", str(hn), subfontIndex=2))
        pdfmetrics.registerFont(TTFont("Sans-BoldItalic", str(hn), subfontIndex=3))
        pdfmetrics.registerFont(TTFont("Sans-Medium", str(hn), subfontIndex=10))
        pdfmetrics.registerFontFamily(
            "Sans",
            normal="Sans",
            bold="Sans-Bold",
            italic="Sans-Italic",
            boldItalic="Sans-BoldItalic",
        )
        pdfmetrics.registerFont(TTFont("Mono", str(menlo), subfontIndex=0))
        _FONT_NAMES.update(
            {
                "serif": "Serif",
                "serif_bold": "Serif-Bold",
                "serif_italic": "Serif-Italic",
                "sans": "Sans",
                "sans_bold": "Sans-Bold",
                "sans_medium": "Sans-Medium",
                "mono": "Mono",
            }
        )
    _FONTS_REGISTERED = True
    return _FONT_NAMES


def resolve_url(href: str) -> str:
    href = href.strip()
    if href.startswith(("http://", "https://", "mailto:")):
        return href
    if href.startswith("#"):
        return SITE_URL + "antigen-technical-report/" + href
    return SITE_URL + href.lstrip("./")


def escape_xml(s: str) -> str:
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def parse_ref_links(lines: list[str]) -> dict[str, str]:
    refs: dict[str, str] = {}
    for line in lines:
        m = re.match(r"^\[([^\]]+)\]:\s*(\S+)\s*$", line.strip())
        if m:
            refs[m.group(1).strip().lower()] = m.group(2).strip()
    return refs


def expand_ref_links(text: str, refs: dict[str, str]) -> str:
    def _repl(match: re.Match[str]) -> str:
        label = match.group(1)
        key = (match.group(2) or label).strip().lower()
        if key in refs:
            return f"[{label}]({refs[key]})"
        return match.group(0)

    return re.sub(r"\[([^\]]+)\]\[([^\]]*)\]", _repl, text)


def _substitute_glyphs(out: str, mono_font: str) -> str:
    # Render emojis and symbols missing from Palatino/Helvetica cleanly.
    out = out.replace("🔴", '<font color="#B91C1C">●</font>')
    out = out.replace("🟡", '<font color="#B45309">●</font>')
    out = out.replace("🟢", '<font color="#15803D">●</font>')
    out = out.replace("→", f'<font face="{mono_font}" size="8.2">→</font>')
    out = out.replace("↔", f'<font face="{mono_font}" size="8.2">↔</font>')
    out = out.replace("∩", f'<font face="{mono_font}" size="8.8">∩</font>')
    out = out.replace("≥", f'<font face="{mono_font}" size="8.2">≥</font>')
    out = out.replace("≤", f'<font face="{mono_font}" size="8.2">≤</font>')
    out = out.replace("★", f'<font face="{mono_font}" size="8.2">★</font>')
    out = out.replace("⁺", "<super>+</super>")
    out = out.replace("⁻", "<super>−</super>")
    out = out.replace("³", "<super>3</super>")
    out = out.replace("⁵", "<super>5</super>")
    out = out.replace("₀", "<sub>0</sub>")
    out = out.replace("₁", "<sub>1</sub>")
    out = out.replace("₂", "<sub>2</sub>")
    out = out.replace("₄", "<sub>4</sub>")
    out = out.replace("₆", "<sub>6</sub>")
    return out


def md_inline_to_rl(text: str, refs: dict[str, str], fonts: dict[str, str]) -> str:
    """Convert inline markdown and OncoRef category spans to ReportLab XML."""
    text = expand_ref_links(text, refs)
    text = text.replace(r"\*", "*")
    text = re.sub(r"<a\s+id=[^>]+>\s*</a>", "", text)

    # Temporarily replace <span class="cat cat-...">LABEL</span> with sentinel tokens
    cat_placeholders: list[tuple[str, str]] = []

    def _cat_repl(m: re.Match[str]) -> str:
        cls_attr = m.group(1)
        inner = html.unescape(m.group(2).strip())
        color = "#1B4F72"
        for k, v in CAT_COLORS.items():
            if k in cls_attr:
                color = v
                break
        token = f"@@CAT{len(cat_placeholders)}@@"
        cat_placeholders.append(
            (token, f'<font face="{fonts["sans_bold"]}" color="{color}">{escape_xml(inner)}</font>')
        )
        return token

    text = re.sub(r'<span\s+class="([^"]*)">(.*?)</span>', _cat_repl, text)
    text = html.unescape(text)

    pattern = re.compile(
        r"\[([^\]]+)\]\(([^)]+)\)"
        r"|\*\*\*([^*]+)\*\*\*"
        r"|\*\*([^*]+)\*\*"
        r"|\*([^*]+)\*"
        r"|`([^`]+)`"
    )

    def _render_inner(s: str) -> str:
        parts: list[str] = []
        pos = 0
        for m in pattern.finditer(s):
            if m.start() > pos:
                parts.append(escape_xml(s[pos : m.start()]))
            if m.group(1) is not None:
                label_rl = _render_inner(m.group(1))
                url = escape_xml(resolve_url(m.group(2)))
                parts.append(f'<a href="{url}" color="#1B4F72">{label_rl}</a>')
            elif m.group(3) is not None:
                parts.append(f"<b><i>{_render_inner(m.group(3))}</i></b>")
            elif m.group(4) is not None:
                parts.append(f"<b>{_render_inner(m.group(4))}</b>")
            elif m.group(5) is not None:
                parts.append(f"<i>{_render_inner(m.group(5))}</i>")
            elif m.group(6) is not None:
                parts.append(
                    f'<font face="{fonts["mono"]}" size="7.9" color="#26323D">{escape_xml(m.group(6))}</font>'
                )
            pos = m.end()
        if pos < len(s):
            parts.append(escape_xml(s[pos:]))
        return "".join(parts)

    out = _render_inner(text)
    for token, repl in cat_placeholders:
        out = out.replace(token, repl)
    return _substitute_glyphs(out, fonts["mono"])


def make_styles(fonts: dict[str, str]) -> dict[str, ParagraphStyle]:
    return {
        "eyebrow": ParagraphStyle(
            "eyebrow",
            fontName=fonts["sans_bold"],
            fontSize=7.6,
            leading=10,
            textColor=ACCENT,
            spaceAfter=5,
        ),
        "title": ParagraphStyle(
            "title",
            fontName=fonts["sans_bold"],
            fontSize=17.5,
            leading=22.0,
            textColor=INK,
            spaceAfter=5,
        ),
        "subtitle": ParagraphStyle(
            "subtitle",
            fontName=fonts["serif_italic"],
            fontSize=10.6,
            leading=14.2,
            textColor=MUTED,
            spaceAfter=6,
        ),
        "meta": ParagraphStyle(
            "meta",
            fontName=fonts["sans"],
            fontSize=8.2,
            leading=11.4,
            textColor=MUTED,
            spaceAfter=8,
        ),
        "kicker": ParagraphStyle(
            "kicker",
            fontName=fonts["sans_medium"],
            fontSize=7.4,
            leading=9.5,
            textColor=ACCENT,
            spaceBefore=12,
            spaceAfter=1.5,
            keepWithNext=True,
        ),
        "h2": ParagraphStyle(
            "h2",
            fontName=fonts["sans_bold"],
            fontSize=12.4,
            leading=15.8,
            textColor=INK,
            spaceBefore=1.5,
            spaceAfter=5,
            keepWithNext=True,
        ),
        "h3": ParagraphStyle(
            "h3",
            fontName=fonts["sans_bold"],
            fontSize=9.8,
            leading=13.2,
            textColor=INK,
            spaceBefore=9,
            spaceAfter=3.5,
            keepWithNext=True,
        ),
        "h4": ParagraphStyle(
            "h4",
            fontName=fonts["sans_bold"],
            fontSize=8.9,
            leading=12.0,
            textColor=ACCENT,
            spaceBefore=7,
            spaceAfter=3,
            keepWithNext=True,
        ),
        "abstract_heading": ParagraphStyle(
            "abstract_heading",
            fontName=fonts["sans_bold"],
            fontSize=8.4,
            leading=11.2,
            textColor=ACCENT,
            spaceBefore=1,
            spaceAfter=4,
            keepWithNext=True,
        ),
        "abstract_body": ParagraphStyle(
            "abstract_body",
            fontName=fonts["serif"],
            fontSize=9.3,
            leading=13.2,
            textColor=INK,
            alignment=TA_JUSTIFY,
            spaceAfter=5,
        ),
        "abstract_formula": ParagraphStyle(
            "abstract_formula",
            fontName=fonts["sans_bold"],
            fontSize=9.6,
            leading=13.0,
            textColor=ACCENT,
            alignment=TA_CENTER,
            spaceBefore=2,
            spaceAfter=5,
        ),
        "body": ParagraphStyle(
            "body",
            fontName=fonts["serif"],
            fontSize=9.9,
            leading=13.8,
            textColor=INK,
            alignment=TA_JUSTIFY,
            spaceAfter=6.0,
        ),
        "list_item": ParagraphStyle(
            "list_item",
            fontName=fonts["serif"],
            fontSize=9.6,
            leading=13.3,
            textColor=INK,
            alignment=TA_JUSTIFY,
            leftIndent=14,
            firstLineIndent=-10,
            spaceAfter=4.0,
        ),
        "caption": ParagraphStyle(
            "caption",
            fontName=fonts["serif"],
            fontSize=8.6,
            leading=12.0,
            textColor=MUTED,
            alignment=TA_JUSTIFY,
            spaceBefore=4,
            spaceAfter=9,
        ),
        "footnote": ParagraphStyle(
            "footnote",
            fontName=fonts["serif_italic"],
            fontSize=8.5,
            leading=11.8,
            textColor=MUTED,
            spaceBefore=2,
            spaceAfter=7,
        ),
        "th": ParagraphStyle(
            "th",
            fontName=fonts["sans_bold"],
            fontSize=7.8,
            leading=10.2,
            textColor=INK,
        ),
        "td": ParagraphStyle(
            "td",
            fontName=fonts["serif"],
            fontSize=8.1,
            leading=11.0,
            textColor=INK,
        ),
        "callout": ParagraphStyle(
            "callout",
            fontName=fonts["serif"],
            fontSize=8.9,
            leading=12.8,
            textColor=INK,
            alignment=TA_JUSTIFY,
        ),
        "code_block": ParagraphStyle(
            "code_block",
            fontName=fonts["mono"],
            fontSize=7.5,
            leading=10.4,
            textColor=CODE_INK,
        ),
    }


def build_callout_box(
    paragraphs: list[str],
    styles: dict[str, ParagraphStyle],
    page_width: float,
    refs: dict[str, str],
    fonts: dict[str, str],
) -> Table:
    flow = [Paragraph(md_inline_to_rl(p, refs, fonts), styles["callout"]) for p in paragraphs]
    tbl = Table([[flow]], colWidths=[page_width])
    tbl.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, -1), TINT),
                ("LINEBEFORE", (0, 0), (0, -1), 1.8, ACCENT),
                ("TOPPADDING", (0, 0), (-1, -1), 6),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 6),
                ("LEFTPADDING", (0, 0), (-1, -1), 10),
                ("RIGHTPADDING", (0, 0), (-1, -1), 10),
            ]
        )
    )
    return tbl


def build_code_box(code_text: str, styles: dict[str, ParagraphStyle], page_width: float) -> Table:
    pre = Preformatted(code_text.rstrip(), styles["code_block"])
    tbl = Table([[pre]], colWidths=[page_width])
    tbl.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, -1), TINT),
                ("LINEBEFORE", (0, 0), (0, -1), 1.8, ACCENT),
                ("LINEABOVE", (0, 0), (-1, 0), 0.35, RULE),
                ("LINEBELOW", (0, -1), (-1, -1), 0.35, RULE),
                ("TOPPADDING", (0, 0), (-1, -1), 6),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 6),
                ("LEFTPADDING", (0, 0), (-1, -1), 8),
                ("RIGHTPADDING", (0, 0), (-1, -1), 8),
            ]
        )
    )
    return tbl


def _plain_len(cell: str) -> int:
    s = re.sub(r"\[([^\]]+)\]\([^)]+\)", r"\1", cell)
    s = re.sub(r"<[^>]+>", "", s)
    s = re.sub(r"[*_`]", "", s)
    return max(4, len(s.strip()))


def _compute_col_widths(rows: list[list[str]], page_width: float) -> list[float]:
    ncols = len(rows[0])
    sample = rows[: min(len(rows), 25)]
    weights = []
    for c in range(ncols):
        lengths = sorted(_plain_len(r[c]) if c < len(r) else 4 for r in sample)
        p80 = lengths[int(0.8 * (len(lengths) - 1))]
        # Dampen extreme width disparity with power 0.58 while honoring compact numeric columns
        weights.append(max(6.0, min(55.0, float(p80))) ** 0.58)
    total = sum(weights)
    min_frac = 0.065 if ncols >= 7 else 0.09
    fracs = [max(min_frac, w / total) for w in weights]
    fsum = sum(fracs)
    return [page_width * (f / fsum) for f in fracs]


def build_table(
    rows: list[list[str]],
    styles: dict[str, ParagraphStyle],
    page_width: float,
    refs: dict[str, str],
    fonts: dict[str, str],
) -> Table:
    ncols = len(rows[0])
    # Normalize ragged rows
    norm_rows = [r + [""] * (ncols - len(r)) if len(r) < ncols else r[:ncols] for r in rows]
    col_widths = _compute_col_widths(norm_rows, page_width)

    if ncols >= 8:
        th_style = ParagraphStyle("th_xs", parent=styles["th"], fontSize=6.6, leading=8.5)
        td_style = ParagraphStyle("td_xs", parent=styles["td"], fontSize=6.7, leading=8.8)
        pad_v, pad_h = 2.6, 3.0
    elif ncols >= 6:
        th_style = ParagraphStyle("th_sm", parent=styles["th"], fontSize=7.1, leading=9.2)
        td_style = ParagraphStyle("td_sm", parent=styles["td"], fontSize=7.2, leading=9.6)
        pad_v, pad_h = 3.2, 3.8
    else:
        th_style, td_style = styles["th"], styles["td"]
        pad_v, pad_h = 4.2, 4.8

    data = [[Paragraph(md_inline_to_rl(cell, refs, fonts), th_style) for cell in norm_rows[0]]]
    for r in norm_rows[1:]:
        data.append([Paragraph(md_inline_to_rl(cell, refs, fonts), td_style) for cell in r])

    ts = [
        ("BACKGROUND", (0, 0), (-1, -1), colors.white),
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("TOPPADDING", (0, 0), (-1, -1), pad_v),
        ("BOTTOMPADDING", (0, 0), (-1, -1), pad_v),
        ("LEFTPADDING", (0, 0), (-1, -1), pad_h),
        ("RIGHTPADDING", (0, 0), (-1, -1), pad_h),
        ("LINEABOVE", (0, 0), (-1, 0), 1.0, RULE_DARK),
        ("LINEBELOW", (0, 0), (-1, 0), 0.55, RULE_DARK),
        ("LINEBELOW", (0, -1), (-1, -1), 1.0, RULE_DARK),
    ]
    for idx in range(1, len(data) - 1):
        ts.append(("LINEBELOW", (0, idx), (-1, idx), 0.25, colors.HexColor("#E6E9EC")))

    tbl = Table(data, colWidths=col_widths, repeatRows=1)
    tbl.spaceBefore = 4
    tbl.spaceAfter = 6
    tbl.setStyle(TableStyle(ts))
    return tbl


def draw_first_page(canvas, doc) -> None:
    fonts = register_fonts()
    canvas.saveState()
    canvas.setFont(fonts["serif"], 8.6)
    canvas.setFillColor(MUTED)
    canvas.drawCentredString(letter[0] / 2.0, 0.48 * inch, f"{doc.page}")
    canvas.restoreState()


def draw_later_pages(canvas, doc, *, report_date: str) -> None:
    fonts = register_fonts()
    margin = 0.85 * inch
    canvas.saveState()
    y_hdr = letter[1] - 0.52 * inch
    canvas.setFont(fonts["serif_italic"], 8.3)
    canvas.setFillColor(MUTED)
    canvas.drawString(margin, y_hdr, "OncoRef: Cancer-selective and cancer–testis antigens")
    canvas.setFont(fonts["sans"], 7.5)
    canvas.drawRightString(
        letter[0] - margin, y_hdr, f"Technical Report  ·  v{VERSION}  ·  {report_date}"
    )
    canvas.setStrokeColor(RULE)
    canvas.setLineWidth(0.4)
    canvas.line(margin, y_hdr - 4.5, letter[0] - margin, y_hdr - 4.5)
    canvas.setFont(fonts["serif"], 8.6)
    canvas.drawCentredString(letter[0] / 2.0, 0.48 * inch, f"{doc.page}")
    canvas.restoreState()


def resolve_image_path(rel_path: str) -> Path:
    candidate = DOCS / rel_path
    if candidate.is_file():
        return candidate
    resolved = audit_archive.resolve_path(ROOT, f"docs/{rel_path}")
    if resolved.is_file():
        return resolved
    raise FileNotFoundError(f"Whitepaper figure not found: {rel_path}")


def _extract_image_line(line: str) -> tuple[str, str] | None:
    # Matches either ![alt](img.png) or [![alt](img.png)](link)
    m_linked = re.match(r"^\[!\[([^\]]*)\]\(([^)]+)\)\]\(([^)]+)\)$", line)
    if m_linked:
        return m_linked.group(1), m_linked.group(2)
    m_plain = re.match(r"^!\[([^\]]*)\]\(([^)]+)\)$", line)
    if m_plain:
        return m_plain.group(1), m_plain.group(2)
    return None


def _is_caption_line(line: str) -> bool:
    return bool(
        re.match(r"^\*(?:Appendix\s+figure\s+[A-Z]\d+|Figure\s+[A-Z]?\d+)\.\*\s+", line)
        or (
            line.startswith("*")
            and line.endswith("*")
            and not line.startswith("**")
            and re.match(r"^\*(?:Appendix\s+figure\s+[A-Z]\d+|Figure\s+[A-Z]?\d+)\.", line)
        )
    )


def _format_caption(cap_line: str, refs: dict[str, str], fonts: dict[str, str]) -> str:
    m_split = re.match(
        r"^\*((?:Appendix\s+figure\s+[A-Z]\d+|Figure\s+[A-Z]?\d+)\.)\*\s*(.*)$", cap_line
    )
    if m_split:
        return (
            f'<font face="{fonts["sans_bold"]}" color="#141414">{escape_xml(m_split.group(1))}</font>  '
            f"{md_inline_to_rl(m_split.group(2), refs, fonts)}"
        )
    cap = cap_line[1:-1].strip()
    m = re.match(r"^((?:Appendix\s+figure\s+[A-Z]\d+|Figure\s+[A-Z]?\d+)\.)\s*(.*)$", cap)
    if m:
        return (
            f'<font face="{fonts["sans_bold"]}" color="#141414">{escape_xml(m.group(1))}</font>  '
            f"{md_inline_to_rl(m.group(2), refs, fonts)}"
        )
    return md_inline_to_rl(cap, refs, fonts)


def _kicker_for_heading(heading_text: str) -> str | None:
    m_app = re.match(r"^Appendix\s+([A-Z])\b", heading_text, re.I)
    if m_app:
        return f"APPENDIX {m_app.group(1).upper()}"
    return KICKER_BY_HEADING.get(heading_text.strip().lower())


def build_pdf(md_path: Path = WP_MD, out_pdf: Path = OUT_PDF) -> Path:
    fonts = register_fonts()
    styles = make_styles(fonts)
    margin = 0.85 * inch
    page_w = letter[0] - 2 * margin

    raw_lines = md_path.read_text(encoding="utf-8").splitlines()
    stamp = next(line for line in raw_lines if "· **OncoRef v" in line)
    report_date = stamp.split("**")[1]
    refs = parse_ref_links(raw_lines)
    # Strip reference link definition lines so they don't appear as body text
    lines = [ln for ln in raw_lines if not re.match(r"^\[([^\]]+)\]:\s*\S+\s*$", ln.strip())]

    story: list = []
    i = 0
    while i < len(lines):
        line = lines[i].strip()
        if not line:
            i += 1
            continue

        # Skip web-only HTML anchor tags and jump-to bar
        if re.fullmatch(r"<a\s+id=[^>]+>\s*</a>", line):
            i += 1
            continue
        if line.startswith('<p class="section-nav">'):
            i += 1
            continue
        if line in ("</details>",):
            i += 1
            continue

        # Technical report cover
        if line.startswith("# "):
            story.append(
                Paragraph(
                    "TECHNICAL REPORT  ·  ANTIGEN DEFINITION &amp; VALIDATION", styles["eyebrow"]
                )
            )
            story.append(Paragraph(escape_xml(line[2:].strip()), styles["title"]))
            i += 1
            while i < len(lines) and not lines[i].strip():
                i += 1
            if i < len(lines) and not lines[i].strip().startswith(("#", stamp)):
                story.append(Paragraph(escape_xml(lines[i].strip()), styles["subtitle"]))
                i += 1
            story.append(
                Paragraph(
                    f"OncoRef v{escape_xml(VERSION)}  ·  {escape_xml(report_date)}  ·  Online edition at "
                    f'<a href="{SITE_URL}antigen-technical-report/" color="#1B4F72">pirl-unc.github.io/oncoref</a>',
                    styles["meta"],
                )
            )
            story.append(
                HRFlowable(
                    width="100%", thickness=0.6, color=RULE_DARK, spaceBefore=2, spaceAfter=10
                )
            )
            while i < len(lines) and not lines[i].strip():
                i += 1
            # Skip web-only download link bar line
            if i < len(lines) and lines[i] == stamp:
                i += 1
            continue

        # Framed preprint Abstract box
        if line in ("## Abstract", "### Abstract"):
            i += 1
            abs_flow: list = [Paragraph("ABSTRACT", styles["abstract_heading"])]
            while i < len(lines):
                nxt = lines[i].strip()
                if nxt.startswith("#"):
                    break
                if re.fullmatch(r"<a\s+id=[^>]+>\s*</a>", nxt):
                    i += 1
                    continue
                if nxt.startswith("> "):
                    formula = nxt[2:].strip()
                    abs_flow.append(
                        Paragraph(md_inline_to_rl(formula, refs, fonts), styles["abstract_formula"])
                    )
                elif nxt:
                    abs_flow.append(
                        Paragraph(md_inline_to_rl(nxt, refs, fonts), styles["abstract_body"])
                    )
                i += 1
            abs_tbl = Table([[abs_flow]], colWidths=[page_w])
            abs_tbl.setStyle(
                TableStyle(
                    [
                        ("BACKGROUND", (0, 0), (-1, -1), TINT),
                        ("LINEBEFORE", (0, 0), (0, -1), 1.8, ACCENT),
                        ("LINEABOVE", (0, 0), (-1, 0), 0.4, RULE),
                        ("LINEBELOW", (0, -1), (-1, -1), 0.4, RULE),
                        ("TOPPADDING", (0, 0), (-1, -1), 8),
                        ("BOTTOMPADDING", (0, 0), (-1, -1), 5),
                        ("LEFTPADDING", (0, 0), (-1, -1), 11),
                        ("RIGHTPADDING", (0, 0), (-1, -1), 11),
                    ]
                )
            )
            story.append(abs_tbl)
            story.append(Spacer(1, 8))
            continue

        # Skip web-only companion links bar directly under Graphical Abstract
        if line.startswith("*[Interactive antigen explorer]"):
            i += 1
            continue

        # <details> disclosure blocks
        if line.startswith("<details"):
            i += 1
            summary_text = ""
            while i < len(lines) and not lines[i].strip():
                i += 1
            if i < len(lines):
                m_sum = re.match(r"^<summary>(.*)</summary>$", lines[i].strip())
                if m_sum:
                    summary_text = html.unescape(m_sum.group(1).strip())
                    i += 1
            # Omit the 324-row raw SHA-256 download table from print; link to CSV instead
            if "files by evidence type" in summary_text.lower():
                while i < len(lines) and lines[i].strip() != "</details>":
                    i += 1
                if i < len(lines):
                    i += 1
                story.append(
                    Paragraph(
                        md_inline_to_rl(
                            "The complete 324-file versioned download inventory with exact URLs and SHA-256 checksums "
                            "is distributed in the machine-readable [sources.csv](antigen-whitepaper/sources.csv) table "
                            "and browsable interactively in the online edition.",
                            refs,
                            fonts,
                        ),
                        styles["footnote"],
                    )
                )
                continue
            if summary_text:
                story.append(Paragraph(md_inline_to_rl(summary_text, refs, fonts), styles["h4"]))
            continue

        # Major H2 section heading
        if line.startswith("## "):
            heading_text = line[3:].strip()
            i += 1
            if heading_text.lower() == "appendices":
                # Appendices start individually on fresh pages via Appendix A..F headings
                continue
            kicker = _kicker_for_heading(heading_text)
            if kicker and kicker.startswith("APPENDIX "):
                story.append(PageBreak())
            if kicker:
                story.append(Paragraph(escape_xml(kicker), styles["kicker"]))
            story.append(Paragraph(md_inline_to_rl(heading_text, refs, fonts), styles["h2"]))
            continue

        if line.startswith("### "):
            story.append(Paragraph(md_inline_to_rl(line[4:].strip(), refs, fonts), styles["h3"]))
            i += 1
            continue

        if line.startswith("#### "):
            story.append(Paragraph(md_inline_to_rl(line[5:].strip(), refs, fonts), styles["h4"]))
            i += 1
            continue

        # Fenced code block
        if line.startswith("```"):
            i += 1
            code_lines = []
            while i < len(lines) and not lines[i].strip().startswith("```"):
                code_lines.append(lines[i].rstrip("\n"))
                i += 1
            if i < len(lines):
                i += 1
            story.append(
                KeepTogether(
                    [
                        Spacer(1, 3),
                        build_code_box("\n".join(code_lines), styles, page_w),
                        Spacer(1, 6),
                    ]
                )
            )
            continue

        # Blockquote / GitHub alert callout
        if line.startswith(">"):
            q_paras: list[str] = []
            cur: list[str] = []
            while i < len(lines) and lines[i].strip().startswith(">"):
                content = lines[i].strip()[1:].strip()
                if not content:
                    if cur:
                        q_paras.append(" ".join(cur))
                        cur = []
                elif re.fullmatch(r"\[!(IMPORTANT|NOTE|TIP|WARNING|CAUTION)\]", content):
                    label = content[2:-1].title()
                    cur.append(f"**{label}:**")
                else:
                    cur.append(content)
                i += 1
            if cur:
                q_paras.append(" ".join(cur))
            if q_paras:
                story.append(
                    KeepTogether(
                        [
                            Spacer(1, 3),
                            build_callout_box(q_paras, styles, page_w, refs, fonts),
                            Spacer(1, 6),
                        ]
                    )
                )
            continue

        # Markdown table
        if line.startswith("|"):
            rows: list[list[str]] = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                raw = lines[i].strip().strip("|")
                cells = [c.strip() for c in raw.split("|")]
                if not all(set(c) <= {"-", ":", " "} for c in cells):
                    rows.append(cells)
                i += 1
            if rows:
                tbl = build_table(rows, styles, page_w, refs, fonts)
                if len(rows) <= 10:
                    if (
                        story
                        and isinstance(story[-1], Paragraph)
                        and story[-1].style.name in ("h2", "h3", "h4")
                    ):
                        hdr_el = story.pop()
                        story.append(KeepTogether([hdr_el, tbl]))
                    else:
                        story.append(KeepTogether([tbl]))
                else:
                    story.append(tbl)
            continue

        # Figure image + paired caption
        img_info = _extract_image_line(line)
        if img_info is not None:
            _alt, rel_path = img_info
            img_path = resolve_image_path(rel_path)
            with PILImage.open(img_path) as im:
                pw, ph = im.size
            is_ga = "graphical-abstract" in rel_path
            max_w = page_w
            max_h = 4.65 * inch if is_ga else (4.25 * inch if ph > pw * 0.85 else 3.55 * inch)
            scale = min(max_w / pw, max_h / ph)
            rl_img = RLImage(str(img_path), width=pw * scale, height=ph * scale)
            rl_img.hAlign = "CENTER"
            fig_block: list = [Spacer(1, 5), rl_img]
            i += 1
            j = i
            while j < len(lines) and not lines[j].strip():
                j += 1
            if j < len(lines) and _is_caption_line(lines[j].strip()):
                fig_block.append(
                    Paragraph(_format_caption(lines[j].strip(), refs, fonts), styles["caption"])
                )
                i = j + 1
            else:
                fig_block.append(Spacer(1, 6))
            # If the immediately preceding flowables are an H2 (+ optional kicker), keep them attached!
            if (
                len(story) >= 2
                and isinstance(story[-1], Paragraph)
                and story[-1].style.name == "h2"
                and isinstance(story[-2], Paragraph)
                and story[-2].style.name == "kicker"
            ):
                h2_el = story.pop()
                kick_el = story.pop()
                story.append(KeepTogether([kick_el, h2_el, *fig_block]))
            elif (
                story
                and isinstance(story[-1], Paragraph)
                and story[-1].style.name in ("h2", "h3", "h4")
            ):
                hdr_el = story.pop()
                story.append(KeepTogether([hdr_el, *fig_block]))
            else:
                story.append(KeepTogether(fig_block))
            continue

        # Standalone caption line
        if _is_caption_line(line):
            story.append(Paragraph(_format_caption(line, refs, fonts), styles["caption"]))
            i += 1
            continue

        # Bullet list item (- or *)
        m_bul = re.match(r"^[-*]\s+(.*)$", line)
        if m_bul:
            item_text = m_bul.group(1).strip()
            i += 1
            # Continuation lines indented with spaces
            while (
                i < len(lines)
                and lines[i].startswith("  ")
                and not re.match(r"^\s*[-*]\s+", lines[i])
            ):
                item_text += " " + lines[i].strip()
                i += 1
            story.append(
                Paragraph(f"•  {md_inline_to_rl(item_text, refs, fonts)}", styles["list_item"])
            )
            continue

        # Numbered list item (1. 2. ...)
        m_num = re.match(r"^(\d+\.)\s+(.*)$", line)
        if m_num:
            num_lbl, item_text = m_num.group(1), m_num.group(2).strip()
            i += 1
            while (
                i < len(lines)
                and lines[i].startswith("   ")
                and not re.match(r"^\s*[-*]\s+", lines[i])
            ):
                item_text += " " + lines[i].strip()
                i += 1
            story.append(
                Paragraph(
                    f'<font face="{fonts["sans_bold"]}">{num_lbl}</font>  {md_inline_to_rl(item_text, refs, fonts)}',
                    styles["list_item"],
                )
            )
            continue

        # Italic note / table footnote
        if line.startswith("*") and line.endswith("*") and not line.startswith("**"):
            story.append(Paragraph(md_inline_to_rl(line[1:-1], refs, fonts), styles["footnote"]))
            i += 1
            continue

        # Regular paragraph
        story.append(Paragraph(md_inline_to_rl(line, refs, fonts), styles["body"]))
        i += 1

    out_pdf.parent.mkdir(parents=True, exist_ok=True)
    doc = SimpleDocTemplate(
        str(out_pdf),
        pagesize=letter,
        leftMargin=margin,
        rightMargin=margin,
        topMargin=0.84 * inch,
        bottomMargin=0.78 * inch,
        title="Cancer-selective and cancer–testis antigens in OncoRef",
        author="OncoRef",
        subject="Quantitative multi-assay definition, adult normal-tissue safety screening, and cross-species classification across human, dog, and mouse",
    )
    doc.build(
        story,
        onFirstPage=draw_first_page,
        onLaterPages=partial(draw_later_pages, report_date=report_date),
    )
    return out_pdf


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=WP_MD)
    parser.add_argument("--output", type=Path, default=OUT_PDF)
    args = parser.parse_args()
    out = build_pdf(args.input, args.output)
    print(f"Wrote {out} ({out.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
