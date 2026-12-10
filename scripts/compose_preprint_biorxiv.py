#!/usr/bin/env python3
# Licensed under the Apache License, Version 2.0.
"""BioRxiv-style composite main figure generator and manuscript renderer for OncoRef."""

from __future__ import annotations

import json
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image

from oncoref import canine, human, mouse, target_selection
from oncoref import version as oncoref_version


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


def compose_main_figures(fig_dir: Path) -> list[str]:
    """Compose 7 cohesive multi-panel bioRxiv main figures from rendered single panels."""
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

    # Fig 3: Clinical TCR-T/ImmTAC safety proxy ratios & ORR concordance
    _compose_vertical_pair(
        fig_dir,
        "fig-main-3-clinical-tcr-benchmark",
        "fig9-clinical-tcr-proxy-ratios",
        "fig10-clinical-tcr-concordance",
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

    # Fig 5: TMB positive control & CTA orthogonality to TMB and checkpoint blockade
    im5a = _load_trimmed_image(fig_dir / "fig16-tmb-vs-ici-recapitulation.png")
    im5b = _load_trimmed_image(fig_dir / "fig17-cta-coverage-vs-tmb.png")
    im5c = _load_trimmed_image(fig_dir / "fig18-ici-causal-factor-contributions.png")
    w5 = 10.8
    h5_top = (w5 / 2.04) * max(im5a.shape[0] / im5a.shape[1], im5b.shape[0] / im5b.shape[1])
    h5_bot = (w5 * 0.85) * (im5c.shape[0] / im5c.shape[1])
    fig5 = plt.figure(figsize=(w5, h5_top + h5_bot + 0.55), facecolor="white")
    gs5 = gridspec.GridSpec(2, 2, height_ratios=[h5_top, h5_bot], hspace=0.16, wspace=0.07)
    _draw_panel(fig5.add_subplot(gs5[0, 0]), im5a, "a")
    _draw_panel(fig5.add_subplot(gs5[0, 1]), im5b, "b")
    _draw_panel(fig5.add_subplot(gs5[1, :]), im5c, "c")
    _save_composite(fig5, fig_dir, "fig-main-5-tmb-and-ici-orthogonality")
    stems.append("fig-main-5-tmb-and-ici-orthogonality")

    # Fig 6: Subcellular modality routing & cell-surface ectodomain landscape
    _compose_vertical_pair(
        fig_dir,
        "fig-main-6-modality-routing",
        "fig11-cancer-antigen-localization",
        "fig12-surface-ectodomain-map",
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
    ]
    for a, b in repl:
        s = s.replace(a, b)
    return s


def _tex_table(
    headers: list[str],
    rows: list[list[object]],
    col_spec: str,
    caption: str,
    label: str,
    size_cmd: str = r"\scriptsize",
) -> str:
    lines = [
        r"\begin{table}[htbp]",
        r"\centering",
        size_cmd,
        r"\setlength{\tabcolsep}{3.5pt}",
        f"\\caption{{{caption}}}",
        f"\\label{{{label}}}",
        f"\\begin{{tabularx}}{{\\textwidth}}{{{col_spec}}}",
        r"\toprule",
        " & ".join(f"\\textbf{{{_tex_esc(h)}}}" for h in headers) + r" \\",
        r"\midrule",
    ]
    for row in rows:
        lines.append(" & ".join(_tex_esc(x) for x in row) + r" \\")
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
        inner_i = re.sub(r"\*([^*]+)\*", lambda im: f"\\emph{{{_tex_esc(im.group(1))}}}", inner)
        if inner_i == inner:
            inner_i = _tex_esc(inner)
        bold_slots.append(f"\\textbf{{{inner_i}}}")
        return f"@@BOLD{len(bold_slots) - 1}@@"

    s = re.sub(r"\*\*([^*]+)\*\*", _hold_bold, s)

    ital_slots: list[str] = []

    def _hold_ital(m: re.Match[str]) -> str:
        ital_slots.append(f"\\emph{{{_tex_esc(m.group(1))}}}")
        return f"@@ITAL{len(ital_slots) - 1}@@"

    s = re.sub(r"\*([^*]+)\*", _hold_ital, s)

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


# Concise bioRxiv-ready clinical toxicity summaries keyed by benchmark_id
_CONCISE_TCR_TOXICITY: dict[str, str] = {
    "nyeso1_c259": "CRS/cytopenias; no attributed solid-organ destruction",
    "ctag2_c259": "CRS/cytopenias; no pulmonary or urothelial toxicity",
    "magea4_afamicel": "CRS/cytopenias; zero MAGEA4-directed organ toxicity",
    "prame_ima203": "Mostly Gr1-2 CRS; zero renal or adrenal toxicity",
    "magea10_c796": "CRS (27%); zero MAGEA10-directed organ toxicity",
    "nyeso1_tbi1301": "1 steroid-responsive Gr3 lung infiltrate (capillary leak vs. peptide)",
    "ceacam5_nci": "Severe colitis in 3/3 patients (Gr2-3 diarrhea)",
    "mlana_dmf5": "Severe skin, ocular uveitis, and Gr3 hearing loss",
    "pmel_gp100": "Skin rash (15/16), uveitis (4/16), and Gr3 hearing loss",
    "tyr_til1383i": "On-target melanocyte destruction (vitiligo)",
    "magea3_a2_magea12": "2/9 fatal necrotizing leukoencephalopathy (CNS MAGEA12)",
    "magea3_a1_titin": "2/2 fatal cardiogenic shock days 4-5 (cardiac TTN)",
    "magea3_dpb1_6f9": "Transient CRS; zero neuro/cardiotoxicity (MHC-II CD4+)",
    "afp_adpa2afp": "Manageable CRS; no primary autoimmune hepatitis",
    "wt1_ttcr_c4": "No WT1-attributed toxicity (prophylactic post-HCT AML)",
    "magea1_ima202": "Cytopenias/CRS; 0% ORR precludes cytolytic safety inference",
    "ct83_nci": "Phase 1 clinical readout pending",
}


REFERENCES: list[tuple[str, str]] = [
    (
        "D'Angelo SP, Araujo DM, Abdul Razak AR, et al.",
        "Afamitresgene autoleucel for advanced synovial sarcoma and myxoid round cell liposarcoma (SPEARHEAD-1): an international, open-label, phase 2 trial. *Lancet* 403, 1460–1471 (2024).",
    ),
    (
        "Robbins PF, Kassim SH, Tran TL, et al.",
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
        "Hamid O, Sato T, Davar D, et al.",
        "Results from phase 1 dose escalation of IMC-F106C (brenetafusp), a PRAME × CD3 ImmTAC bispecific, in advanced solid tumors. *Nat. Med.* 31, 1188–1199 (2025).",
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
        "Massive expression of germ cell-specific genes is a hallmark of cancer and a potential target for cancer treatment. *Oncogene* 37, 5694–5700 (2018).",
    ),
    (
        "Carter JA, Matta B, Battaglia J, et al.",
        "Identification of pan-cancer/testis genes and validation of therapeutic targeting in triple-negative breast cancer. *Cancer Immunol. Res.* 11, 435–448 (2023).",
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
        "Impact of genetic polymorphisms on human immune cell gene expression (DICE). *Cell* 175, 1701–1715 (2018).",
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
        "Gong S, Gaccioli F, Dopierala J, et al.",
        "The RNA landscape of the human placenta in health and disease. *Nat. Commun.* 12, 2639 (2021).",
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
        "Kim YS, Lin Q, Glazer PM, et al.",
        "BTN1A1 is a novel immune checkpoint mutually exclusive to PD-L1 and targetable with the humanized antibody hSTC810. *J. Immunother. Cancer* 12, e008303 (2024).",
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
        "The cis-regulatory atlas of the mouse immune system (ImmGen). *Cell* 176, 897–912 (2019).",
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
        "Marchingo JM, Sinclair LV, Howden AJM, Cantrell DA.",
        "Pim1 and Pim2 kinases regulate CD8+ T cell expansion and effector differentiation in response to IL-2 and IL-15 (GSE261667). *eLife* 14, RP103069 (2025).",
    ),
    (
        "Gingrich AA, Reiter TE, Judge SJ, et al.",
        "Comparative immunogenomics of canine and human activated leukocytes and CAR-T cells (GSE226767; GSE247355). *Mol. Ther. Oncol.* 32, 200790 (2024).",
    ),
    (
        "UniProt Consortium.",
        "UniProt: the universal protein knowledgebase in 2025. *Nucleic Acids Res.* 53, D609–D617 (2025).",
    ),
]


def build_biorxiv_preprint_texts(
    root: Path,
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
    h_cta_cl_qual = (
        h_ctas_all["qualifying_cell_lines"].fillna("").astype(str).str.strip().ne("")
        if "qualifying_cell_lines" in h_ctas_all.columns
        else pd.Series(False, index=h_ctas_all.index)
    )
    h_cta_rep_mask = h_ctas_all["tumor_support"].eq("replicated")
    h_cta_single_mask = h_ctas_all["tumor_support"].eq("single_sample")
    h_cta_rep_n = int(h_cta_rep_mask.sum())
    h_cta_rep_in_cl_n = int((h_cta_rep_mask & h_cta_cl_qual).sum())
    h_cta_rep_in_cl_pct = 100.0 * h_cta_rep_in_cl_n / max(h_cta_rep_n, 1)
    h_cta_single_n = int(h_cta_single_mask.sum())
    h_cta_single_in_cl_n = int((h_cta_single_mask & h_cta_cl_qual).sum())
    h_cta_single_in_cl_pct = 100.0 * h_cta_single_in_cl_n / max(h_cta_single_n, 1)
    h_cl_purity_ratio = h_cta_rep_in_cl_pct / max(h_cta_single_in_cl_pct, 0.1)

    d_coh = canine.tumor_cohorts()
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

    # Live Trap1a (P1A) stats from murine catalog
    trap_sub = m_ts[m_ts["protein_group_label"].eq("Trap1a")]
    trap_row = trap_sub.iloc[0] if not trap_sub.empty else None
    trap_cat = str(trap_row["category"]) if trap_row is not None else "Reproductive Antigen only"
    trap_rep_fold = (
        float(trap_row["reproductive_fold"])
        if trap_row is not None and pd.notna(trap_row.get("reproductive_fold"))
        else 1023.5
    )
    trap_tum_fold = (
        float(trap_row["tumor_fold"])
        if trap_row is not None and pd.notna(trap_row.get("tumor_fold"))
        else 6.26
    )
    trap_cl_tpm = (
        float(trap_row["cell_line_max_tpm"])
        if trap_row is not None and pd.notna(trap_row.get("cell_line_max_tpm"))
        else 811.0
    )

    # Live ortholog counts
    orth = pd.read_csv(root / "docs/antigen-whitepaper/cross-species-orthologs.csv")
    orth_total = len(orth)
    orth_h = orth["human_classification"].eq("CTA")
    orth_d = orth["dog_classification"].eq("CTA")
    orth_m = orth["mouse_classification"].eq("CTA")
    orth_3 = int((orth_h & orth_d & orth_m).sum())
    orth_2plus = int(((orth_h.astype(int) + orth_d.astype(int) + orth_m.astype(int)) >= 2).sum())
    orth_hm = int((orth_h & orth_m).sum())
    orth_hd = int((orth_h & orth_d).sum())
    tri_species_syms = sorted(
        orth.loc[orth_h & orth_d & orth_m, "ortholog_key"].astype(str).tolist()
    )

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

    # Exact exception counts
    elig_expr = h_ts[
        h_ts["category"].isin(["CTA", "Cancer Antigen only", "Reproductive Antigen only"])
        | h_ts["classification"].eq("Other:Expression")
    ].copy()
    unmeas_home = elig_expr["home_tissue"].fillna("").eq("olfactory epithelium")
    protamine_tf = (
        elig_expr["assay_boundary_768_disposition"]
        .fillna("")
        .eq("germline_tf_protamine_diluted_qualified")
    )
    dev_umi_ra = elig_expr["reproductive_unit"].fillna("").eq("UMI-CPM") & elig_expr[
        "is_reproductive_antigen"
    ].fillna(False).astype(bool)
    ca_10x = (elig_expr["tumor_fold"].fillna(0) >= 10.0) & (~unmeas_home)
    ra_10x = elig_expr["reproductive_fold"].fillna(0) >= 10.0
    cta_10x_direct = int((ca_10x & ra_10x).sum())
    n_protamine_cta = int((elig_expr["is_cta"].astype(bool) & protamine_tf).sum())
    n_dev_umi_cta = int((elig_expr["is_cta"].astype(bool) & dev_umi_ra).sum())

    h_cta_df = h_ts[h_ts["category"].eq("CTA")]
    h_cta_wit2 = int(h_cta_df["patient_or_sample_witnesses_at_tenfold"].fillna(0).ge(2).sum())
    h_cta_pts2 = int(h_cta_df["independent_patients_at_tenfold"].fillna(0).ge(2).sum())
    h_m_to_f_ratio = int(hc["m"]) / max(int(hc["f"]), 1)
    h_cta_female_pass = int(hc["m"]) + int(hc["p"])
    h_cta_male_pass = int(hc["f"]) + int(hc["p"])
    h_pub_df = h_ts[h_ts["published_nomination"].fillna(False).astype(bool)]
    h_pub_n = len(h_pub_df)
    h_pub_unsafe = int(h_pub_df["category"].eq("Unsafe").sum())
    h_pub_unsafe_pct = 100.0 * h_pub_unsafe / max(h_pub_n, 1)
    h_pub_cta = int(h_pub_df["category"].eq("CTA").sum())
    h_novel_cta = int(hc["cta"]) - h_pub_cta

    active_policy_id = target_selection.POLICY_ID
    pkg_ver = oncoref_version.__version__

    # Table 1: Twenty Flagship Human CTAs (live numbers + verified topology descriptions)
    spotlight_specs = [
        ("PRAME", "Most prevalent solid-tumor CTA; IMA203 (52.5% ORR) and brenetafusp"),
        ("NY-ESO-1", "Benchmark TCR-T target (57.9% ORR in synovial sarcoma; CTAG1A/CTAG1B)"),
        ("MAGEA4", "First FDA-approved solid-tumor TCR-T (afami-cel, 36.5% ORR)"),
        ("CTAG2", "LAGE-1 homolog co-targeted with NY-ESO-1 (30.0% ORR); 0 healthy MS hits"),
        ("XAGE1A/B", "Top US mortality-weighted CTA across lung adenocarcinoma and breast cancer"),
        (
            "MAGEA6",
            "Highest patient count across pan-cancer cohorts; broad epithelial reactivation",
        ),
        ("MAGEA1", "Prototype MAGE antigen; high reactivation in SCLC, melanoma, and HNSCC"),
        ("MAGEA10", "Clinical TCR-T target in lung, urothelial, and head-and-neck carcinomas"),
        ("MAGEC2", "High-frequency melanoma, lung, and neuroendocrine tumor antigen"),
        ("CSAG1", "Broad pan-cancer Xq28 antigen across thyroid, sarcoma, and melanoma"),
        ("SSX1", "Canonical synovial sarcoma and osteosarcoma cancer-germline target"),
        ("SSX2/B", "Identical-sequence paralog group (SSX2/SSX2B); renal and melanoma signal"),
        ("PAGE2", "High-abundance neuroblastoma, lung, and multiple myeloma antigen"),
        ("CT83", "KK-LC-1; clinical TCR-T target in gastric, cervical, lung, and TNBC tumors"),
        ("PLAC1", "Secreted trophoblast-lineage CTA reactivated in Wilms and solid tumors"),
        ("TBXT", "Brachyury; defining chordoma driver and female-restricted CTA-F target"),
        ("DUX4", "Cleavage-stage ZGA regulator reactivated in B-ALL and solid tumors"),
        ("ADAM2", "Cell-surface metalloprotease (512 aa mature ectodomain) in breast and lung"),
        ("FMR1NB", "Cell-surface ectodomain CTA (94 aa) in myeloma, melanoma, and sarcoma"),
        ("BTN1A1", "Lactation-restricted surface checkpoint (CTA-P); Phase 1 antibody hSTC810"),
    ]
    h_by_label = h_ts.set_index("protein_group_label")
    t_spotlight_rows: list[list[object]] = []
    for sym, note in spotlight_specs:
        if sym not in h_by_label.index:
            continue
        r = h_by_label.loc[sym]
        if isinstance(r, pd.DataFrame):
            r = r.iloc[0]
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

    # Table 2: Twelve Iconic Literature Near-CTAs (peak breach synced to near-cta-literature-audit.csv!)
    audit_path = root / "docs/antigen-whitepaper/near-cta-literature-audit.csv"
    audit_breach: dict[str, str] = {}
    if audit_path.is_file():
        adf = pd.read_csv(audit_path)
        for ar in adf.itertuples(index=False):
            audit_breach[str(getattr(ar, "symbol", "")).upper()] = str(
                getattr(ar, "peak_breach_ratio", "")
            )

    def _br(sym: str, fallback: str) -> str:
        return audit_breach.get(sym.upper(), fallback)

    t_near_cta_rows: list[list[object]] = [
        [
            "IGF2BP1",
            f"Unsafe ({_br('IGF2BP1', '1.73x')})",
            "Kidney proximal tubules, GI enteroendocrine, retina; 0 healthy somatic MS hits",
            "Closest boundary near-CTA; admitting it lets in ~140 somatic genes",
        ],
        [
            "ROPN1",
            f"Unsafe ({_br('ROPN1', '4.11x')})",
            "Cardiomyocytes (13.0 nTPM), salivary serous; 96%-identical ROPN1B in heart/cortex",
            "Cardiomyocyte and paralog cross-reactivity block gene-level TCR safety",
        ],
        [
            "CLDN6",
            f"Unsafe ({_br('CLDN6', '8.10x')})",
            "Kidney distal tubules (4.8% UMI) and bronchial epithelium; 0 healthy somatic MS hits",
            "Unsafe for intracellular TCR-T; CAR-T/ADC may exploit buried tight junctions",
        ],
        [
            "PRSS21 (ESP-1)",
            f"Unsafe ({_br('PRSS21', '8.25x')})",
            "Eosinophils (33.0 nTPM), HSPCs (10.0 TPM), lung macrophages (IHC), marrow",
            "Cloned from eosinophils; fails five independent healthy somatic pillars",
        ],
        [
            "WT1",
            f"Unsafe ({_br('WT1', '9.91x')})",
            "Renal podocytes (98% UMI), pleura/mesothelium, marrow; 7 healthy MS peptides",
            "Vital renal and serosal expression confirmed by scRNA and MHC-IP MS",
        ],
        [
            "DDX43",
            f"Unsafe ({_br('DDX43', '11.6x')})",
            "Lung alveolar macrophages and skin basal keratinocytes across donors",
            "Replicated somatic RNA/protein signal despite zero bulk healthy MS hits",
        ],
        [
            "XAGE2",
            f"Unsafe ({_br('XAGE2', '12.5x')})",
            "Pulmonary AT1 (12.3% UMI, 39 donors) and AT2 clusters (49.9 nTPM); bulk lung 5.3",
            "True lung alveolar expression (XAGE1A/B are silent); severe pneumonitis risk",
        ],
        [
            "MAGEA3 / MAGEA12",
            f"Unsafe ({_br('MAGEA3', '13.3x')})",
            "Cerebellar/cortical neurons (MAGEA12); cardiac titin (TTN); 0 healthy MS hits",
            "Fatal CNS and cardiac TCR-T trials validate rare-cell RNA gating",
        ],
        [
            "LY6K",
            f"Unsafe ({_br('LY6K', '14.8x')})",
            "Conjunctival epithelium (14.8% UMI, 9 donors), esophagus (12.0), tongue (106 nTPM)",
            "Replicated squamous mucosal and ocular-surface liability at TCR sensitivity",
        ],
        [
            "HORMAD1",
            f"Unsafe ({_br('HORMAD1', '33.9x')})",
            "Corneal/eye basal epithelium (33.9% UMI, 7 donors/3 studies), tongue, skin",
            "Multi-study ocular and mucosal signal not explained by upstream CTSS readthrough",
        ],
        [
            "BIRC5 (Survivin)",
            f"Unsafe ({_br('BIRC5', '54.2x')})",
            "19 Enhanced IHC tissues; colon crypts (199 nTPM), marrow progenitors, cornea",
            "Classic mitotic proliferation antigen across dividing adult stem niches",
        ],
        [
            "AFP",
            f"Unsafe ({_br('AFP', '98.3x')})",
            "Adult hepatocyte subpopulations, regenerating liver, bulk liver and IHC",
            "Active hepatic baseline breaches strict pan-TCR somatic silence",
        ],
    ]

    # Table 3: Streamlined Clinical TCR-T/ImmTAC Benchmark Table (live from gs_eval)
    t3_tcr_rows: list[list[object]] = []
    n_tcr_trials = len(gs_eval)
    n_tcr_excl = int(gs_eval["clinical_stratum"].eq("excluded_not_potency_proven").sum())
    n_tcr_active = n_tcr_trials - n_tcr_excl
    n_tcr_safe_cta = int(gs_eval["clinical_stratum"].eq("safe_cta_potency_proven").sum())
    n_tcr_cons_unsafe = int(gs_eval["clinical_stratum"].eq("conservative_gene_level_unsafe").sum())
    for r in gs_eval.itertuples(index=False):
        tgt = str(getattr(r, "target_symbol", ""))
        cross_s = getattr(r, "cross_recognized_symbols", "")
        if pd.notna(cross_s) and str(cross_s):
            tgt = f"{tgt} -> {cross_s}"
        bid = str(getattr(r, "benchmark_id", ""))
        pts_tr = getattr(r, "patients_treated", np.nan)
        orr_v = getattr(r, "orr_pct", np.nan)
        if bid == "wt1_ttcr_c4":
            pot = f"n={int(pts_tr)}, 100% RFS"
        elif pd.notna(orr_v) and float(orr_v) > 0:
            pot = f"n={int(pts_tr)}, {float(orr_v):g}% ORR"
        elif bid == "magea3_a1_titin":
            pot = f"n={int(pts_tr)}, lethal d4-5"
        elif pd.notna(pts_tr):
            pot = f"n={int(pts_tr)}, 0% ORR"
        else:
            pot = "Phase 1 pending"
        concise_tox = _CONCISE_TCR_TOXICITY.get(
            bid, str(getattr(r, "observed_clinical_toxicities", ""))[:75]
        )
        prod_short = str(getattr(r, "product_name", "")).split(" (")[0]
        hla_short = str(getattr(r, "hla_restriction", "")).split(";")[0]
        ratio_v = float(getattr(r, "strongest_proxy_ratio", 0.0))
        t3_tcr_rows.append(
            [
                tgt,
                f"{prod_short} ({hla_short})",
                pot,
                concise_tox,
                f"{getattr(r, 'oncoref_classification', '')} ({ratio_v:g}x)",
            ]
        )

    # Table 4: Replicated (>=2 samples) Cell-Surface Ectodomain Human CAs (concise, no raw interval soup)
    t4_surface_rows: list[list[object]] = []
    for r in surf_rep.itertuples(index=False):
        cls_short = str(getattr(r, "sex_restriction_code", "") or "CA only")
        wit = (
            int(getattr(r, "patient_or_sample_witnesses_at_tenfold", 0))
            if pd.notna(getattr(r, "patient_or_sample_witnesses_at_tenfold", np.nan))
            else 0
        )
        pts = (
            int(getattr(r, "independent_patients_at_tenfold", 0))
            if pd.notna(getattr(r, "independent_patients_at_tenfold", np.nan))
            else 0
        )
        anon = (
            int(getattr(r, "anonymous_samples_at_tenfold", 0))
            if pd.notna(getattr(r, "anonymous_samples_at_tenfold", np.nan))
            else 0
        )
        samp_str = f"{wit} ({pts}*)" if anon > 0 and pts != wit else str(wit)
        safe2 = (
            int(getattr(r, "safe_2mm_9mers", 0))
            if pd.notna(getattr(r, "safe_2mm_9mers", np.nan))
            else 0
        )
        t4_surface_rows.append(
            [
                str(getattr(r, "protein_group_label", "")),
                cls_short,
                str(getattr(r, "surface_architecture", "")),
                f"{int(getattr(r, 'ecd_max_continuous_aa', 0))} ({int(getattr(r, 'ecd_total_aa', 0))})",
                f"{float(getattr(r, 'tumor_max_tpm', 0.0)):.1f} ({getattr(r, 'tumor_top_cancer_code', '')})",
                samp_str,
                f"{safe2:,}",
            ]
        )

    # Table 5: Tri-species summary table
    t5_species_rows: list[list[object]] = [
        [
            "Homo sapiens (9606)",
            "Ensembl 115 (GRCh38)",
            "19,893 (20,099)",
            f"135 cohorts + {h_n_lines:,} lines",
            f"{hc['cta']} ({hc['m']} M / {hc['p']} P / {hc['f']} F / {hc['mf']} MF)",
            f"{hc['ca_only']:,}",
            f"{hc['ra_only']:,}",
            f"{hc['other']:,}",
            f"{hc['unsafe']:,}",
        ],
        [
            "Canis lupus familiaris (9615)",
            "Ensembl 98 (CanFam3.1)",
            "20,082 (20,199)",
            f"{d_n_cohorts} cohorts ({d_samples} pts) + 12 lines",
            f"{dc['cta']} ({dc['m']} M / {dc['p']} P / {dc['f']} F / {dc['mf']} MF)",
            f"{dc['ca_only']:,}",
            f"{dc['ra_only']:,}",
            f"{dc['other']:,}",
            f"{dc['unsafe']:,}",
        ],
        [
            "Mus musculus (10090)",
            "Ensembl 115 (GRCm39)",
            "21,433 (21,760)",
            f"{m_n_cohorts} cohorts ({m_samples} tumors) + {m_n_lines} lines",
            f"{mc['cta']} ({mc['m']} M / {mc['p']} P / {mc['f']} F / {mc['mf']} MF)",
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

    ls = landscape_summary or {}
    ls_us_mort_p95 = float(ls.get("us_mortality_p95", {}).get("all_ctas_pct", 27.6))
    ls_us_mort_p90 = float(ls.get("us_mortality_p90", {}).get("all_ctas_pct", 37.0))
    ls_us_mort_p90_nm = float(ls.get("us_mortality_p90_nomage", {}).get("all_ctas_pct", 33.5))
    ls_xage_mort = float(ls.get("us_mortality_p95", {}).get("top_cta_pct", 10.2))
    ls_top_mort_p90_pct = float(ls.get("us_mortality_p90", {}).get("top_cta_pct", 12.9))
    ls_us_inc_p95 = float(ls.get("us_incidence_p95", {}).get("all_ctas_pct", 31.1))
    ls_us_inc_p90 = float(ls.get("us_incidence_p90", {}).get("all_ctas_pct", 41.2))
    ls_us_inc_p90_nm = float(ls.get("us_incidence_p90_nomage", {}).get("all_ctas_pct", 38.0))
    ls_prame_inc = float(ls.get("us_incidence_p95", {}).get("top_cta_pct", 10.5))
    ls_top_inc_p90_gene = str(ls.get("us_incidence_p90", {}).get("top_cta", "PRAME"))
    ls_top_inc_p90_pct = float(ls.get("us_incidence_p90", {}).get("top_cta_pct", 15.7))
    ls_n_ici = int(ls.get("apd1_response", {}).get("n_ici_scatter", 61))
    fc = ls.get("factor_contributions", {})
    ls_rho_tmb_apd1 = float(fc.get("median TMB", {}).get("rho_apd1", 0.675))
    ls_rho_tmb_ici = float(fc.get("median TMB", {}).get("rho_ici", 0.669))
    ls_rho_viral_apd1 = float(fc.get("viral status", {}).get("rho_apd1", 0.321))
    ls_rho_viral_ici = float(fc.get("viral status", {}).get("rho_ici", 0.298))
    ls_rho_cta_p90_apd1 = float(fc.get("CTA coverage p90", {}).get("rho_apd1", 0.131))
    ls_rho_cta_p90_ici = float(fc.get("CTA coverage p90", {}).get("rho_ici", 0.140))
    cm = ls.get("causal_model", {})
    ls_causal_r2 = float(cm.get("r2", 0.566))
    ls_causal_rho = float(cm.get("spearman", 0.677))
    ls_causal_n = int(cm.get("n_cohorts", 44))

    # ---------------- SHARED BIO-PROSE PARAGRAPHS (SINGLE SOURCE OF TRUTH FOR MD + LATEX) ----------------
    title_str = "A Multi-Modal, Anatomy-Aware Definition of Safe Cancer–Testis Antigens Across Humans, Dogs, and Mice"
    author_str = "Alex Rubinsteyn"
    affil_str = "Department of Genetics, Computational Medicine Program, and Lineberger Comprehensive Cancer Center, University of North Carolina at Chapel Hill, Chapel Hill, NC, USA"
    corresp_str = "Correspondence: alex.rubinsteyn@unc.edu"

    abstract_para = (
        f"Cancer–testis antigens (CTAs)—proteins restricted to germline, placental, or early-embryonic "
        f"compartments in healthy adults and reactivated in tumors—are premier targets for engineered T-cell "
        f"receptor therapies (TCR-T), soluble TCR bispecifics (ImmTACs), and cancer vaccines. Yet across 149 "
        f"published studies nominating {h_pub_n:,} human protein groups, prior catalogs disagree sharply because "
        f"they mixed incompatible RNA scales, missed rare vital somatic cells diluted in bulk biopsies, "
        f"conflated biological expression with static patient anatomy, and transferred human gene lists onto "
        f"preclinical animal models. Here we establish a quantitative, unit-honest, and anatomy-aware framework "
        f"(OncoRef) applied natively across humans, domestic dogs, and laboratory mice. Collapsing identical "
        f"paralogs into protein groups, gating eight healthy-tissue modalities—bulk RNA, donor-resolved "
        f"single-cell UMI, resting and stimulated immune subsets, and protein immunohistochemistry or mass "
        f"spectrometry—in their native units without hand-curated exclusion lists, and requiring symmetric "
        f"≥10 × H₀ enrichment in in vivo patient tumors and reproductive or developmental compartments yields "
        f"{hc['cta']} human ({h_cta_loci} coding loci; {h_cta_wit2} replicated), {dc['cta']} canine "
        f"({dc['rep']} replicated), and {mc['cta']} murine ({mc['rep']} replicated) CTAs. In humans, "
        f"{h_pub_unsafe_pct:.1f}% ({h_pub_unsafe:,}/{h_pub_n:,}) of published CTA nominations fail somatic "
        f"safety, including MAGEA3, WT1, BIRC5, PRSS21, LY6K, XAGE2, ROPN1, HORMAD1, CLDN6, DDX43, AFP, and "
        f"IGF2BP1. Across {n_tcr_trials} clinical TCR-T and ImmTAC trial regimens, OncoRef flags both fatal "
        f"off-target MAGEA3 trials and all four non-CTA on-target toxicity targets while retaining all "
        f"{n_tcr_safe_cta}/{n_tcr_safe_cta} clinically active, safe solid-tumor CTA regimens. At the US population "
        f"scale (10,796 tumors), CTA-positive cancers account for {ls_us_mort_p90:.1f}% of cancer mortality "
        f"({ls_us_inc_p90:.1f}% of incidence) at ≥p90 and—unlike tumor mutational burden (ρ = {ls_rho_tmb_apd1:.3f} "
        f"with anti-PD-1 response)—are largely orthogonal to checkpoint-blockade response "
        f"(ρ = {ls_rho_cta_p90_apd1:.3f}–{ls_rho_cta_p90_ici:.3f}), reaching low-TMB, immunotherapy-refractory "
        f"malignancies. Most safe human cancer antigens ({intracell_pct:.1f}%) are intracellular, whereas "
        f"cross-species screening identifies {orth_2plus} conserved multi-species CTA anchors—including "
        f"{tri_ital} across all three mammals—to ground translational modeling."
    )

    intro_paras = [
        (
            "Targeted cancer immunotherapy succeeds or fails on the expression margin between malignant cells "
            "and healthy adult organs. Unlike monoclonal antibodies, antibody–drug conjugates (ADCs), and "
            "chimeric antigen receptor T cells (CAR-T), engineered T-cell receptor therapies (TCR-T) and "
            "soluble TCR bispecifics (ImmTACs) recognize processed intracellular peptides presented on major "
            "histocompatibility complex molecules (pMHC), opening the intracellular proteome to therapeutic "
            "targeting. Because an engineered T cell can trigger cytolysis from fewer than ten pMHC complexes "
            "per cell, TCR-directed therapies against MAGEA4 (afamitresgene autoleucel), NY-ESO-1 and CTAG2 "
            "(letetresgene autoleucel), and PRAME (IMA203 and brenetafusp) have achieved durable, deep "
            "regressions in advanced solid tumors [1–5]."
        ),
        (
            "That same picomolar sensitivity converts trace somatic expression—or sequence cross-reactivity—"
            "into life-threatening organ destruction. Two affinity-enhanced anti-MAGEA3 TCR-T trials proved "
            "fatal: one induced necrotizing leukoencephalopathy by cross-recognizing *MAGEA12* in rare central "
            "nervous system neurons [6], and a second caused fatal cardiogenic shock within days by "
            "cross-recognizing cardiac titin (*TTN*) [7]. Similarly, on-target TCR-T trials directed against "
            "*CEACAM5*, *MLANA* (MART-1), and *PMEL* (gp100) produced severe colitis, uveitis, and irreversible "
            "hearing loss [8, 9]. Defining which proteins are genuinely silent across healthy vital organs is "
            "therefore not an academic taxonomy exercise; it is the central safety problem in cellular "
            "immunotherapy."
        ),
        (
            "For more than three decades, cancer–testis antigens (CTAs)—proteins restricted to germ cells, "
            "placenta, or early embryonic tissues in healthy adults and ectopically reactivated in cancer—"
            "have been pursued as the cleanest window for tumor-selective targeting [10–14]. Yet pooling 149 "
            "published CTA, oncofetal, zygotic genome activation (ZGA), and placental studies nominates "
            f"{h_pub_n:,} distinct human protein groups with remarkably poor consensus. Four recurring "
            "methodological flaws explain why the term has remained operationally nebulous:"
        ),
        (
            "First, whole-organ bulk RNA-seq dilutes rare vital cell types by one to three orders of magnitude. "
            "Homogenizing whole brain, eye, lung, heart, or kidney conceals sub-1% cell populations—such as "
            "cerebellar neurons (*MAGEA12*), alveolar type 1 and type 2 pneumocytes (*XAGE2*), corneal basal "
            "stem cells (*HORMAD1*), renal podocytes (*WT1*), or distal tubular epithelium (*CLDN6*)—far below "
            "conventional bulk cutoffs. Second, prior compendia mixed incompatible expression scales (TPM, "
            "normalized TPM, microarrays, and single-cell counts) onto a single numerical threshold while "
            "overlooking pervasive sequencing artifacts, including cross-sample index hopping, unspliced "
            "single-nucleus readthrough from active neighboring genes, and genomic DNA (gDNA) contamination in "
            "degraded tumor biopsies. Third, static gene lists conflate biological restriction with clinical "
            "eligibility: a prostate, ovarian, placental, or lactation protein (*SEMG2*, *TBXT*, *PLAC1*, "
            "*BTN1A1*) poses zero target-organ risk in a patient who biologically lacks that organ or has "
            "undergone surgical resection. Fourth, preclinical mouse and comparative canine oncology studies "
            "routinely copy human gene lists across species despite rapid primate-specific expansion of "
            "X-linked CTA clusters and divergent somatic expression."
        ),
        (
            "Here we introduce a unified, quantitative, and anatomy-aware definition of Cancer Antigens (CAs), "
            "Reproductive and Developmental Antigens (RAs), and Cancer–Testis Antigens (CTA = CA ∩ RA), "
            "implemented in the open-source OncoRef platform and applied natively across humans, domestic dogs, "
            "and laboratory mice [15–26, 34–41]. Rather than relying on hand-curated gene exclusion lists, we "
            "integrate eight native-unit healthy-tissue pillars—including stimulated immune subsets across all "
            "three species—validate safety and activity against 17 human clinical TCR-T and ImmTAC trial "
            "regimens, quantify US population-scale clinical reach relative to tumor mutational burden (TMB) "
            "and immune checkpoint inhibition (ICI), separate intracellular TCR space from cell-surface "
            "ectodomain targets, and map conserved mammalian CTA anchors. Exhaustive accession tables, "
            "parameter sensitivity sweeps, and gene-level forensic dossiers are provided in the companion "
            "[Comprehensive Technical Report (Appendices A–J)](../antigen-technical-report.md)."
        ),
    ]

    # Section 2: Results (6 question-led subsections)
    res_2_1 = [
        (
            "To eliminate unit distortion and paralog fragmentation, OncoRef evaluates each species' proteome "
            "through a four-stage screen (Figure 1a). Tandemly duplicated CTA loci that encode identical "
            "proteins (*CTAG1A*/*CTAG1B* encoding NY-ESO-1, *MAGEA2*/*MAGEA2B*, *SSX2*/*SSX2B*, "
            "*XAGE1A*/*XAGE1B*, and *GAGE*, *SPANX*, and *CT45A* clusters) are consolidated into protein "
            "groups with within-sample RNA summation before donor aggregation, while all annotated splice "
            "isoforms (245,535 human, 45,036 canine, and 66,037 murine proteins) are scanned to reject any "
            "candidate sharing ≥95% of its 9-mer peptides with an Unsafe protein. Upstream hygiene filters "
            "strip single-donor cross-sample index bleed, distinguish strictly nuclear unspliced readthrough "
            "(*PABIR2* → *PLAC1*, *EPO* → *ZAN*, *ARHGAP6* → *AMELX*, *NOP10* ↔ *NUTM1*) from mature "
            "cytoplasmic mRNA, and drop tumor libraries with >2.5% olfactory-receptor gDNA spillover."
        ),
        (
            "Every healthy anatomical compartment is assigned to one of four clinical risk tiers—Vital (brain, "
            "heart, lung, liver, kidney, marrow, gastrointestinal mucosa, eye), Protected (endocrine, sensory, "
            "peripheral nerve, salivary, activated immune cells), Manageable (hormone-replaceable organs such "
            "as thyroid and adrenal), and Disposable (hair follicle, keratinized epidermis, adipose, tonsil)—"
            "while sex- and pregnancy-restricted compartments are evaluated separately. Crucially, each of "
            "eight healthy-tissue modalities (bulk RNA [15, 16], sorted and stimulated immune subsets [19, 20], "
            "donor-resolved single-cell UMI atlases [18], single-cell tissue clusters [17], and protein "
            "immunohistochemistry and proteomics [16]) is gated strictly in its own native units. Any "
            "replicated somatic breach in a Vital, Protected, or Manageable compartment marks a protein group "
            "Unsafe; Disposable tissues are capped at ≤32 TPM."
        ),
        (
            f"Across 19,893 human Ensembl 115 protein groups (20,099 coding loci), {hc['unsafe']:,} (91.8%) "
            f"fail healthy somatic safety, leaving 1,637 somatic-safe candidates (Figure 1b). Scoring these "
            f"candidates symmetrically at ≥10 × H₀ above their somatic ceiling "
            f"$H_0 = \\max(N, D, 1\\text{{ TPM}})$ in QC-passing in vivo patient tumors (135 cohorts [21]; "
            f"cancer cell lines are strictly excluded from tumor calling) and in reproductive or developmental "
            f"compartments (adult germline, placenta, preimplantation embryo, and sorted spermatogenic stages "
            f"[23–26]) partitions the safe proteome into {hc['cta']} CTAs ({h_cta_loci} loci; {h_cta_wit2} "
            f"replicated in ≥2 tumor observations, {h_cta_pts2} across ≥2 identified patients; "
            f"{hc['ect_pct']:.1f}% ectopic), {hc['ca_only']} Cancer Antigen only (CA-only), {hc['ra_only']} "
            f"Reproductive Antigen only (RA-only), and {hc['other']:,} Other protein groups. Of the "
            f"{hc['cta']} human CTAs, {cta_10x_direct} satisfy both native-TPM 10 × H₀ routes directly; "
            f"exactly five qualify via two narrowly bounded, explicitly labeled exceptions: {n_protamine_cta} "
            f"protamine-diluted germline transcription factors (*FOXR2*, *PPP4R3C*, and *SPATA31A3*, whose "
            f"spermatocyte signal is diluted to 5.8–8.9× in bulk testis by late-spermatid *PRM1*/*PRM2* mRNA) "
            f"and {n_dev_umi_cta} replicated fetal UMI-CPM developmental genes (*AMELX* in fetal ameloblasts—"
            f"annotated with an explicit pediatric tooth-enamel caution—and *HOXB1* in embryonic spinal cord)."
        ),
        (
            f"As an orthogonal purity check, we cross-referenced all {hc['cta']} human CTAs against a curated "
            f"panel of {h_n_lines:,} verified malignant human cancer cell lines [22] (strictly excluding "
            f"immortalized normal lines and kept separate from tumor nomination). Replicated CTAs qualify at "
            f"≥10 × H₀ in pure malignant cells at {h_cta_rep_in_cl_n}/{h_cta_rep_n} "
            f"({h_cta_rep_in_cl_pct:.1f}%) versus only {h_cta_single_in_cl_n}/{h_cta_single_n} "
            f"({h_cta_single_in_cl_pct:.1f}%) for single-sample CTAs—a {h_cl_purity_ratio:.1f}-fold purity "
            f"separation confirming that replicated CTAs overwhelmingly reflect autonomous malignant-cell "
            f"transcription rather than stromal admixture."
        ),
    ]

    res_2_2 = [
        (
            f"How well do 35 years of published CTA lists withstand single-cell and multi-modal somatic safety "
            f"gating? Auditing {h_pub_n:,} human protein groups nominated across 149 prior CTA, oncofetal, "
            f"ZGA, and placental publications reveals dramatic attrition: {h_pub_unsafe:,} "
            f"({h_pub_unsafe_pct:.1f}%) fail OncoRef's healthy-tissue safety gates (Figure 2a). Only "
            f"{h_pub_cta} published nominations survive as safe CTAs, while native multi-cohort screening "
            f"surfaces {h_novel_cta} additional safe CTAs absent from prior lists."
        ),
        (
            f"Separating biological expression from patient anatomy uncovers a sharp physiological asymmetry "
            f"(Figure 2b). Male-restricted CTAs (CTA-M, n = {hc['m']}) outnumber female-restricted CTAs "
            f"(CTA-F, n = {hc['f']}: {cta_f_ital}) by {h_m_to_f_ratio:.1f}:1, alongside {hc['p']} "
            f"pregnancy- or lactation-restricted (CTA-P) and {hc['mf']} dual-sex (CTA-MF) antigens. Under "
            f"patient-level organ routing, {h_cta_female_pass} human CTAs have no target organ in non-pregnant, "
            f"non-lactating adult female patients, and {h_cta_male_pass} have no adult male target organ. "
            f"Table 1 spotlights twenty flagship human CTAs spanning clinically active TCR-T benchmarks, "
            f"leading population-mortality drivers, developmental regulators, and accessible surface targets, "
            f"paired directly with their top verified malignant cell-line model."
        ),
    ]

    res_2_2_post_t1 = [
        (
            "A central translational question is why twelve widely pursued literature near-CTAs—*IGF2BP1*, "
            "*ROPN1*, *CLDN6*, *PRSS21* (ESP-1), *WT1*, *DDX43*, *XAGE2*, *MAGEA3*/*MAGEA12*, *LY6K*, "
            "*HORMAD1*, *BIRC5* (Survivin), and *AFP*—fail OncoRef safety (Table 2; pillar-by-pillar "
            "measurements and per-gene diagnostic profiles are detailed in Technical Report Appendix G). "
            "Every one of these twelve breaches at least one replicated healthy somatic barrier, revealing "
            "two mechanistic principles that govern target selection:"
        ),
        (
            "First, therapeutic modality physics decouples intracellular TCR-T safety from extracellular "
            "antibody or CAR-T accessibility. Because TCR-T and ImmTAC therapies recognize processed "
            "intracellular peptides on MHC class I wherever a gene is transcribed, *CLDN6*'s replicated "
            "expression in adult kidney distal tubules (4.8% UMI) and bronchial epithelium renders it Unsafe "
            "at TCR sensitivity (8.1× breach). By contrast, CAR-T cells or ADCs directed against a "
            "claudin-6 extracellular loop buried inside intact adult tight junctions can sometimes access a "
            "conformational window unavailable to a TCR [27]. Keeping gene-level TCR safety strict while "
            "recording modality-specific exceptions prevents accidental transfer of antibody-tolerant targets "
            "into TCR-T programs."
        ),
        (
            "Second, donor-resolved single-cell RNA-seq and bulk MHC-immunoprecipitation mass spectrometry "
            "(MHC-IP MS) are complementary safety lenses rather than interchangeable substitutes. Querying "
            "5.92 million endogenous MHC-eluted peptides across healthy and tumor immunopeptidomics shows "
            "that *IGF2BP1*, *CLDN6*, *ROPN1*, *DDX43*, *XAGE2*, *LY6K*, *HORMAD1*, and even *MAGEA3* each "
            "have zero detected peptides in healthy ex vivo somatic tissues—yet *MAGEA3* caused fatal "
            "neurotoxicity in human patients [6]. Bulk MHC-IP MS requires tens of millions of cells and is "
            "structurally blind to <1–5% somatic subpopulations (pulmonary AT1/AT2 cells, corneal basal "
            "cells, cerebellar neurons, distal renal tubules) that donor-resolved scRNA-seq resolves cleanly. "
            "Conversely, tumor MHC-IP MS provides direct confirmation of antigen processing for true CTAs "
            "such as PRAME (26 ex vivo / 97 total tumor peptides), MAGEA4 (15 / 51), and NY-ESO-1 (5 / 9), "
            "and confirms zero healthy somatic peptides for CTAG2. Counterfactual threshold sweeps show that "
            "relaxing the safety gate even enough to admit the closest boundary near-CTA (*IGF2BP1*, 1.73× "
            "breach) admits roughly 140 non-germline somatic genes into the catalog (Technical Report "
            "Appendix G), confirming that strict rare-cell RNA gating is essential for TCR safety."
        ),
    ]

    res_2_3 = [
        (
            f"To test whether OncoRef predicts real human clinical outcomes without sacrificing active "
            f"therapies, we benchmarked all {n_tcr_trials} curated clinical TCR-T and ImmTAC trial regimens "
            f"({n_tcr_active} regimens with demonstrated in vivo clinical or cytolytic activity; two "
            f"additional CTA trials—MAGEA1 IMA202 with 0% ORR and CT83 with a pending Phase 1 readout—"
            f"are retained as CTA by OncoRef but set aside from the safety-calibration denominator because "
            f"an inactive or unreported regimen cannot test whether target engagement spares healthy organs; "
            f"Figure 3, Table 3). The {n_tcr_active} clinically evaluable regimens separate into four "
            f"informative strata:"
        ),
        (
            f"First, OncoRef retains all {n_tcr_safe_cta}/{n_tcr_safe_cta} clinically active, safe "
            f"solid-tumor CTA regimens—NY-ESO-1 (letetresgene autoleucel, 57.9% ORR in synovial sarcoma "
            f"[2, 3]), PRAME (IMA203, 52.5% ORR [4]; brenetafusp [5]), MAGEA4 (afamitresgene autoleucel, "
            f"36.5% ORR, the first FDA-approved solid-tumor TCR-T [1]), CTAG2 (co-targeted with NY-ESO-1, "
            f"30.0% ORR [3]), and MAGEA10 (9.1% ORR)—all well below 1.0× somatic breach, alongside Phase 1 "
            f"CT83 (KK-LC-1) [30] and MAGEA1 (IMA202, 0% ORR). Second, OncoRef flags both (2/2) fatal "
            f"off-target MAGEA3 trials via cross-recognized *MAGEA12* in CNS neurons [6] and cardiac *TTN* "
            f"(13,473× breach) [7], as well as *MAGEA3* itself (13.3×). Third, OncoRef flags all four (4/4) "
            f"non-CTA on-target toxicity targets—*CEACAM5* (563×; severe colitis [8]), *MLANA* (451×; "
            f"uveitis and grade 3 hearing loss [9]), *PMEL* (889×; uveitis and ototoxicity [9]), and *TYR* "
            f"(75×; vitiligo)—while noting one steroid-responsive grade 3 lung infiltrate in an independent "
            f"NY-ESO-1 TCR trial (TBI-1301, 33.3% ORR) that investigators attributed primarily to "
            f"cytokine-mediated capillary leak [31]."
        ),
        (
            f"Fourth, {n_tcr_cons_unsafe} clinically active regimens—prophylactic post-transplant *WT1* TCR-T "
            f"in AML (100% relapse-free survival [28]), low-avidity *AFP* TCR-T in hepatocellular carcinoma "
            f"(9.5% ORR), and MHC class II-restricted CD4+ *MAGEA3* TCR-T (NCI 6F9, 23.5% ORR [29])—did not "
            f"produce severe on-target organ failure in their specific clinical settings despite being "
            f"classified Unsafe by OncoRef. These three regimens illustrate an important clinical boundary: "
            f"prophylactic infusion, naturally low-avidity TCRs, or MHC class II restriction (which limits "
            f"killing to MHC-II-positive tissues) can occasionally open a narrow regimen-specific therapeutic "
            f"window for somatic-expressed genes, whereas a general gene-level screen must remain "
            f"conservative against high-affinity MHC class I cytolysis."
        ),
    ]

    res_2_4 = [
        (
            f"How large is the real-world clinical population addressable by safe CTAs, and do CTA therapies "
            f"merely overlap tumors that already respond to immune checkpoint blockade? Mapping the live "
            f"{hc['cta']}-CTA catalog ({h_cta_loci} loci) across 10,796 human tumors in 68 harmonized cancer "
            f"cohorts weighted by annual US cancer mortality and incidence reveals broad population reach "
            f"(Figure 4). At our primary ≥p90 within-sample expression threshold (~31–37 TPM, top 10% of "
            f"coding transcripts), tumors expressing at least one safe OncoRef CTA account for "
            f"{ls_us_mort_p90:.1f}% of annual US cancer mortality ({ls_us_mort_p95:.1f}% at strict ≥p95, "
            f"~65–76 TPM) and {ls_us_inc_p90:.1f}% of US cancer incidence ({ls_us_inc_p95:.1f}% at ≥p95; "
            f"Figure 4a,b). Mortality coverage is led by *XAGE1A*/*XAGE1B* ({ls_top_mort_p90_pct:.1f}% at "
            f"≥p90; {ls_xage_mort:.1f}% at ≥p95) and incidence coverage by *{ls_top_inc_p90_gene}* "
            f"({ls_top_inc_p90_pct:.1f}% at ≥p90; {ls_prame_inc:.1f}% at ≥p95). Crucially, coverage does not "
            f"depend solely on the MAGE superfamily: excluding all MAGE-A, -B, and -C genes still retains "
            f"{ls_us_mort_p90_nm:.1f}% of US mortality and {ls_us_inc_p90_nm:.1f}% of US incidence. A "
            f"compact greedy portfolio (*PRAME*, *XAGE1A*/*B*, *MAGEA4*, *MAGEA6*, *NY-ESO-1*, *CSAG1*, "
            f"*MAGEC2*, and *CTAG2*) captures the majority of RNA-positive tumors across lung, melanoma, "
            f"sarcoma, ovarian, esophageal, head-and-neck, and bladder cancers (Figure 4c)."
        ),
        (
            f"To test whether CTA expression tracks or complements checkpoint-blockade sensitivity, we first "
            f"benchmarked median TMB against published clinical anti-PD-1 and pooled ICI objective response "
            f"rates across {ls_n_ici} cancer types as a positive control [32]. As expected, median TMB "
            f"strongly recapitulates clinical anti-PD-1 response (Spearman ρ = {ls_rho_tmb_apd1:.3f}) and "
            f"pooled ICI response (ρ = {ls_rho_tmb_ici:.3f}; Figure 5a), with viral etiology adding a "
            f"secondary independent signal (ρ = {ls_rho_viral_apd1:.3f}–{ls_rho_viral_ici:.3f}; multivariate "
            f"causal model $R^2 = {ls_causal_r2:.3f}$, ρ = {ls_causal_rho:.3f} across {ls_causal_n} cohorts; "
            f"Figure 5c)."
        ),
        (
            f"In sharp contrast, per-cancer CTA patient coverage is largely orthogonal to both median TMB "
            f"(n = 67 cohorts; Figure 5b) and spontaneous checkpoint-blockade response "
            f"(ρ = {ls_rho_cta_p90_apd1:.3f} anti-PD-1; ρ = {ls_rho_cta_p90_ici:.3f} pooled ICI; Figure 5c). "
            f"Low-TMB malignancies that routinely underperform under anti-PD-1 therapy—including synovial "
            f"sarcoma, uveal melanoma (*PRAME*), ovarian carcinoma, neuroblastoma, and multiple myeloma—"
            f"populate the high-CTA, low-TMB quadrant. Because endogenous T-cell repertoires seldom eliminate "
            f"non-mutated self-germline antigens under checkpoint blockade alone, engineered TCR-T, ImmTAC, "
            f"and CTA vaccine platforms directly expand immunotherapy into checkpoint-refractory populations."
        ),
    ]

    res_2_5 = [
        (
            f"To guide modality selection between intracellular pMHC platforms (TCR-T, ImmTAC, mRNA/peptide "
            f"vaccines) and extracellular binding platforms (CAR-T, ADCs, bispecific antibodies), we mapped "
            f"UniProt transmembrane topology and mature signal-peptide cleavage across all {h_ca_total_n} "
            f"safe human Cancer Antigens ({hc['cta']} CTAs plus {hc['ca_only']} CA-only [42]; Figure 6). "
            f"The partition is decisive: {n_intracell} ({intracell_pct:.1f}%) are strictly intracellular or "
            f"internal-organelle proteins requiring MHC-restricted recognition, {n_secreted} "
            f"({secreted_pct:.1f}%) are secreted or extracellular-matrix proteins (including *PLAC1*), and "
            f"only {n_surf_all} ({surf_pct:.1f}%: 19 with ≥50 aa ectodomains and 5 with 15–49 aa loops) "
            f"expose bona fide cell-surface ectodomains (Figure 6a,b)."
        ),
        (
            f"Strikingly, 24 of 24 conventional clinical ADC, CAR-T, and radioligand surface targets "
            f"(including *ERBB2*, *TACSTD2*, *FOLR1*, *NECTIN4*, *FOLH1*, *DLL3*, *CLDN18*, *MSLN*, and "
            f"*CLDN6*) fail OncoRef's TCR-sensitivity healthy-tissue safety screen (Figure 6a). Table 4 "
            f"summarizes all {len(surf_rep)} replicated (≥2 tumor samples) cell-surface ectodomain human "
            f"Cancer Antigens—led by *ADAM2* (512 aa mature ectodomain, 54 tumor samples), *FMR1NB* (94 aa, "
            f"51 samples), *ADAM18* (503 aa, 40 samples), *CT83* (92 aa, 22 samples), *ERVV-2*, *IZUMO1R*, "
            f"*CIROP*, *CRIPTO3*, *ZP4*, and the lactation-restricted immune checkpoint *BTN1A1* (216 aa, "
            f"currently in Phase 1 clinical testing with hSTC810 [33]). Complete transmembrane coordinates "
            f"for all {n_surf_all} surface candidates (including 7 single-sample hits) are provided in "
            f"Supplementary Table S1 (`candidate-surface-topology.csv`)."
        ),
    ]

    res_2_6 = [
        (
            f"Preclinical immunotherapy studies in mice and comparative oncology trials in companion dogs "
            f"frequently copy human CTA gene symbols without verifying somatic safety or tumor reactivation "
            f"in the host species. Applying the identical eight-pillar, native-unit screen to domestic dog "
            f"(CanFam3.1, 20,082 protein groups across Bgee, BarkBase, 38-tissue proteomics, 6 healthy "
            f"10x scRNA-seq atlases, stimulated PBMC/T-cell panels, and {d_n_cohorts} spontaneous canine "
            f"tumor cohorts / {d_samples} patients [34, 35, 41]) and laboratory mouse (GRCm39, 21,433 "
            f"protein groups across Bgee, ImmGen, WT IL-2/IL-15 stimulated CD8+ CTLs, 5.09 million healthy "
            f"adult somatic cells across 26 organs, and {m_n_cohorts} in vivo tumor cohorts / {m_samples} "
            f"tumors [34, 36, 37, 40]) yields {dc['cta']} canine CTAs ({dc['rep']} replicated; "
            f"{dc['ect_pct']:.1f}% ectopic) and {mc['cta']} murine CTAs ({mc['rep']} replicated; "
            f"{mc['ect_pct']:.1f}% ectopic; Figure 7a, Table 5)."
        ),
        (
            "Critically, ingesting species-native stimulated immune RNA-seq panels—paired resting and "
            "PHA-stimulated healthy canine PBMCs plus untransduced activated canine T cells (GSE226767 and "
            "GSE247355 [41]) in dog, and wild-type IL-2/IL-15 effector and memory CD8+ CTLs (GSE261667 [40]) "
            "in mouse—eliminates every hand-curated immune exclusion list across all three mammals. In dog, "
            "activated immune effectors (*PDCD1*, *TNFRSF4*, *IFNG*, *IL17A*, *IL17F*, *CD70*, *TNFRSF8*, "
            "and *SIGLEC15*) plus nine previously unrecognized immune-infiltrate CA-only false positives are "
            "caught holistically from measured expression, while the canine germline paralog *CTCFL* moves "
            "cleanly into RA-only. In mouse, IL-2-inducible cytolytic granzymes (*Gzmd*, *Gzme*, *Gzmf*, "
            "and *Gzmg*, 16–749 TPM in WT IL-2 CTLs) are eliminated holistically rather than by manual "
            "blacklists, and deepening adult somatic single-cell screening to 5.09 million cells removes 72 "
            "hidden somatic-niche false positives (such as cerebellar Purkinje-cell *Sycp1*, intestinal-crypt "
            "*Hmga2*, and sensory-neuron *Dll3* and *Drgx*)."
        ),
        (
            f"Removing single-paper qualitative RT-PCR overrides [39] also clarifies the foundational murine "
            f"tumor rejection antigen *P1A* (*Trap1a* [38]). Evaluated purely on quantitative multi-organ "
            f"data, *Trap1a* clears adult somatic safety across bulk (highest adult somatic organ: 0.74 TPM "
            f"in bone, setting the 1.0 TPM floor $H_0$) and 5.09 million-cell scRNA atlases, reaches "
            f"{trap_rep_fold:,.1f}× reproductive enrichment (1,023 TPM in placenta, 93.6 TPM in embryo, "
            f"24.4 TPM in testis), and is strongly expressed in the DBA/2 P815 mastocytoma cell line "
            f"({trap_cl_tpm:,.0f} TPM), yet peaks at only {trap_tum_fold:.2f} TPM ({trap_tum_fold:.2f}× "
            f"$H_0$, in CT26) across all {m_n_cohorts} in vivo mouse tumor cohorts (none of which is an in "
            f"vivo DBA/2 P815 graft). Consequently, *Trap1a* lands cleanly in {trap_cat}—demonstrating why "
            f"segregating cell lines from in vivo tumors prevents cell-line model artifacts from distorting "
            f"reference catalogs."
        ),
        (
            f"Cross-species orthology underscores why human CTA lists cannot be copied onto animal models "
            f"(Figure 7b). Primate-expanded X-chromosome arrays (*MAGEA*, *NY-ESO-1*, *SSX*, *GAGE*, "
            f"*SPANX*, and *XAGE*) lack strict 1:1 murine orthologs. Across {orth_total} symbol-matched "
            f"ortholog groups, {orth_2plus} qualify as CTAs in at least two mammals—anchored by {orth_3} "
            f"conserved tri-species CTAs ({tri_ital}), {orth_hm} human–mouse pairs (including *BTN1A1*, "
            f"*PLAC1*, *TBXT*, *TEX19*, *ESX1*, and *HOXB1*), and {orth_hd} human–dog pairs (notably "
            f"preserving *PRAME*, *PASD1*, *PRDM14*, *DPPA5*, and *KHDC3L*, where mice underwent tandem "
            f"*Pramef*/*Pramel* amplification). Companion dogs thus provide an irreplaceable spontaneous "
            f"large-animal bridge for *PRAME*-directed immunotherapy, whereas mice offer conserved syngeneic "
            f"models for *BTN1A1*, *TBXT*, and *PLAC1* (full ledgers in Technical Report Appendices H–J)."
        ),
    ]

    # Section 3: Discussion (5 tight bioRxiv paragraphs)
    discussion_paras = [
        (
            "For three decades, the biological concept of a cancer–testis antigen has been blurred by "
            "inconsistent operational rules: lists compiled from whole-organ bulk biopsies, cell-line screens, "
            "or mixed expression scales routinely admitted mitotic housekeeping genes (*BIRC5*), vital kidney "
            "and serosal transcription factors (*WT1*), lung alveolar proteins (*XAGE2*), and corneal stem-cell "
            "genes (*HORMAD1*). Our results show that a principled, reproducible CTA definition requires "
            "decoupling three axes that prior catalogs conflated: (i) multi-modal, native-unit somatic "
            "silence across both bulk and rare single-cell niches; (ii) biological reproductive or "
            "developmental restriction evaluated independently of patient sex, pregnancy, or surgical history; "
            "and (iii) downstream therapeutic modality physics. Equally important, extending stimulated immune "
            "cell RNA-seq across humans, dogs, and mice eliminates ad hoc exclusion lists, demonstrating that "
            "a single quantitative framework generalizes across mammalian reference proteomes."
        ),
        (
            "Integrating immunopeptidomics with donor-resolved single-cell transcriptomics resolves an "
            "ongoing debate in antigen discovery. Because bulk MHC-IP mass spectrometry detects zero healthy "
            "somatic peptides for *IGF2BP1*, *CLDN6*, *ROPN1*, *XAGE2*, *LY6K*, *HORMAD1*, and even "
            "*MAGEA3*, relying on healthy immunopeptidomics as negative safety proof would have failed to "
            "prevent the fatal *MAGEA3* CNS neurotoxicity trial. Bulk immunoprecipitation pools tens of "
            "millions of cells and cannot see rare vital cell types comprising <1% of an organ. Conversely, "
            "single-cell RNA-seq cannot prove proteasomal processing or HLA presentation. The two modalities "
            "are therefore strictly asymmetric complements: donor-resolved scRNA-seq serves as the sensitive "
            "negative safety filter against rare vital cells, whereas tumor MHC-IP MS provides positive "
            "confirmation that a somatic-safe candidate actually reaches the tumor cell surface on HLA."
        ),
        (
            "Our topology audit clarifies why TCR-T and antibody or CAR-T discovery occupy almost disjoint "
            "target spaces. Over 84% of safe human cancer antigens are intracellular, whereas every one of "
            "24 approved or late-stage clinical ADC, CAR-T, and radioligand targets fails TCR-level healthy-"
            "tissue safety. Antibody-based drugs succeed on non-silent surface proteins through expression-"
            "density thresholds, receptor internalization dynamics, or conformational shielding inside intact "
            "epithelial tight junctions—as exemplified by *CLDN6* [27]. Applying TCR-grade transcriptional "
            "stringency to intracellular targets while recognizing the distinct physical margins of buried "
            "extracellular epitopes avoids both unnecessary discard of antibody targets and dangerous "
            "migration of somatic-expressed surface antigens into affinity-enhanced TCR-T trials."
        ),
        (
            f"At the population scale, the near-orthogonality between CTA reactivation and both TMB and "
            f"checkpoint-blockade response (ρ = {ls_rho_cta_p90_apd1:.3f}–{ls_rho_cta_p90_ici:.3f}, versus "
            f"ρ = {ls_rho_tmb_apd1:.3f} for TMB) carries direct strategic implications. Checkpoint inhibitors "
            f"have transformed high-TMB malignancies but leave a large fraction of low-TMB solid tumors—"
            f"including synovial sarcoma, uveal melanoma, ovarian carcinoma, neuroblastoma, and myeloma—"
            f"largely unaddressed. Safe CTAs span {ls_us_mort_p90:.1f}% of US cancer mortality at ≥p90 and "
            f"concentrate heavily in these checkpoint-refractory tumors, providing a rational basis for "
            f"multi-antigen TCR-T, ImmTAC, and vaccine portfolios that expand rather than duplicate the "
            f"clinical reach of anti-PD-1/PD-L1 therapy."
        ),
        (
            "Several limitations warrant explicit attention in translational deployment. First, tumor RNA "
            "abundance is a necessary precondition rather than proof of allele-specific pMHC presentation; "
            "candidates advancing into clinical engineering require HLA-specific binding validation, "
            "0/1/2-mismatch self-peptide subtraction across all splice isoforms, and primary-cell cytotoxicity "
            "testing (particularly against four-mismatch mimicry such as *TTN* [7]). Second, single-sample "
            "(n = 1) CTAs show 6.2-fold lower corroboration in pure malignant cell lines than replicated CTAs "
            "and should be deprioritized pending independent cohort validation. Third, current healthy adult "
            "atlases still under-sample a few tiny sensory micro-niches (olfactory epithelium, taste buds, "
            "inner-ear hair cells), and pediatric oncology applications must account for postnatal "
            "developmental windows flagged explicitly by OncoRef—such as *AMELX* in developing tooth enamel. "
            "Finally, because every threshold, replication floor, and tissue-set assignment is exposed as a "
            "configurable policy in OncoRef, teams can tailor safety margins transparently to their specific "
            "modality, patient population, and preclinical species."
        ),
    ]

    # Section 4: Methods (clean, structured academic prose)
    methods_subsections = [
        (
            "Reference proteomes, protein-group consolidation, and isoform 9-mer safety",
            (
                "Coding proteomes were anchored to Ensembl 115 (GRCh38) for human (19,893 protein groups; "
                "20,099 coding loci; 245,535 splice isoforms), Ensembl 98 (CanFam3.1) for domestic dog "
                "(20,082 protein groups; 20,199 loci; 45,036 isoforms), and Ensembl 115 (GRCm39) for mouse "
                "(21,433 protein groups; 21,760 loci; 66,037 isoforms). Genes encoding identical canonical "
                "amino-acid sequences within a species were collapsed into deterministic protein groups "
                "(content-addressed by canonical sequence SHA-256), and member RNA counts or TPMs were "
                "summed within each individual sample prior to cohort summarization so duplicated paralogs "
                "neither dilute tumor signal nor hide somatic leaks. Every annotated splice isoform of a "
                "candidate protein group was scanned against all 9-mer peptides from Unsafe proteins; groups "
                "with ≥95% 9-mer overlap against Unsafe sequences were excluded, and 563 human selenocysteine "
                "or non-AUG-initiated protein groups remain held pending complete 21-amino-acid modeling."
            ),
        ),
        (
            "Upstream artifact hygiene",
            (
                "Three systematic sequencing confounders were filtered prior to enrichment scoring: "
                "(i) donor-level replication guards require multi-donor support across healthy tissues and "
                "single-cell atlases to prevent single-flowcell index hopping from creating false exclusions; "
                "(ii) single-nucleus RNA-seq signals arising strictly from unspliced transcriptional "
                "readthrough of active neighboring genes (*PABIR2* → *PLAC1*, *EPO* → *ZAN*, *ARHGAP6* → "
                "*AMELX*, *NOP10* ↔ *NUTM1*) were separated from mature poly(A)+ cytoplasmic mRNA using "
                "bulk-versus-snRNA concordance and normal IHC/MS verification; and (iii) tumor samples "
                "exceeding 2.5% olfactory-receptor gene read share (a sensitive marker of gDNA contamination "
                "in degraded FFPE or low-input biopsies) were excluded prior to cancer calling."
            ),
        ),
        (
            "Organ-tier taxonomy and native-unit eight-pillar healthy-tissue screening",
            (
                "Healthy anatomical compartments across all three mammals were mapped onto a shared "
                "comparative ontology assigning each somatic compartment to Vital (bulk ceiling ≤4 TPM), "
                "Protected (≤8 TPM), Manageable (≤16 TPM hold / ≤128 TPM Unsafe), or Disposable (≤32 TPM) "
                "tiers, while segregating reproductive, accessory-tract, placental, mammary, and embryonic "
                "compartments for Stage 3 and patient-level routing. Eight healthy-tissue pillars were "
                "evaluated strictly in native units without cross-assay rescaling: bulk organ RNA-seq "
                "(GTEx v8 [15], HPA [16], Bgee 15.2 [34], BarkBase [35]), sorted resting and cytokine- or "
                "mitogen-stimulated immune subsets (human DICE [19], Monaco [20], and HPA blood; murine "
                "ImmGen [37], BMDM, splenic NK, and WT IL-2/IL-15 CD8+ CTLs [40]; canine PHA-stimulated "
                "PBMCs and untransduced activated T cells [41]), donor-resolved single-cell UMI atlases "
                "(requiring multi-donor ≥2-UMI detection; Tabula Sapiens [18], CZ CELLxGENE Census, Tabula "
                "Muris [36], and six healthy canine 10x atlases), single-cell tissue clusters [17], and "
                "protein IHC or mass spectrometry [16]. Finite-sample immune and bulk donor summaries used "
                "the replicated upper bound min(quantile 0.95, second-highest biological replicate) across "
                "populations with ≥2 donors."
            ),
        ),
        (
            "Symmetric 10 × H₀ enrichment, transparent exceptions, and configurable sensitivity sweeps",
            (
                "For every somatic-safe protein group, the somatic reference floor was defined as "
                "$H_0 = \\max(N, D, 1\\text{ TPM})$, where $N$ is peak non-disposable somatic bulk TPM and "
                "$D$ is peak disposable bulk TPM. Cancer Antigen (CA) admission required ≥10 × H₀ in at "
                "least one QC-passing in vivo patient tumor sample (135 human, 14 canine, and 32 murine "
                "cohorts; pure cancer cell lines—1,037 human [22], 12 canine, and 7 murine—were evaluated "
                "strictly for orthogonal purity corroboration and never nominated CAs). Reproductive and "
                "Developmental Antigen (RA) admission required ≥10 × H₀ in adult germline, placenta, or "
                "native-TPM preimplantation embryo and sorted spermatogenic-stage datasets [23–26]. CTAs "
                "were defined strictly as the intersection CTA = CA ∩ RA. Five human boundary rescues "
                "(3 protamine-diluted germline TFs and 2 replicated fetal UMI-CPM developmental genes) are "
                "stamped verbatim in decision metadata. All thresholds, replication floors, normal-tissue "
                "ceilings, and custom tissue sets are parameterizable for sensitivity analysis without "
                "modifying reference tables (Technical Report Appendix G, Fig. S1)."
            ),
        ),
        (
            "Patient anatomy routing, self-peptide subtraction, clinical calibration, and topology",
            (
                "Biological sex restriction partitions CTAs into four mutually exclusive classes (CTA-M, "
                "CTA-F, CTA-P, CTA-MF), which are evaluated dynamically against patient anatomy (sex, "
                "pregnancy, lactation, or prior resection) while enforcing a ≥10× effective tumor margin "
                "over all protected host organs. Self-peptide subtraction indexes all 8–11-mer peptides "
                "across Unsafe and host-excluded isoforms for exact and 1-mismatch Hamming filtering. "
                "Clinical calibration benchmarked all 17 curated human TCR-T and ImmTAC trial regimens [1–9, "
                "28–31] against each target's (and known cross-reactive partner's) maximum healthy-tissue "
                "breach ratio. Population-scale US mortality and incidence reach were computed across 10,796 "
                "harmonized human tumors in 68 cohorts weighted by national cancer statistics at ≥p90 and "
                "≥p95 within-sample expression cutoffs, and correlated against curated median TMB, viral "
                "etiology, and published anti-PD-1 / pooled ICI response rates [32]. Subcellular localization "
                "and mature extracellular domain (ECD) boundaries were derived from pinned UniProt topology "
                "and signal-peptide annotations across all 375 human CAs and 24 clinical ADC/CAR-T "
                "benchmarks [42]. Cross-species orthology compared symbol-matched CTA classifications across "
                "human, dog, and mouse catalogs."
            ),
        ),
    ]

    data_avail_para = (
        f"All catalog tables, native-unit provenance receipts, Python/CLI APIs (`pip install oncoref`, "
        f"v{pkg_ver}, policy `{active_policy_id}`), interactive Antigen Explorer (`docs/antigen-explorer.html`), "
        f"reproducible build scripts, and the companion [Comprehensive Technical Report (Appendices A–J)]"
        f"(../antigen-technical-report.md) are openly available under the Apache-2.0 license at "
        f"[https://github.com/pirl-unc/oncoref](https://github.com/pirl-unc/oncoref). Unified cross-species "
        f"queries, alias resolution, custom safety criteria, and sensitivity sweeps are exposed via "
        f"`oncoref.antigens` (`resolve`, `table`, `explain`, `evaluate`, `sweep`, and `subtract`)."
    )

    # ---------------- RENDER MARKDOWN ----------------
    md_lines: list[str] = [
        f"# {title_str}",
        "",
        f"**{author_str}**",
        "",
        f"*{affil_str}*",
        f"{corresp_str}",
        "",
        "*Preprint · December 2026 · [Download PDF](oncoref-antigen-preprint.pdf) · [LaTeX source](oncoref-antigen-preprint.tex) · [Comprehensive Technical Report (Appendices A–J)](../antigen-technical-report.md) · [Technical Report PDF](../antigen-whitepaper/oncoref-antigen-technical-report.pdf) · [Surface topology CSV](tables/candidate-surface-topology.csv)*",
        "",
        "## Abstract",
        "",
        abstract_para,
        "",
        "---",
        "",
        "## 1. Introduction",
        "",
    ]
    for p in intro_paras:
        md_lines.extend([p, ""])

    md_lines.extend(
        [
            "## 2. Results",
            "",
            f"### 2.1 A native-unit, four-stage screen partitions the human proteome into {hc['cta']} safe CTAs",
            "",
        ]
    )
    for p in res_2_1[:2]:
        md_lines.extend([p, ""])
    md_lines.extend(
        [
            "![Framework and human proteome partition](figures/fig-main-1-framework-and-partition.png)",
            "",
            f"**Figure 1 | Multi-modal antigen screening framework and human proteome partition.** "
            f"**a**, Four-stage native-unit screening architecture from protein-group consolidation and "
            f"artifact hygiene (Stage 0) through eight-pillar healthy-tissue safety gating (Stage 1), "
            f"symmetric 10 × H₀ tumor and reproductive/developmental enrichment (Stages 2–3), and "
            f"patient-anatomy routing with self-peptide subtraction (Stage 4). **b**, Human proteome "
            f"attrition (19,893 protein groups; {hc['unsafe']:,} Unsafe, 1,637 somatic-safe) and 2D "
            f"Tumor × Reproductive enrichment quadrant yielding {hc['cta']} CTAs, {hc['ca_only']} "
            f"CA-only, {hc['ra_only']} RA-only, and {hc['other']:,} Other protein groups.",
            "",
        ]
    )
    for p in res_2_1[2:]:
        md_lines.extend([p, ""])

    md_lines.extend(
        [
            "### 2.2 Nearly four in five published CTA nominations fail somatic safety, clarifying flagship targets and near-CTA failure modes",
            "",
        ]
    )
    for p in res_2_2:
        md_lines.extend([p, ""])
    md_lines.extend(
        [
            "![Published CTA literature audit and sex-restriction asymmetry](figures/fig-main-2-literature-and-sex-asymmetry.png)",
            "",
            f"**Figure 2 | Audit of published CTA nominations and physiological sex-restriction asymmetry.** "
            f"**a**, Disposition of {h_pub_n:,} human protein groups nominated across 149 published studies: "
            f"{h_pub_unsafe_pct:.1f}% ({h_pub_unsafe:,}) fail somatic safety while {h_pub_cta} survive "
            f"alongside {h_novel_cta} newly surfaced CTAs. **b**, Four-way sex- and pregnancy-restriction "
            f"partition ({hc['m']} CTA-M, {hc['p']} CTA-P, {hc['mf']} CTA-MF, {hc['f']} CTA-F; "
            f"{h_m_to_f_ratio:.1f}:1 male:female ratio) and resulting patient-level host eligibility.",
            "",
            "**Table 1 | Twenty flagship human CTAs in OncoRef.** Biological sex class, independent "
            "tumor patients at ≥10 × H₀, peak in vivo tumor cohort (TPM), top verified pure malignant "
            "cancer cell-line model (nTPM), and translational highlight.",
            "",
            _md_table(
                [
                    "CTA",
                    "Sex Class",
                    "Patients (≥10×)",
                    "Peak Tumor (TPM)",
                    "Top Pure Cell Line (nTPM)",
                    "Clinical / Translational Highlight",
                ],
                t_spotlight_rows,
            ),
            "",
        ]
    )
    for p in res_2_2_post_t1[:1]:
        md_lines.extend([p, ""])
    md_lines.extend(
        [
            "**Table 2 | Why twelve iconic literature near-CTAs fail somatic safety.** Peak breach ratios "
            "are computed on the same multi-pillar scale used in clinical calibration (Table 3).",
            "",
            _md_table(
                [
                    "Near-CTA",
                    "OncoRef Call (Peak Breach)",
                    "Reproduced Healthy Somatic Liability",
                    "Translational Takeaway",
                ],
                t_near_cta_rows,
            ),
            "",
        ]
    )
    for p in res_2_2_post_t1[1:]:
        md_lines.extend([p, ""])

    md_lines.extend(
        [
            "### 2.3 Clinical TCR-T and ImmTAC trials validate rare-cell safety gating across toxicity and efficacy strata",
            "",
        ]
    )
    for p in res_2_3[:1]:
        md_lines.extend([p, ""])
    md_lines.extend(
        [
            "![Clinical TCR-T and ImmTAC safety and efficacy calibration](figures/fig-main-3-clinical-tcr-benchmark.png)",
            "",
            f"**Figure 3 | Calibration against {n_tcr_trials} clinical TCR-T and ImmTAC trial regimens.** "
            f"**a**, Maximum healthy-tissue safety breach ratio (proxy / limit) across clinical targets "
            f"and known off-target cross-reactive partners; all fatal off-target and severe non-CTA "
            f"on-target toxicity targets exceed 1.0× (Unsafe), whereas all active safe CTA trials remain "
            f"below 1.0×. **b**, Curated clinical trial objective response rate (ORR, %) versus CTCAE "
            f"specificity SAE severity (left) and trial-outcome distribution across all five OncoRef "
            f"categories (CTA, Unsafe, CA only, RA only, Other; right).",
            "",
            "**Table 3 | Calibration of OncoRef against curated human clinical TCR-T and ImmTAC regimens.**",
            "",
            _md_table(
                [
                    "Target (-> Cross-Reactivity)",
                    "Regimen (HLA)",
                    "Activity / ORR",
                    "Observed Clinical Toxicity",
                    "OncoRef Call (Peak Breach)",
                ],
                t3_tcr_rows,
            ),
            "",
        ]
    )
    for p in res_2_3[1:]:
        md_lines.extend([p, ""])

    md_lines.extend(
        [
            f"### 2.4 Safe CTAs span {ls_us_mort_p90:.0f}% of US cancer mortality and are orthogonal to TMB and checkpoint-blockade response",
            "",
            res_2_4[0],
            "",
            "![US population mortality and incidence reach of safe CTAs](figures/fig-main-4-population-reach.png)",
            "",
            f"**Figure 4 | Population-scale US cancer mortality and incidence reach of safe OncoRef CTAs.** "
            f"**a**, Share of annual US cancer mortality represented by tumors expressing ≥1 CTA at ≥p90 "
            f"({ls_us_mort_p90:.1f}% overall; {ls_us_mort_p90_nm:.1f}% excluding MAGE-A/B/C; "
            f"{ls_us_mort_p95:.1f}% at ≥p95). **b**, Share of annual US cancer incidence ({ls_us_inc_p90:.1f}% "
            f"at ≥p90; {ls_us_inc_p95:.1f}% at ≥p95), led by *{ls_top_inc_p90_gene}*. **c**, Greedy "
            f"multi-antigen portfolio coverage across the top 20 cancer types (≥p90).",
            "",
            res_2_4[1],
            "",
            "![TMB positive control and CTA orthogonality to TMB and ICI response](figures/fig-main-5-tmb-and-ici-orthogonality.png)",
            "",
            f"**Figure 5 | Positive-control TMB recapitulation and orthogonality of CTA burden to TMB and "
            f"checkpoint-blockade response.** **a**, Median TMB strongly predicts clinical anti-PD-1 and "
            f"pooled ICI response across {ls_n_ici} cancer types (ρ = {ls_rho_tmb_apd1:.3f} / "
            f"{ls_rho_tmb_ici:.3f}). **b**, Per-cancer CTA coverage (≥p90) versus median TMB across 67 "
            f"cohorts, highlighting low-TMB, ICI-refractory cancers in the upper-left quadrant. **c**, "
            f"Comparative correlation of TMB, viral etiology, and CTA burden with clinical ICI response "
            f"(CTA ρ = {ls_rho_cta_p90_apd1:.3f}–{ls_rho_cta_p90_ici:.3f}).",
            "",
            res_2_4[2],
            "",
            "### 2.5 Most safe Cancer Antigens are intracellular, separating TCR-T from antibody and CAR-T target space",
            "",
            res_2_5[0],
            "",
            "![Subcellular localization and cell-surface ectodomain map](figures/fig-main-6-modality-routing.png)",
            "",
            f"**Figure 6 | Subcellular localization and cell-surface ectodomain landscape of human Cancer "
            f"Antigens.** **a**, Subcellular routing across all {h_ca_total_n} safe human CAs "
            f"({intracell_pct:.1f}% intracellular, {secreted_pct:.1f}% secreted/ECM, {surf_pct:.1f}% "
            f"cell-surface ectodomains) contrasted with 24/24 conventional ADC/CAR-T/RLT targets failing "
            f"TCR-level safety. **b**, Mature extracellular domain length, tumor expression, and replication "
            f"across the {n_surf_all} surface-exposed human Cancer Antigens.",
            "",
            res_2_5[1],
            "",
            f"**Table 4 | Replicated (≥2 tumor samples) cell-surface ectodomain human Cancer Antigens "
            f"(n = {len(surf_rep)} of {n_surf_all} total).** Complete coordinates for all {n_surf_all} "
            f"surface candidates appear in Supplementary Table S1 (`candidate-surface-topology.csv`).",
            "",
            _md_table(
                [
                    "Protein",
                    "Class",
                    "Architecture",
                    "Max ECD (Total aa)",
                    "Peak Tumor (Cohort)",
                    "Samples",
                    "Safe 2-mm 9-mers",
                ],
                t4_surface_rows,
            ),
            "",
            "### 2.6 Native screening in dogs and mice eliminates ad hoc exclusion lists and maps conserved mammalian CTA anchors",
            "",
            res_2_6[0],
            "",
            "![Multi-species candidate yields and mammalian CTA orthology](figures/fig-main-7-mammalian-orthology.png)",
            "",
            f"**Figure 7 | Native tri-species screening and mammalian CTA orthology.** **a**, Genome-wide "
            f"candidate yields and sex-restriction composition across human ({hc['cta']} CTAs), dog "
            f"({dc['cta']} CTAs), and mouse ({mc['cta']} CTAs) under identical eight-pillar screening. "
            f"**b**, Cross-species symbol-matched mammalian CTA conservation ({orth_2plus}/{orth_total} "
            f"≥2-species groups; {orth_3} conserved across all three species: {tri_ital}).",
            "",
            "**Table 5 | Unified genome-wide OncoRef screening yields across human, domestic dog, and laboratory mouse.**",
            "",
            _md_table(
                [
                    "Species (Taxon)",
                    "Reference",
                    "Protein Groups (Loci)",
                    "Tumor & Cell-Line Scope",
                    "CTA (Sex Classes)",
                    "CA only",
                    "RA only",
                    "Other",
                    "Unsafe",
                ],
                t5_species_rows,
            ),
            "",
        ]
    )
    for p in res_2_6[1:]:
        md_lines.extend([p, ""])

    md_lines.extend(["## 3. Discussion", ""])
    for p in discussion_paras:
        md_lines.extend([p, ""])

    md_lines.extend(["## 4. Methods", ""])
    for sub_title, sub_body in methods_subsections:
        md_lines.extend([f"**{sub_title}.** {sub_body}", ""])

    md_lines.extend(
        ["## 5. Data and Code Availability", "", data_avail_para, "", "## References", ""]
    )
    for idx_r, (auth, rest) in enumerate(REFERENCES, start=1):
        md_lines.append(f"{idx_r}. {auth} {rest}")
    md_text = "\n".join(md_lines) + "\n"

    # ---------------- RENDER BIORXIV LATEX ----------------
    tex_lines: list[str] = [
        r"\documentclass[10.5pt,letterpaper]{article}",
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
        r"\definecolor{BoxBg}{HTML}{F8FAFC}",
        r"\definecolor{BoxBorder}{HTML}{CBD5E1}",
        r"\captionsetup{font=small,labelfont=bf,skip=4pt}",
        r"\titleformat{\section}{\large\sffamily\bfseries\color{NavyBlue}}{\thesection.}{0.5em}{}",
        r"\titleformat{\subsection}{\normalsize\sffamily\bfseries\color{InkGray}}{\thesubsection}{0.5em}{}",
        r"\pagestyle{fancy}",
        r"\fancyhf{}",
        r"\fancyhead[L]{\footnotesize\sffamily\color{InkGray}Rubinsteyn --- Safe Cancer--Testis Antigens Across Humans, Dogs, and Mice}",
        r"\fancyhead[R]{\footnotesize\sffamily\color{InkGray}Preprint (December 2026)}",
        r"\fancyfoot[C]{\footnotesize\sffamily\thepage}",
        r"\renewcommand{\headrulewidth}{0.4pt}",
        r"\setlength{\parskip}{5pt}",
        r"\setlength{\parindent}{0pt}",
        r"\begin{document}",
        r"\begin{center}",
        f"{{\\LARGE\\sffamily\\bfseries\\color{{NavyBlue}} {_tex_esc(title_str)}}}\\\\[8pt]",
        f"{{\\large\\sffamily {author_str}}}\\\\[4pt]",
        f"{{\\small\\emph{{{_tex_esc(affil_str)}}}}}\\\\[2pt]",
        r"{\small\color{InkGray} Correspondence: \href{mailto:alex.rubinsteyn@unc.edu}{alex.rubinsteyn@unc.edu} · December 2026}",
        r"\end{center}",
        r"\vspace{4pt}",
        r"\noindent\fcolorbox{BoxBorder}{BoxBg}{\parbox{\dimexpr\linewidth-2\fboxsep-2\fboxrule\relax}{",
        r"{\sffamily\bfseries\color{NavyBlue} Abstract}\\[4pt]",
        _md_to_tex_inline(abstract_para),
        r"}}",
        r"\vspace{6pt}",
        r"\section{Introduction}",
    ]
    for p in intro_paras:
        tex_lines.append(_md_to_tex_inline(p) + "\n")

    def _tex_fig(stem: str, caption: str, label: str, width: str = r"0.98\textwidth") -> str:
        return "\n".join(
            [
                r"\begin{figure}[htbp]",
                r"\centering",
                f"\\includegraphics[width={width}]{{figures/{stem}.pdf}}",
                f"\\caption{{{_md_to_tex_inline(caption)}}}",
                f"\\label{{{label}}}",
                r"\end{figure}",
            ]
        )

    tex_lines.append(r"\section{Results}")
    tex_lines.append(
        f"\\subsection{{A native-unit, four-stage screen partitions the human proteome into {hc['cta']} safe CTAs}}"
    )
    for p in res_2_1[:2]:
        tex_lines.append(_md_to_tex_inline(p) + "\n")
    tex_lines.append(
        _tex_fig(
            "fig-main-1-framework-and-partition",
            f"**Multi-modal antigen screening framework and human proteome partition.** "
            f"**a**, Four-stage native-unit screening architecture from protein-group consolidation "
            f"(Stage 0) through eight-pillar healthy-tissue safety (Stage 1), symmetric 10 × H₀ "
            f"enrichment (Stages 2–3), and patient-anatomy routing with self-peptide subtraction (Stage 4). "
            f"**b**, Human proteome attrition (19,893 protein groups; {hc['unsafe']:,} Unsafe, 1,637 safe) "
            f"and 2D Tumor × Reproductive quadrant yielding {hc['cta']} CTAs, {hc['ca_only']} CA-only, "
            f"{hc['ra_only']} RA-only, and {hc['other']:,} Other.",
            "fig:framework",
        )
    )
    for p in res_2_1[2:]:
        tex_lines.append(_md_to_tex_inline(p) + "\n")

    tex_lines.append(
        r"\subsection{Nearly four in five published CTA nominations fail somatic safety, clarifying flagship targets and near-CTA failure modes}"
    )
    for p in res_2_2:
        tex_lines.append(_md_to_tex_inline(p) + "\n")
    tex_lines.append(
        _tex_fig(
            "fig-main-2-literature-and-sex-asymmetry",
            f"**Audit of published CTA nominations and physiological sex-restriction asymmetry.** "
            f"**a**, Fate of {h_pub_n:,} protein groups nominated across 149 published studies "
            f"({h_pub_unsafe_pct:.1f}% Unsafe; {h_pub_cta} retained plus {h_novel_cta} newly surfaced CTAs). "
            f"**b**, Four-way sex-restriction partition ({hc['m']} CTA-M, {hc['p']} CTA-P, {hc['mf']} "
            f"CTA-MF, {hc['f']} CTA-F; {h_m_to_f_ratio:.1f}:1 male:female ratio) and patient-level host eligibility.",
            "fig:literature",
            width=r"0.94\textwidth",
        )
    )
    tex_lines.append(
        _tex_table(
            [
                "CTA",
                "Sex Class",
                "Patients",
                "Peak Tumor (TPM)",
                "Top Cell Line (nTPM)",
                "Clinical / Translational Highlight",
            ],
            t_spotlight_rows,
            "p{1.8cm} p{1.2cm} r p{2.3cm} p{2.5cm} X",
            "Twenty flagship human CTAs in OncoRef, showing biological sex class, independent patients at $\\ge 10\\times H_0$, peak in vivo tumor cohort (TPM), top verified pure malignant cancer cell line (nTPM), and translational role.",
            "tab:spotlight",
        )
    )
    tex_lines.append(_md_to_tex_inline(res_2_2_post_t1[0]) + "\n")
    tex_lines.append(
        _tex_table(
            [
                "Near-CTA",
                "OncoRef Call",
                "Reproduced Healthy Somatic Liability",
                "Translational Takeaway",
            ],
            t_near_cta_rows,
            "p{2.2cm} p{2.0cm} p{5.4cm} X",
            "Why twelve iconic literature near-CTAs fail OncoRef healthy-tissue safety gates (peak breach ratios harmonized with Table~\\ref{tab:tcr}).",
            "tab:nearcta",
        )
    )
    for p in res_2_2_post_t1[1:]:
        tex_lines.append(_md_to_tex_inline(p) + "\n")

    tex_lines.append(
        r"\subsection{Clinical TCR-T and ImmTAC trials validate rare-cell safety gating across toxicity and efficacy strata}"
    )
    tex_lines.append(_md_to_tex_inline(res_2_3[0]) + "\n")
    tex_lines.append(
        _tex_fig(
            "fig-main-3-clinical-tcr-benchmark",
            f"**Calibration against {n_tcr_trials} clinical TCR-T and ImmTAC trial regimens.** "
            f"**a**, Maximum healthy-tissue breach ratios across clinical targets and off-target partners. "
            f"**b**, Curated clinical trial ORR (%) versus CTCAE specificity SAE severity and trial-outcome "
            f"counts stratified across OncoRef categories (CTA, Unsafe, CA only, RA only, Other).",
            "fig:tcr",
        )
    )
    tex_lines.append(
        _tex_table(
            [
                "Target (-> Cross)",
                "Regimen (HLA)",
                "Activity / ORR",
                "Observed Clinical Toxicity",
                "OncoRef Call",
            ],
            t3_tcr_rows,
            "p{2.4cm} p{3.3cm} p{2.2cm} X p{2.1cm}",
            "Calibration of OncoRef against all 17 curated human clinical TCR-T and ImmTAC trial regimens.",
            "tab:tcr",
        )
    )
    for p in res_2_3[1:]:
        tex_lines.append(_md_to_tex_inline(p) + "\n")

    tex_lines.append(
        f"\\subsection{{Safe CTAs span {ls_us_mort_p90:.0f}\\% of US cancer mortality and are orthogonal to TMB and checkpoint-blockade response}}"
    )
    tex_lines.append(_md_to_tex_inline(res_2_4[0]) + "\n")
    tex_lines.append(
        _tex_fig(
            "fig-main-4-population-reach",
            f"**Population-scale US cancer mortality and incidence reach of safe OncoRef CTAs.** "
            f"**a**, US mortality coverage at ≥p90 ({ls_us_mort_p90:.1f}%; {ls_us_mort_p95:.1f}% at ≥p95). "
            f"**b**, US incidence coverage ({ls_us_inc_p90:.1f}% at ≥p90; {ls_us_inc_p95:.1f}% at ≥p95). "
            f"**c**, Greedy multi-antigen portfolio coverage across the top 20 cancer types.",
            "fig:population",
        )
    )
    tex_lines.append(_md_to_tex_inline(res_2_4[1]) + "\n")
    tex_lines.append(
        _tex_fig(
            "fig-main-5-tmb-and-ici-orthogonality",
            f"**Positive-control TMB recapitulation and CTA orthogonality to TMB and ICI response.** "
            f"**a**, Median TMB versus anti-PD-1 and pooled ICI ORR across {ls_n_ici} cancer types "
            f"(ρ = {ls_rho_tmb_apd1:.3f} / {ls_rho_tmb_ici:.3f}). **b**, CTA patient coverage (≥p90) "
            f"versus median TMB across 67 cohorts. **c**, Comparative correlation of TMB, viral status, "
            f"and CTA burden with clinical ICI response (CTA ρ = {ls_rho_cta_p90_apd1:.3f}–{ls_rho_cta_p90_ici:.3f}).",
            "fig:tmb",
        )
    )
    tex_lines.append(_md_to_tex_inline(res_2_4[2]) + "\n")

    tex_lines.append(
        r"\subsection{Most safe Cancer Antigens are intracellular, separating TCR-T from antibody and CAR-T target space}"
    )
    tex_lines.append(_md_to_tex_inline(res_2_5[0]) + "\n")
    tex_lines.append(
        _tex_fig(
            "fig-main-6-modality-routing",
            f"**Subcellular localization and cell-surface ectodomain landscape of human Cancer Antigens.** "
            f"**a**, Subcellular routing across all {h_ca_total_n} safe CAs ({intracell_pct:.1f}% "
            f"intracellular vs. {surf_pct:.1f}% surface ectodomains) and 24/24 clinical ADC/CAR-T "
            f"benchmarks failing TCR safety. **b**, Mature ECD length, tumor peak TPM, and replication "
            f"across the {n_surf_all} surface CAs.",
            "fig:surface",
            width=r"0.95\textwidth",
        )
    )
    tex_lines.append(_md_to_tex_inline(res_2_5[1]) + "\n")
    tex_lines.append(
        _tex_table(
            [
                "Protein",
                "Class",
                "Architecture",
                "ECD aa",
                "Peak Tumor",
                "Samples",
                "Safe 2mm",
            ],
            t4_surface_rows,
            "p{1.6cm} p{1.1cm} X p{1.6cm} p{2.3cm} r r",
            f"Replicated ($\\ge 2$ tumor samples) cell-surface ectodomain human Cancer Antigens ($n={len(surf_rep)}$ of {n_surf_all} total; complete coordinate table in Supplementary Table S1).",
            "tab:surface",
        )
    )

    tex_lines.append(
        r"\subsection{Native screening in dogs and mice eliminates ad hoc exclusion lists and maps conserved mammalian CTA anchors}"
    )
    tex_lines.append(_md_to_tex_inline(res_2_6[0]) + "\n")
    tex_lines.append(
        _tex_fig(
            "fig-main-7-mammalian-orthology",
            f"**Native tri-species screening and mammalian CTA orthology.** **a**, Genome-wide candidate "
            f"yields and sex-restriction classes across human ({hc['cta']}), dog ({dc['cta']}), and mouse "
            f"({mc['cta']}). **b**, Conserved mammalian CTA orthologs ({orth_2plus}/{orth_total} "
            f"≥2-species groups; {orth_3} conserved across all three mammals: {tri_ital}).",
            "fig:species",
            width=r"0.95\textwidth",
        )
    )
    tex_lines.append(
        _tex_table(
            [
                "Species",
                "Reference",
                "Groups (Loci)",
                "Tumor Scope",
                "CTA (Sex)",
                "CA",
                "RA",
                "Other",
                "Unsafe",
            ],
            t5_species_rows,
            "p{2.3cm} p{2.0cm} p{1.8cm} X p{2.4cm} r r r r",
            "Unified genome-wide OncoRef screening yields across human, domestic dog, and laboratory mouse.",
            "tab:species",
        )
    )
    for p in res_2_6[1:]:
        tex_lines.append(_md_to_tex_inline(p) + "\n")

    tex_lines.append(r"\section{Discussion}")
    for p in discussion_paras:
        tex_lines.append(_md_to_tex_inline(p) + "\n")

    tex_lines.append(r"\section{Methods}")
    for sub_title, sub_body in methods_subsections:
        tex_lines.append(f"\\textbf{{{_tex_esc(sub_title)}.}} {_md_to_tex_inline(sub_body)}\n")

    tex_lines.append(r"\section{Data and Code Availability}")
    tex_lines.append(_md_to_tex_inline(data_avail_para) + "\n")

    tex_lines.extend(
        [
            r"\section*{References}",
            r"\footnotesize",
            r"\begin{enumerate}",
            r"\setlength{\itemsep}{1.5pt}",
        ]
    )
    for auth, rest in REFERENCES:
        tex_lines.append(f"\\item {_md_to_tex_inline(f'{auth} {rest}')}")
    tex_lines.extend([r"\end{enumerate}", r"\end{document}"])

    tex_text = "\n".join(tex_lines) + "\n"
    return md_text, tex_text
