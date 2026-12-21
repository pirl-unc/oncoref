# CTA Landscape, Population Prevalence, TMB & ICI Figure Outline

This page documents the reproducible, `pirlygenes`-parity CTA landscape plotting suite in `oncoref` ([`scripts/build_cta_landscape_figures.py`](https://github.com/pirl-unc/oncoref/blob/main/scripts/build_cta_landscape_figures.py), modular implementation under `scripts/cta_landscape/`). Every figure is rendered directly from `oncoref`-owned source matrices (`source-v5.22.17`), curated TMB/ICI/aPD-1 clinical anchors, ACS/GLOBOCAN burden weights, and Ensembl 115 background-subtracted 9-mer peptide counts, preserving `pirlygenes` visual styling, typography, deterministic non-overlapping scatter-label placement, symlog zero-preserving scales, clinical-trial sample-size opacity ramps, and colorectal tier pooling (`CRC` / `CRC_MSI` / `CRC_MSS`).

```bash
# Current default (source-v5.22.17, NUTM included, sample_qc="pass" -> 10,792 specimens, 90 source cohorts)
python scripts/build_cta_landscape_figures.py --output-dir tmp/cta-landscape/run_latest

# All-sample sensitivity (includes all 3 UNC_NUTM1 specimens and 5 QC-failing Treehouse specimens)
python scripts/build_cta_landscape_figures.py --sample-qc all --output-dir tmp/cta-landscape/run_all_samples

# Dated preprint baseline prior to the UNC_NUTM1 rebuild (NUTM excluded, sample_qc="all" -> 10,796 specimens)
python scripts/build_cta_landscape_figures.py --historical-preprint --output-dir tmp/cta-landscape/run_preprint_baseline
```

Following the linear Salmon TPM rebuild of `UNC_NUTM1` (`NUTM`) in `source-v5.22.17` (`#604`, `#945`, `#950`), no expression cohorts are excluded by default (`EXCLUDED_EXPRESSION_COHORTS = {}`). Default landscape runs apply `sample_qc="pass"`, retaining `n = 1` QC-passing `NUTM` specimen (`UNC_NUTM_03`, where all 338 cDNA-collapsed CTA features are measured and `NUTM1` reaches `10.96 TPM`, `CTAGE6` `8.79 TPM`) while excluding the 2 `high_zero_fraction` `NUTM` libraries and 5 QC-failing Treehouse specimens (`10,792` specimens across `90` source cohorts / `94` display cohorts and `26` deduplicated burden categories). `NUTM` maps into `head_and_neck` burden weighting (`n = 644`) with 1 known-negative specimen at the `>25 TPM` / `>50 TPM` / `≥p90` / `≥p95` landscape thresholds. Pass `--historical-preprint` to reproduce the dated `10,796`-specimen preprint comparison set (`NUTM` excluded, `sample_qc="all"`).

A full run generates **153 single-panel figures** (high-resolution `.png` + vector `.pdf` pairs), deduplicated patient-count and burden CSV tables, a JSON manifest (`figure-manifest.json`), an explicit exclusion policy record (`data-exclusions.json`), and uniform US Letter vector PDF books with cover, Table of Contents, and section dividers (`cta-landscape-figures.pdf` for the 53 headline figures and `cta-landscape-all-figures.pdf` for all 153 figures).

---

## Key Quantitative Takeaways (`source-v5.22.17`, `sample_qc="pass"`, `335` Human CTAs / `371` Ensembl 115 Loci → `338` Measured Matrix Features)

*(The 335 human CTA protein groups span 371 Ensembl 115 coding loci; after collapsing shared-cDNA loci and dropping loci absent from the `source-v5.22.17` pan-cancer expression matrices, 338 distinct measured features enter the pan-cancer landscape calculations across `10,792` QC-passing specimens in `90` source cohorts.)*

| Metric | Value | Headline Finding |
| --- | --- | --- |
| **US Annual Cancer Incidence Addressable (`≥p95`)** | **31.1%** (`28.5%` excl. MAGE-A/B/C) | Top CTA **`PRAME` (`10.5%`)**, followed by **`XAGE1A/B` (`~8.0%`)**, **`MAGE-A4`**, **`RLN1`**, **`CSAG1`**, **`TGM4`**, **`MAGE-A6`**, **`CTAG2`**, **`NY-ESO-1`** (`90` cohorts → `26` deduplicated categories, `90.1%` ceiling; `41.2%` at `≥p90`) |
| **US Annual Cancer Deaths Addressable (`≥p95`)** | **27.6%** (`24.6%` excl. MAGE-A/B/C) | Top CTA **`XAGE1A/B` (`10.2%`)** driven by lung cancer, followed by **`PRAME` (`~7.1%`)**, **`MAGE-A4`**, **`MAGE-A6`**, **`CTAG2`**, **`CSAG1`**, **`NY-ESO-1`** (`83.8%` ceiling; `37.1%` at `≥p90`) |
| **Worldwide Burden Addressable (`≥p95`)** | **25.7%** incidence / **27.4%** deaths | `35.7%` / `38.1%` at `≥p90`; **`XAGE1A/B`** leads global `≥p95` mortality (`10.2%`) and **`PRAME`** leads `≥p90` (`11.6%`) |
| **Median TMB and checkpoint response** | ρ = 0.653 (41 cancer types) | The primary analysis uses a verified response rate with at least 20 patients and a source-checked median TMB. |
| **CTA coverage and median TMB** | ρ = 0.081 (67 cancer types) | The 95% bootstrap interval runs from −0.17 to 0.35. |
| **CTA coverage and checkpoint response** | ρ = 0.237 (29 types, anti-PD-1) and 0.241 (30 types, prioritized ICI) | Both intervals include zero. These associations do not measure patient-level overlap. |

---

## RNA coverage and supplementary figures in the preprint

Section 2.3 of the [antigen preprint](../preprint/index.md) compares candidate definitions on the dated `10,796`-specimen preprint comparison set (`--historical-preprint`, predating the `UNC_NUTM1` rebuild). [Figure 3](../preprint/figures/fig-definition-gains.png) separates expression within a mapped tissue lineage from ectopic expression. [Table S11](../preprint/tables/nomination-sources.csv) lists the sources used to compare nominations. [Table S5](../preprint/tables/definition-coverage.csv) gives the paired counts for every source cohort. The checkpoint analysis uses a reviewed subset of the landscape data.

1. **[Preprint Figure S3a / panel `fig13`](../preprint/figures/fig13-cta-addressable-us-mortality.png)** (`cta_addressable_us_mortality_p90`, dated `10,796`-specimen preprint baseline): Annual US cancer deaths addressable by individual CTAs and the whole CTA union (**37.0%** at `≥p90`; **27.6%** at `≥p95`; **37.1%** / **27.6%** on `source-v5.22.17` with `NUTM` and `sample_qc="pass"`).
2. **[Preprint Figure S3b / panel `fig14`](../preprint/figures/fig14-cta-addressable-us-incidence.png)** (`cta_addressable_us_incidence_p90`, dated `10,796`-specimen preprint baseline): Annual US cancer incidence addressable by individual CTAs and the whole CTA union (**41.2%** at `≥p90`; **31.1%** at `≥p95`; unchanged at **41.2%** / **31.1%** on `source-v5.22.17` with `NUTM` and `sample_qc="pass"`).
3. **[Preprint Figure S3c / panel `fig15`](../preprint/figures/fig15-cta-stacked-coverage-top20.png)** (`cta_stacked_coverage/p90_top20`): Per-cancer greedy co-occurrence-aware CTA composition across the top 20 cancer types (`≥p90`).
4. [Figure S1a](../preprint/figures/fig16-tmb-vs-ici-recapitulation.png) compares median tumor mutational burden (TMB) with objective response to immune checkpoint inhibitors (ICIs).
5. [Figure S1b](../preprint/figures/fig17-cta-coverage-vs-tmb.png) compares coverage at p90 with median TMB.
6. [Figure S1c](../preprint/figures/fig18-matched-checkpoint-response.png) compares TMB and coverage on the same cancer types within each response analysis.

[Table S2](../preprint/tables/checkpoint-sources.csv) records sources, assays, response populations, denominators and panel membership. [Table S3](../preprint/tables/checkpoint-estimates.csv) reports bootstrap intervals and sensitivity analyses. The primary sets exclude TMB proxies, means and unspecified statistics. They retain differences in assay design, case mix and variant filters. A checked source can describe a disease subset. Categories such as head and neck cancer and its HPV subtypes can overlap.

In panel a, adding the pending chordoma response gives ρ = 0.633 (42 types). Restoring proxy medians and unspecified statistics as well gives 0.642 (45 types). Removing the denominator cutoff from this mixed set gives 0.689 (61 types). Panel b uses the [reported colorectal median](https://jgo.amegroups.org/article/view/21425/html) of 4.5 mutations/Mb for 6,004 specimens. Its mixed set gives ρ = 0.129 (72 types).

The earlier [factor summary](https://github.com/pirl-unc/oncoref/blob/v1.67.27/docs/preprint/data/preprint-fig5c-factors.csv) used different cancer types across features and did not record their identities. It cannot establish a matched comparison.

---

## Complete Topic Catalog (`153` Figures)

### Topic 1 — Population Prevalence & Addressable Burden (`25` figures)

| Folder / Pattern | Variants | Purpose |
| --- | --- | --- |
| `cta_addressable/cta_addressable_us_incidence_{p95,p90,t50}{,_noMAGE}.png` | 6 | Top-40 CTAs + gold `All CTAs` union bar weighted by ACS US incidence; viridis breadth coloring |
| `cta_addressable/cta_addressable_us_mortality_{p95,p90,t50}{,_noMAGE}.png` | 6 | Top-40 CTAs + gold `All CTAs` union bar weighted by ACS US deaths |
| `cta_addressable/cta_addressable_world_incidence_{p95,p90,t50}{,_noMAGE}.png` | 6 | GLOBOCAN worldwide incidence addressability |
| `cta_addressable/cta_addressable_world_mortality_{p95,p90,t50}{,_noMAGE}.png` | 6 | GLOBOCAN worldwide mortality addressability |
| `cta_addressable/cta_burden_categories.png` | 1 | Transparency reference mapping constituent cancer cohorts into 26 deduplicated burden categories |

### Topic 2 — Per-Cancer CTA Coverage, Greedy Panels & Expression Heatmaps (`34` figures)

| Folder / Pattern | Variants | Purpose |
| --- | --- | --- |
| `cta_stacked_coverage/{p95,p95_top20,p95_bottom20,p90,p90_top20,p90_bottom20,t50}.png` | 7 | Co-occurrence-aware greedy CTA new-patient coverage colored by antigen family |
| `cta_expression_heatmaps/cta_{breadth,maxcta,size}_{median,q3,q1}{,_linear,_coarse}.png` | 21 | Top-30 cohorts × coverage-maximizing top-30 CTAs on log, linear, and clinically anchored `coarse` TPM scales |
| `cta_covering_set/cta_covering_set_{median,q3}.png` | 2 | Compact 1–10 CTA panels weighted by US annual incidence (`>30` clean TPM) |
| `cta_patient_count_heatmap/t50.png`, `cta_patient_pct_heatmap/t50.png` | 2 | Patient count and cohort-prevalence (%) heatmaps across top 40 CTAs |
| `cta_coverage_curves/t50.png`, `cta_pct_bar/GBM_t50.png` | 2 | Overlaid multi-cohort cumulative coverage curves and focus-cohort breadth bar |

### Topic 3 — TMB & Immune-Checkpoint (aPD-1 / ICI) Response Recapitulation (`25` figures)

| Folder / Pattern | Variants | Purpose |
| --- | --- | --- |
| `apd1_response/apd1_vs_tmb_ici/x{log,lin}_y{lin,log}_{minn20,alln}.png` | 8 | Broad ICI ORR vs TMB across all 4 axis scales (symlog zero-heel) with opacity-by-`n` and PD-L1 / dual-checkpoint markers |
| `apd1_response/apd1_vs_tmb_strict_pd1/x{log,lin}_y{lin,log}.png` | 4 | Strict single-agent anti-PD-1 monotherapy ORR vs TMB across all 4 axis scales |
| `apd1_response/apd1_orr_bars_{ici,strict_pd1}/{all,part*}.png` | 9 | Sorted ORR horizontal bars colored by lineage with evidence-weight opacity |
| `ici_vs_tmb/x{log,lin}_y{lin,log}.png` | 4 | Context ICI vs TMB scatters matching the CTA scatter visual grammar |

### Topic 4 — CTA Coverage & Peptide Burden vs TMB, ICI, aPD-1, US Incidence & Mortality (`60` figures)

| Folder / Pattern | Variants | Purpose |
| --- | --- | --- |
| `cta_coverage_vs_{tmb,ici,apd1,incidence_usa,mortality_usa}/{p95,p90,t50}.png` | 15 | Patient coverage plateau vs TMB (shaded `antigen-rich / mutation-poor` quadrant), ICI, strict aPD-1, US incidence, US mortality |
| `cta_mean_count_vs_{tmb,ici,apd1,incidence_usa,mortality_usa}/{p95,p90,t50}.png` | 15 | Mean active CTA RNA features per patient across all 5 axes |
| `cta_9mer_load_vs_{tmb,ici,apd1,incidence_usa,mortality_usa}/{p95,p90,t50}.png` | 15 | Mean background-subtracted CTA-specific 9-mer payload per patient across all 5 axes |
| `cta_total_tpm_vs_{tmb,ici,apd1,incidence_usa,mortality_usa}/{p95,p90,t50}.png` | 15 | Mean summed active CTA TPM per patient across all 5 axes |

### Topic 5 — Causal Drivers, Immune Exclusion & ICI Landscape Synthesis (`9` figures)

| Folder / Pattern | Variants | Purpose |
| --- | --- | --- |
| `apd1_ici_contributions/apd1_ici_factor_contributions.png` | 1 | Side-by-side Spearman ρ bars for strict anti-PD-1 vs broad ICI ORR across drivers and suppressors |
| `ici_landscape/{ici_causal_heatmap,ici_antigen_load,ici_favorability,ici_cta_metrics_heatmap}.png` | 4 | Z-scored causal heatmap sorted by ORR, composite antigen load, net ICI favorability, and 4-threshold CTA matrix |
| `apd1_causal_model/apd1_causal_factors/{standardized_drivers,predicted_vs_actual,antigen_x_exclusion_map}.png` | 3 | Standardized causal OLS (excluding circular IFN/infiltrate markers), RCC indel/ERV residual diagnostics, and 2-axis map |
| `antigen_or_suppression/antigen_or_suppression_score.png` | 1 | 2D immune-handle quadrant map (`antigen ≥1 source` vs `TGF-β/Wnt suppression`), colored by ORR and sized by `√n` |
