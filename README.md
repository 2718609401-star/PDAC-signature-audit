# Audit of prognostic gene-expression signatures in pancreatic ductal adenocarcinoma

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25478449.svg)](https://doi.org/10.5281/zenodo.25478449)

Code and derived tables for a systematic audit of **160 evaluable multigene prognostic
signatures** in PDAC, drawn from **387 unique eligible reports** (214 with extractable gene
coefficients, 55.3%). For each signature we extracted the published coefficients, recomputed
discrimination in cohorts that did not contribute to its development, compared it with
expression-matched random gene sets, and assessed clinical increment against stage-based
baselines.

**Data sharing.** The repository includes a harmonised, de-identified sample-level clinical
table (`04_tables/SR_clin_harmonized.csv`) assembled from TCGA-PAAD, E-MTAB-6134,
GSE85916, GSE62452 and GSE57495 (671 rows). It contains cohort, sample accession,
overall survival time and event, age, sex, stage, grade and T stage; it contains no
direct identifiers. GSE85916 has no staging data and is not represented in the staging-based increment analysis. Source cohorts and their access conditions are
listed in the Data sources section. Processed expression matrices are not distributed
because of size and must be downloaded and processed by the user.

---

## Headline numbers (primary analysis)

| Quantity | Value |
|---|---|
| Eligible reports / with coefficients / main analysis | 387 / 214 (55.3%) / **160** |
| Eligible signature–cohort pairs | 595 |
| Median C-index in independent cohorts | **0.5495** (95% CI 0.5405–0.5553) |
| Interquartile range | 0.528–0.574 |
| Reaching 0.55 / 0.60 | 80/160 (50.0%) / 7/160 (4.38%) |
| Reproducibility level 3 / borderline / level 2 | 36 / 1 / 123 |
| Random-gene null (160 signatures, 2,000 draws, seed 20261207) | observed 0.55005 vs null 0.5305; median gain 0.0191; 50/160 nominal (31%) and 16/160 Benjamini–Hochberg adjusted (10%) |
| Clinical increment (151 signatures, 437 pairs, 3 non-overlapping cohorts) | fixed +0.0463 (95% CI 0.0370–0.0514); re-estimated +0.0543; reverse +0.0144 |
| PROBAST (provisional, combined) | 29 high / 131 unclear / 0 low; sensitivity 1 (Q4.5 PN alone) 153/7; sensitivity 2 (broad Q4.2) 133/27 |

An older analysis of 125 signatures (median 0.547) is superseded; earlier scripts and
tables are retained for provenance but **do not reproduce the submitted results**.

---

## Data sources

| Cohort | Source | Accession | Use |
|---|---|---|---|
| TCGA-PAAD | GDC Data Portal | https://portal.gdc.cancer.gov | comparator / development for most |
| E-MTAB-6134 | ArrayExpress / BioStudies | E-MTAB-6134 | independent |
| GSE62452 | NCBI GEO | GSE62452 | independent |
| GSE57495 | NCBI GEO | GSE57495 | independent |
| GSE85916 | NCBI GEO | GSE85916 | independent |
| GSE183795 | NCBI GEO | GSE183795 | excluded (overlaps GSE62452; r = 0.86) |
| GSE28735 | NCBI GEO | GSE28735 | excluded (first 90 samples overlap GSE62452) |

Access conditions: TCGA-PAAD data are available from GDC under the TCGA data use
certification; E-MTAB-6134 is available from BioStudies/ArrayExpress; the GSE series are
available from NCBI GEO under their respective data-use terms. Users must comply with
the conditions of each source database when reusing the harmonised clinical table.
GSE28735 and GSE183795 were excluded after checking GEO records; the primary analysis
uses five cohorts and the clinical increment uses the three with pathological stage.
Processed matrices belong in `01_data/processed/` (not distributed because of size).

---

## Repository layout

```
01_data/processed/   place downloaded matrices here (empty in this repository)
02_scripts/          analysis scripts, R 4.2.2 and Python 3.11+
03_figures/          final figures (manuscript numbering, Fig1–Fig8 + FigS14/FigS15)
04_tables/           derived tables: SR_* (study level), PROBAST_*, S4/S5/S17 ...
```

**Figures.** `03_figures/` holds the submitted versions of the ten figures (PDF + PNG).
Scripts that regenerate them from `04_tables/`:

| Figure | Script | Input |
|---|---|---|
| Fig1 | `02_scripts/fig1_redraw_20261221.py` | flow counts fixed in the manuscript (387 / 173) |
| Fig2, Fig5, Fig7, FigS14 | `02_scripts/figs_redraw_20261216.py` | `S4_models.csv`, `S15_PROBAST.csv`, `S11_reporting.csv`, `S14.csv`, `SR_W5_unified_161_nooverlap.csv` |
| Fig6 (PROBAST domains), FigS15 (signalling questions) | `02_scripts/fig6_s15_tiff_20261221.py` | `S15_PROBAST.csv` (final two-reviewer ratings) |
| Fig3 | `02_scripts/fig3_roles_20261221.py --plot` | `S4_models.csv` (also prints the three bootstrap intervals) |
| Fig4 | `02_scripts/fig4_redraw_20261218.py` | `SR_random_null_sig_161_B2000.csv` |
| Fig8 | `02_scripts/fig8_cohort_correlation_20261216.py` | `Figure9_matrix_161x5.csv` (file name keeps the legacy Fig9 suffix) |

**Legacy scripts.** `s102_fig9_161.py`, `s103_stats_161.py`, `s105_fig6_nooverlap.py` and
`s21_clin_harmonize.R` read earlier input tables and reproduce superseded results; do not
use them to regenerate the submitted outputs. `s102_fig9_161.py` rebuilds the correlation
matrix from old tables and must not be used for Fig8; use
`fig8_cohort_correlation_20261216.py` instead.

Scripts are numbered in execution order. Earlier versions (`_v31`, `_v40`, ...) are
retained so that the sequence of decisions is visible. Files with a `_161` suffix are
the current analysis set (160 signatures after the final exclusions); files without it are legacy.

---

## Reproducing the submitted numbers

```bash
# 1. Place processed matrices in 01_data/processed/ (see Data sources)

# 2. Model-level inputs for the 160 signatures
#    SR_pairs_for_R_v161.csv (gene–coefficient pairs),
#    SR_whitelist_161.csv, SR_main_layered_v2_161.csv

# 3. Descriptive statistics / C-index summaries (Python)
# NOTE: s103_stats_161.py is legacy; use 78_report scripts / frozen tables instead

# 4. Random-gene null distribution: 2,000 draws, 10 workers (~12 min)
#    Reads the eligible cohort list per signature from SR_main_decontam_161.csv;
#    applies the same 80% gene-coverage rule to observed and random scores; keeps
#    p values unrounded before Benjamini–Hochberg adjustment.
NULL_B=2000 NW=10 SKIP_SENS=TRUE Rscript 02_scripts/reanalysis_null_sig_par_161.R

# 5. Clinical increment, three non-overlapping cohorts with stage
Rscript 02_scripts/s104_W5_unified_161_nooverlap.R

# 6. Figures (run from the repository root)
python 02_scripts/fig1_redraw_20261221.py
python 02_scripts/figs_redraw_20261216.py
python 02_scripts/fig3_roles_20261221.py --plot   # needs reportlab + Windows Arial for the PDF
python 02_scripts/fig4_redraw_20261218.py
python 02_scripts/fig8_cohort_correlation_20261216.py
```

Following source review, we excluded 14 signature–cohort pairs across 12 signatures, comprising
12 historically flagged pairs, one additional outcome-driven cut-off exclusion and one additional
sample-overlap exclusion. This left 595 eligible signature–cohort pairs. One signature fell below
the 0.55 threshold (39279964, 0.5503 to 0.5341) and the seven signatures reaching 0.60 were
unchanged. Undetected sample overlap or development use may still affect the remaining estimates.

---

## Environment

- R 4.2.2: `survival`, `qs`, `parallel`
- Python 3.11+: `numpy`, `matplotlib` (figures); `reportlab` (Fig3 PDF)

Seeds are set explicitly. The parallel null-distribution script uses
`clusterSetRNGStream` with seed 20261207, so results are reproducible for a fixed worker
count. The sign-flip sensitivity analysis consumes the random stream differently and
shifts the median gain by about 0.0005; both runs use the same recorded seed.

---

## Licence

Code: MIT (see `LICENSE`). Derived tables in `04_tables/`: CC-BY-4.0.

## Registration

PROSPERO CRD420261602870 (v1.0, 3 December 2026; v1.1, 7 December 2026).
