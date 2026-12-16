# Audit of prognostic gene-expression signatures in pancreatic ductal adenocarcinoma

Code and derived tables for a systematic audit of **160 evaluable multigene prognostic
signatures** in PDAC, drawn from 392 eligible reports (214 with extractable gene
coefficients). For each signature we extracted the published coefficients, recomputed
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
| Eligible reports / with coefficients / main analysis | 392 / 214 / **160** |
| Median C-index in independent cohorts | **0.5502** (95% CI 0.5405–0.5560) |
| Interquartile range | 0.527–0.574 |
| Reaching 0.55 / 0.60 | 81/160 (50.6%) / 7/160 (4.38%) |
| Reproducibility level 3 / borderline / level 2 | 36 / 1 / 123 |
| Random-gene null (159 evaluable in the earlier run; 158 after final exclusions) | observed 0.550 vs null 0.531; gain 0.019; 19/158 adjusted significant |
| Clinical increment (151 signatures, 437 pairs, 3 non-overlapping cohorts) | fixed +0.0463 (95% CI 0.0370–0.0514); re-estimated +0.0543; reverse +0.0144 |
| PROBAST (provisional, combined) | 34 high / 126 unclear / 0 low |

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
02_scripts/          analysis scripts, R 4.2.2 and Python 3.11
03_figures/          figures
04_tables/           derived tables: SR_* (study level), PROBAST_*, Supplementary_*
```

**Legacy scripts.** `s102_fig9_161.py`, `s103_stats_161.py`, `s105_fig6_nooverlap.py` and `s21_clin_harmonize.R` read earlier input tables and reproduce superseded results; do not use them to regenerate the submitted outputs. The final figures were produced with `fig4_redraw_20261216.py` and `fig9_redraw_20261216.py` from the frozen tables.

Scripts are numbered in execution order. Earlier versions (`_v31`, `_v40`, ...) are
retained so that the sequence of decisions is visible. Files with a `_161` suffix are
the current analysis set; files without it are legacy.

---

## Reproducing the submitted numbers

```bash
# 1. Place processed matrices in 01_data/processed/ (see Data sources)

# 2. Model-level inputs for the 160 signatures
#    SR_pairs_for_R_v161.csv (954 gene-coefficient pairs),
#    SR_whitelist_161.csv, SR_main_layered_v2_161.csv

# 3. Descriptive statistics / C-index summaries (Python)
# NOTE: s103_stats_161.py is legacy; use 78_report scripts / frozen tables instead

# 4. Random-gene null distribution: 2,000 draws, 10 workers (~12 min)
NULL_B=2000 NW=10 SKIP_SENS=TRUE Rscript 02_scripts/reanalysis_null_sig_par_161.R

# 5. Clinical increment, three non-overlapping cohorts with stage
Rscript 02_scripts/s104_W5_unified_161_nooverlap.R

# 6. Figure 9 (rank correlations across five cohorts)
python 02_scripts/fig9_redraw_20261216.py

# 7. Figure 6 (clinical increment)
# s105_fig6_nooverlap.py is legacy (hardcodes 152 signatures / 438 pairs); see Legacy scripts above
```

Three signatures with source-text evidence of development-cohort reuse were handled by
removing the affected cohorts (PMID 34095229, 26247463, 43112334); all remained
evaluable and none crossed a reporting threshold, so the headline numbers were unchanged.

---

## Environment

- R 4.2.2: `survival`, `qs`, `parallel`
- Python 3.11+: `numpy`, `matplotlib`

Seeds are set explicitly. The parallel null-distribution script uses
`clusterSetRNGStream`, so results are reproducible for a fixed worker count. The
sign-flip sensitivity analysis consumes the random stream differently and shifts the
median gain by about 0.0005; both runs use the same recorded seed.

---

## Licence

Code: MIT (see `LICENSE`). Derived tables in `04_tables/`: CC-BY-4.0.

## Registration

PROSPERO CRD420261602870 (v1.0, 3 December 2026; v1.1, 7 December 2026).
