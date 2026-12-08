# Audit of prognostic gene-expression signatures in pancreatic ductal adenocarcinoma

Code and derived tables for a systematic audit of 125 published multigene prognostic
signatures in PDAC. For each signature we extracted the published gene coefficients,
recomputed discrimination in cohorts that did not contribute to its development, compared
it with expression-matched random gene sets, and asked whether it adds prognostic
information beyond routine clinical variables.

**This repository contains no patient data.** All expression and clinical data are public
and must be downloaded by the user (see *Data sources*).

---

## Data sources

| Cohort | Source | Accession |
|---|---|---|
| TCGA-PAAD | GDC Data Portal | https://portal.gdc.cancer.gov |
| E-MTAB-6134 | ArrayExpress / BioStudies | E-MTAB-6134 |
| GSE183795 | NCBI GEO | GSE183795 |
| GSE62452 | NCBI GEO | GSE62452 |
| GSE57495 | NCBI GEO | GSE57495 |
| GSE85916 | NCBI GEO | GSE85916 |
| GSE28735 | NCBI GEO | GSE28735 — **excluded**; its first 90 samples overlap GSE62452 |

Processed matrices are expected in `01_data/processed/` with the filenames referenced in
`02_scripts/reanalysis_null_sig_par.R`: `tcga_paad_expr.qs`, `emtab6134_symbol.rds`,
`gse183795_symbol.rds`, `gse62452_expr.qs`, `gse57495_expr.qs`, `gse85916_symbol.rds`.
They are not distributed here because of size; all derive from the accessions above.

---

## Repository layout

```
01_data/processed/   place downloaded matrices here (empty in this repository)
02_scripts/          analysis scripts, R 4.2.2 and Python 3.11
03_figures/          Figures 1-6
04_tables/           derived tables: SR_* (study level), PROBAST_*, Supplementary_*
```

Scripts are numbered in execution order. Earlier numbers exist as multiple versions
(`_v31`, `_v40`, ...); all are retained so that the sequence of decisions is visible.

---

## Analysis pipeline

| Step | Script | Output |
|---|---|---|
| 1. Extract gene–coefficient pairs from full texts | `s06_extract_pairs_v40.py` | `SR_pairs_for_R_v43.csv` |
| 2. Model-level master table | `s10_model_master.py`, `s10b_cohort_role.py` | `SR_model_master.csv` |
| 3. Cancer-type audit (12 non-PDAC records removed) | `s14_cancer_type_audit.py` | Supplementary Table S2 |
| 4. Remove development-cohort contamination | `s15_decontam.py` | `SR_main_decontam.csv` |
| 5. Reproducibility grading, levels 1–4 | `s31_L3_prescreen.py`, `s33_L3_classify.py`, `s37_human_verdict.py` | `SR_main_layered_v2.csv` |
| 6. Harmonise clinical variables | `s21_clin_harmonize.R` | `SR_clin_harmonized.csv` |
| 7. Cross-cohort C-index, paired comparison, null plot | `s17_fig23.R` | Figures 2–4 |
| 8. Random-signature null distribution | `reanalysis_null_sig_par.R` | `SR_random_null_sig_B2000.csv` |
| 9. Clinical increment, 423 pairs | `s43_W5_sweep.R` | `SR_W5_sweep111.csv` |
| 10. Optimism correction | `s61_W5_optimism.R` | `SR_W5_optimism_20261207.csv` |
| 11. Cohort with grade but no stage | `s64_W5_EMTAB_grade.R` | `SR_W5_EMTAB_grade.csv` |
| 12. PROBAST, 20 items × 125 models | `s44_probast_worksheet.py`, `s60_probast_master.py` | `PROBAST_master_20261207.csv` |
| 13. Figures | `s50_fig1_flow.py`, `s20_fig5.R`, `s62_fig6_v2.R`, `s54_probast_fig7_8.R` | `03_figures/` |
| 14. Supplementary tables | `s55_build_suppl_tables.R`, `s65_make_S8_docx.py` | `04_tables/Supplementary_*` |

---

## Reproducing the headline numbers

```bash
# 1. Place processed matrices in 01_data/processed/ (see Data sources)

# 2. Null distribution: 2,000 draws, 12 workers (~11 min on 24 cores)
NULL_B=2000 NW=12 SKIP_SENS=TRUE Rscript 02_scripts/reanalysis_null_sig_par.R

# 3. Clinical increment across four cohorts
Rscript 02_scripts/s43_W5_sweep.R

# 4. Optimism correction, 300 bootstrap resamples
OPT_B=300 Rscript 02_scripts/s61_W5_optimism.R

# 5. Figures
Rscript 02_scripts/s17_fig23.R
Rscript 02_scripts/s62_fig6_v2.R
```

Expected values:

| Quantity | Value |
|---|---|
| Signatures in main analysis | 125 of 166 with extractable coefficients |
| Median C-index in independent cohorts | 0.547 (95% CI 0.541–0.554) |
| Median gain over expression-matched null | +0.017; 24/125 significant after BH (q < 0.05) |
| Median ΔC over stage + grade + age | 0.0417 across 423 pairs; 0.0308 after optimism correction (313 pairs) |

---

## Environment

- R 4.2.2: `survival`, `qs`, `ggplot2`, `parallel`, `patchwork`
- Python 3.11: `pandas`, `python-docx`, `matplotlib`

Seeds are set explicitly in each script. The parallel null-distribution script uses
`clusterSetRNGStream`, so results are reproducible for a fixed worker count. Runs with
and without the sign-flip sensitivity analysis consume the random stream differently,
which shifts the median gain by about 0.0005; the values above come from the run without
sign flipping, and both are reported in the manuscript.

---

## Licence

Code: MIT (see `LICENSE`). Derived tables in `04_tables/`: CC-BY-4.0.

## Registration

PROSPERO CRD420261602870 (v1.0, 3 December 2026; v1.1, 7 December 2026).
