# Audit of prognostic gene-expression signatures in pancreatic ductal adenocarcinoma

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25478448.svg)](https://doi.org/10.5281/zenodo.25478448)

Code and derived tables for a systematic audit of **159 evaluable multigene prognostic
signatures** in PDAC, drawn from **387 unique eligible reports** (214 with extractable
scoring coefficients, 55.3%, including coefficients for ordered gene-pair indicators).
For each signature we extracted the published coefficients, recomputed discrimination in
cohorts that did not contribute to its development, compared it with expression-matched
random gene sets, and assessed clinical increment against stage-based baselines.

**Release:** v1.5 (22 December 2026), 159 signatures / 583 eligible signature–cohort pairs.
The previous 160-model release is tag `v1.4` and remains in the same Zenodo series.

**Data sharing.** The repository includes a harmonised, de-identified sample-level clinical
table (`04_tables/SR_clin_harmonized.csv`) assembled from TCGA-PAAD, E-MTAB-6134,
GSE85916, GSE62452 and GSE57495 (671 rows). It contains cohort, sample accession,
overall survival time and event, age, sex, stage, grade and T stage; it contains no
direct identifiers. GSE85916 has no staging data and is not represented in the
staging-based increment analysis. Source cohorts and their access conditions are
listed in the Data sources section. Processed expression matrices are not distributed
because of size and must be downloaded and processed by the user.

---

## Headline numbers (primary analysis)

| Quantity | Value |
|---|---|
| Eligible reports / with coefficients / main analysis | 387 / 214 (55.3%) / **159** |
| Eligible signature–cohort pairs | 583 |
| Median C-index in independent cohorts | **0.5490** (95% CI 0.5405–0.5546) |
| Interquartile range | 0.52765–0.57425 |
| Reaching 0.55 / 0.60 | 79/159 (49.7%) / 8/159 (5.03%) |
| Reproducibility level 3 / borderline / level 2 | 36 / 1 / 122 |
| Random-gene null (159 signatures, 2,000 draws, seed 20261207) | 51/159 nominal (32%) and 16/159 Benjamini–Hochberg adjusted (10%); median gain 0.0193; median empirical p 0.177 |
| Clinical increment (150 signatures, 434 pairs, 3 non-overlapping cohorts) | fixed +0.0466 (95% CI 0.0382–0.0517); re-estimated +0.0545; reverse +0.0146 |
| PROBAST (primary mapping) | 29 high / 130 unclear / 0 low; sensitivity 1 152/7; sensitivity 2 132/27 |
| Strict two-GEO vs three-cohort clinical sensitivity | 0.0095 vs 0.0444 (113 signatures; paired difference −0.0322) |

The 582-pair and 580-pair eligibility scenarios gave the same median (0.5490), 79
signatures at 0.55 and eight at 0.60. The three-scenario paired TCGA difference was
0.1010.

### Changes from the 160-model release

- PMID **34956177** was removed: its published score is ten ordered gene-pair indicators,
  not nine continuous single-gene weights.
- Nine **GSE62452** pairs were removed because candidate screening used **GSE28735** or
  the overlapping **GSE183795** series.
- **GSE57495** was restored for PMID **41073999**.
- Recorded TCGA roles were updated for PMIDs 42184045 (development), 30710069 (validation)
  and 42329507 (unrecorded).
- Three gene counts (6, 16 and 4) were recovered from the implementation table.
- Compared with the 160-model baseline, 13 pairs were removed and one pair was added
  (595 − 13 + 1 = 583).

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
Processed matrices belong in `01_data/processed/` (not distributed because of size).

---

## Repository layout

```text
01_data/processed/   place downloaded matrices here (empty in this repository)
02_scripts/          current 159-model analysis scripts
03_figures/          10 final TIFF figures (manuscript numbering, Fig1–Fig8 + FigS14/FigS15)
04_tables/           derived tables and supplementary tables
04_复跑依据/          portable precision/S10 reproduction package and public reproduction notes
```

### Tables

`04_tables/` contains the supplementary tables S1, S3–S7, S9–S11b, S14–S17, `Guide.md`
and the public `PRISMA_2020_checklist.csv`, plus the model-level tables:

- `S4_models.csv` — authoritative 159-model / 583-pair eligibility table. The `use_`
  fields are authoritative. The `primary_analysis` column is the unrounded median of
  eligible cohort scores; `primary` is the historical four-decimal display value.
- `S5_key_numbers.csv` — key numbers with denominators and sources.
- `S10_permutations.csv` — 11 permutation tests (20,000 permutations each).
- `S14.csv` — patient-level bootstrap intervals for the eight signatures at 0.60.
- `S15_PROBAST.csv` — 20 signalling questions and domain ratings per model.
- `S17_null_distribution.csv` — 2,000-draw random-gene null results per signature.
- `SR_W5_unified_159_commoncase_20261222.csv` — 434 clinical model–cohort records with
  common-case counts; patient-set hashes are not included in this public table.
- `SR_clin_harmonized.csv` — the 671-row de-identified clinical table.
- `SR_pairs_for_R_v161.csv` — original gene–coefficient source table (used only to
  generate the 159-model whitelist-filtered `SR_pairs_for_R_v159_20261222.csv`; old
  161-model results are not analysis inputs).
- `SR_whitelist_159_20261222.csv`, `SR_pairs_for_R_v159_20261222.csv`,
  `SR_main_decontam_159_20261222.csv`, `Cindex_by_cohort_159x5_20261222.csv` —
  intermediate tables generated by `build_inputs_159_20261222.py`.
- `Figure9_matrix_159x5_20261222.csv` and `Figure9_spearman_159_20261222.csv` —
  Figure 8 inputs.

### Figures

`03_figures/` holds the ten final TIFF figures (RGB, LZW; Fig3 400 dpi, others 320 dpi):
`Fig1_flow.tiff`, `Fig2_cohorts.tiff`, `Fig3_roles.tiff`, `Fig4_null.tiff`,
`Fig5_clinical.tiff`, `Fig6_PROBAST.tiff`, `Fig7_reporting.tiff`,
`Fig8_cohort_correlation.tiff`, `FigS14_intervals.tiff` and `FigS15_questions.tiff`.
Figure scripts in `02_scripts/` write regenerated PNG/PDF files to `_figtmp_159/`;
they do not overwrite the released TIFF files.

---

## Reproducing the results

The authoritative commands, dependency order, environment variables and frozen-input
hashes are in `04_复跑依据/复跑命令.md`.

### Precision table and S10 (provided and verified in this release)

```powershell
python -B 04_复跑依据/复现包/scripts/A_precision_unify_20261222.py --s4 04_复跑依据/复现包/inputs/S4_models_C1_frozen.csv --outdir _outputs/A_precision --only-precision-s10
```

`--only-precision-s10` generates `A_159行精度对照.csv`, `A_S10_permutations.csv`,
`A_S10_counts.csv` and `A_运行记录.json`, and skips scenarios, strata, role-pair
summaries and bootstrap. Missing analysis values raise an error; the script never
falls back to the display column `primary`. The frozen input
`04_复跑依据/复现包/inputs/S4_models_C1_frozen.csv` is the submission S4 before
`primary_analysis` was appended; it is not the submission S4.

### Other analyses

The remaining scripts are in `02_scripts/` and require the processed expression
matrices and survival table placed in `01_data/processed/` under the source data-use
conditions. `02_scripts/S14_intervals_159_20261222.R` writes
`04_tables/S14_159_20261222.csv`; `02_scripts/reanalysis_null_sig_par_159_det_20261222.R`
writes `04_tables/SR_random_null_sig_159_det_B2000.csv` (the published
`S17_null_distribution.csv` is the same result with `s4_id` appended);
`02_scripts/s104b_W5_159_commoncase_20261222.R` writes the 434-row clinical table.
Figure 3 must be run with `--plot` and reads only `04_tables/S4_models.csv`
`primary_analysis`. Full commands are in `04_复跑依据/复跑命令.md`.

The published precision/S10 outputs were verified in a clean directory with the
frozen input; see the `04_复跑依据/复现包/` inputs and hashes in `复跑命令.md`.
Historical 160-model scripts and tables are preserved by tag `v1.4` and are not part
of the current execution chain.

---

## Environment

- R 4.2.2: `survival`, `qs`, `parallel`, `digest`
- Python 3.13.16: `numpy` (2.5.5), `matplotlib`; `reportlab` for the Figure 3 PDF
- Seeds are set explicitly. The S17 null uses a deterministic per-signature seed derived
  from base seed 20261207 and the signature ID; NW=9 and NW=4 give identical per-ID
  results for all 159 signatures.

## Licence

Code: MIT (see `LICENSE`). Derived tables in `04_tables/`: CC-BY-4.0.

## Registration

PROSPERO CRD420261602870 (v1.0, 3 December 2026; v1.1, 7 December 2026).

## Citation

Version v1.5 of the 159-signature audit. Zenodo DOI for all versions:
https://doi.org/10.5281/zenodo.25478448. Release:
https://github.com/2718609401-star/PDAC-signature-audit/releases/tag/v1.5.
