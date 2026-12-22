# Supplementary material for the revised working analysis

**Version note.** S3–S6, S10, S11, S14, S15, S17 and the corresponding figures reflect the 159-model main analysis after the 2026-12-22 adjudication: PMID 34956177 was excluded for an incompatible ordered gene-pair score, nine GSE62452 pairs were excluded because candidate screening used GSE28735 or the overlapping GSE183795 series, and GSE57495 was restored for PMID 41073999. S17 and Figure 4 were re-run on the 159-signature set (2,000 draws per signature, seed 20261207).

**Numbering.** Supplementary items retain the working analysis identifiers used
throughout the audit. Submission numbering follows BMC "Additional file 1–18": Additional
file N corresponds to Table N for N = 1–16, Additional file 17 is the Guide and
Additional file 18 is the PRISMA 2020 checklist. Working
IDs S14 and S15 denote both a table and a figure; the figures are supplied as Supplementary
Figures 1 and 2 (working Figures S14 and S15). The mapping to submission numbering is:

| Working ID | Submission No. | Content |
|---|---|---|
| S1 | Table 1 | Search strategy and provenance |
| S3 | Table 2 | Cohorts and sample mapping |
| S4 | Table 3 | Model characteristics (159 signatures) |
| S5 | Table 4 | Key numbers and provenance |
| S6 | Table 5 | PROBAST mapping rules |
| S7 | Table 6 | Screening agreement gap |
| S9 | Table 7 | Strict level-3 assessment (36 reports) |
| S10 | Table 8 | Permutation tests |
| S11 | Table 9 | Reporting frequency (11 items) |
| S11b | Table 10 | Reporting by model |
| S14 | Table 11 | Cohort bootstrap intervals |
| S15 | Table 12 | PROBAST signalling questions |
| S16 | Table 13 | Code availability (two reviews) |
| S16b | Table 14 | Complementary code review records |
| S16c | Table 15 | Code follow-up evidence |
| S17 | Table 16 | Random-gene null distribution (re-run after the additional exclusions) |

Main figures are numbered consecutively Figures 1-8 in both the working set and the
submission; figure numbers were made continuous on 18 December 2026 (former working
numbers 6/7/8/9 are now 5/6/7/8). Supplementary Figures S14 and S15 correspond to
Supplementary Figures 1 and 2.

Read CSV files as UTF-8 with BOM. Identifiers are PMIDs or DOIs stored as text. Supplement numbering follows the working manuscript. Only files used in this revision are included.

- S1 documents the search. S3 concerns the five primary cohorts. Its available score counts include measurements that did not enter a particular signature's independent median. GSE183795 was excluded from the clinical analysis.
- S4 contains 583 eligible pairs for 159 signatures. The 160-model baseline contained 595 pairs after 14 documented exclusions (12 historical flags, one outcome-driven cut-off exclusion for PMID 43112334 x GSE57495, and one sample-overlap exclusion for PMID 39430819 x GSE62452). In this revision, nine GSE62452 pairs were removed because candidate screening used GSE28735 or the overlapping GSE183795 series (PMIDs 34887861, 37371833, 42729487, 42920552, 33015155, 41816588, 35035831, 38125471, 42184045), four pairs for PMID 34956177 were removed because its published score uses ordered gene-pair indicators, and one pair (PMID 41073999 x GSE57495) was restored: 595 - 9 - 4 + 1 = 583. Each use_ field specifies inclusion. Three gene counts were recovered from the implementation table and are flagged in gene_count_source. Blank cohort scores are unavailable. Ledger proxies are administrative role labels. The 12 source-reviewed historical flags are recorded in prior_exclusion_still_counted; the 18 rows that carried an unresolved historical flag now record the 2026-12-22 decision in basis (nine GSE62452 exclusions, two B-class decisions, five C-class retentions and two D-class role updates). The use_ fields are authoritative for the primary analysis. primary_analysis is the unrounded median of the eligible cohort scores; primary is the historical four-decimal display value. Cohort values are entered at the precision recorded in the table.
- S6 documents the PROBAST mapping. S7 records the missing paired screening decisions. S9 covers the 36 level-3 reports, excluding the borderline report. Y indicates information detected, P indicates partial information and N means no information identified in the materials available. An identifier source is insufficient to establish its version. Both additional reproducibility criteria are needed to pass.
- S10 reports independent reruns using the tabulated scores in S4. The subgroup statistic is the difference of medians. Paired tests use the median of within-signature differences. Available pairs require both measurements. Counted pairs additionally require use_ = Y for the non-TCGA cohort. The three subgroup tests and each of the two sets of four paired comparisons are separate Bonferroni families. The size analysis uses the completed gene counts. The level comparison excludes one borderline record. The paired tests use the S4 cohort score columns directly and do not pass through primary or primary_analysis; medians are not rounded before use.
- S11 and S11b cover presence of reporting items. Y indicates detection and N indicates no detection. LASSO includes other penalised methods. Events concerns event counts. Independent refers to reported independent prognostic value. The 119 earlier records were retained and the added review also used available supplementary material.
- S14 gives the fixed point estimate and bootstrap interval. The bootstrap median is a diagnostic. The check field records agreement within 0.01, without changing a point estimate.
- S15 contains 20 responses per model. Y, PY, NI, PN and N denote yes, probably yes, no information, probably no and no. The added batch is provisional. D3 for PMID 26247463 applies to development only.
- S17 reports the re-run random-gene null for all 159 signatures (2,000 draws per signature; seed 20261207; BH applied to unrounded p values). The s4_id field links each row to S4. The flip fields are placeholders.
- S16 summarises two access reviews. In the complementary review A denotes accessible study code in a repository, B supplementary code or a log, C request only and D no accessible study code located. S16b lists the complementary records. S16c reports follow-up evidence separately. Neither availability nor a log establishes runnable reproduction.

For the working summaries, bootstrap resampling used S4 row order after selecting signatures, 5,000 resamples with replacement and linear percentile limits. NumPy PCG64 used SeedSequence([20261218, j]) with j = 101 for all signatures, 102 for paired differences and 103 for level 3. The resampling unit was the signature, including for paired differences. The working summaries and bootstrap read primary_analysis, not the display column primary.
