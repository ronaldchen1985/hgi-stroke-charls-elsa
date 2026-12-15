# Analysis Code — Reproduction Guide

Manuscript: *Hemoglobin glycation index and incident stroke in middle-aged and older adults:
prospective evidence from the CHARLS and ELSA cohorts with internal and external consistency
evaluation* (Diabetes Research and Clinical Practice, manuscript DIAB-D-26-04652; revision R2, December 2026).

> **Revision R2 note (editorial methodological comments):** three scripts were added — nested likelihood-ratio model comparisons of HbA1c / FPG / HGI (alone and in combination) with C-index contrasts (Table S3); P85/P95 cut-off sensitivity analyses in all four analytic sets (Figure S4, Table S5); and a cross-cohort forest plot of model-3 and HbA1c-adjusted estimates with interaction P values and HbA1c-adjusted fixed-effect pooling (Figure S1, Table S5). Pooled HbA1c-adjusted key test: HR 1.355 (1.079–1.701); without diabetes: HR 1.502 (1.150–1.963); both I² = 0%. Supplementary items are numbered in order of first citation in the main text; mapping from the previous submission: Tables S4→S1, S6→S2, S9→S3, S8→S4, S10→S5, S1→S6, S3→S7, S2→S8, S7→S9, S5→S10; Figures S4→S1, S1→S2, S2→S3, S3→S4.

> **Revision R1 note:** in the revised manuscript, analysis identifiers were harmonized to separate them from supplementary table numbers (S1–S8): prespecified sensitivity analyses S1–S6 are now PRE1–PRE6, the unified absolute cut-off analysis is PRE7, and post hoc analyses run P1–P14 (formerly S7–S9 are P10–P12, the five-group mid-range model S17 is P13, E-values are P14); revision-added diagnostics are R1–R3. Script file names are unchanged. Table 1's "Diabetes" row is now labelled "Self-reported diabetes".

## 1. Data access (raw data are NOT included)

This study is a secondary analysis of two publicly available cohorts whose user agreements
prohibit redistribution of microdata:

- **CHARLS** (China Health and Retirement Longitudinal Study): register at
  https://charls.pku.edu.cn/ ; download Waves 1–6 (2011–2023) questionnaire data and the
  2011/2015 blood assay data.
- **ELSA** (English Longitudinal Study of Ageing): UK Data Service study number **5050**;
  nurse datasets (Waves 2/4/6/8/9) and main interview data (Waves 1–11).

The de-identified **analytic datasets** produced by the extraction scripts
(`analytic_*.csv`) accompany this code package so that every downstream step can be
verified without access to the raw data. Set the path variables at the top of each script
(`OUT_DIR`, default `D:/CHARLS/HGI_stroke`) to the folder holding these CSV files.

## 2. Environment

- R ≥ 4.0 (analyses run under R 4.6 on Windows; scripts are platform-independent)
- Packages: `survival`, `cmprsk`, `mice`, `tableone`, `dplyr`, `splines`, `metafor`
- Random seed wherever resampling is involved (multiple imputation, bootstrap): **20260903**

## 3. Pipeline overview

### 3.1 CHARLS main analysis (`R_scripts/charls/`)

| Order | Script | Purpose | Key outputs |
|---|---|---|---|
| 1 | `CHARLS_HGI_S01_data_extraction_screening.R` | Variable extraction from raw CHARLS; baseline analytic set; HGI derivation | `analytic_hgi_baseline.csv`, `analytic_delta_hgi.csv` |
| 2 | `CHARLS_HGI_W6_S01_data_extension.R` | Extension to Wave 6 (2023) follow-up; event-time rules fu_v2 / fu_v2b | `analytic_hgi_baseline_w6.csv` |
| 3 | `CHARLS_HGI_W6_S02_main_analysis.R` | Main analysis: Cox M1–M3, prespecified HbA1c key test, RCS, Fine–Gray, subgroups | main-set estimates (Table 2; Figs 2–3) |
| 4 | `CHARLS_HGI_S04_sensitivity_S1_S6.R` | Prespecified sensitivity analyses S1–S6 (incl. multiple imputation, m = 20) | Fig. S3b, Table S4 |
| 5 | `CHARLS_HGI_2015_internal_validation.R` | 2015 landmark internal-consistency set (independent blood batch, post-2015 window) | landmark estimates (Table 2) |
| 6 | `CHARLS_HGI_W6_S06_figure_table_patch_20261119.R` | Table/figure numeric patches | — |
| 7 | `CHARLS_HGI_W6_S07_HGI_SHR_mutual_20261119.R` | Mutual HGI × SHR adjustment (manuscript analysis P10) | Table S4 |
| 8 | `CHARLS_HGI_W6_S08_Evalue_interval_censoring_20261119.R` | E-values; interval-censoring refits (manuscript analysis P11) | Table S4 |
| 9 | `CHARLS_HGI_W6_S09_revision_supplementary_20261120.R` | Post hoc analyses P-series (kidney function, early events, etc.) | Table S4 |
| 10 | `CHARLS_HGI_W6_S10_2015_covariate_refit_nonDM_20261120.R` | Landmark refit with 2015-measured covariates; non-diabetic layer | Tables S7, S4 |
| 11 | `CHARLS_HGI_W6_S11_2015_definition_switch_20261120.R` | Definition-switch values (S11) | Table S4 |
| 12 | `CHARLS_HGI_W6_S12_nonDM_stratification_landmark_20261120.R` | Non-diabetic reconciliation; landmark extensions (S12) | Table S4 |
| 13 | `CHARLS_HGI_W6_S13_treatment_strata_eGFR_early_20261120.R` | Diabetes-treatment strata; eGFR; early-event exclusion | Table S4 |
| 14 | `CHARLS_HGI_W6_S14_landmark_FG_absolute_risk_Evalue_20261121.R` | Landmark Fine–Gray; absolute risk (Table S10); E-values; interaction power (MDE 1.81) | Table S10, S4 |
| 15 | `CHARLS_HGI_W6_S15_equivalence_TyG_mutual_20261121.R` | Algebraic-equivalence verification (HGI+HbA1c ≡ FPG+HbA1c); TyG mutual adjustment; AIC ladder | Table S2 |
| 16 | `CHARLS_HGI_W6_S16_Cindex_paired_test_20261121.R` | Harrell's C-indices of the model-3 base plus each marker; paired bootstrap vs HGI (B = 2,000) | Table S9 |
| 17 | `CHARLS_HGI_W6_S17_five_group_middle_reference_20261122.R` | Five-group model with mid-range (P25–P75) reference; high- and low-tail contrasts (manuscript analysis P13) | Table S4 |
| 18 | `CHARLS_HGI_W6_S18_anemia_MCV_stratification_20261122.R` | Anemia etiology stratification by MCV: HGI shift, high-tail depletion, subtype-adjusted Cox, low-end carrier analysis (manuscript diagnostics R3) | Table S4 |

### 3.2 ELSA external evaluation (`R_scripts/elsa/`)

| Order | Script | Purpose |
|---|---|---|
| 1 | `ELSA_S01_build_analytic_set.R` | Build ELSA Wave 2 analytic set (fasting FPG + HbA1c, stroke-free, ≥ 1 follow-up) |
| 2 | `ELSA_S02_main_analysis.R` | Cox ladder, key test, Fine–Gray, non-diabetic layer (Table 2; Fig. 2) |
| 3 | `ELSA_S03_pooled_baseline.R` | Pooled Waves 2/4/6 stratified sensitivity analysis (Table S6) |
| 4 | `ELSA_parent_cutoffs_20261215.R` | Reconstruction of ELSA parent-sample HGI cut-offs (P85/P90/P95 on the n = 3,062 parent sample) so threshold sensitivity analyses remain commensurate with the frozen P90 definition (Figure S4, Table S5) |

### 3.3 Cross-cohort meta-analysis (`R_scripts/meta/`)

- `CHARLS_ELSA_cross_cohort_meta.R`: fixed/random-effects pooling of the two independent sets
  (primary pooled estimate 1.363), the three sets, and the three non-diabetic sets (Fig. 2).
- `CHARLS_ELSA_continuous_keytest_collinearity_20261122.R`: continuous-form (per-SD) key tests
  in all three sets and the non-diabetic counterparts, numeric algebraic-equivalence
  verification, VIF / condition-index diagnostics, and fragility indices (R1/R2; Table S4).
- `CHARLS_ELSA_unified_absolute_cutoff_20261122.R`: unified absolute cut-off (HGI ≥ 0.5)
  applied across all three sets, with fixed-effect pooling (S5; Table S4).
- `CHARLS_ELSA_editor_round2_model_comparison_thresholds_20261215.R`: revision-R2 editorial
  analyses — nested likelihood-ratio tests and C-indices for HbA1c / FPG / HGI added alone and
  in combination to the model-3 base (Table S3); P85/P90/P95 cut-off sensitivity in all four
  analytic sets (Figure S4, Table S5); HbA1c-adjusted fixed-effect pooling of the two
  independent sets, overall and without diabetes (Figure S1, Table S5).

### 3.4 Figures and tables

- `figure_scripts/fig1_strobe.R` … `fig5_robust.R`: Figures 1–3 and Supplementary
  Figures S2–S3 (600-dpi TIFF).
- `figure_scripts/figS3S4_editor_20261215.R`: Supplementary Figures S4 (cut-off sensitivity)
  and S1 (cross-cohort forest plot) (600-dpi TIFF).
- `table_scripts/build_tables.R`: all manuscript and supplementary tables (CSV).

## 4. Verification anchors

Every number in the manuscript was machine-checked against the frozen result files
(audit report: `DRCP版数字核对说明_20261121.md`). Primary anchors:

- Main set: n = 8,684; 852 events; model 3 HR 1.352 (1.108–1.650); key test HR 1.337 (1.039–1.719).
- Non-diabetic: n = 7,283; 681 events; model 3 HR 1.475 (1.147–1.896).
- Pooled CHARLS 2011 + ELSA: HR 1.363 (1.136–1.635), I² = 0%.
- Pooled HbA1c-adjusted key test (CHARLS 2011 + ELSA): HR 1.355 (1.079–1.701);
  without diabetes: HR 1.502 (1.150–1.963); both I² = 0%.

## 5. Notes

- A few legacy pipeline scripts (notably the early CHARLS extraction and patch scripts)
  contain Chinese-language comments; all executable code, variable names, and output
  files are in English, and every script was syntax-checked under R 4.6.2 before release.
- Path defaults at the top of some scripts point to local Windows folders (the ELSA
  scripts use a Chinese folder name, `ELSA验证`); set `DATA_DIR` / `OUT_DIR` (ELSA:
  `D` / `O`) to your own folders before running.

Contact: Jing Tian, jingscorpio@163.com