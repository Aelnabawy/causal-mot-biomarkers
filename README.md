# Causal MOT: causal robust biomarker discovery from cancer DNA methylation

Code for the paper **"Causal MOT: Causal Robust Biomarkers Discovery of Cancer DNA Methylation using Multi-outcome RNA Expression Transformation"**
(A. El-Nabawy, O. Alshabrawy, W. L. Woo; Northumbria University), submitted to *Artificial Intelligence in Medicine*.

Causal MoT Bio-miner selects DNA-methylation biomarkers by causal mediation. For each candidate CpG, the expression of its
target genes is transformed into one supervised outcome (the RNA MoT score), and the CpG is kept only if tissue status acts on
that outcome through its methylation: a significant natural indirect effect, at least 10% mediated, and robust to unmeasured
confounding as strong as the strongest measured clinical covariate.

## Pipeline and paper sections

| Stage | Paper section | Scripts |
| --- | --- | --- |
| Data download and cohort assembly | 3.1, 4.2 | `data/` |
| Patient-grouped folds, limma candidate pool, covariate benchmarks | 3.1, 3.2 | `pipeline/tn_v2.py` (with `BASEONLY=1`) |
| MoT transformation, causal estimation and selection | 3.3–3.5 | `pipeline/mot_v4_pilot.py` (with `V4FINAL=1`) |
| Comparators (elastic net, biotmle, HITON-PC) | 4.1 | `pipeline/ref_comp.py`, `pipeline/ref_comp.R`, `pipeline/ref_external.py`, `pipeline/ref_summary.py` |
| Classification, clinical validity | 3.6 | `pipeline/clin_*.py`, `pipeline/site_calib.py`, `pipeline/full_internal.py` |
| Causal and standard SHAP | 3.6 | `pipeline/shap_v4.py`, `interpretation/causal_shap_v4.py` |
| Causal biomarkers assessment (discovery and testing phases) | 3.7 | `pipeline/causal_factors_v2.py`, `pipeline/v4_classic_factors.py`, `pipeline/ext_gene_factors.py` |
| Pathways, meta-analysis, value of the transformation | 3.8 | `pipeline/meta_causal.py`, `pipeline/mot_value*.py`, `pipeline/why_per_cancer.py` |
| Bayesian sensitivity analysis | 3.9 | `pipeline/bayes_v4.py` |
| Figures 7 and 8 | 5 | `figures/figure7_8.py` |
| limma equivalence check | 3.2 | `checks/limma_check_python.py`, `checks/limma_check.R` |

## Data

All data are public and are not stored in this repository.

* **Discovery:** CPTAC-3 DNA methylation (Illumina EPIC) and matched RNA-seq for head and neck, pancreatic, lung adenocarcinoma,
  clear-cell renal and lung squamous cancer, from the NCI Genomic Data Commons.
* **External validation:** TCGA (HNSC, PAAD, LUAD, KIRC, LUSC) and GEO series GSE75537, GSE87053, GSE97784, GSE234379, GSE178216,
  GSE49149, GSE155353, GSE74071, GSE83842, GSE85845, GSE66836, GSE61441 and GSE206049.
* **Annotation:** CanMethDB CpG–gene maps, GENCODE v44 transcription start sites, ENCODE candidate cis-regulatory elements, and the
  probe mask of Zhou et al. (2017).

The scripts use the working directory `/tmp/redo` as their root, with the subfolders `v4/` (assembled cohorts), `runs/` (results),
`geo/`, `tcga/` and `anno/`. Place the repository there, or change the paths at the top of each script.

## Running the pipeline

For each cancer (`HN`, `PDAC`, `LUAD`, `KIRCTN`, `LSCC`):

1. Download and assemble the data with the scripts in `data/`.
2. Build the folds, candidate pools and benchmarks: `BASEONLY=1 python3 pipeline/tn_v2.py CANCER nested LDA`
3. Run Causal MoT in nested cross-validation and on all data: `V4FINAL=1 python3 pipeline/mot_v4_pilot.py CANCER nested`, then `... full`
4. Run the comparators, the clinical evaluation, the causal biomarkers assessment, SHAP and the further analyses with the scripts listed above.

Random seeds are fixed (987654321 for folds and models; 2024 for the R comparators).

## Requirements

Python 3.12 with the packages in `requirements.txt`; R 4.3.3 with the packages in `R_packages.txt`.

## Script index

### data/
| Script | Usage | Purpose |
| --- | --- | --- |
| `assemble.py` | — | Assemble a cohort from downloaded GDC files: beta -> M-values; drop CpGs with >5% missing; impute the rest |
| `assemble_v4.py` | — | v4 pre-processing (identical for all cohorts): |
| `dl_paad.sh` | — |  |
| `ext_fresh.py` | `ext_fresh.py CANCER` | One-time confirmatory test of the LOCKED v4 panels on fresh cohorts (pre-declared 2026-11-29). Usage: ext_fresh.py CANCER |
| `ext_med3.py` | `ext_med3.py CANCER` | External validation of MoT v3 locked panels (pre-declared 2026-11-28). Usage: ext_med3.py CANCER |
| `fetch_fresh.py` | — | Stream the four fresh GEO cohorts, keeping only CpGs in each cancer's locked candidate pool, plus sample annotations. |
| `fetch_kidney.py` | — | Kidney test cohorts (tumour vs normal), stored compactly over the KIRCTN CpGs: GSE61441 (primary), TCGA KIRC (tumour + normal), GSE206049 (tumour + no |
| `fetch_tcga_rna.py` | — | TCGA RNA-seq (STAR counts, unstranded) for the TCGA methylation samples used externally, matched by sample barcode. |
| `gdc_dl.py` | — | Resumable, parallel GDC downloader. mode 'meth': beta values -> float32 vector over a fixed probe order. |
| `tcga_clinical.py` | — |  |
| `v4_download.py` | — | Download for the v4 pipeline: every methylation array (incl. replicates) and STAR counts with Ensembl IDs. |

### pipeline/
| Script | Usage | Purpose |
| --- | --- | --- |
| `bayes_v4.py` | `bayes_v4.py CANCER MODE(nested/full)` | Bayesian view of the v4 causal selection (2026-11-30). Same graphs, sparse-LDA MoT outcome, pools and folds as v4. |
| `causal_factors_v2.py` | `causal_factors_v2.py CANCER PANELS_JSON MOT(LDA/sparse LDA) EST(two-stage regression/DML mediation) [MODEL]` | New causality factors (pre-specified 2026-11-29): specificity (negative-control outcomes), DoWhy-style refuters, Cinelli-Hazlett robustness values, |
| `causal_mot.py` | — | Causal MoT Bio-miner -- improved protocol (nested, patient-grouped CV). |
| `causal_mot_v2.py` | — | Causal MoT Bio-miner v2: DR (LDA) and LS (standardised linear autoencoder, thesis designs) outcomes, |
| `clin_external_lean.py` | `clin_external_lean.py CANCER` | Lean external pass of clin_metrics.py (2026-12-02): same training matrix as ref_external.py (impute(all) then M-values), |
| `clin_internal_lean.py` | `clin_internal_lean.py CANCER` | Lean internal pass of clin_metrics.py (2026-12-02) for cohorts too large for tn_v2's full in-memory load. |
| `clin_metrics.py` | `clin_metrics.py CANCER` | Clinical-validation metrics for the tumour/normal paper (2026-12-02). Usage: clin_metrics.py CANCER |
| `eb_select.py` | — | Empirical-Bayes (adaptive-shrinkage) selection of causal CpGs, applied to the saved v5 causal estimates. |
| `ext_gene_factors.py` | `ext_gene_factors.py CANCER` | External gene-level causality factors in TCGA (matched methylation + RNA-seq): mechanism, link E-value, target specificity, placebo. |
| `full_internal.py` | `full_internal.py CANCER` | Full-panel comparison, internal (nested folds): v4 diagnostic / predictive full selections per fold (+ late fusion) and a random panel |
| `lda_fast.py` | — | Memory-efficient two-class LDA coefficients reproducing scikit-learn's 'svd' solver, computed through the |
| `limma_py.py` | — | Python re-implementation of limma lmFit + eBayes for a two-group design (Smyth 2004). |
| `meta_causal.py` | — | Random-effects meta-analyses across the five cancers: selected (v4 full diagnostic panel) vs rejected CpGs of each candidate pool. |
| `mot_v4_pilot.py` | `mot_v4_pilot.py CANCER MODE(nested/full/smoke)` | MoT v4 PILOT (pre-declared 2026-11-29). Per CpG, graph: C -> {T,M,Y}; T -> M -> Y; T -> Y. NIE identified with DoWhy (mediation estimand). |
| `mot_value.py` | — | Value of the MoT transformation: for each CpG of v4's full diagnostic panel, the indirect effect (tissue -> CpG -> outcome, two-stage, covariates adju |
| `mot_value_full.py` | — | Value of the MoT transformation: for each CpG of v4's full diagnostic panel, the indirect effect (tissue -> CpG -> outcome, two-stage, covariates adju |
| `mot_value_pool.py` | — | Value of the MoT transformation: for each CpG of v4's full diagnostic panel, the indirect effect (tissue -> CpG -> outcome, two-stage, covariates adju |
| `panel_k.py` | `panel_k.py CANCER` | Panel-size analysis for any cancer: every external cohort, panels of 5/10/15/20 CpGs (top-k of each method's locked CPTAC-3 ranking), v4 late fusion i |
| `ref_comp.R` | — | Reference implementations with package defaults. args: input.csv output.csv |
| `ref_comp.py` | `ref_comp.py CANCER full/folds` | Run glmnet, bnlearn HITON-PC and biotmle (reference R packages, defaults) on exactly the paper's inputs; compare with our panels. |
| `ref_external.py` | `panel_k.py CANCER` | Panel-size analysis for any cancer: every external cohort, panels of 5/10/15/20 CpGs (top-k of each method's locked CPTAC-3 ranking), v4 late fusion i |
| `ref_summary.py` | — | Summary of the verified comparators (reference packages) vs v4, per cancer: panels, internal & external BA / ROC-AUC, causal factors (same per-CpG fil |
| `shap_v4.py` | `shap_v4.py CANCER` | SHAP importance of v4's diagnostic panel (2026-12-02). Usage: shap_v4.py CANCER |
| `site_calib.py` | `site_calib.py CANCER COHORT [COHORT...]` | Threshold transfer (2026-12-02, post hoc, exploratory). Usage: site_calib.py CANCER COHORT [COHORT...] |
| `tn_v2.py` | `tn_v2.py CANCER MODE (nested/full/smoke) [OUTCOME=LDA/singscore] [POOLFRAC=0.00025]` | Tumour vs normal, algorithm v2 (frozen 2026-11-27). Usage: tn_v2.py CANCER MODE (nested/full/smoke) [OUTCOME=LDA/singscore] [POOLFRAC=0.00025] |
| `tnv2_factors.py` | `tnv2_factors.py CANCER [OUTCOME]` | Causality factors for the tumour-vs-normal v2 compact panels (3/5/10). Usage: tnv2_factors.py CANCER [OUTCOME] |
| `v3_common.py` | — | v3 changes (pre-specified): (3) consensus causal ranking = mean rank of ATE across DML, CFDML, XL, TL, SL |
| `v4_classic_factors.py` | `v4_classic_factors.py CANCER` | Original causality factors for v4 and the benchmarks (5 CpGs): selection stability across folds (Jaccard of top-5), tissue-effect E-value, |
| `why_per_cancer.py` | — | Per-cancer investigation: dataset specifications, CpG-level characteristics of v4-only / gene-by-gene-HIMA-only / shared CpGs, |

### interpretation/
| Script | Usage | Purpose |
| --- | --- | --- |
| `causal_shap_v4.py` | `causal_shap_v4.py CANCER` | Causal SHAP vs standard SHAP (2026-12-02). Usage: causal_shap_v4.py CANCER |

### figures/
| Script | Usage | Purpose |
| --- | --- | --- |
| `figure7_8.py` | — |  |

Scripts for the remaining figures will be added.

### checks/
| Script | Usage | Purpose |
| --- | --- | --- |
| `limma_check.R` | — |  |
| `limma_check_python.py` | — | Write a 20,000-CpG head and neck subset and the pipeline's own moderated-t results, for comparison with R limma (limma_check.R). |

## Citation

If you use this code, please cite the paper above. Citation details will be added on publication.

## Contact

Ala'a El-Nabawy — aelnabwy@gmail.com
