# Resolving the Field State in the Oral Carcinogenesis Trajectory

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://opensource.org/licenses/MIT)
[![Paper Status](https://img.shields.io/badge/Paper-Accepted%20IEEE%20CMES%202027-success)](#citation--copyright)
[![Language](https://img.shields.io/badge/Language-R-276DC3.svg)](https://www.r-project.org/)

> **Current Stage: Accepted at IEEE CMES 2027.**  
> *A Three-Gene Panel Resolves the Field State in the Oral Carcinogenesis Trajectory*  
> Md Aamir Raza, Amay Sanjay Redkar, Vibin Ramakrishnan

<div align="center">
  <!-- Place your flowchart schematic image here. Name the file pipeline_schematic.png and keep it in the root folder -->
  <!-- <img src="pipeline_schematic.png" alt="Computational Pipeline Schematic" width="850"> -->
</div>

---

## 🔬 Scientific Overview

**The Clinical Challenge:** Standard oral squamous cell carcinoma (OSCC) transcriptomic classifiers treat non-tumor tissue as a single "normal" class. This practice obscures a critical biological reality: independent healthy donor mucosa is fundamentally different from normal-appearing "field" mucosa excised from cancer patients. Pooling these samples discards the early molecular signals of field cancerization.

**The Computational Strategy:** This repository contains an end-to-end machine learning pipeline that resolves this hidden biological state. By curating a massive compendium of 463 microarrays across seven independent datasets, we reclassified the normal cohort based on provenance. We deployed parallel batch-correction arms, bootstrap stability selection, and gradient-boosted trees to isolate a highly specific transcriptomic signature for the field state. 

**The Impact:** We identified a robust 3-gene diagnostic panel (***ENAH, MAGI1, MMP1***) that successfully separates donor mucosa, field mucosa, and carcinoma. Our pipeline demonstrates that field mucosa carries a muted version of the carcinoma signature and proves that unsupervised batch correction (ComBat) actively erases this intermediate biological state.

---

## 🚀 Core Machine Learning & Bioinformatics Pipeline

This codebase demonstrates a rigorous, reproducible approach to multi-cohort transcriptome integration and biomarker discovery:

*   **Data Engineering & Batch Correction:** Integrated 7 distinct GEO series (Affymetrix GPL570). Evaluated biological signal preservation across three parallel preprocessing arms: unadjusted (fRMA baseline), unsupervised batch correction (ComBat mod=NULL), and class-protected batch correction (ComBat mod=~class).
*   **Robust Feature Selection:** Deployed Bootstrap Stability Selection via Elastic Net regularization ($\alpha = 0.5$) over 500 class-stratified resamples to identify robust markers avoiding dataset-specific overfitting.
*   **Multiclass Tree Ensembles & Explainability:** Trained XGBoost multiclass classifiers across 200 stratified resampled splits. Utilized exact Shapley Additive Explanations (SHAP) feature importance to guide forward selection, reducing the 16-gene signature to a minimal 3-gene panel.
*   **Biological Grounding & Progression Scoring:** 
    *   Mapped progression along the tissue ladder (Donor → Contralateral → Adjacent → Matched → Dysplasia → Carcinoma) using non-parametric **Jonckheere-Terpstra** tests.
    *   Validated cross-platform transferability using within-sample gene rank transformations on independent cohorts (Human Exon 1.0 ST Arrays).
    *   Grounded the panel in somatic driver mutations (OncodriveCLUST) and inferred transcription factor regulon activity (**DoRothEA/VIPER** network analysis) via **STRING** PPI networks.

---

## 📊 Key Quantitative Findings

1.  **Diagnostic Precision:** The uncorrected baseline arm yielded a signature achieving a multiclass **AUC of 0.991** and a balanced accuracy of **0.923**.
2.  **Parsimonious Signature:** SHAP-guided forward selection identified a 3-gene panel (*ENAH, MAGI1, MMP1*) that performs within  Δ0.01 AUC of the full 16-gene signature.
3.  **Trajectory Validation:** 100% of held-out pre-malignant dysplasia arrays were correctly assigned to the carcinoma end of the trajectory, confirming the algorithm's understanding of disease progression.
4.  **Batch Correction Artifacts:** Unsupervised batch correction artificially lowered field mucosa recall to 0.468 (down from 0.852), demonstrating that aggressive mathematical correction destroys true biological continuum variance.

---

## 📁 Repository Structure

The codebase is divided into modular, sequentially numbered `R` scripts designed for strict reproducibility.

### Phase 1: Data Assembly & Quality Control
*   `00_oral_common.R` — Global configuration, manifest loading, and sample cohort definitions.
*   `01_frma_normalization.R` — Isolated per-series fRMA normalization and master matrix assembly.
*   `03_build_preprocessing_arms.R` / `3.1_build_preprocessing_arms.R` — Construction of parallel batch-correction arms (ComBat) and variance filtering.
*   `04_qc_umap_and_batch_metric.R` / `4.1_quality_control_figures.R` — PCA silhouette width quantification and UMAP dimensionality reduction plotting.

### Phase 2: Biomarker Discovery & Trajectory Modeling
*   `05_stability_selection.R` — Distributed Elastic Net stability selection (500 resamples).
*   `06_panel_evaluation.R` — Multi-model benchmarking (Elastic Net, XGBoost, Random Forest, Logistic Regression).
*   `07_shap_and_min_panel.R` — SHAP feature ranking and forward selection optimization.
*   `08_ladder_test.R` — Jonckheere-Terpstra progression scoring across the histological tissue ladder.

### Phase 3: External Validation & Multi-Omics Grounding
*   `09_external_validation.R` — Rank-based cross-platform transfer validation on GSE25099.
*   `10_network_proximity.R` — Shortest-path physical interaction (STRING) network permutations.
*   `11_field_axis.R` — Orthogonal quantification of the carcinoma vs. field effect axes.
*   `12_continuum_panel.R` — Multiclass OSCC continuum panel isolation.
*   `13_continuum_evaluation.R` — Dysplasia projection and binary model cost evaluation.
*   `14_panel_grounding.R` — TCGA somatic driver and DoRothEA/VIPER regulon integration.

---

## 💻 Installation & Reproducibility

### Data Availability
The primary compendium is assembled from the following publicly available Gene Expression Omnibus (GEO) series: `GSE30784`, `GSE42743`, `GSE9844`, `GSE78060`, `GSE6791`, `GSE138206`, and `GSE74530`. External cross-platform validation was conducted on `GSE25099`. 

### Execution
1. Clone the repository:
   ```bash
   git clone https://github.com/AamirRaza01/oral-carcinogenesis-field-state-resolution
   cd oral-carcinogenesis-field-state-resolution
   ```
2. Define the local working directory environment variable so scripts can route paths automatically:
   ```bash
   export ORAL_CANCER_BASE_DIR="/path/to/your/workspace"
   ```
3. Install required R dependencies: 
   ```R
   install.packages(c("xgboost", "glmnet", "pROC", "ggplot2", "patchwork", "uwot", "data.table", "igraph"))
   BiocManager::install(c("sva", "AnnotationDbi", "hgu133plus2.db", "GEOquery", "affy", "frma", "viper", "dorothea"))
   ```
4. Execute scripts sequentially starting from `00_oral_common.R`. Output matrices, evaluation CSVs, and plots/figures will automatically generate in the respective `processed_data/`, `results/`, and `figures/` directories.

---

## 📄 Citation & Copyright

**Source Code License:** The analytical R scripts in this repository are released under the [MIT License](LICENSE).

If you use this code in your research, please cite:
```bibtex
@inproceedings{
  title={A Three-Gene Panel Resolves the Field State in the Oral Carcinogenesis Trajectory},
  author={Raza, Md Aamir and Redkar, Amay Sanjay and Ramakrishnan, Vibin},
  booktitle={IEEE Conference on Medical Engineering and Sciences (CMES)},
  year={2027},
  organization={IEEE}
}
```
