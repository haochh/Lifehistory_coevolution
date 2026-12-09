# Life-history trait coevolution across mammals, birds, and reptiles

This repository contains **species-level data, phylogenies, R scripts, and precomputed model results** for a phylogenetic comparative study titled **'Multivariate Coevolution Shapes Life-History Strategies Across Amniotes'**. The analyses examine five focal traits while accounting for shared ancestry and body size. They combine phylogenetic generalized least squares (PGLS), phylogenetic principal component analysis (pPCA), phylogenetic path analysis (PPA), and multivariate Ornstein–Uhlenbeck (mvOU) models.

The five scripts follow four main stages: **(1) data preparation and phylogenetic comparative analyses (PGLS, pPCA, PPA)**, **(2) multivariate evolutionary modeling (mvOU)**, **(3) supporting and sensitivity analyses**, and **(4) visualization of the main findings**. The supplied archives let readers reproduce downstream results without repeating the parallel optimizations and PGLS bootstraps. See the accompanying manuscript for the original data sources, methods, and biological interpretation.

## Repository contents

```text
Lifehistory_coevolution/
├── README.md
├── Data/
├── result/
│   ├── model_comparison/
│   ├── PGLS/
│   ├── pPCA/
│   ├── PPA/
│   └── mvOU/
├── LifeHis_PGLS_pPCA_PPA.R
├── LifeHis_mvOU.R
├── LifeHis_Supporting_mvOU.R
├── LifeHis_visualization.R
└── LifeHis_Supporting_visualization.R
```

## Life-history variables

| Column | Variable | Role |
|---|---|---|
| `BS` | Body size | Covariate for body-size correction |
| `OS` | Offspring size | Focal trait |
| `DT` | Development time | Focal trait |
| `AL` | Adult lifespan | Focal trait |
| `CS` | Clutch size | Focal trait |
| `CF` | Clutch frequency | Focal trait |

The primary comparative analyses log-transform the six numerical variables. For each of the five life-history traits (`OS`, `DT`, `AL`, `CS`, and `CF`), a phylogenetic regression against `BS` is fitted using a Pagel's λ model for mammals and reptiles and an early-burst (EB) model for birds. The residuals are centered and standardized (mean zero, standard deviation one) to produce the body-size-corrected datasets used in subsequent analyses. 

## Data

In the file patterns below, `{group}` expands to `mammal`, `bird`, or `reptile`.

| Project-relative path | Description and use |
|---|---|
| `Data/all_{group}_data.csv` | Original species-level data, including taxonomic information, body size, and focal trait measurements. Inputs to comparative preprocessing and the Figure 2 trait overview. |
| `Data/last_{group}_tree.tre` | Group-specific phylogenies for comparative analyses. |
| `Data/{group}_data_corrected.csv` | Standardized residuals for the five focal traits after body-size correction. Used in the primary comparative and multivariate modeling workflows. |

### Expanded avian dataset for sensitivity anlyses

| Project-relative path | Description and use |
|---|---|
| [`Data/bdata_sensitive.csv`](Data/bdata_sensitive.csv) | Expanded avian dataset retaining species with empirical measurements for at least four of the five focal traits. The observed values and remaining missing values are inputs to phylogenetic imputation based on OU model. |
| [`Data/btree_sensitive.tre`](Data/btree_sensitive.tre) | Avian phylogeny supplied to the imputation workflow after matching tip labels to species in the expanded dataset. |
| [`Data/bdata_corrected_imputation_OU.csv`](Data/bdata_corrected_imputation_OU.csv) | Post-imputation avian trait data. Following phylogenetic imputation based on OU model, the workflow excludes species with any non-positive or non-finite trait values, log-transforms the retained values, corrects for body size using Pagel’s λ, and standardizes the residuals. |
| [`Data/btree_OU.tre`](Data/btree_OU.tre) | Post-imputation phylogeny pruned to the retained species. |

Section 4 of the supporting mvOU script `LifeHis_Supporting_mvOU.R` shows how to reconstruct the imputed traits and pruned tree. The downstream fitting section reads the archived data and tree from `Data/`.

## R scripts and manuscript outputs

### [`LifeHis_PGLS_pPCA_PPA.R`](LifeHis_PGLS_pPCA_PPA.R)

The script repeats the first five steps for mammals, birds, and reptiles, then runs body-size-inclusive PPA for all three groups. It reads the original trait CSVs and matching Newick trees from `Data/`.

| Section | Figures or tables supported | Description |
|---|---|---|
| 1. Data preparation and body-size correction | Inputs to the downstream comparative and mvOU analyses | Log-transforms the six traits, aligns species with tree tips, fits each focal trait against body size, and writes standardized residuals to `Data/{group}_data_corrected.csv`. |
| 2. Evolutionary models for individual traits | Figures S2–S4 | Compares BM, EB, Pagel’s λ, `OUrandomRoot`, and `OUfixedRoot` by AIC for log body size and the five corrected traits. Saves the results to `result/model_comparison/`. |
| 3. Pairwise PGLS | Figures 4 and S2–S7, S11, S13; Table S6 | Compares evolutionary models for ten trait pairs per group and saves the ten OU and ten BM regressions in `result/PGLS/`. These fits request 1,000 bootstrap replicates each. |
| 4. Phylogenetic PCA | Figures S8, S9, and S12 | Orders the corrected trait matrix by the phylogeny and runs pPCA under Pagel’s λ and BM in covariance mode. Saves objects to `result/pPCA/`. |
| 5. PPA of corrected traits | Figures 4, S10, S11, and S13; Tables S4–S6 | Defines 32 candidate path models (`Model_0`–`Model_31`) and fits them under `OUrandomRoot` and BM. Saves the model set and fitted PPA results in `result/PPA/`. |
| 6. PPA including body size | Figure S1 | Fits the 186 candidate structures (`Model_0`–`Model_185`) under `OUrandomRoot` using standardized log-transformed values for all six traits. Writes the three `PPA_*_BS.RData` archives. |

### [`LifeHis_mvOU.R`](LifeHis_mvOU.R)

The mammal, bird, and reptile sections follow the same eight steps. Inputs are the corrected CSVs and original trees under `Data/` and the PPA objects under `result/mvOU/`.

| Step | Figures or tables supported | Description |
|---|---|---|
| 1. Prepare traits and trees | Figure 5; Table 1 | Rescales each tree to unit height and aligns the trait matrix with tip labels in the order `DT`, `OS`, `AL`, `CS`, `CF`. |
| 2. Construct candidate adaptation matrices | Figure 5a | Converts candidate PPA structures to restrictions on the adaptation matrix `A`. Absent links are fixed to zero and diagonal entries are constrained positive. |
| 3. Fit structural mvOU candidates | Figure 5a | Runs 500 repeated optimizations per group with diagonal `Syy`. Each run fits a starting model and uses its parameters to initialize constrained fits. |
| 4. Compare structural fits | Figure 5a–b | Loads the archived diagonal-`Syy` results and compares candidates by AICc. The main visualization also loads the separately archived upper-triangular fits for Figure 5a. |
| 5. Enumerate directions | Figure 5b–c | Constructs directional configurations for the selected structures, `Model_6` for mammals, `Model_3` for birds, and `Model_10` for reptiles. |
| 6. Apply sign restrictions | Figure 5c | Uses coefficients from the best PPA model to constrain the signs of candidate interactions. |
| 7. Fit directional mvOU candidates | Figure 5c; Table 1 | Runs 100 repeated optimizations per group over the directional configurations. |
| 8. Select and summarize the directional model | Figure 5c; Table 1 | Loads the archived directional fits, compares AICc values, and extracts the selected adaptation matrix, eigendecomposition, and phylogenetic half-lives. |

The supplied fitting sections specify five parallel workers. The saved results in `result/mvOU/` let readers run the model comparison and parameter extraction steps without launching those workers.

### [`LifeHis_Supporting_mvOU.R`](LifeHis_Supporting_mvOU.R)

This script combines selected main-model results with additional fits and archives for the sensitivity analyses.

| Section | Figures or tables | Description |
|---|---|---|
| 1. mvBM versus mvOU | Figure S14 | Aligns corrected data and rescaled trees and fits a multivariate Brownian motion model for each group. |
| 2. Fully parameterized versus candidate mvOU | Figure S14 | Compares minimum AICc values for mvBM, the archived fully parameterized diagonal-`Syy` mvOU fits, and the archived structural candidates. |
| 3. Covariance structure | Figures S16–S18 | Extracts stationary covariance matrices for the selected directional models, then summarizes their eigendecompositions and correlations. |
| 4. Expanded avian dataset | Figure S15a–b | Step 1 reconstructs the OU-imputed data for birds. Step 2 reads the supplied post-imputation CSV and tree. Later steps evaluate structural and directional candidates, using the archived best PPA model for sign constraints, and extract the selected adaptation matrix and its eigendecomposition. |
| 5. Avian analysis excluding offspring size | Figure S15c–d | Reads the saved four-trait fits, compares them by AICc, and extracts the selected adaptation matrix and its eigendecomposition. |

The two imputed-data parallel fitting blocks in Section 4 each specify 100 repeated optimization runs and 100 workers. The archive-based workflow uses the corresponding saved results in `result/mvOU/` and keeps the downstream model selection and plotting code.

### [`LifeHis_visualization.R`](LifeHis_visualization.R)

| Section | Figures or tables | Description |
|---|---|---|
| Phylogenetic trait overview | Figure 2 | Combines trait measurements, phylogenies, geological time, and taxonomic silhouettes for mammals, birds, and reptiles. Fetches the silhouettes from PhyloPic. |
| OU PPA and PGLS results | Figure 4 | Loads the three OU PPA archives and the coefficient table in `result/PPA/combined_data_OU.csv`. Combines model-averaged association diagrams with the PPA and PGLS confidence-interval forest plot. |
| Stochastic-matrix comparison | Figure 5a; Table S7 | Loads the diagonal and upper-triangular `Syy` structural fits for all three groups and compares minimum AICc across candidate structures. |
| Selected interaction structures | Figure 5b; Table S7 | Reads `Model6_models.RData`, `Model3_models.RData`, and `Model10_models.RData` and draws the selected mammalian, avian, and reptilian structures. |
| Final directional models | Figure 5c | Loads the directional-fit archives and extracts the selected adaptation matrices. The script documents how entries from the matrices are added to the final path diagrams. |
| Adaptation-matrix eigendecomposition | Table 1 | Extracts the eigendecomposition and phylogenetic half-life information for the selected models in each group. |

### [`LifeHis_Supporting_visualization.R`](LifeHis_Supporting_visualization.R)

This script uses the saved results in `result/model_comparison/`, `result/PGLS/`, `result/pPCA/`, and `result/PPA/` together with the trait and tree files.

| Section | Figures or tables | Description |
|---|---|---|
| 1. PPA including body size | Figure S1 | Displays model-averaged associations among body size and the five focal traits. |
| 2. Evolutionary model comparison | Figures S2–S4 | Displays AIC differences for alternative evolutionary models for individual traits and pairwise PGLS, one figure per group. |
| 3. Pairwise OU PGLS | Figures S5–S7 | Draws ten pairwise trait comparisons per group from the saved OU regressions. |
| 4. pPCA scree plots | Figure S8 | Shows variance explained under Pagel’s λ and computes BM scree summaries for comparison. Loads data and pPCA objects needed in Section 5. |
| 5. Taxonomic pPCA biplots | Figures S9 and S12 | Recomputes pPCA for selected major taxonomic groups and plots biplots under Pagel’s λ (S9) and BM (S12). Run Section 4 first. |
| 6. PPA candidate models | Figure S10; Table S4 | Visualizes the five-trait PPA candidate model set and supplies the path definitions used to prepare Table S4. |
| 7. OU PPA and PGLS | Tables S5–S6; input to Figure 4 | Exports PPA model-selection summaries and compiles model-averaged PPA and pairwise PGLS coefficients into `result/PPA/combined_data_OU.csv`. |
| 8. BM PPA and PGLS | Figure S11; Tables S5–S6 | Produces the analogous BM summaries, coefficient dataset, and plots. Writes `result/PPA/combined_data_BM.csv`. |
| 9. OU versus BM coefficients | Figure S13 | Combines the OU and BM association estimates, writes `result/PPA/combined_data_OU_BM.csv`, and plots the comparisons. |
| 10. Univariate versus multivariate PGLS | Table S3 | Fits the 15 non-empty combinations of the other four traits for each response under `OUfixedRoot` and compares models using AICc. Writes one Table S3 CSV per group. |

## Intermediate model objects

| Directory | Contents and downstream use |
|---|---|
| [`result/model_comparison/`](result/model_comparison/) | Group-specific `*_trait_model.RData` and `*_pgls_model_comp.RData` objects for evolutionary-model comparisons in Figures S2–S4. |
| [`result/PGLS/`](result/PGLS/) | Saved group-specific `*_PGLS_OU.RData` and `*_PGLS_BM.RData` fits for the pairwise plots and coefficient tables. |
| [`result/pPCA/`](result/pPCA/) | Group-specific `*_pPCA_lambda.RData` and `*_pPCA_BM.RData` objects for scree plots and biplots. |
| [`result/PPA/`](result/PPA/) | `candidate_models.RData` defines the candidate PPA paths. `*_PPA_results.RData`, `*_PPA_BM.RData`, and `PPA_*_BS.RData` contain OU, BM, and body-size-inclusive PPA results. The `combined_data_*.csv` files collect PPA and PGLS coefficients for the forest plots. |
| [`result/mvOU/`](result/mvOU/) | The `*_SyyDiagonal_OUOU_fit_niter500.RData` and `*_SyyUpperTri_OUOU_fit_niter500.RData` archives support structural and stochastic-matrix comparisons. `Model6_models.RData`, `Model3_models.RData`, and `Model10_models.RData` provide selected mammal, bird, and reptile structures. The corresponding `result_constrained_Model_*.RData` files provide the directional candidate fits. The folder also holds the PPA objects expected by the mvOU scripts. |

Additional archives in `result/mvOU/` include the group-specific fully parameterized mvOU model fits `*_SyyDiagonal_FULL_niter100.RData`, `best_PPA_model_birds_imputation_OU.RData` for imputed-data sign constraints, `Bird_imputated_SyyDiagonal_OUOU_fit_niter100.RData` and `Bird_imputated_constrained_SyyDiagonal_niter100.RData` for the imputed avian analyses, and `Bird_No_OS_SyyDiagonal_fit_niter100.RData` for the four-trait avian analysis. 

## Software and versions

The repository checks used **R 4.5.3** and the following **32 explicitly referenced packages**. Figure 2 also needs network access to retrieve silhouettes from [PhyloPic](https://www.phylopic.org/).

| Package | Version | Package | Version |
|---|---|---|---|
| ape | 5.8.1 | MuMIn | 1.48.19 |
| deeptime | 2.4.0 | mvSLOUCH | 2.7.7 |
| doParallel | 1.0.17 | paletteer | 1.7.0 |
| dplyr | 1.2.1 | patchwork | 1.3.2 |
| factoextra | 2.0.0 | PCMBaseCpp | 0.1.12 |
| FactoMineR | 2.15 | phylolm | 2.6.5 |
| foreach | 1.5.2 | phylopath | 1.3.1 |
| ggimage | 0.3.5 | phytools | 2.5.2 |
| ggnewscale | 0.5.2 | purrr | 1.2.2 |
| ggplot2 | 4.0.3 | Rphylopars | 0.3.10 |
| ggpubr | 0.6.3 | rphylopic | 1.6.0 |
| ggtree | 4.0.5 | scales | 1.4.0 |
| ggtreeExtra | 1.20.1 | tibble | 3.3.1 |
| grid | 4.5.3 | tidyverse | 2.0.0 |
| igraph | 2.3.0 | treeio | 1.34.0 |
| kableExtra | 1.4.0 | knitr | 1.51 |

## Reproducing the analyses

Run R from the checked-out `Lifehistory_coevolution/` directory. Input and output paths are relative to that project root. Use a separate R session for each script. Several scripts write CSV or RData files, including files at the same paths as supplied results, so use a copy of the checkout if you want to preserve the archives.

### Reproduce outputs from the supplied results

1. Run `Rscript LifeHis_visualization.R` for the main figures and Table 1, excluding Figure 1 and 3 which are not code-based. These figures were manually formatted to improve readability and visual presentation. These modifications did not alter any underlying numerical values or parameter estimates.
2. Run `Rscript LifeHis_Supporting_visualization.R` to regenerate supplementary figures and tables. Figure S19 is not code-based. 
3. Fitting the multivariate OU models is computationally intensive and may require several days or longer. Furthermore, owing to the numerical optimization involved in maximum-likelihood estimation, rerunning the model-fitting procedures may yield parameter estimates that differ slightly from those originally reported. To facilitate the verification and exact reproduction of our reported results without requiring the full computationally intensive model-fitting procedures to be repeated, we have provided pre-computed intermediate outputs from the multivariate OU analyses at each relevant stage of the workflow. To reproduce the downstream mvOU summaries, run the relevant sections of `LifeHis_mvOU.R` and `LifeHis_Supporting_mvOU.R`. In each script, bypass the parallel cluster setup and `foreach` model-fitting block, then resume at the following `load()` call to load the pre-computed mvOU fitting results.

#### Jump points for the saved mvOU fits

Run the data preparation and candidate construction before each fitting block. To use the pre-computed fits, skip the inclusive line ranges below and continue to the listed `load()` call. 

| Script | Fit | Skip lines | `load()` line |
|---|---|---:|---:|
| `LifeHis_mvOU.R` | Mammal, structural | 89–162 | 168 |
| `LifeHis_mvOU.R` | Mammal, directional | 295–351 | 357 |
| `LifeHis_mvOU.R` | Bird, structural | 460–533 | 539 |
| `LifeHis_mvOU.R` | Bird, directional | 663–717 | 723 |
| `LifeHis_mvOU.R` | Reptile, structural | 823–896 | 902 |
| `LifeHis_mvOU.R` | Reptile, directional | 1027–1084 | 1090 |
| `LifeHis_Supporting_mvOU.R` | Imputed avian, structural | 830–896 | 902 |
| `LifeHis_Supporting_mvOU.R` | Imputed avian, directional | 1031–1092 | 1099 |

To also bypass avian imputation and its PGLS bootstrap, start Section 4 of `LifeHis_Supporting_mvOU.R` at Step 2 (line 772). This step loads the supplied post-imputation tree and corrected trait CSV. Then run Step 3 to construct `A.Matrix`, which is required to summarize the saved structural fits.

### Refit the models

1. Run `LifeHis_PGLS_pPCA_PPA.R` to regenerate corrected data and the main comparative fits. The PGLS code requests **1,000 bootstrap replicates** per applicable fit. The supplied PGLS archives make it possible to generate downstream outputs without repeating those bootstraps.
2. Run the fitting sections of `LifeHis_mvOU.R` for the main diagonal-`Syy` results. They use **500 repeated structural optimizations** and **100 repeated directional optimizations** per group. For the expanded avian data, the fitting sections of `LifeHis_Supporting_mvOU.R` use **100 repeated optimizations** at each stage. The imputed-data preprocessing also requests 1,000 PGLS bootstrap replicates per trait. Adjust worker counts to the available hardware.

