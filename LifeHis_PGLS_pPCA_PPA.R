
#----------------------------------------------------------------------------#
#                                                                            #
#                   Zhang et al. Code for main analyses                      #
#                   regarding: pairwise PGLS, pPCA, PPA                      #
#                                                                            #
#----------------------------------------------------------------------------#

## load packages 
library(dplyr)
library(purrr)
library(ape)
library(phytools)
library(phylolm)
library(phylopath)
library(FactoMineR)

#-------#-------#-------#-------#-------#-------#-------#-------#-------#
#                                                                       #
#                                Mammals                                #
#                                                                       #
#-------#-------#-------#-------#-------#-------#-------#-------#-------#


#------------------------------------------------------------------------------------------------#
#     1 Preparation: Generate body-size-corrected data for further phylogenetic analyses         #
#------------------------------------------------------------------------------------------------#

### 1.1 Load data & tree
mammal_data <- read.csv("Data/all_mammal_data.csv")
mammal_tree <- read.tree("Data/last_mammal_tree.tre")


### 1.2 Log-transform key life-history traits
# Keep species names
rownames(mammal_data) <- mammal_data$Species
mammal_trait_data <- mammal_data[, c("BS", "OS", "DT", "AL", "CS", "CF")]
mammal_trait_data <- log(mammal_trait_data)


### 1.3 Body-size correction (using BS) with PGLS
mammal_residual_data <- data.frame(row.names = rownames(mammal_trait_data))
for (trait in names(mammal_trait_data)) {  
  if (trait != "BS") {  
    model <- phylolm(formula = as.formula(paste(trait, "~ BS")), phy = mammal_tree, data = mammal_trait_data, model = "lambda", boot = 1000)  
    mammal_residual_data[[trait]] <- residuals(model)  
  }
}

### 1.4 Standardize data
mammal_data_corrected <- scale(mammal_residual_data)
mammal_data_corrected <- as.data.frame(mammal_data_corrected)


### 1.5 Get the the body-size-corrected data used for phylogenetic analyses
write.csv(mammal_data_corrected, "Data/mammal_data_corrected.csv", row.names = TRUE)

#------------------------------------------------------------------------------------------------#
#             2  Modelling trait evolution to determine the best model for evolution             #
#------------------------------------------------------------------------------------------------#

### 2.1 Functions to fit and compare trait evolution models
fit_models_for_trait <- function(trait, tree, data) {
  form <- reformulate("1", response = trait)
  models <- c("BM", "EB", "lambda", "OUrandomRoot", "OUfixedRoot")
  
  fits <- lapply(models, function(m)
    phylolm(formula = form, phy = tree, data = data, model = m)
  )
  
  tibble(trait = trait, model = models, AIC = sapply(fits, AIC)) %>%
    mutate(deltaAIC = AIC - min(AIC)) %>%
    arrange(AIC)
}

### 2.2 Fit models for BS
mammal_BS_model <- fit_models_for_trait("BS", mammal_tree, mammal_trait_data)

mammal_BS_model

### 2.3 Fit models for 5 body-size-corrected traits
traits_to_fit <- c("OS", "DT", "AL", "CS", "CF")

mammal_trait_model_comp <- map_dfr(
  traits_to_fit,
  function(x) {
    fit_models_for_trait(
      trait = x,
      tree = mammal_tree,
      data = mammal_data_corrected
    )
  }
)

### 2.3 Model comparison based on AIC, ΔAIC were computed. OU model turns out to be the best model for most traits
mammal_trait_model_comp

# 2.4 Save model comparison results
save(mammal_BS_model, mammal_trait_model_comp,file = "result/model_comparison/mammal_trait_model.RData")


#--------------------------------------------------------------------------------#
#             3  Pairwise PGLS for each trait pair based on OU or BM model       #
#--------------------------------------------------------------------------------#

### 3.1 Compare evolutionary models for all PGLS trait pairs
fit_pgls_models <- function(formula, tree, data) {
  models <- c("BM", "EB", "lambda", "OUrandomRoot", "OUfixedRoot")
  fits <- lapply(models, function(m)
    phylolm(formula = formula, phy = tree, data = data, model = m)
  )
  
  tibble(formula = deparse(formula), model = models,
         AIC = sapply(fits, AIC)) %>%
    mutate(deltaAIC = AIC - min(AIC)) %>%
    arrange(AIC)
}

### 3.2 Fit models for all 10 trait pairs
trait_pairs <- list(
  c("DT", "OS"), c("CS", "OS"), c("CF", "OS"), c("AL", "OS"),
  c("DT", "CS"), c("CF", "CS"), c("AL", "CS"),
  c("AL", "DT"), c("CF", "DT"), c("AL", "CF")
)

mammal_pgls_model_comp <- purrr::map_dfr(trait_pairs, function(x)
  fit_pgls_models(as.formula(paste(x[1], "~", x[2])),
                  mammal_tree, mammal_data_corrected)
)

### 3.3 View and save model comparison results
mammal_pgls_model_comp

save(mammal_pgls_model_comp, file = "result/model_comparison/mammal_pgls_model_comp.RData")


### 3.4 Fit PGLS for all trait pairs
# OU model
mammal_pgls1_OU <- phylolm(formula = DT ~ OS, phy = mammal_tree, data = mammal_data_corrected, model = "OUrandomRoot", boot = 1000)
mammal_pgls2_OU <- phylolm(formula = CS ~ OS, phy = mammal_tree, data = mammal_data_corrected, model = "OUrandomRoot", boot = 1000)
mammal_pgls3_OU <- phylolm(formula = CF ~ OS, phy = mammal_tree, data = mammal_data_corrected, model = "OUrandomRoot", boot = 1000)
mammal_pgls4_OU <- phylolm(formula = AL ~ OS, phy = mammal_tree, data = mammal_data_corrected, model = "OUrandomRoot", boot = 1000)
mammal_pgls5_OU <- phylolm(formula = DT ~ CS, phy = mammal_tree, data = mammal_data_corrected, model = "OUrandomRoot", boot = 1000)
mammal_pgls6_OU <- phylolm(formula = CF ~ CS, phy = mammal_tree, data = mammal_data_corrected, model = "OUrandomRoot", boot = 1000)
mammal_pgls7_OU <- phylolm(formula = AL ~ CS, phy = mammal_tree, data = mammal_data_corrected, model = "OUrandomRoot", boot = 1000)
mammal_pgls8_OU <- phylolm(formula = AL ~ DT, phy = mammal_tree, data = mammal_data_corrected, model = "OUrandomRoot", boot = 1000)
mammal_pgls9_OU <- phylolm(formula = CF ~ DT, phy = mammal_tree, data = mammal_data_corrected, model = "OUrandomRoot", boot = 1000)
mammal_pgls10_OU <- phylolm(formula = AL ~ CF, phy = mammal_tree, data = mammal_data_corrected, model = "OUrandomRoot", boot = 1000)

# BM model
mammal_pgls1_BM <- phylolm(formula = DT ~ OS, phy = mammal_tree, data = mammal_data_corrected, model = "BM", boot = 1000)
mammal_pgls2_BM <- phylolm(formula = CS ~ OS, phy = mammal_tree, data = mammal_data_corrected, model = "BM", boot = 1000)
mammal_pgls3_BM <- phylolm(formula = CF ~ OS, phy = mammal_tree, data = mammal_data_corrected, model = "BM", boot = 1000)
mammal_pgls4_BM <- phylolm(formula = AL ~ OS, phy = mammal_tree, data = mammal_data_corrected, model = "BM", boot = 1000)
mammal_pgls5_BM <- phylolm(formula = DT ~ CS, phy = mammal_tree, data = mammal_data_corrected, model = "BM", boot = 1000)
mammal_pgls6_BM <- phylolm(formula = CF ~ CS, phy = mammal_tree, data = mammal_data_corrected, model = "BM", boot = 1000)
mammal_pgls7_BM <- phylolm(formula = AL ~ CS, phy = mammal_tree, data = mammal_data_corrected, model = "BM", boot = 1000)
mammal_pgls8_BM <- phylolm(formula = AL ~ DT, phy = mammal_tree, data = mammal_data_corrected, model = "BM", boot = 1000)
mammal_pgls9_BM <- phylolm(formula = CF ~ DT, phy = mammal_tree, data = mammal_data_corrected, model = "BM", boot = 1000)
mammal_pgls10_BM <- phylolm(formula = AL ~ CF, phy = mammal_tree, data = mammal_data_corrected, model = "BM", boot = 1000)


### 3.5 Summarize PGLS results
save(mammal_pgls1_OU, mammal_pgls2_OU, mammal_pgls3_OU, mammal_pgls4_OU, mammal_pgls5_OU,
     mammal_pgls6_OU, mammal_pgls7_OU, mammal_pgls8_OU, mammal_pgls9_OU, mammal_pgls10_OU,
     file = "result/PGLS/mammal_PGLS_OU.RData"
)

save(mammal_pgls1_BM, mammal_pgls2_BM, mammal_pgls3_BM, mammal_pgls4_BM, mammal_pgls5_BM,
     mammal_pgls6_BM, mammal_pgls7_BM, mammal_pgls8_BM, mammal_pgls9_BM, mammal_pgls10_BM,
     file = "result/PGLS/mammal_PGLS_BM.RData"
)



#-----------------------------------------------------------#
#             4  pPCA analysis; model = lambda or BM        #
#-----------------------------------------------------------#

### 4.1 Prepare the data
mammal_ppca_matrix <- as.matrix(mammal_data_corrected[, c("OS", "DT", "AL", "CS", "CF")]) 

# Match species order with phylogenetic tree
mammal_ppca_matrix <- mammal_ppca_matrix[mammal_tree$tip.label,, drop = FALSE]

### 4.2 Phylogenetic PCA
# lambda model
pPCA_mammal_lambda <- phyl.pca(mammal_tree, mammal_ppca_matrix, method = "lambda", mode = "cov") 

# BM model
pPCA_mammal_BM <- phyl.pca(mammal_tree, mammal_ppca_matrix, method = "BM", mode = "cov") 

### 4.3 Save pPCA results
save(pPCA_mammal_lambda, file = "result/pPCA/mammal_pPCA_lambda.RData")
save(pPCA_mammal_BM, file = "result/pPCA/mammal_pPCA_BM.RData")


#--------------------------------------------------------------------------#
#             5  Phylogenetic path analysis (PPA); model = OU or BM        #
#--------------------------------------------------------------------------#

### 5.1 Define candidate causal models

models <- define_model_set(
  Model_0=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT),
  Model_1=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS),
  Model_2=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS),
  Model_3=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CS),
  Model_4=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CF~CS),
  Model_5=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CF),
  Model_6=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS),
  Model_7=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS),
  Model_8=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CF),
  Model_9=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,CF~CS),
  Model_10=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS),
  Model_11=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CF),
  Model_12=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,CF~CS),
  Model_13=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CS,AL~CF),
  Model_14=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CS,CF~CS),
  Model_15=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CF,CF~CS),
  Model_16=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CS),
  Model_17=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CF),
  Model_18=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,CF~CS),
  Model_19=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS,AL~CF),
  Model_20=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS,CF~CS),
  Model_21=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CF,CF~CS),
  Model_22=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,AL~CF),
  Model_23=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,CF~CS),
  Model_24=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CF,CF~CS),
  Model_25=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,CF~CS,AL~CS),
  Model_26=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CS,AL~CF),
  Model_27=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CS,CF~CS),
  Model_28=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CF,CF~CS),
  Model_29=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS,AL~CF,CF~CS),
  Model_30=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,AL~CF,CF~CS),
  Model_31=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,AL~CF,CF~CS)
  
)

### 5.2 Save candidate model sets
save(models, file = "result/PPA/candidate_models.RData")

### 5.3 Run the PPA analysis
# OU model
PPA_mammals <- phylo_path(models, data = mammal_data_corrected, tree = mammal_tree, model = 'OUrandomRoot')

# BM model
PPA_mammals_BM <- phylo_path(models, data = mammal_data_corrected, tree = mammal_tree, model = 'BM')

### 5.4 Save PPA results
save(PPA_mammals,file = "result/PPA/mammal_PPA_results.RData")
save(PPA_mammals_BM,file = "result/PPA/mammal_PPA_BM.RData")

#-------#-------#-------#-------#-------#-------#-------#-------#-------#
#                                                                       #
#                                  Birds                                #
#                                                                       #
#-------#-------#-------#-------#-------#-------#-------#-------#-------#


#------------------------------------------------------------------------------------------------#
#     1 Preparation: Generate body-size-corrected data for further phylogenetic analyses         #
#------------------------------------------------------------------------------------------------#

### 1.1 Load data & tree
bird_data <- read.csv("Data/all_bird_data.csv")
bird_tree <- read.tree("Data/last_bird_tree.tre")


### 1.2 Log-transform key life-history traits
# Keep species names
rownames(bird_data) <- bird_data$Species
bird_trait_data <- bird_data[, c("BS", "OS", "DT", "AL", "CS", "CF")]
bird_trait_data <- log(bird_trait_data)


### 1.3 Body-size correction (using BS) with PGLS
bird_residual_data <- data.frame(row.names = rownames(bird_trait_data))
for (trait in names(bird_trait_data)) {  
  if (trait != "BS") {  
    model <- phylolm(formula = as.formula(paste(trait, "~ BS")), phy = bird_tree, data = bird_trait_data, model = "EB", boot = 1000)  
    bird_residual_data[[trait]] <- residuals(model)  
  }
}

### 1.4 Standardize data
bird_data_corrected <- scale(bird_residual_data)
bird_data_corrected <- as.data.frame(bird_data_corrected)


### 1.5 Get the the body-size-corrected data used for phylogenetic analyses
write.csv(bird_data_corrected, "Data/bird_data_corrected.csv", row.names = TRUE)

#------------------------------------------------------------------------------------------------#
#             2  Modelling trait evolution to determine the best model for evolution             #
#------------------------------------------------------------------------------------------------#

### 2.1 Functions to fit and compare trait evolution models
fit_models_for_trait <- function(trait, tree, data) {
  form <- reformulate("1", response = trait)
  models <- c("BM", "EB", "lambda", "OUrandomRoot", "OUfixedRoot")
  
  fits <- lapply(models, function(m)
    phylolm(formula = form, phy = tree, data = data, model = m)
  )
  
  tibble(trait = trait, model = models, AIC = sapply(fits, AIC)) %>%
    mutate(deltaAIC = AIC - min(AIC)) %>%
    arrange(AIC)
}

### 2.2 Fit models for BS
bird_BS_model <- fit_models_for_trait("BS", bird_tree, bird_trait_data)

bird_BS_model

### 2.3 Fit models for 5 body-size-corrected traits
traits_to_fit <- c("OS", "DT", "AL", "CS", "CF")

bird_trait_model_comp <- map_dfr(
  traits_to_fit,
  function(x) {
    fit_models_for_trait(
      trait = x,
      tree = bird_tree,
      data = bird_data_corrected
    )
  }
)

### 2.3 Model comparison based on AIC, ΔAIC were computed. OU model turns out to be the best model for most traits
bird_trait_model_comp

# 2.4 Save model comparison results
save(bird_BS_model, bird_trait_model_comp,file = "result/model_comparison/bird_trait_model.RData")



#--------------------------------------------------------------------------------#
#             3  Pairwise PGLS for each trait pair based on OU or BM model       #
#--------------------------------------------------------------------------------#

### 3.1 Compare evolutionary models for all PGLS trait pairs
fit_pgls_models <- function(formula, tree, data) {
  models <- c("BM", "EB", "lambda", "OUrandomRoot", "OUfixedRoot")
  fits <- lapply(models, function(m)
    phylolm(formula = formula, phy = tree, data = data, model = m)
  )
  
  tibble(formula = deparse(formula), model = models,
         AIC = sapply(fits, AIC)) %>%
    mutate(deltaAIC = AIC - min(AIC)) %>%
    arrange(AIC)
}

### 3.2 Fit models for all 10 trait pairs
trait_pairs <- list(
  c("DT", "OS"), c("CS", "OS"), c("CF", "OS"), c("AL", "OS"),
  c("DT", "CS"), c("CF", "CS"), c("AL", "CS"),
  c("AL", "DT"), c("CF", "DT"), c("AL", "CF")
)

bird_pgls_model_comp <- purrr::map_dfr(trait_pairs, function(x)
  fit_pgls_models(as.formula(paste(x[1], "~", x[2])),
                  bird_tree, bird_data_corrected)
)

### 3.3 View and save model comparison results
bird_pgls_model_comp

save(bird_pgls_model_comp, file = "result/model_comparison/bird_pgls_model_comp.RData")


### 3.4 Fit PGLS for all trait pairs
# OU model
bird_pgls1_OU <- phylolm(formula = DT ~ OS, phy = bird_tree, data = bird_data_corrected, model = "OUrandomRoot", boot = 1000)
bird_pgls2_OU <- phylolm(formula = CS ~ OS, phy = bird_tree, data = bird_data_corrected, model = "OUrandomRoot", boot = 1000)
bird_pgls3_OU <- phylolm(formula = CF ~ OS, phy = bird_tree, data = bird_data_corrected, model = "OUrandomRoot", boot = 1000)
bird_pgls4_OU <- phylolm(formula = AL ~ OS, phy = bird_tree, data = bird_data_corrected, model = "OUrandomRoot", boot = 1000)
bird_pgls5_OU <- phylolm(formula = DT ~ CS, phy = bird_tree, data = bird_data_corrected, model = "OUrandomRoot", boot = 1000)
bird_pgls6_OU <- phylolm(formula = CF ~ CS, phy = bird_tree, data = bird_data_corrected, model = "OUrandomRoot", boot = 1000)
bird_pgls7_OU <- phylolm(formula = AL ~ CS, phy = bird_tree, data = bird_data_corrected, model = "OUrandomRoot", boot = 1000)
bird_pgls8_OU <- phylolm(formula = AL ~ DT, phy = bird_tree, data = bird_data_corrected, model = "OUrandomRoot", boot = 1000)
bird_pgls9_OU <- phylolm(formula = CF ~ DT, phy = bird_tree, data = bird_data_corrected, model = "OUrandomRoot", boot = 1000)
bird_pgls10_OU <- phylolm(formula = AL ~ CF, phy = bird_tree, data = bird_data_corrected, model = "OUrandomRoot", boot = 1000)

# BM model
bird_pgls1_BM <- phylolm(formula = DT ~ OS, phy = bird_tree, data = bird_data_corrected, model = "BM", boot = 1000)
bird_pgls2_BM <- phylolm(formula = CS ~ OS, phy = bird_tree, data = bird_data_corrected, model = "BM", boot = 1000)
bird_pgls3_BM <- phylolm(formula = CF ~ OS, phy = bird_tree, data = bird_data_corrected, model = "BM", boot = 1000)
bird_pgls4_BM <- phylolm(formula = AL ~ OS, phy = bird_tree, data = bird_data_corrected, model = "BM", boot = 1000)
bird_pgls5_BM <- phylolm(formula = DT ~ CS, phy = bird_tree, data = bird_data_corrected, model = "BM", boot = 1000)
bird_pgls6_BM <- phylolm(formula = CF ~ CS, phy = bird_tree, data = bird_data_corrected, model = "BM", boot = 1000)
bird_pgls7_BM <- phylolm(formula = AL ~ CS, phy = bird_tree, data = bird_data_corrected, model = "BM", boot = 1000)
bird_pgls8_BM <- phylolm(formula = AL ~ DT, phy = bird_tree, data = bird_data_corrected, model = "BM", boot = 1000)
bird_pgls9_BM <- phylolm(formula = CF ~ DT, phy = bird_tree, data = bird_data_corrected, model = "BM", boot = 1000)
bird_pgls10_BM <- phylolm(formula = AL ~ CF, phy = bird_tree, data = bird_data_corrected, model = "BM", boot = 1000)


### 3.5 Summarize PGLS results
save(bird_pgls1_OU, bird_pgls2_OU, bird_pgls3_OU, bird_pgls4_OU, bird_pgls5_OU,
     bird_pgls6_OU, bird_pgls7_OU, bird_pgls8_OU, bird_pgls9_OU, bird_pgls10_OU,
     file = "result/PGLS/bird_PGLS_OU.RData"
)

save(bird_pgls1_BM, bird_pgls2_BM, bird_pgls3_BM, bird_pgls4_BM, bird_pgls5_BM,
     bird_pgls6_BM, bird_pgls7_BM, bird_pgls8_BM, bird_pgls9_BM, bird_pgls10_BM,
     file = "result/PGLS/bird_PGLS_BM.RData"
)




#-----------------------------------------------------------#
#             4  pPCA analysis; model = lambda or BM        #
#-----------------------------------------------------------#

### 4.1 Prepare the data
bird_ppca_matrix <- as.matrix(bird_data_corrected[, c("OS", "DT", "AL", "CS", "CF")]) 

# Match species order with phylogenetic tree
bird_ppca_matrix <- bird_ppca_matrix[bird_tree$tip.label,, drop = FALSE]

### 4.2 Phylogenetic PCA
# lambda model
pPCA_bird_lambda <- phyl.pca(bird_tree, bird_ppca_matrix, method = "lambda", mode = "cov") 

# BM model
pPCA_bird_BM <- phyl.pca(bird_tree, bird_ppca_matrix, method = "BM", mode = "cov") 

### 4.3 Save pPCA results
save(pPCA_bird_lambda, file = "result/pPCA/bird_pPCA_lambda.RData")
save(pPCA_bird_BM, file = "result/pPCA/bird_pPCA_BM.RData")


#--------------------------------------------------------------------------#
#             5  Phylogenetic path analysis (PPA); model = OU or BM        #
#--------------------------------------------------------------------------#

### 5.1 Define candidate causal models

models <- define_model_set(
  Model_0=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT),
  Model_1=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS),
  Model_2=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS),
  Model_3=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CS),
  Model_4=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CF~CS),
  Model_5=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CF),
  Model_6=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS),
  Model_7=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS),
  Model_8=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CF),
  Model_9=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,CF~CS),
  Model_10=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS),
  Model_11=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CF),
  Model_12=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,CF~CS),
  Model_13=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CS,AL~CF),
  Model_14=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CS,CF~CS),
  Model_15=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CF,CF~CS),
  Model_16=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CS),
  Model_17=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CF),
  Model_18=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,CF~CS),
  Model_19=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS,AL~CF),
  Model_20=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS,CF~CS),
  Model_21=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CF,CF~CS),
  Model_22=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,AL~CF),
  Model_23=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,CF~CS),
  Model_24=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CF,CF~CS),
  Model_25=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,CF~CS,AL~CS),
  Model_26=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CS,AL~CF),
  Model_27=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CS,CF~CS),
  Model_28=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CF,CF~CS),
  Model_29=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS,AL~CF,CF~CS),
  Model_30=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,AL~CF,CF~CS),
  Model_31=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,AL~CF,CF~CS)
  
)


### 5.2 Run the PPA analysis
# OU model
PPA_birds <- phylo_path(models, data = bird_data_corrected, tree = bird_tree, model = 'OUrandomRoot')


# BM model
PPA_birds_BM <- phylo_path(models, data = bird_data_corrected, tree = bird_tree, model = 'BM')

### 5.3 Save PPA results
save(PPA_birds,file = "result/PPA/bird_PPA_results.RData")
save(PPA_birds_BM,file = "result/PPA/bird_PPA_BM.RData")




#-------#-------#-------#-------#-------#-------#-------#-------#-------#
#                                                                       #
#                                  Reptiles                             #
#                                                                       #
#-------#-------#-------#-------#-------#-------#-------#-------#-------#


#------------------------------------------------------------------------------------------------#
#     1 Preparation: Generate body-size-corrected data for further phylogenetic analyses         #
#------------------------------------------------------------------------------------------------#

### 1.1 Load data & tree
reptile_data <- read.csv("Data/all_reptile_data.csv")
reptile_tree <- read.tree("Data/last_reptile_tree.tre")


### 1.2 Log-transform key life-history traits
# Keep species names
rownames(reptile_data) <- reptile_data$Species
reptile_trait_data <- reptile_data[, c("BS", "OS", "DT", "AL", "CS", "CF")]
reptile_trait_data <- log(reptile_trait_data)


### 1.3 Body-size correction (using BS) with PGLS
reptile_residual_data <- data.frame(row.names = rownames(reptile_trait_data))
for (trait in names(reptile_trait_data)) {  
  if (trait != "BS") {  
    model <- phylolm(formula = as.formula(paste(trait, "~ BS")), phy = reptile_tree, data = reptile_trait_data, model = "lambda", boot = 1000)  
    reptile_residual_data[[trait]] <- residuals(model)  
  }
}

### 1.4 Standardize data
reptile_data_corrected <- scale(reptile_residual_data)
reptile_data_corrected <- as.data.frame(reptile_data_corrected)


### 1.5 Get the the body-size-corrected data used for phylogenetic analyses
write.csv(reptile_data_corrected, "Data/reptile_data_corrected.csv", row.names = TRUE)

#------------------------------------------------------------------------------------------------#
#             2  Modelling trait evolution to determine the best model for evolution             #
#------------------------------------------------------------------------------------------------#

### 2.1 Functions to fit and compare trait evolution models
fit_models_for_trait <- function(trait, tree, data) {
  form <- reformulate("1", response = trait)
  models <- c("BM", "EB", "lambda", "OUrandomRoot", "OUfixedRoot")
  
  fits <- lapply(models, function(m)
    phylolm(formula = form, phy = tree, data = data, model = m)
  )
  
  tibble(trait = trait, model = models, AIC = sapply(fits, AIC)) %>%
    mutate(deltaAIC = AIC - min(AIC)) %>%
    arrange(AIC)
}

### 2.2 Fit models for BS
reptile_BS_model <- fit_models_for_trait("BS", reptile_tree, reptile_trait_data)

reptile_BS_model

### 2.3 Fit models for 5 body-size-corrected traits
traits_to_fit <- c("OS", "DT", "AL", "CS", "CF")

reptile_trait_model_comp <- map_dfr(
  traits_to_fit,
  function(x) {
    fit_models_for_trait(
      trait = x,
      tree = reptile_tree,
      data = reptile_data_corrected
    )
  }
)

### 2.3 Model comparison based on AIC, ΔAIC were computed. OU model turns out to be the best model for most traits
reptile_trait_model_comp

# 2.4 Save model comparison results
save(reptile_BS_model, reptile_trait_model_comp,file = "result/model_comparison/reptile_trait_model.RData")



#--------------------------------------------------------------------------------#
#             3  Pairwise PGLS for each trait pair based on OU or BM model       #
#--------------------------------------------------------------------------------#

### 3.1 Compare evolutionary models for all PGLS trait pairs
fit_pgls_models <- function(formula, tree, data) {
  models <- c("BM", "EB", "lambda", "OUrandomRoot", "OUfixedRoot")
  fits <- lapply(models, function(m)
    phylolm(formula = formula, phy = tree, data = data, model = m)
  )
  
  tibble(formula = deparse(formula), model = models,
         AIC = sapply(fits, AIC)) %>%
    mutate(deltaAIC = AIC - min(AIC)) %>%
    arrange(AIC)
}

### 3.2 Fit models for all 10 trait pairs
trait_pairs <- list(
  c("DT", "OS"), c("CS", "OS"), c("CF", "OS"), c("AL", "OS"),
  c("DT", "CS"), c("CF", "CS"), c("AL", "CS"),
  c("AL", "DT"), c("CF", "DT"), c("AL", "CF")
)

reptile_pgls_model_comp <- purrr::map_dfr(trait_pairs, function(x)
  fit_pgls_models(as.formula(paste(x[1], "~", x[2])),
                  reptile_tree, reptile_data_corrected)
)

### 3.3 View and save model comparison results
reptile_pgls_model_comp

save(reptile_pgls_model_comp, file = "result/model_comparison/reptile_pgls_model_comp.RData")


### 3.4 Fit PGLS for all trait pairs
# OU model
reptile_pgls1_OU <- phylolm(formula = DT ~ OS, phy = reptile_tree, data = reptile_data_corrected, model = "OUrandomRoot", boot = 1000)
reptile_pgls2_OU <- phylolm(formula = CS ~ OS, phy = reptile_tree, data = reptile_data_corrected, model = "OUrandomRoot", boot = 1000)
reptile_pgls3_OU <- phylolm(formula = CF ~ OS, phy = reptile_tree, data = reptile_data_corrected, model = "OUrandomRoot", boot = 1000)
reptile_pgls4_OU <- phylolm(formula = AL ~ OS, phy = reptile_tree, data = reptile_data_corrected, model = "OUrandomRoot", boot = 1000)
reptile_pgls5_OU <- phylolm(formula = DT ~ CS, phy = reptile_tree, data = reptile_data_corrected, model = "OUrandomRoot", boot = 1000)
reptile_pgls6_OU <- phylolm(formula = CF ~ CS, phy = reptile_tree, data = reptile_data_corrected, model = "OUrandomRoot", boot = 1000)
reptile_pgls7_OU <- phylolm(formula = AL ~ CS, phy = reptile_tree, data = reptile_data_corrected, model = "OUrandomRoot", boot = 1000)
reptile_pgls8_OU <- phylolm(formula = AL ~ DT, phy = reptile_tree, data = reptile_data_corrected, model = "OUrandomRoot", boot = 1000)
reptile_pgls9_OU <- phylolm(formula = CF ~ DT, phy = reptile_tree, data = reptile_data_corrected, model = "OUrandomRoot", boot = 1000)
reptile_pgls10_OU <- phylolm(formula = AL ~ CF, phy = reptile_tree, data = reptile_data_corrected, model = "OUrandomRoot", boot = 1000)

# BM model
reptile_pgls1_BM <- phylolm(formula = DT ~ OS, phy = reptile_tree, data = reptile_data_corrected, model = "BM", boot = 1000)
reptile_pgls2_BM <- phylolm(formula = CS ~ OS, phy = reptile_tree, data = reptile_data_corrected, model = "BM", boot = 1000)
reptile_pgls3_BM <- phylolm(formula = CF ~ OS, phy = reptile_tree, data = reptile_data_corrected, model = "BM", boot = 1000)
reptile_pgls4_BM <- phylolm(formula = AL ~ OS, phy = reptile_tree, data = reptile_data_corrected, model = "BM", boot = 1000)
reptile_pgls5_BM <- phylolm(formula = DT ~ CS, phy = reptile_tree, data = reptile_data_corrected, model = "BM", boot = 1000)
reptile_pgls6_BM <- phylolm(formula = CF ~ CS, phy = reptile_tree, data = reptile_data_corrected, model = "BM", boot = 1000)
reptile_pgls7_BM <- phylolm(formula = AL ~ CS, phy = reptile_tree, data = reptile_data_corrected, model = "BM", boot = 1000)
reptile_pgls8_BM <- phylolm(formula = AL ~ DT, phy = reptile_tree, data = reptile_data_corrected, model = "BM", boot = 1000)
reptile_pgls9_BM <- phylolm(formula = CF ~ DT, phy = reptile_tree, data = reptile_data_corrected, model = "BM", boot = 1000)
reptile_pgls10_BM <- phylolm(formula = AL ~ CF, phy = reptile_tree, data = reptile_data_corrected, model = "BM", boot = 1000)


### 3.5 Summarize PGLS results
save(reptile_pgls1_OU, reptile_pgls2_OU, reptile_pgls3_OU, reptile_pgls4_OU, reptile_pgls5_OU,
     reptile_pgls6_OU, reptile_pgls7_OU, reptile_pgls8_OU, reptile_pgls9_OU, reptile_pgls10_OU,
     file = "result/PGLS/reptile_PGLS_OU.RData"
)

save(reptile_pgls1_BM, reptile_pgls2_BM, reptile_pgls3_BM, reptile_pgls4_BM, reptile_pgls5_BM,
     reptile_pgls6_BM, reptile_pgls7_BM, reptile_pgls8_BM, reptile_pgls9_BM, reptile_pgls10_BM,
     file = "result/PGLS/reptile_PGLS_BM.RData"
)



#-----------------------------------------------------------#
#             4  pPCA analysis; model = lambda or BM        #
#-----------------------------------------------------------#

### 4.1 Prepare the data
reptile_ppca_matrix <- as.matrix(reptile_data_corrected[, c("OS", "DT", "AL", "CS", "CF")]) 

# Match species order with phylogenetic tree
reptile_ppca_matrix <- reptile_ppca_matrix[reptile_tree$tip.label,, drop = FALSE]

### 4.2 Phylogenetic PCA
# lambda model
pPCA_reptile_lambda <- phyl.pca(reptile_tree, reptile_ppca_matrix, method = "lambda", mode = "cov") 

# BM model
pPCA_reptile_BM <- phyl.pca(reptile_tree, reptile_ppca_matrix, method = "BM", mode = "cov") 

### 4.3 Save pPCA results
save(pPCA_reptile_lambda, file = "result/pPCA/reptile_pPCA_lambda.RData")
save(pPCA_reptile_BM, file = "result/pPCA/reptile_pPCA_BM.RData")


#--------------------------------------------------------------------------#
#             5  Phylogenetic path analysis (PPA); model = OU or BM        #
#--------------------------------------------------------------------------#

### 5.1 Define candidate causal models

models <- define_model_set(
  Model_0=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT),
  Model_1=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS),
  Model_2=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS),
  Model_3=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CS),
  Model_4=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CF~CS),
  Model_5=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CF),
  Model_6=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS),
  Model_7=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS),
  Model_8=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CF),
  Model_9=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,CF~CS),
  Model_10=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS),
  Model_11=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CF),
  Model_12=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,CF~CS),
  Model_13=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CS,AL~CF),
  Model_14=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CS,CF~CS),
  Model_15=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CF,CF~CS),
  Model_16=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CS),
  Model_17=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CF),
  Model_18=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,CF~CS),
  Model_19=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS,AL~CF),
  Model_20=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS,CF~CS),
  Model_21=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CF,CF~CS),
  Model_22=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,AL~CF),
  Model_23=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,CF~CS),
  Model_24=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CF,CF~CS),
  Model_25=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,CF~CS,AL~CS),
  Model_26=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CS,AL~CF),
  Model_27=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CS,CF~CS),
  Model_28=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CF,CF~CS),
  Model_29=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS,AL~CF,CF~CS),
  Model_30=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,AL~CF,CF~CS),
  Model_31=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,AL~CF,CF~CS)
  
)


### 5.2 Run the PPA analysis
# OU model 
PPA_reptiles <- phylo_path(models, data = reptile_data_corrected, tree = reptile_tree, model = 'OUrandomRoot')

# BM model
PPA_reptiles_BM <- phylo_path(models, data = reptile_data_corrected, tree = reptile_tree, model = 'BM')

### 5.3 Save PPA results
save(PPA_reptiles,file = "result/PPA/reptile_PPA_results.RData")
save(PPA_reptiles_BM,file = "result/PPA/reptile_PPA_BM.RData")



#-------#-------#-------#-------#-------#-------#-------#-------#-------#
#                                                                       #
#             raw data (including BS) PPA for three taxa                #
#                                                                       #
#-------#-------#-------#-------#-------#-------#-------#-------#-------#

mammal_trait_scale <- scale(mammal_trait_data)
mammal_trait_scale <- as.data.frame(mammal_trait_scale)

bird_trait_scale <- scale(bird_trait_data)
bird_trait_scale <- as.data.frame(bird_trait_scale)

reptile_trait_scale <- scale(reptile_trait_data)
reptile_trait_scale <- as.data.frame(reptile_trait_scale)

# Define candidate causal models
models <- define_model_set(
  Model_0=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,OS~BS,DT~BS,AL~BS),
  Model_1=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~BS),
  Model_2=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CF~BS),
  Model_3=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,OS~BS,DT~BS,AL~BS,CS~BS),
  Model_4=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,OS~BS,DT~BS,AL~BS,CF~BS),
  Model_5=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~BS,CF~BS),
  Model_6=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,OS~BS,DT~BS,AL~BS),
  Model_7=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,CS~BS),
  Model_8=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,CF~BS),
  Model_9=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,OS~BS,DT~BS,AL~BS,CS~BS),
  Model_10=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,OS~BS,DT~BS,AL~BS,CF~BS),
  Model_11=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,CS~BS,CF~BS),
  Model_12=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,OS~BS,DT~BS,AL~BS),
  Model_13=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,CS~BS),
  Model_14=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,CF~BS),
  Model_15=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,OS~BS,DT~BS,AL~BS,CS~BS),
  Model_16=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,OS~BS,DT~BS,AL~BS,CF~BS),
  Model_17=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,CS~BS,CF~BS),
  Model_18=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CS,OS~BS,DT~BS,AL~BS),
  Model_19=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CS,CS~BS),
  Model_20=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CS,CF~BS),
  Model_21=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CS,OS~BS,DT~BS,AL~BS,CS~BS),
  Model_22=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CS,OS~BS,DT~BS,AL~BS,CF~BS),
  Model_23=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CS,CS~BS,CF~BS),
  Model_24=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CF~CS,OS~BS,DT~BS,AL~BS),
  Model_25=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CF~CS,CS~BS),
  Model_26=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CF~CS,CF~BS),
  Model_27=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CF~CS,OS~BS,DT~BS,AL~BS,CS~BS),
  Model_28=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CF~CS,OS~BS,DT~BS,AL~BS,CF~BS),
  Model_29=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CF~CS,CS~BS,CF~BS),
  Model_30=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CF,OS~BS,DT~BS,AL~BS),
  Model_31=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CF,CS~BS),
  Model_32=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CF,CF~BS),
  Model_33=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CF,OS~BS,DT~BS,AL~BS,CS~BS),
  Model_34=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CF,OS~BS,DT~BS,AL~BS,CF~BS),
  Model_35=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CF,CS~BS,CF~BS),
  Model_36=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,OS~BS,DT~BS,AL~BS),
  Model_37=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,CS~BS),
  Model_38=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,CF~BS),
  Model_39=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,OS~BS,DT~BS,AL~BS,CS~BS),
  Model_40=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,OS~BS,DT~BS,AL~BS,CF~BS),
  Model_41=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,CS~BS,CF~BS),
  Model_42=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS,OS~BS,DT~BS,AL~BS),
  Model_43=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS,CS~BS),
  Model_44=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS,CF~BS),
  Model_45=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS,OS~BS,DT~BS,AL~BS,CS~BS),
  Model_46=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS,OS~BS,DT~BS,AL~BS,CF~BS),
  Model_47=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS,CS~BS,CF~BS),
  Model_48=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CF,OS~BS,DT~BS,AL~BS),
  Model_49=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CF,CS~BS),
  Model_50=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CF,CF~BS),
  Model_51=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CF,OS~BS,DT~BS,AL~BS,CS~BS),
  Model_52=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CF,OS~BS,DT~BS,AL~BS,CF~BS),
  Model_53=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CF,CS~BS,CF~BS),
  Model_54=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,CF~CS,OS~BS,DT~BS,AL~BS),
  Model_55=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,CF~CS,CS~BS),
  Model_56=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,CF~CS,CF~BS),
  Model_57=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,CF~CS,OS~BS,DT~BS,AL~BS,CS~BS),
  Model_58=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,CF~CS,OS~BS,DT~BS,AL~BS,CF~BS),
  Model_59=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,CF~CS,CS~BS,CF~BS),
  Model_60=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,OS~BS,DT~BS,AL~BS),
  Model_61=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,CS~BS),
  Model_62=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,CF~BS),
  Model_63=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,OS~BS,DT~BS,AL~BS,CS~BS),
  Model_64=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,OS~BS,DT~BS,AL~BS,CF~BS),
  Model_65=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,CS~BS,CF~BS),
  Model_66=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CF,OS~BS,DT~BS,AL~BS),
  Model_67=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CF,CS~BS),
  Model_68=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CF,CF~BS),
  Model_69=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CF,OS~BS,DT~BS,AL~BS,CS~BS),
  Model_70=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CF,OS~BS,DT~BS,AL~BS,CF~BS),
  Model_71=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CF,CS~BS,CF~BS),
  Model_72=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,CF~CS,OS~BS,DT~BS,AL~BS),
  Model_73=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,CF~CS,CS~BS),
  Model_74=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,CF~CS,CF~BS),
  Model_75=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,CF~CS,OS~BS,DT~BS,AL~BS,CS~BS),
  Model_76=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,CF~CS,OS~BS,DT~BS,AL~BS,CF~BS),
  Model_77=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,CF~CS,CS~BS,CF~BS),
  Model_78=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CS,AL~CF,OS~BS,DT~BS,AL~BS),
  Model_79=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CS,AL~CF,CS~BS),
  Model_80=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CS,AL~CF,CF~BS),
  Model_81=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CS,AL~CF,OS~BS,DT~BS,AL~BS,CS~BS),
  Model_82=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CS,AL~CF,OS~BS,DT~BS,AL~BS,CF~BS),
  Model_83=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CS,AL~CF,CS~BS,CF~BS),
  Model_84=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CS,CF~CS,OS~BS,DT~BS,AL~BS),
  Model_85=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CS,CF~CS,CS~BS),
  Model_86=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CS,CF~CS,CF~BS),
  Model_87=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CS,CF~CS,OS~BS,DT~BS,AL~BS,CS~BS),
  Model_88=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CS,CF~CS,OS~BS,DT~BS,AL~BS,CF~BS),
  Model_89=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CS,CF~CS,CS~BS,CF~BS),
  Model_90=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CF,CF~CS,OS~BS,DT~BS,AL~BS),
  Model_91=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CF,CF~CS,CS~BS),
  Model_92=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CF,CF~CS,CF~BS),
  Model_93=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CF,CF~CS,OS~BS,DT~BS,AL~BS,CS~BS),
  Model_94=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CF,CF~CS,OS~BS,DT~BS,AL~BS,CF~BS),
  Model_95=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CF,CF~CS,CS~BS,CF~BS),
  Model_96=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CS,OS~BS,DT~BS,AL~BS),
  Model_97=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CS,CS~BS),
  Model_98=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CS,CF~BS),
  Model_99=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CS,OS~BS,DT~BS,AL~BS,CS~BS),
  Model_100=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CS,OS~BS,DT~BS,AL~BS,CF~BS),
  Model_101=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CS,CS~BS,CF~BS),
  Model_102=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CF,OS~BS,DT~BS,AL~BS),
  Model_103=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CF,CS~BS),
  Model_104=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CF,CF~BS),
  Model_105=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CF,OS~BS,DT~BS,AL~BS,CS~BS),
  Model_106=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CF,OS~BS,DT~BS,AL~BS,CF~BS),
  Model_107=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CF,CS~BS,CF~BS),
  Model_108=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,CF~CS,OS~BS,DT~BS,AL~BS),
  Model_109=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,CF~CS,CS~BS),
  Model_110=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,CF~CS,CF~BS),
  Model_111=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,CF~CS,OS~BS,DT~BS,AL~BS,CS~BS),
  Model_112=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,CF~CS,OS~BS,DT~BS,AL~BS,CF~BS),
  Model_113=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,CF~CS,CS~BS,CF~BS),
  Model_114=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS,AL~CF,OS~BS,DT~BS,AL~BS),
  Model_115=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS,AL~CF,CS~BS),
  Model_116=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS,AL~CF,CF~BS),
  Model_117=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS,AL~CF,OS~BS,DT~BS,AL~BS,CS~BS),
  Model_118=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS,AL~CF,OS~BS,DT~BS,AL~BS,CF~BS),
  Model_119=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS,AL~CF,CS~BS,CF~BS),
  Model_120=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS,CF~CS,OS~BS,DT~BS,AL~BS),
  Model_121=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS,CF~CS,CS~BS),
  Model_122=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS,CF~CS,CF~BS),
  Model_123=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS,CF~CS,OS~BS,DT~BS,AL~BS,CS~BS),
  Model_124=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS,CF~CS,OS~BS,DT~BS,AL~BS,CF~BS),
  Model_125=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS,CF~CS,CS~BS,CF~BS),
  Model_126=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CF,CF~CS,OS~BS,DT~BS,AL~BS),
  Model_127=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CF,CF~CS,CS~BS),
  Model_128=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CF,CF~CS,CF~BS),
  Model_129=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CF,CF~CS,OS~BS,DT~BS,AL~BS,CS~BS),
  Model_130=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CF,CF~CS,OS~BS,DT~BS,AL~BS,CF~BS),
  Model_131=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CF,CF~CS,CS~BS,CF~BS),
  Model_132=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,AL~CF,OS~BS,DT~BS,AL~BS),
  Model_133=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,AL~CF,CS~BS),
  Model_134=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,AL~CF,CF~BS),
  Model_135=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,AL~CF,OS~BS,DT~BS,AL~BS,CS~BS),
  Model_136=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,AL~CF,OS~BS,DT~BS,AL~BS,CF~BS),
  Model_137=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,AL~CF,CS~BS,CF~BS),
  Model_138=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,CF~CS,OS~BS,DT~BS,AL~BS),
  Model_139=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,CF~CS,CS~BS),
  Model_140=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,CF~CS,CF~BS),
  Model_141=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,CF~CS,OS~BS,DT~BS,AL~BS,CS~BS),
  Model_142=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,CF~CS,OS~BS,DT~BS,AL~BS,CF~BS),
  Model_143=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,CF~CS,CS~BS,CF~BS),
  Model_144=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CF,CF~CS,OS~BS,DT~BS,AL~BS),
  Model_145=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CF,CF~CS,CS~BS),
  Model_146=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CF,CF~CS,CF~BS),
  Model_147=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CF,CF~CS,OS~BS,DT~BS,AL~BS,CS~BS),
  Model_148=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CF,CF~CS,OS~BS,DT~BS,AL~BS,CF~BS),
  Model_149=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CF,CF~CS,CS~BS,CF~BS),
  Model_150=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CS,AL~CF,CF~CS,OS~BS,DT~BS,AL~BS),
  Model_151=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CS,AL~CF,CF~CS,CS~BS),
  Model_152=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CS,AL~CF,CF~CS,CF~BS),
  Model_153=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CS,AL~CF,CF~CS,OS~BS,DT~BS,AL~BS,CS~BS),
  Model_154=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CS,AL~CF,CF~CS,OS~BS,DT~BS,AL~BS,CF~BS),
  Model_155=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~CS,AL~CF,CF~CS,CS~BS,CF~BS),
  Model_156=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CS,AL~CF,OS~BS,DT~BS,AL~BS),
  Model_157=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CS,AL~CF,CS~BS),
  Model_158=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CS,AL~CF,CF~BS),
  Model_159=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CS,AL~CF,OS~BS,DT~BS,AL~BS,CS~BS),
  Model_160=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CS,AL~CF,OS~BS,DT~BS,AL~BS,CF~BS),
  Model_161=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CS,AL~CF,CS~BS,CF~BS),
  Model_162=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CS,CF~CS,OS~BS,DT~BS,AL~BS),
  Model_163=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CS,CF~CS,CS~BS),
  Model_164=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CS,CF~CS,CF~BS),
  Model_165=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CS,CF~CS,OS~BS,DT~BS,AL~BS,CS~BS),
  Model_166=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CS,CF~CS,OS~BS,DT~BS,AL~BS,CF~BS),
  Model_167=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CS,CF~CS,CS~BS,CF~BS),
  Model_168=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CF,CF~CS,OS~BS,DT~BS,AL~BS),
  Model_169=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CF,CF~CS,CS~BS),
  Model_170=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CF,CF~CS,CF~BS),
  Model_171=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CF,CF~CS,OS~BS,DT~BS,AL~BS,CS~BS),
  Model_172=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CF,CF~CS,OS~BS,DT~BS,AL~BS,CF~BS),
  Model_173=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~OS,AL~CF,CF~CS,CS~BS,CF~BS),
  Model_174=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS,AL~CF,CF~CS,OS~BS,DT~BS,AL~BS),
  Model_175=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS,AL~CF,CF~CS,CS~BS),
  Model_176=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS,AL~CF,CF~CS,CF~BS),
  Model_177=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS,AL~CF,CF~CS,OS~BS,DT~BS,AL~BS,CS~BS),
  Model_178=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS,AL~CF,CF~CS,OS~BS,DT~BS,AL~BS,CF~BS),
  Model_179=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,CS~OS,AL~CS,AL~CF,CF~CS,CS~BS,CF~BS),
  Model_180=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,AL~CF,CF~CS,OS~BS,DT~BS,AL~BS),
  Model_181=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,AL~CF,CF~CS,CS~BS),
  Model_182=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,AL~CF,CF~CS,CF~BS),
  Model_183=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,AL~CF,CF~CS,OS~BS,DT~BS,AL~BS,CS~BS),
  Model_184=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,AL~CF,CF~CS,OS~BS,DT~BS,AL~BS,CF~BS),
  Model_185=c(CF~OS,DT~OS,DT~CS,AL~DT,CF~DT,AL~OS,AL~CS,AL~CF,CF~CS,CS~BS,CF~BS))


# mammal 
PPA_mammal_BS <- phylo_path(models, data = mammal_trait_scale, tree = mammal_tree, model = 'OUrandomRoot')

# bird
PPA_bird_BS <- phylo_path(models, data = bird_trait_scale, tree = bird_tree, model = 'OUrandomRoot')

# reptile
PPA_reptile_BS <- phylo_path(models, data = reptile_trait_scale, tree = reptile_tree, model = 'OUrandomRoot')

save(PPA_mammal_BS,file = "result/PPA/PPA_mammal_BS.RData")
save(PPA_bird_BS,file = "result/PPA/PPA_bird_BS.RData")
save(PPA_reptile_BS,file = "result/PPA/PPA_reptile_BS.RData")

