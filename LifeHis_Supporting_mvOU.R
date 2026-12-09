#----------------------------------------------------------------------------#
#                                                                            #
#                  Zhang et al. Code for sensitive analyses                  #
#                   regarding: multivariate OU modelling                     #
#                                                                            #
#----------------------------------------------------------------------------#

library(tidyverse)
library(ape)
library(mvSLOUCH)
library(phylopath)
library(PCMBaseCpp) 
library(igraph)
library(tidyverse)
library(foreach)
library(doParallel)
library(ggpubr)
library(patchwork)
library(knitr)
library(kableExtra)
library(Rphylopars)
library(phylolm)

#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#
#                                                                           #
#                                                                           #
#           1. mvBM vs. mvOU; Syytype = Diagonal (Figure S14)               #
#           2. mvOU: NULL vs. candidate models (Figure S14)                 #
#           3. mvOU: Covariance matrix (Figure S16-S18)                     #
#           4. mvOU: Imputated data for birds (Figure S15a-b)               #
#           5. mvOU: Without Offspring size (Figure S15c-d)                 #
#                                                                           #
#                                                                           #
#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#


#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#
#                                                                           #
#                           1. mvBM; Syytype = Diagonal                     #
#                                                                           #
#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#

# Description: This analysis is to check if the coevolution of life history traits can be better explained
# by mvBM models, rather than mvOU models reported in the main text. 

#-----------------------------#
#            Mammal           # 
#-----------------------------#

#-------------------------------------
#      Step 1: Data preparation 
#-------------------------------------

### 1 Scale the maximum tree height to 1
mammal_tree <- read.tree("Data/last_mammal_tree.tre")
tree_height <-mvSLOUCH::phyltree_paths(mammal_tree)$tree_height
mammal_tree_scaled <- mammal_tree
mammal_tree_scaled$edge.length <- mammal_tree_scaled$edge.length/tree_height

### 2 Prepare the data to have the order of columns constrained
mammal_data <- read.csv("Data/mammal_data_corrected.csv")
mammal_data <- mammal_data[,1:6]
mammal_data <- mammal_data %>% column_to_rownames(var = "X")
colnames(mammal_data) <- c("OS", "DT", "AL", "CS", "CF")
mammal_data <- mammal_data[, c("DT", "OS", "AL", "CS", "CF")]
mammal_data_ordered <- mammal_data[mammal_tree_scaled$tip.label, ]

### 3 Check the data and tree 
# Check the tree height = 1
mvSLOUCH::phyltree_paths(mammal_tree_scaled)$tree_height
# Column orders: should return all TRUE
table(colnames(mammal_data_ordered) == c("DT", "OS", "AL", "CS", "CF"))
# Row orders: confirm if this is done, should return TRUE
isTRUE(all.equal(mammal_tree_scaled$tip.label,rownames(mammal_data_ordered)))
# Row orders: should return all TRUE
table(row.names(mammal_data_ordered) == mammal_tree_scaled$tip.label)

#  Transform the data to a matrix
mammal_data_ordered <- as.matrix(mammal_data_ordered)

#-------------------------------------
#       Step 2: Model fitting
#-------------------------------------
# mvBM model
mvBM_mammal <- mvSLOUCH::BrownianMotionModel(mammal_tree_scaled,mammal_data_ordered)


#-----------------------------#
#             Bird            # 
#-----------------------------#

#-------------------------------------
#      Step 1: Data preparation 
#-------------------------------------

### 1 Scale the maximum tree height to 1
bird_tree <- read.tree("Data/last_bird_tree.tre")
tree_height <- mvSLOUCH::phyltree_paths(bird_tree)$tree_height
bird_tree_scaled <- bird_tree
bird_tree_scaled$edge.length <- bird_tree_scaled$edge.length/tree_height

# Check the tree height = 1
mvSLOUCH::phyltree_paths(bird_tree_scaled)$tree_height

### 2 Prepare the data to have the order of columns constrained
bird_data <- read.csv("Data/bird_data_corrected.csv")

bird_data <- bird_data[,1:6]
bird_data <- bird_data %>% column_to_rownames(var = "X")
colnames(bird_data) <- c("OS", "DT", "AL", "CS", "CF")
bird_data <- bird_data[, c("DT", "OS", "AL", "CS", "CF")]
bird_data_ordered <- bird_data[bird_tree_scaled$tip.label, ]

### 3 Check the data and tree 
# Check the tree height = 1
mvSLOUCH::phyltree_paths(bird_tree_scaled)$tree_height
# Column orders: should return all TRUE
table(colnames(bird_data_ordered) == c("DT", "OS", "AL", "CS", "CF"))
# Row orders: confirm if this is done, should return TRUE
isTRUE(all.equal(bird_tree_scaled$tip.label,rownames(bird_data_ordered)))
# Row orders: should return all TRUE
table(row.names(bird_data_ordered) == bird_tree_scaled$tip.label)
#  Transform the data to a matrix
bird_data_ordered <- as.matrix(bird_data_ordered)

#-------------------------------------
#       Step 2: Model fitting
#-------------------------------------
# mvBM model
mvBM_bird <- mvSLOUCH::BrownianMotionModel(bird_tree_scaled,bird_data_ordered)



#--------------------------------#
#             Reptile            # 
#--------------------------------#

#-------------------------------------
#      Step 1: Data preparation 
#-------------------------------------
### 1 Scale the maximum tree height to 1
reptile_tree <- read.tree("Data/last_reptile_tree.tre")
tree_height <-mvSLOUCH::phyltree_paths(reptile_tree)$tree_height
reptile_tree_scaled <- reptile_tree
reptile_tree_scaled$edge.length <- reptile_tree_scaled$edge.length/tree_height

### 2 Prepare the data to have the order of columns constrained
reptile_data <- read.csv("Data/reptile_data_corrected.csv")
reptile_data <- reptile_data[,1:6]
reptile_data <- reptile_data %>% column_to_rownames(var = "X")
colnames(reptile_data) <- c("OS", "DT", "AL", "CS", "CF")
reptile_data <- reptile_data[, c("DT", "OS", "AL", "CS", "CF")]
reptile_data_ordered <- reptile_data[reptile_tree_scaled$tip.label, ]

### 3 Check the data and tree 
# Check the tree height = 1
mvSLOUCH::phyltree_paths(reptile_tree_scaled)$tree_height
# Column orders: should return all TRUE
table(colnames(reptile_data_ordered) == c("DT", "OS", "AL", "CS", "CF"))
# Row orders: confirm if this is done, should return TRUE
isTRUE(all.equal(reptile_tree_scaled$tip.label,rownames(reptile_data_ordered)))
# Row orders: should return all TRUE
table(row.names(reptile_data_ordered) == reptile_tree_scaled$tip.label)

#  Transform the data to a matrix
reptile_data_ordered <- as.matrix(reptile_data_ordered)

#-------------------------------------
#       Step 2: Model fitting
#-------------------------------------
# mvBM model
mvBM_reptile <- mvSLOUCH::BrownianMotionModel(reptile_tree_scaled,reptile_data_ordered)


#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#
#                                                                           #
#                          2. mvOU Full; Syytype = Diagonal                 #
#                                                                           #
#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#

# Description: This analysis is to check if the coevolution of life history traits can be better explained
# by a full-parameterized mvOU models, rather than mvOU models reported in the main text. 

#-----------------------------#
#            Mammal           # 
#-----------------------------#
### Load the pre-computated mvOU results
load("result/mvOU/Mammal_SyyDiagonal_OUOU_fit_niter500.RData")
load("result/mvOU/Mammal_SyyDiagonal_FULL_niter100.RData")

#---------------------------------------------------------
#      Step 1: Obtain AICc for models in comparison 
#---------------------------------------------------------

### 1 Get the AICc of 100 iterations of full mvOU models
Mammal_SyyDiagonal_FULL_niter100_AICc <- data.frame()
for (n in 1:100) {
  OUOUmodel <- Mammal_SyyDiagonal_FULL_niter100[[n]]
  df <- data.frame(
    Model = "Full",
    AIC = OUOUmodel$FinalFound$ParamSummary$aic,
    AICc = OUOUmodel$FinalFound$ParamSummary$aic.c,
    SIC = OUOUmodel$FinalFound$ParamSummary$sic,
    BIC = OUOUmodel$FinalFound$ParamSummary$bic,
    R2 = OUOUmodel$FinalFound$ParamSummary$RSS$R2,
    LogLik = OUOUmodel$FinalFound$ParamSummary$LogLik,
    DOF = OUOUmodel$FinalFound$ParamSummary$dof,
    Group = "Mammal",
    Syytype="Diagonal",
    Iteration = n
  )
  Mammal_SyyDiagonal_FULL_niter100_AICc <- rbind(Mammal_SyyDiagonal_FULL_niter100_AICc, df)
}

### 2 Get the AICc for the best full mvOU model, and add AICc for mvBM model
Mammal_SyyDiagonal_FULL_niter100_AICc_best <- Mammal_SyyDiagonal_FULL_niter100_AICc %>%
  slice_min(AICc, n = 1, with_ties = FALSE) %>%
  select(Model, AICc) %>%
  add_row(Model = "mvBM", AICc = mvBM_mammal[["ParamSummary"]][["aic.c"]])

### 3 Get the AICc for the best mvOU model out of 32 candidate models
Mammal_SyyDiagonal_OUOU_fit_niter500_best <- Mammal_SyyDiagonal_OUOU_fit_niter500 %>%
  group_by(Model) %>%
  slice_min(AICc, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(Model, AICc)

### 4 Get the Final AICc for all models in comparison
Mammal_SyyDiagonal_AICc <- rbind(Mammal_SyyDiagonal_FULL_niter100_AICc_best, Mammal_SyyDiagonal_OUOU_fit_niter500_best)

#-----------------------------------------------------------
#      Step 2: Visualization (Figure S14; Mammal panel) 
#-----------------------------------------------------------
df <- Mammal_SyyDiagonal_AICc %>%
  arrange(AICc) %>%
  mutate(
    Model = factor(Model, levels = Model),
    group = case_when(
      Model == "mvBM" ~ "mvBM",
      Model == "Full" ~ "Full",
      TRUE ~ "Candidate"
    )
  )

p1 <- ggplot(df, aes(x = AICc, y = Model)) +
  geom_segment(aes(x = min(AICc), xend = AICc, yend = Model),
               color = "grey80") +
  geom_point(aes(color = group), size = 3) +
  scale_color_manual(values = c(
    "mvBM" = "#D55E00", 
    "Full" = "skyblue3",   
    "Candidate" = "grey30"
  )) +
  theme_classic() +
  labs(x = "AICc", y = "Model", color = NULL) +
  ggtitle("Mammal") +
  theme(
    panel.grid.major.y = element_blank(),
    plot.title = element_text(face = "bold", hjust = 0.5),
    legend.position = "none"
  )
p1

#-----------------------------#
#             Bird            # 
#-----------------------------#
### Load the pre-computated mvOU results
load("result/mvOU/Bird_SyyDiagonal_OUOU_fit_niter500.RData")
load("result/mvOU/Bird_SyyDiagonal_FULL_niter100.RData")

#---------------------------------------------------------
#      Step 1: Obtain AICc for models in comparison 
#---------------------------------------------------------
### 1 Get the AICc of 100 iterations of full mvOU models
Bird_SyyDiagonal_FULL_niter100_AICc <- data.frame()
for (n in 1:100) {
  OUOUmodel <- Bird_SyyDiagonal_FULL_niter100[[n]]
  df <- data.frame(
    Model = "Full",
    AIC = OUOUmodel$FinalFound$ParamSummary$aic,
    AICc = OUOUmodel$FinalFound$ParamSummary$aic.c,
    SIC = OUOUmodel$FinalFound$ParamSummary$sic,
    BIC = OUOUmodel$FinalFound$ParamSummary$bic,
    R2 = OUOUmodel$FinalFound$ParamSummary$RSS$R2,
    LogLik = OUOUmodel$FinalFound$ParamSummary$LogLik,
    DOF = OUOUmodel$FinalFound$ParamSummary$dof,
    Group = "Mammal",
    Syytype="Diagonal",
    Iteration = n
  )
  Bird_SyyDiagonal_FULL_niter100_AICc <- rbind(Bird_SyyDiagonal_FULL_niter100_AICc, df)
}

### 2 Get the AICc for the best full mvOU model, and add AICc for mvBM model
Bird_SyyDiagonal_FULL_niter100_AICc_best <- Bird_SyyDiagonal_FULL_niter100_AICc %>%
  slice_min(AICc, n = 1, with_ties = FALSE) %>%
  select(Model, AICc) %>%
  add_row(Model = "mvBM", AICc = mvBM_bird[["ParamSummary"]][["aic.c"]])

### 3 Get the AICc for the best mvOU model out of 32 candidate models
Bird_SyyDiagonal_OUOU_fit_niter500_best <- Bird_SyyDiagonal_OUOU_fit_niter500 %>%
  group_by(Model) %>%
  slice_min(AICc, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(Model, AICc)

### 4 Get the Final AICc for all models in comparison
Bird_SyyDiagonal_AICc <- rbind(Bird_SyyDiagonal_FULL_niter100_AICc_best, Bird_SyyDiagonal_OUOU_fit_niter500_best)

#-----------------------------------------------------------
#      Step 2: Visualization (Figure S14; Bird panel) 
#-----------------------------------------------------------
df <- Bird_SyyDiagonal_AICc %>%
  arrange(AICc) %>%
  mutate(
    Model = factor(Model, levels = Model),
    group = case_when(
      Model == "mvBM" ~ "mvBM",
      Model == "Full" ~ "Full",
      TRUE ~ "Candidate"
    )
  )

p2 <- ggplot(df, aes(x = AICc, y = Model)) +
  geom_segment(aes(x = min(AICc), xend = AICc, yend = Model),
               color = "grey80") +
  geom_point(aes(color = group), size = 3) +
  scale_color_manual(values = c(
    "mvBM" = "#D55E00", 
    "Full" = "skyblue3",   
    "Candidate" = "grey30"
  )) +
  theme_classic() +
  labs(x = "AICc", y = "Model", color = NULL) +
  ggtitle("Bird") +
  theme(
    panel.grid.major.y = element_blank(),
    plot.title = element_text(face = "bold", hjust = 0.5),
    legend.position = "none"
  )

p2

#--------------------------------#
#             Reptile            # 
#--------------------------------#
### Load the pre-computated mvOU results
load("result/mvOU/Reptile_SyyDiagonal_OUOU_fit_niter500.RData")
load("result/mvOU/Reptile_SyyDiagonal_FULL_niter100.RData")

#---------------------------------------------------------
#      Step 1: Obtain AICc for models in comparison 
#---------------------------------------------------------
### 1 Get the AICc of 100 iterations of full mvOU models
Reptile_SyyDiagonal_FULL_niter100_AICc <- data.frame()
for (n in 1:100) {
  OUOUmodel <- Reptile_SyyDiagonal_FULL_niter100[[n]]
  df <- data.frame(
    Model = "Full",
    AIC = OUOUmodel$FinalFound$ParamSummary$aic,
    AICc = OUOUmodel$FinalFound$ParamSummary$aic.c,
    SIC = OUOUmodel$FinalFound$ParamSummary$sic,
    BIC = OUOUmodel$FinalFound$ParamSummary$bic,
    R2 = OUOUmodel$FinalFound$ParamSummary$RSS$R2,
    LogLik = OUOUmodel$FinalFound$ParamSummary$LogLik,
    DOF = OUOUmodel$FinalFound$ParamSummary$dof,
    Group = "Mammal",
    Syytype="Diagonal",
    Iteration = n
  )
  Reptile_SyyDiagonal_FULL_niter100_AICc <- rbind(Reptile_SyyDiagonal_FULL_niter100_AICc, df)
}

### 2 Get the AICc for the best full mvOU model, and add AICc for mvBM model
Reptile_SyyDiagonal_FULL_niter100_AICc_best <- Reptile_SyyDiagonal_FULL_niter100_AICc %>%
  slice_min(AICc, n = 1, with_ties = FALSE) %>%
  select(Model, AICc) %>%
  add_row(Model = "mvBM", AICc = mvBM_reptile[["ParamSummary"]][["aic.c"]])

### 3 Get the AICc for the best mvOU model out of 32 candidate models
Reptile_SyyDiagonal_OUOU_fit_niter500_best <- Reptile_SyyDiagonal_OUOU_fit_niter500 %>%
  group_by(Model) %>%
  slice_min(AICc, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(Model, AICc)

### 4 Get the Final AICc for all models in comparison
Reptile_SyyDiagonal_AICc <- rbind(Reptile_SyyDiagonal_FULL_niter100_AICc_best, Reptile_SyyDiagonal_OUOU_fit_niter500_best)

#-----------------------------------------------------------
#      Step 2: Visualization (Figure S14; Reptile panel) 
#-----------------------------------------------------------
df <- Reptile_SyyDiagonal_AICc %>%
  arrange(AICc) %>%
  mutate(
    Model = factor(Model, levels = Model),
    group = case_when(
      Model == "mvBM" ~ "mvBM",
      Model == "Full" ~ "Full",
      TRUE ~ "Candidate"
    )
  )

p3 <- ggplot(df, aes(x = AICc, y = Model)) +
  geom_segment(aes(x = min(AICc), xend = AICc, yend = Model),
               color = "grey80") +
  geom_point(aes(color = group), size = 3) +
  scale_color_manual(values = c(
    "mvBM" = "#D55E00", 
    "Full" = "skyblue3",   
    "Candidate" = "grey30"
  )) +
  theme_classic() +
  labs(x = "AICc", y = "Model", color = NULL) +
  ggtitle("Reptile") +
  theme(
    panel.grid.major.y = element_blank(),
    plot.title = element_text(face = "bold", hjust = 0.5)
  )
p3

#--------------------------------#
#            Figure S14          # 
#--------------------------------#

FigS14 <- (p1 | p2 | p3) +
  plot_layout(guides = "collect") &
  theme(legend.position = "right")

FigS14


#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#
#                                                                           #
#                            3. mvOU: Covariance matrix                     #
#                                                                           #
#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#

# Description: This analysis is to analyse the stationary covariance matrix of mvOU models, to check the robustness of our findings

#-----------------------------#
#            Mammal           # 
#-----------------------------#
#----------------------------------------------------------------------------
#      Step 1: Obtain the model output for the best supported mvOU model
#----------------------------------------------------------------------------
### 1 Load the pre-computed mvOU outputs
load("result/mvOU/result_constrained_Model_6_mammal_OU_niter100.RData")

### 1 Get the summary of AICc for each run
causal_constrained_mammal_OU_dignosis <- data.frame()
for (n in 1:100) {
  for (i in 1:128) {
    df <- data.frame(
      AICc = result_constrained_Model_6_mammal_OU_niter100[[n]][[i]][["FinalFound"]][["ParamSummary"]][["aic.c"]],
      AIC = result_constrained_Model_6_mammal_OU_niter100[[n]][[i]][["FinalFound"]][["ParamSummary"]][["aic"]],
      BIC = result_constrained_Model_6_mammal_OU_niter100[[n]][[i]][["FinalFound"]][["ParamSummary"]][["bic"]],
      LogLik = result_constrained_Model_6_mammal_OU_niter100[[n]][[i]][["FinalFound"]][["ParamSummary"]][["LogLik"]],
      R2 = result_constrained_Model_6_mammal_OU_niter100[[n]][[i]][["FinalFound"]][["ParamSummary"]][["RSS"]][["R2"]],
      DOF = result_constrained_Model_6_mammal_OU_niter100[[n]][[i]][["FinalFound"]][["ParamSummary"]][["dof"]],
      Iteration = n,
      Model = i,
      Group = "Mammal"
    )
    causal_constrained_mammal_OU_dignosis <- rbind(causal_constrained_mammal_OU_dignosis, df)
  }
}
### 2 The best model is when Iteration = 5, Model = 55
causal_constrained_mammal_OU_dignosis %>%
  slice_min(order_by = AICc, n = 1, with_ties = TRUE)

causal_constrained_mammal_OU_best <- result_constrained_Model_6_mammal_OU_niter100[[5]][[55]]

### 3 Get the best A matrix
A.causal_constrained_mammal_OU_best <- causal_constrained_mammal_OU_best[["FinalFound"]][["ParamsInModel"]][["A"]]

#---------------------------------------------------------------------------------------------------
#      Step 2: Obtain the matrices (covariance, correlation, eigen-decomposition of covariance)
#---------------------------------------------------------------------------------------------------
### 1 Get the covariance matrix 
cov_mammal_OU <- causal_constrained_mammal_OU_best[["FinalFound"]][["ParamSummary"]][["cov.matrix"]]

cov_tbl_m <- round(cov_mammal_OU, 4)

### 2 Get the correlation matrix 
cor_tbl_m <- round(causal_constrained_mammal_OU_best[["FinalFound"]][["ParamSummary"]][["corr.matrix"]],4)

### 3 Eigen-decomposition of the covariance matrix
eig <- eigen(cov_mammal_OU)
# eigenvectors 
vec <- eig$vectors
# eigenvalues
val <- eig$values
# variance explained 
var_exp <- val / sum(val)
# Create the table
colnames(vec) <- paste0("e", 1:ncol(vec))

eig_tbl_m <- as.data.frame(round(vec, 4))
rownames(eig_tbl_m) <- rownames(cov_mammal_OU)

eig_tbl_m <- rbind(
  eig_tbl_m,
  Eigenvalue = round(val, 4),
  `Variance explained` = round(var_exp, 4)
)

#-----------------------------#
#             Bird            # 
#-----------------------------#
#----------------------------------------------------------------------------
#      Step 1: Obtain the model output for the best supported mvOU model
#----------------------------------------------------------------------------
### 1 Load the pre-computed mvOU outputs
load("result/mvOU/result_constrained_Model_3_bird_OU_niter100.RData")

### 1 Get the summary of AICc for each run
causal_constrained_bird_OU_dignosis <- data.frame()
for (n in 1:100) {
  for (i in 1:64) {
    df <- data.frame(
      AICc = result_constrained_Model_3_bird_OU_niter100[[n]][[i]][["FinalFound"]][["ParamSummary"]][["aic.c"]],
      AIC = result_constrained_Model_3_bird_OU_niter100[[n]][[i]][["FinalFound"]][["ParamSummary"]][["aic"]],
      BIC = result_constrained_Model_3_bird_OU_niter100[[n]][[i]][["FinalFound"]][["ParamSummary"]][["bic"]],
      LogLik = result_constrained_Model_3_bird_OU_niter100[[n]][[i]][["FinalFound"]][["ParamSummary"]][["LogLik"]],
      R2 = result_constrained_Model_3_bird_OU_niter100[[n]][[i]][["FinalFound"]][["ParamSummary"]][["RSS"]][["R2"]],
      DOF = result_constrained_Model_3_bird_OU_niter100[[n]][[i]][["FinalFound"]][["ParamSummary"]][["dof"]],
      Iteration = n,
      Model = i,
      Group = "Bird"
    )
    causal_constrained_bird_OU_dignosis <- rbind(causal_constrained_bird_OU_dignosis, df)
  }
}
### 2 The best model is when Iteration = 64, Model = 58
causal_constrained_bird_OU_dignosis %>%
  slice_min(order_by = AICc, n = 1, with_ties = TRUE)

causal_constrained_bird_OU_best <- result_constrained_Model_3_bird_OU_niter100[[64]][[58]]

### 3 Get the best A matrix
A.causal_constrained_bird_OU_best <- causal_constrained_bird_OU_best[["FinalFound"]][["ParamsInModel"]][["A"]]

#---------------------------------------------------------------------------------------------------
#      Step 2: Obtain the matrices (covariance, correlation, eigen-decomposition of covariance)
#---------------------------------------------------------------------------------------------------
### 1 Get the covariance matrix 
cov_bird_OU <- causal_constrained_bird_OU_best[["FinalFound"]][["ParamSummary"]][["cov.matrix"]]

cov_tbl_b <- round(cov_bird_OU, 4)

### 2 Get the correlation matrix 
cor_tbl_b <- round(causal_constrained_bird_OU_best[["FinalFound"]][["ParamSummary"]][["corr.matrix"]],4)

### 3 Eigen-decomposition of the covariance matrix
### Eigen
eig <- eigen(cov_bird_OU)
# eigenvectors 
vec <- eig$vectors
# eigenvalues
val <- eig$values
# variance explained 
var_exp <- val / sum(val)
# Create the table
colnames(vec) <- paste0("e", 1:ncol(vec))

eig_tbl_b <- as.data.frame(round(vec, 4))
rownames(eig_tbl_b) <- rownames(cov_bird_OU)

eig_tbl_b <- rbind(
  eig_tbl_b,
  Eigenvalue = round(val, 4),
  `Variance explained` = round(var_exp, 4)
)

#--------------------------------#
#             Reptile            # 
#--------------------------------#
### 1 Load the pre-computed mvOU outputs
load("result/mvOU/result_constrained_Model_10_reptile_OU_niter100.RData")

#----------------------------------------------------------------------------
#      Step 1: Obtain the model output for the best supported mvOU model
#----------------------------------------------------------------------------
### 1 Get the summary of AICc for each run
causal_constrained_reptile_OU_dignosis <- data.frame()
for (n in 1:100) {
  for (i in 1:128) {
    df <- data.frame(
      AICc = result_constrained_Model_10_reptile_OU_niter100[[n]][[i]][["FinalFound"]][["ParamSummary"]][["aic.c"]],
      AIC = result_constrained_Model_10_reptile_OU_niter100[[n]][[i]][["FinalFound"]][["ParamSummary"]][["aic"]],
      BIC = result_constrained_Model_10_reptile_OU_niter100[[n]][[i]][["FinalFound"]][["ParamSummary"]][["bic"]],
      LogLik = result_constrained_Model_10_reptile_OU_niter100[[n]][[i]][["FinalFound"]][["ParamSummary"]][["LogLik"]],
      R2 = result_constrained_Model_10_reptile_OU_niter100[[n]][[i]][["FinalFound"]][["ParamSummary"]][["RSS"]][["R2"]],
      DOF = result_constrained_Model_10_reptile_OU_niter100[[n]][[i]][["FinalFound"]][["ParamSummary"]][["dof"]],
      Iteration = n,
      Model = i,
      Group = "Reptile"
    )
    causal_constrained_reptile_OU_dignosis <- rbind(causal_constrained_reptile_OU_dignosis, df)
  }
}
### 2 The best model is when Iteration = 52, Model = 83
causal_constrained_reptile_OU_dignosis %>%
  slice_min(order_by = AICc, n = 1, with_ties = TRUE)

causal_constrained_reptile_OU_best <- result_constrained_Model_10_reptile_OU_niter100[[52]][[83]]

### 3 Get the best A matrix
A.causal_constrained_reptile_OU_best <- causal_constrained_reptile_OU_best[["FinalFound"]][["ParamsInModel"]][["A"]]

#---------------------------------------------------------------------------------------------------
#      Step 2: Obtain the matrices (covariance, correlation, eigen-decomposition of covariance)
#---------------------------------------------------------------------------------------------------
### 1 Get the covariance matrix 
cov_reptile_OU <- causal_constrained_reptile_OU_best[["FinalFound"]][["ParamSummary"]][["cov.matrix"]]

cov_tbl_r <- round(cov_reptile_OU, 4)

### 2 Get the correlation matrix 
cor_tbl_r <- round(causal_constrained_reptile_OU_best[["FinalFound"]][["ParamSummary"]][["corr.matrix"]],4)

### 3 Eigen-decomposition of the covariance matrix
### Eigen
eig <- eigen(cov_reptile_OU)
# eigenvectors 
vec <- eig$vectors
# eigenvalues
val <- eig$values
# variance explained 
var_exp <- val / sum(val)
# Create the table
colnames(vec) <- paste0("e", 1:ncol(vec))

eig_tbl_r <- as.data.frame(round(vec, 4))
rownames(eig_tbl_r) <- rownames(cov_reptile_OU)

eig_tbl_r <- rbind(
  eig_tbl_r,
  Eigenvalue = round(val, 4),
  `Variance explained` = round(var_exp, 4)
)

#---------------------------------------------------#
#           Figure S16: Covariance matrix           # 
#---------------------------------------------------#

big_tbl_cov <- cbind(
  cov_tbl_m,
  cov_tbl_b,
  cov_tbl_r
)

rownames(big_tbl_cov)[1:5] <- c("Development time","Offspring size","Adult lifespan","Clutch size","Clutch frequency")


kable(big_tbl_cov, format = "html") %>%
  kable_styling(full_width = FALSE) %>%
  add_header_above(c(
    " " = 1,
    "Mammals" = 5,
    "Birds" = 5,
    "Reptiles" = 5
  ))%>%
  column_spec(1, bold = TRUE)


#---------------------------------------------------------#
#           Figure S17: Eigen-covariance matrix           # 
#---------------------------------------------------------#
big_tbl_eigen <- cbind(
  eig_tbl_m,
  eig_tbl_b,
  eig_tbl_r
)

rownames(big_tbl_eigen)[1:5] <- c("Development time","Offspring size","Adult lifespan","Clutch size","Clutch frequency")

kable(big_tbl_eigen, format = "html") %>%
  kable_styling(full_width = FALSE) %>%
  add_header_above(c(
    " " = 1,
    "Mammals" = 5,
    "Birds" = 5,
    "Reptiles" = 5
  ))%>%
  column_spec(1, bold = TRUE)


#---------------------------------------------------#
#           Figure S18: Correlation matrix          # 
#---------------------------------------------------#
big_tbl_cor <- cbind(
  cor_tbl_m,
  cor_tbl_b,
  cor_tbl_r
)

rownames(big_tbl_cor)[1:5] <- c("Development time","Offspring size","Adult lifespan","Clutch size","Clutch frequency")


kable(big_tbl_cor, format = "html") %>%
  kable_styling(full_width = FALSE) %>%
  add_header_above(c(
    " " = 1,
    "Mammals" = 5,
    "Birds" = 5,
    "Reptiles" = 5
  ))%>%
  column_spec(1, bold = TRUE)

#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#
#                                                                           #
#         4. Bird: Sensitive analysis based on imputated dataset            #
#                                                                           #
#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#
# Description: This analysis is to fit mvOU models for birds with enlarged dataset derving from phylogenetic imputation

#--------------------------------------------
#      Step 1: Phylogenetic imputation 
#--------------------------------------------
### 1 Load data for sensitivity analysis
# These include avian species with empirical data for at least four of the five focal traits were retained, 
# and the remaining missing values were imputed under the OU model.
bdata <- read.csv("Data/bdata_sensitive.csv")
tree <- read.tree("Data/btree_sensitive.tre")

# Match trait data with phylogeny
btree <- keep.tip(tree, intersect(tree$tip.label, bdata$species))
bdata <- bdata[bdata$species %in% btree$tip.label, ]

### 2 Phylogenetic imputation under the OU model
imputation_OU <- phylopars(trait_data = bdata, tree = btree, model = "OU")
bdata_imputation_OU <- as.data.frame(imputation_OU$anc_recon[btree$tip.label, , drop = FALSE])

# Remove species with non-positive or non-finite trait values
bdata_imputation_OU <- bdata_imputation_OU[apply(bdata_imputation_OU, 1, function(x) all(is.finite(x) & x > 0)), , drop = FALSE]
str(bdata_imputation_OU)

# Match phylogeny with imputed data
btree_OU <- keep.tip(btree, rownames(bdata_imputation_OU))
bdata_imputation_OU <- bdata_imputation_OU[btree_OU$tip.label, , drop = FALSE]

# Log-transform trait values
bdata_imputation_OU <- log(bdata_imputation_OU)

### 3 Compare evolutionary models using AIC
models <- c("BM", "EB", "lambda", "OUrandomRoot", "OUfixedRoot")

aic_values <- sapply(models, function(m) {
  fit <- phylolm(CF ~ 1, phy = btree_OU, data = bdata_imputation_OU, model = m)
  fit$aic
})

print(sort(aic_values))

### 4 Correct for body size using PGLS
bdata_residuals_data <- data.frame(row.names = rownames(bdata_imputation_OU))

for (trait in names(bdata_imputation_OU)) {
  if (trait != "BS") {
    model <- phylolm(formula = as.formula(paste(trait, "~ BS")), phy = btree_OU, data = bdata_imputation_OU, model = "lambda", boot = 1000)
    bdata_residuals_data[[trait]] <- residuals(model)
  }
}

# Standardize phylogenetic residuals
bdata_corrected_imputation_OU <- as.data.frame(scale(bdata_residuals_data))


#-------------------------------------
#      Step 2: Data preparation 
#-------------------------------------
### 1 Load bird tree including species with imputated data; scale the height to 1
bird_tree <- read.tree("Data/btree_OU.tre")
tree_height <-mvSLOUCH::phyltree_paths(bird_tree)$tree_height
bird_tree_scaled <- bird_tree
bird_tree_scaled$edge.length <- bird_tree_scaled$edge.length/tree_height

### 2 Load bird data including species with imputated data
bird_data <- read.csv("Data/bdata_corrected_imputation_OU.csv")
bird_data <- bird_data[,1:6]
bird_data <- bird_data %>% column_to_rownames(var = "X")
colnames(bird_data) <- c("OS", "DT", "AL", "CS", "CF")
bird_data <- bird_data[, c("DT", "OS", "AL", "CS", "CF")]
bird_data_ordered <- bird_data[bird_tree_scaled$tip.label, ]
bird_data_ordered <- as.matrix(bird_data_ordered)

# Column orders: should return all TRUE
table(colnames(bird_data_ordered) == c("DT", "OS", "AL", "CS", "CF"))
# Row orders: confirm if this is done, should return TRUE
isTRUE(all.equal(bird_tree_scaled$tip.label,rownames(bird_data_ordered)))
# Row orders: should return all TRUE
table(row.names(bird_data_ordered) == bird_tree_scaled$tip.label)

#--------------------------------------------------------
#      Step 3: Covert all PPA matrix to A matrix
#--------------------------------------------------------

### 1 Load PPA results for bird
load("result/mvOU/bird_PPA_results.RData")
length(PPA_birds[["model_set"]]) # =32

### 2 Convert PPA matrix to A matrix
A.Matrix <- list()
for (i in 1:32) {
  # Get the name of the candidate model
  model_name <- names(PPA_birds[["model_set"]][i])
  # Get the PPA matrix
  model <- PPA_birds[["model_set"]][i][[1]]
  # Re-order the matrix
  model_reordered <- model[colnames(bird_data_ordered), colnames(bird_data_ordered)]
  # Transpose the matrix
  model_reordered_t <- t(model_reordered)
  # Conduct the transformation
  model_reordered_t[model_reordered_t == 1] <- NA
  diag(model_reordered_t) <- "+"
  mode(model_reordered_t) <- "character"
  # Get the final A matrix
  A <- model_reordered_t
  # Store them in the list
  A.Matrix[[model_name]] <- A
}

#---------------------------------------------------------------------------------------------------------
#        Step 4: Conducting mvOU modelling to fit mvOU models with varying A matrix; Syy = Diagonal
#---------------------------------------------------------------------------------------------------------

### 1 Setup parallel work
ncores <- 100
cl <- makeCluster(ncores)
registerDoParallel(cl)

clusterEvalQ(cl, {
  library(mvSLOUCH)
  library(PCMBaseCpp)
  library(tidyverse)
})



# Export objects that do not change across predictors
clusterExport(
  cl,
  varlist = c("bird_tree_scaled", "bird_data_ordered", "A.Matrix"),
  envir = environment()
)


# Set the number of iteration
niter <- 100

### 2 Conduct the model fitting 
Bird_imputated_SyyDiagonal_OUOU_fit_niter100 <- foreach(
  n = 1:niter, 
  .errorhandling = "pass",
  .verbose = T,
  .packages = c("mvSLOUCH", "PCMBaseCpp")
) %dopar% {
  # Set seed for the starting points model fitting: seed1
  seed1 <- 2025+n
  set.seed(seed1)
  
  OUOUmodel_start <- ouchModel(bird_tree_scaled, bird_data_ordered, regimes=NULL, 
                               Atype="DecomposablePositive", 
                               Syytype="Diagonal",  # or "UpperTri" 
                               diagA=NULL, 
                               maxiter=c(25,50))
  # Set seed for the final model: seed2
  seed2 <- 20250+n
  set.seed(seed2)
  
  # Set data frame for inner layer of iteration
  iteration_result <- list()
  for (i in 1:length(A.Matrix)) {
    # Get the A matrix
    model_A <- A.Matrix[[i]]
    # Get the model name
    nameA <- names(A.Matrix)[i]
    # Fit the model
    OUOUmodel <- ouchModel(bird_tree_scaled, bird_data_ordered, 
                           regimes=NULL, 
                           Atype="Any",  
                           Syytype="Diagonal", 
                           diagA=NULL, 
                           maxiter=c(100,1000),
                           start_point_for_optim=list(A=OUOUmodel_start$FinalFound$ParamsInModel$A, Syy=OUOUmodel_start$FinalFound$ParamsInModel$Syy), 
                           parameter_signs=list(signsA=model_A)
    )
    
    iteration_result[[nameA]] <- OUOUmodel
  }
  return(iteration_result)
}

stopCluster(cl)

#---------------------------------------------------------------------------------------------------------------------------------
#        Step 5: Model diagnosis: Final the best solution across various candidate models and staring points based on AICc 
#---------------------------------------------------------------------------------------------------------------------------------
### 1 Load the pre-computed mvOU outputs from the Step 4
load("result/mvOU/Bird_imputated_SyyDiagonal_OUOU_fit_niter100.RData")

### 2 Get the best model structure based on AICc
Bird_imputated_OU_AICc <- data.frame()
for (nameA in names(A.Matrix)) {
  for (n in 1:100) {
    OUOUmodel <- Bird_imputated_SyyDiagonal_OUOU_fit_niter100[[n]][[nameA]]
    result <- data.frame(
      Model = nameA,
      AIC = OUOUmodel$FinalFound$ParamSummary$aic,
      AICc = OUOUmodel$FinalFound$ParamSummary$aic.c,
      SIC = OUOUmodel$FinalFound$ParamSummary$sic,
      BIC = OUOUmodel$FinalFound$ParamSummary$bic,
      R2 = OUOUmodel$FinalFound$ParamSummary$RSS$R2,
      LogLik = OUOUmodel$FinalFound$ParamSummary$LogLik,
      DOF = OUOUmodel$FinalFound$ParamSummary$dof,
      Group = "Bird",
      Syytype="Diagonal",
      Iteration = n
    )
    Bird_imputated_OU_AICc <- rbind(Bird_imputated_OU_AICc, result)
  }
}

head(Bird_imputated_OU_AICc)
# Get the best model: Model == "Model_3" & Iteration == 96; AICc = 8420.033
Bird_imputated_OU_AICc %>%
  slice_min(order_by = AICc, n = 1, with_ties = TRUE)

#---------------------------------------------------------------------------------------------------------
#         Step 6: Generate all possible combinations of directional interactions of the best model
#---------------------------------------------------------------------------------------------------------
### 1 The best model is Model_3

mat <- A.Matrix[["Model_3"]]
mat[is.na(mat)] <- "NA"

n <- nrow(mat)
non_diag <- matrix(TRUE, n, n)
diag(non_diag) <- FALSE
arrow_positions <- which(mat == "NA" & non_diag, arr.ind = TRUE)
k <- nrow(arrow_positions)
combos <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), k)))

### 2 get all possible combinations of directional interactions of the best model, n = 2^8 = 64
all_models <- vector("list", nrow(combos))
for (i in 1:nrow(combos)) {
  new_mat <- mat  
  for (j in 1:k) {
    if (combos[i, j]) {  
      row_idx <- arrow_positions[j, "row"]
      col_idx <- arrow_positions[j, "col"]
      new_mat[row_idx, col_idx] <- "0"         
      new_mat[col_idx, row_idx] <- "NA"        
    }
  }
  
  all_models[[i]] <- new_mat
}


### 3 Name the model list
Model_3_list <- all_models

#--------------------------------------------------------------------------------------------------------------------------
#   Step 7:  Constrain the A matrix of model with different directions to reflect the sign of the PPA-OU best model
#---------------------------------------------------------------------------------------------------------------------------
# When there is a positive parameter between 2 traits was identified in the PPA best model, the off-diagonal parameter of the corresponding A matrix will be constrained to '+'
# When there is a negative parameter between 2 traits was identified in the PPA best model, the off-diagonal parameter of the corresponding A matrix will be constrained to '-'

### 1 Get the pre-computed PPA model 
load("result/mvOU/best_PPA_model_birds_imputation_OU.RData")
PPA_OU_bird <- best_model[["coef"]]
# Change the order of columns and rows to match with A matrix
PPA_OU_bird  <- PPA_OU_bird[, c("DT", "OS", "AL", "CS", "CF")]
PPA_OU_bird  <- PPA_OU_bird[c("DT", "OS", "AL", "CS", "CF"),]

### 2 Initialize a new list for modified matrices
constrained_Model_3_list <- vector("list", length(Model_3_list))

# Get reference matrix dimensions
ref_rows <- rownames(PPA_OU_bird)
ref_cols <- colnames(PPA_OU_bird)

for (idx in seq_along(Model_3_list)) {
  mat <- Model_3_list[[idx]]
  new_mat <- mat  # Create modifiable copy
  
  # Get current matrix's row/column names
  curr_rows <- rownames(mat)
  curr_cols <- colnames(mat)
  
  # Find "NA" positions with names
  na_positions <- which(mat == "NA", arr.ind = TRUE)
  
  for (pos_idx in 1:nrow(na_positions)) {
    i <- na_positions[pos_idx, "row"]
    j <- na_positions[pos_idx, "col"]
    
    row_name <- curr_rows[i]
    col_name <- curr_cols[j]
    
    # Check same position in reference
    ref_val_same <- PPA_OU_bird[row_name, col_name]
    
    if (ref_val_same > 0) {
      new_mat[i, j] <- "+"
    } else if (ref_val_same < 0) {
      new_mat[i, j] <- "-"
    } else {
      # Check transposed position
      ref_val_trans <- PPA_OU_bird[col_name, row_name]
      
      if (ref_val_trans > 0) {
        new_mat[i, j] <- "+"
      } else if (ref_val_trans < 0) {
        new_mat[i, j] <- "-"
      }
      # If both zero, "NA" remains unchanged
    }
  }
  
  constrained_Model_3_list[[idx]] <- new_mat
}

#-----------------------------------------------------------------------------------------------------------
#   Step 8:  Fit all directional mvOU models to get the best model reflect the direction of coevolution 
#-----------------------------------------------------------------------------------------------------------
### 1 Setup parallel work 
ncores <- 100
cl <- makeCluster(ncores)
registerDoParallel(cl)

clusterEvalQ(cl, {
  library(mvSLOUCH)
  library(PCMBaseCpp)
  library(tidyverse)
})

# Export objects that do not change across predictors
clusterExport(
  cl,
  varlist = c("bird_tree_scaled", "bird_data_ordered", "constrained_Model_3_list"),
  envir = environment()
)

# Number of iteration
niter <- 100

### 2 Fit the model
Bird_imputated_constrained_SyyDiagonal_niter100 <- foreach(
  n = 1:niter, 
  .verbose = T,
  .packages = c("mvSLOUCH", "PCMBaseCpp")
) %dopar% {
  # Set seed for the starting points model fitting: seed1
  seed1 <- 2025+n
  set.seed(seed1)
  
  # This starting model might take a long time, because we didn't specify any model structure
  OUOUmodel_start <- ouchModel(bird_tree_scaled, bird_data_ordered, regimes=NULL, 
                               Atype="DecomposablePositive", # Assuming A type as DecomposablePositive
                               Syytype="Diagonal", diagA=NULL, 
                               maxiter=c(25,50))
  # Set seed for the final model: seed2
  seed2 <- 20250+n
  set.seed(seed2)
  
  # Set data frame for inner layer of iteration
  iteration_result <- list()
  for (i in 1:length(constrained_Model_3_list)) {
    # Get the A matrix
    model_A <- constrained_Model_3_list[[i]]
    model_A[model_A == "NA"] <- NA
    
    # Fit the model
    OUOUmodel <- ouchModel(bird_tree_scaled, bird_data_ordered, 
                           regimes=NULL, 
                           Atype="Any",  
                           Syytype="Diagonal", 
                           diagA=NULL, 
                           maxiter=c(100,1000),
                           start_point_for_optim=list(A=OUOUmodel_start$FinalFound$ParamsInModel$A, Syy=OUOUmodel_start$FinalFound$ParamsInModel$Syy), 
                           parameter_signs=list(signsA=model_A)
    )
    iteration_result[[i]] <- OUOUmodel
  }
  return(iteration_result)
}

stopCluster(cl)


#----------------------------------------------------------------------------------------------
#   Step 9:  Select the best model which deciphers the directional coevolution among traits  
#----------------------------------------------------------------------------------------------
### 1 Load the pre-computed mvOU outputs from the Step 8
load("result/mvOU/Bird_imputated_constrained_SyyDiagonal_niter100.RData")

### 2 Get the summary of AICc for each run
Bird_imputated_constrained_SyyDiagonal_niter100_AICc <- data.frame()
for (n in 1:100) {
  for (m in 1:64) {
    OUOUmodel <- Bird_imputated_constrained_SyyDiagonal_niter100[[n]][[m]]
    df <- data.frame(
      Model = m,
      AIC = OUOUmodel$FinalFound$ParamSummary$aic,
      AICc = OUOUmodel$FinalFound$ParamSummary$aic.c,
      SIC = OUOUmodel$FinalFound$ParamSummary$sic,
      BIC = OUOUmodel$FinalFound$ParamSummary$bic,
      R2 = OUOUmodel$FinalFound$ParamSummary$RSS$R2,
      LogLik = OUOUmodel$FinalFound$ParamSummary$LogLik,
      DOF = OUOUmodel$FinalFound$ParamSummary$dof,
      Group = "Mammal",
      Syytype="Diagonal",
      Iteration = n
    )
    Bird_imputated_constrained_SyyDiagonal_niter100_AICc <- rbind(Bird_imputated_constrained_SyyDiagonal_niter100_AICc, df)
  }
}


### 3 Get the best model for all candidate models: Model = 2; Iteration = 43; AICc = 8322.059
Bird_imputated_constrained_SyyDiagonal_niter100_AICc %>%
  slice_min(order_by = AICc, n = 1, with_ties = TRUE)

causal_constrained_imputated_bird_OU_best <- Bird_imputated_constrained_SyyDiagonal_niter100[[43]][[2]]

#---------------------------------------------------#
#                Figure S15a: A matrix              # 
#---------------------------------------------------#
### 1 Get the best A matrix (The parameters of Figure S15c)
A.causal_constrained_imputated_bird_OU_best <- causal_constrained_imputated_bird_OU_best[["FinalFound"]][["ParamsInModel"]][["A"]]
# Create directed graph
A.causal_constrained_imputated_bird_OU_best_t <- t(A.causal_constrained_imputated_bird_OU_best)
g.b <- graph_from_adjacency_matrix(A.causal_constrained_imputated_bird_OU_best_t, 
                                   mode = "directed",
                                   weighted = TRUE,
                                   diag = FALSE)

### 2 Set edge attributes
E(g.b)$color <- ifelse(E(g.b)$weight < 0, "#2E5A87FF", "#A90C38FF")  # Blue/red
w <- abs(E(g.b)$weight)
E(g.b)$width <- scales::rescale(w, to = c(1, 8))* 2.5  # min=1, max=8

# Set vertex attributes for pentagrams (5-pointed stars)
V(g.b)$shape <- "none"
V(g.b)$size <- 40  # Vertex size

# Plot with circular layout
plot(g.b,
     layout = layout_in_circle(g.b),
     vertex.label.color = "black",
     vertex.label.cex = 3.5,
     edge.arrow.size = 2.5,
     edge.curved = 0)

#---------------------------------------------------#
#          Figure S15b: eigen-decomposition         # 
#---------------------------------------------------#
# Get the eigen-decomposition of the A matrix 
half.t.bird_imput_OU <- rbind(causal_constrained_imputated_bird_OU_best[["FinalFound"]][["ParamSummary"]][["phyl.halflife"]][["directions"]],
                              causal_constrained_imputated_bird_OU_best[["FinalFound"]][["ParamSummary"]][["phyl.halflife"]][["halflives"]])

# Figure S15b
half.t.bird_imput_OU


#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#
#                                                                           #
#    5. Bird: Sensitive analysis based on dataset without offspring size    #
#                                                                           #
#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#
### 1 Load the pre-computed mvOU outputs
load("result/mvOU/Bird_No_OS_SyyDiagonal_fit_niter100.RData")

### 2 Get the summary of AICc for each run
causal_constrained_bird_OU_NoOS_dignosis <- data.frame()
for (n in 1:100) {
  for (i in 1:32) {
    df <- data.frame(
      AICc = Bird_No_OS_SyyDiagonal_fit_niter100[[n]][[i]][["FinalFound"]][["ParamSummary"]][["aic.c"]],
      AIC = Bird_No_OS_SyyDiagonal_fit_niter100[[n]][[i]][["FinalFound"]][["ParamSummary"]][["aic"]],
      BIC = Bird_No_OS_SyyDiagonal_fit_niter100[[n]][[i]][["FinalFound"]][["ParamSummary"]][["bic"]],
      LogLik = Bird_No_OS_SyyDiagonal_fit_niter100[[n]][[i]][["FinalFound"]][["ParamSummary"]][["LogLik"]],
      R2 = Bird_No_OS_SyyDiagonal_fit_niter100[[n]][[i]][["FinalFound"]][["ParamSummary"]][["RSS"]][["R2"]],
      DOF = Bird_No_OS_SyyDiagonal_fit_niter100[[n]][[i]][["FinalFound"]][["ParamSummary"]][["dof"]],
      Iteration = n,
      Model = i,
      Group = "Bird_withoutOS"
    )
    causal_constrained_bird_OU_NoOS_dignosis <- rbind(causal_constrained_bird_OU_NoOS_dignosis, df)
  }
}

### 3 Get the best model for all candidate models: Model = 20; Iteration = 21; AICc = 8724.605
causal_constrained_bird_OU_NoOS_dignosis %>%
  slice_min(order_by = AICc, n = 1, with_ties = TRUE)

causal_constrained_bird_OU_NoOS_best <- Bird_No_OS_SyyDiagonal_fit_niter100[[21]][[20]]

#---------------------------------------------------#
#                Figure S15c: A matrix              # 
#---------------------------------------------------#
### 1 Get the best A matrix (The parameters of Figure S15c)
A.causal_constrained_bird_OU_NoOS_best <- causal_constrained_bird_OU_NoOS_best[["FinalFound"]][["ParamsInModel"]][["A"]]

### 2 Create directed graph
A.causal_constrained_bird_OU_NoOS_best <- t(A.causal_constrained_bird_OU_NoOS_best)
g.b <- graph_from_adjacency_matrix(A.causal_constrained_bird_OU_NoOS_best, 
                                   mode = "directed",
                                   weighted = TRUE,
                                   diag = FALSE)

# Set edge attributes
E(g.b)$color <- ifelse(E(g.b)$weight < 0, "#2E5A87FF", "#A90C38FF")  # Blue/red
w <- abs(E(g.b)$weight)
E(g.b)$width <- scales::rescale(w, to = c(1, 6))* 3  # min=1, max=5

# Set vertex attributes for pentagrams (5-pointed stars)
V(g.b)$shape <- "none"
V(g.b)$size <- 40  # Vertex size

# Plot with circular layout
plot(g.b,
     layout = layout_in_circle(g.b),
     vertex.label.color = "black",
     vertex.label.cex = 3.5,
     edge.arrow.size = 2.5,
     edge.curved = 0)


#---------------------------------------------------#
#          Figure S15d: eigen-decomposition         # 
#---------------------------------------------------#
# Get the eigen-decomposition of the A matrix 
half.t.bird_OU_NoOS <- rbind(causal_constrained_bird_OU_NoOS_best[["FinalFound"]][["ParamSummary"]][["phyl.halflife"]][["directions"]],
                             causal_constrained_bird_OU_NoOS_best[["FinalFound"]][["ParamSummary"]][["phyl.halflife"]][["halflives"]])

# Figure S15d
half.t.bird_OU_NoOS

