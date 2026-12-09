#---------------------------------------------------------------------------#
#                                                                           #
#              Zhang et al. Code for the Supporting Information             #
#                      Figures S1-S13 and Tables S3-S6                      #
#                                                                           #
#---------------------------------------------------------------------------#

library(phylopath)
library(ggplot2)
library(patchwork)
library(grid)
library(dplyr)
library(phylolm)
library(ape)
library(phytools)
library(factoextra)
library(tibble)
library(MuMIn)
library(purrr)

#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#
#                                                                           #
# 1. PPA including body size (Figure S1)                                    #
# 2. Evolutionary model comparison (Figures S2-S4)                          #
# 3. Pairwise PGLS under the OU model (Figures S5-S7)                       #
# 4. pPCA: Scree plots (Figure S8)                                          #
# 5. pPCA: Taxonomic biplots (Figures S9 and S12)                           #
# 6. PPA: Candidate model set (Figure S10; Table S4)                        #
# 7. PPA and PGLS under OU (Tables S5-S6)                                   #
# 8. PPA and PGLS under BM (Figure S11; Tables S5-S6)                       #
# 9. PPA and PGLS: OU vs. BM (Figure S13)                                   #
# 10. Univariate vs. multivariate PGLS (Table S3)                           #
#                                                                           #
#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#

#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#
#                                                                           #
#                   1. PPA including body size (Figure S1)                  #
#                                                                           #
#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#

# Description: Visualize model-averaged phylogenetic path relationships including body size.

#--------------------------------------------------------------------
#      Step 1: Load PPA results and perform full model averaging
#--------------------------------------------------------------------

load("result/PPA/PPA_mammal_BS.RData")
load("result/PPA/PPA_bird_BS.RData")
load("result/PPA/PPA_reptile_BS.RData")

average_mammal_BS <- phylopath::average(PPA_mammal_BS, avg_method = "full")
average_bird_BS <- phylopath::average(PPA_bird_BS, avg_method = "full")
average_reptile_BS <- phylopath::average(PPA_reptile_BS, avg_method = "full")

### Define the common network layout
manual_layout_data <- data.frame(
  name = c("BS", "OS", "CS", "DT", "CF", "AL"),
  x = c(14, 8, 20, 8, 20, 14),
  y = c(10.5, 9, 9, 7, 7, 5.5)
)

#-----------------------------------------------------------------
#      Step 2: Visualize the model-averaged path coefficients
#-----------------------------------------------------------------

#-------------------------------#
#             Mammal            #
#-------------------------------#

PPA_mammal_BS <- plot(
  average_mammal_BS,
  type = "width",
  labels = NULL,
  algorithm = "sugiyama",
  manual_layout = manual_layout_data,
  text_size = 10,
  box_x = 18,
  box_y = 14,
  edge_width = 20,
  curvature = 0,
  rotation = 0,
  flip_x = FALSE,
  flip_y = FALSE,
  arrow = grid::arrow(type = "closed", 18, grid::unit(15, "points")),
  colors = c("#2E5A87FF", "#A90C38FF"),
  show.legend = TRUE
) + theme(legend.position = "none") +
  theme(aspect.ratio = 0.7)

print(PPA_mammal_BS)

#-------------------------------#
#              Bird             #
#-------------------------------#

PPA_bird_BS <- plot(
  average_bird_BS,
  type = "width",
  labels = NULL,
  algorithm = "sugiyama",
  manual_layout = manual_layout_data,
  text_size = 10,
  box_x = 18,
  box_y = 14,
  edge_width = 20,
  curvature = 0,
  rotation = 0,
  flip_x = FALSE,
  flip_y = FALSE,
  arrow = grid::arrow(type = "closed", 18, grid::unit(15, "points")),
  colors = c("#2E5A87FF", "#A90C38FF"),
  show.legend = TRUE
) + theme(legend.position = "none") +
  theme(aspect.ratio = 0.7)

print(PPA_bird_BS)

#-------------------------------#
#            Reptile            #
#-------------------------------#

PPA_reptile_BS <- plot(
  average_reptile_BS,
  type = "width",
  labels = NULL,
  algorithm = "sugiyama",
  manual_layout = manual_layout_data,
  text_size = 10,
  box_x = 18,
  box_y = 14,
  edge_width = 20,
  curvature = 0,
  rotation = 0,
  flip_x = FALSE,
  flip_y = FALSE,
  arrow = grid::arrow(type = "closed", 18, grid::unit(15, "points")),
  colors = c("#2E5A87FF", "#A90C38FF"),
  show.legend = TRUE
) + theme(legend.position = "none") +
  theme(aspect.ratio = 0.7)

print(PPA_reptile_BS)

#-------------------------------------------#
#                 Figure S1                 #
#-------------------------------------------#

figS1 <- PPA_mammal_BS | PPA_bird_BS | PPA_reptile_BS

print(figS1)

# Arrowheads were manually removed to indicate associations rather than causal relationships.
# Non-significant associations were manually colored grey in the final figure.

#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#
#                                                                           #
#              2. Evolutionary model comparison (Figures S2-S4)             #
#                                                                           #
#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#

# Description: Compare the AIC of candidate evolutionary models across taxonomic groups.

#-------------------------------#
#       Mammal (Figure S2)      #
#-------------------------------#

#--------------------------------------
#      Step 1: Data preparation
#--------------------------------------

### 1 Load AIC results
load("result/model_comparison/mammal_trait_model.RData")
load("result/model_comparison/mammal_pgls_model_comp.RData")

### 2 Combine three AIC results
AIC_mammal <- bind_rows(
  mammal_BS_model,
  mammal_trait_model_comp,
  mammal_pgls_model_comp
)

### 3 Prepare plotting data
AIC_mammal <- AIC_mammal %>%
  mutate(
    variables = ifelse(
      !is.na(formula),
      formula,
      trait
    )
  ) %>%
  dplyr::select(variables, model, AIC)

### 4 Set the evolutionary model order
AIC_mammal <- AIC_mammal %>%
  mutate(
    Model = factor(
      model,
      levels = c(
        "BM", "EB", "lambda",
        "OUfixedRoot", "OUrandomRoot"
      )
    )
  ) %>%
  dplyr::select(variables, Model, AIC)

### 5 Set facet order
AIC_mammal$variables <- factor(
  AIC_mammal$variables,
  levels = unique(AIC_mammal$variables)
)

#--------------------------------------------
#      Step 2: Visualization (Figure S2)
#--------------------------------------------

figS2 <- ggplot(
  AIC_mammal,
  aes(x = Model, y = AIC, group = 1)
) +
  geom_line(
    color = "steelblue",
    linewidth = 0.9
  ) +
  geom_point(
    color = "steelblue",
    size = 2
  ) +
  facet_wrap(
    ~ variables,
    scales = "free_y",
    ncol = 4
  ) +
  theme_minimal(base_size = 11) +
  theme(
    strip.background = element_rect(
      fill = "grey90",
      color = "grey50",
      linewidth = 0.5
    ),
    strip.text = element_text(
      face = "bold",
      size = 10
    ),
    panel.border = element_rect(
      color = "grey70",
      fill = NA,
      linewidth = 0.5
    ),
    panel.spacing = unit(0.8, "lines"),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 8
    ),
    axis.text.y = element_text(size = 8),
    axis.title = element_text(size = 11),
    plot.title = element_text(
      size = 14,
      face = "bold",
      hjust = 0.5
    )
  ) +
  labs(
    x = "Model",
    y = "AIC"
  )

# Display Figure S2
print(figS2)

#-------------------------------#
#        Bird (Figure S3)       #
#-------------------------------#

#--------------------------------------
#      Step 1: Data preparation
#--------------------------------------

### 1 Load AIC results
load("result/model_comparison/bird_trait_model.RData")
load("result/model_comparison/bird_pgls_model_comp.RData")

### 2 Combine three AIC results
AIC_bird <- bind_rows(
  bird_BS_model,
  bird_trait_model_comp,
  bird_pgls_model_comp
)

### 3 Prepare plotting data
AIC_bird <- AIC_bird %>%
  mutate(
    variables = ifelse(
      !is.na(formula),
      formula,
      trait
    )
  ) %>%
  dplyr::select(variables, model, AIC)

### 4 Set the evolutionary model order
AIC_bird <- AIC_bird %>%
  mutate(
    Model = factor(
      model,
      levels = c(
        "BM", "EB", "lambda",
        "OUfixedRoot", "OUrandomRoot"
      )
    )
  ) %>%
  dplyr::select(variables, Model, AIC)

### 5 Set facet order
AIC_bird$variables <- factor(
  AIC_bird$variables,
  levels = unique(AIC_bird$variables)
)

#--------------------------------------------
#      Step 2: Visualization (Figure S3)
#--------------------------------------------

figS3 <- ggplot(
  AIC_bird,
  aes(x = Model, y = AIC, group = 1)
) +
  geom_line(
    color = "steelblue",
    linewidth = 0.9
  ) +
  geom_point(
    color = "steelblue",
    size = 2
  ) +
  facet_wrap(
    ~ variables,
    scales = "free_y",
    ncol = 4
  ) +
  theme_minimal(base_size = 11) +
  theme(
    strip.background = element_rect(
      fill = "grey90",
      color = "grey50",
      linewidth = 0.5
    ),
    strip.text = element_text(
      face = "bold",
      size = 10
    ),
    panel.border = element_rect(
      color = "grey70",
      fill = NA,
      linewidth = 0.5
    ),
    panel.spacing = unit(0.8, "lines"),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 8
    ),
    axis.text.y = element_text(size = 8),
    axis.title = element_text(size = 11),
    plot.title = element_text(
      size = 14,
      face = "bold",
      hjust = 0.5
    )
  ) +
  labs(
    x = "Model",
    y = "AIC"
  )

# Display Figure S3
print(figS3)

#-------------------------------#
#      Reptile (Figure S4)      #
#-------------------------------#

#--------------------------------------
#      Step 1: Data preparation
#--------------------------------------

### 1 Load AIC results
load("result/model_comparison/reptile_trait_model.RData")
load("result/model_comparison/reptile_pgls_model_comp.RData")

### 2 Combine three AIC results
AIC_reptile <- bind_rows(
  reptile_BS_model,
  reptile_trait_model_comp,
  reptile_pgls_model_comp
)

### 3 Prepare plotting data
AIC_reptile <- AIC_reptile %>%
  mutate(
    variables = ifelse(
      !is.na(formula),
      formula,
      trait
    )
  ) %>%
  dplyr::select(variables, model, AIC)

### 4 Set the evolutionary model order
AIC_reptile <- AIC_reptile %>%
  mutate(
    Model = factor(
      model,
      levels = c(
        "BM", "EB", "lambda",
        "OUfixedRoot", "OUrandomRoot"
      )
    )
  ) %>%
  dplyr::select(variables, Model, AIC)

### 5 Set facet order
AIC_reptile$variables <- factor(
  AIC_reptile$variables,
  levels = unique(AIC_reptile$variables)
)

#--------------------------------------------
#      Step 2: Visualization (Figure S4)
#--------------------------------------------

figS4 <- ggplot(
  AIC_reptile,
  aes(x = Model, y = AIC, group = 1)
) +
  geom_line(
    color = "steelblue",
    linewidth = 0.9
  ) +
  geom_point(
    color = "steelblue",
    size = 2
  ) +
  facet_wrap(
    ~ variables,
    scales = "free_y",
    ncol = 4
  ) +
  theme_minimal(base_size = 11) +
  theme(
    strip.background = element_rect(
      fill = "grey90",
      color = "grey50",
      linewidth = 0.5
    ),
    strip.text = element_text(
      face = "bold",
      size = 10
    ),
    panel.border = element_rect(
      color = "grey70",
      fill = NA,
      linewidth = 0.5
    ),
    panel.spacing = unit(0.8, "lines"),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 8
    ),
    axis.text.y = element_text(size = 8),
    axis.title = element_text(size = 11),
    plot.title = element_text(
      size = 14,
      face = "bold",
      hjust = 0.5
    )
  ) +
  labs(
    x = "Model",
    y = "AIC"
  )

# Display Figure S4
print(figS4)

# Trait abbreviations were replaced with their full names in the final versions of Figures S2-S4.

#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#
#                                                                           #
#            3. Pairwise PGLS under the OU model (Figures S5-S7)            #
#                                                                           #
#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#

# Description: Visualize pairwise phylogenetic regressions under the OU model.

#-------------------------------------------------------
#      Step 1: Load models and corrected trait data
#-------------------------------------------------------

### 1 Load PGLS models
load("result/PGLS/mammal_PGLS_OU.RData")
load("result/PGLS/bird_PGLS_OU.RData")
load("result/PGLS/reptile_PGLS_OU.RData")

### 2 Load corrected data
data_list <- list(
  mammal = read.csv(
    "Data/mammal_data_corrected.csv",
    row.names = 1
  ),
  bird = read.csv(
    "Data/bird_data_corrected.csv",
    row.names = 1
  ),
  reptile = read.csv(
    "Data/reptile_data_corrected.csv",
    row.names = 1
  )
)

### 3 Define trait pairs
trait_pairs <- list(
  c("DT", "OS"),
  c("CS", "OS"),
  c("CF", "OS"),
  c("AL", "OS"),
  c("DT", "CS"),
  c("CF", "CS"),
  c("AL", "CS"),
  c("AL", "DT"),
  c("CF", "DT"),
  c("AL", "CF")
)

#----------------------------------------------------
#      Step 2: Define the PGLS plotting function
#----------------------------------------------------

plot_pgls <- function(model, data, x, y) {

  # Extract model statistics
  summ <- summary(model)

  r_squared <- summ$r.squared
  p_value <- summ$coefficients[x, "p.value"]

  # Format P value
  p_label <- if (is.na(p_value)) {
    "P = NA"
  } else if (p_value < 0.001) {
    "P < 0.001"
  } else {
    sprintf("P = %.3f", p_value)
  }

  # Show R² only when P <= 0.05
  stats_label <- if (
    !is.na(p_value) && p_value <= 0.05
  ) {
    sprintf(
      "R² = %.3f\n%s",
      r_squared,
      p_label
    )
  } else {
    p_label
  }

  # Prepare original data
  df_original <- data[, c(x, y), drop = FALSE]

  df_original <- df_original[
    is.finite(df_original[[x]]) &
      is.finite(df_original[[y]]),
    ,
    drop = FALSE
  ]

  # Initialize plot
  p <- ggplot()

  # Add regression line and 95% CI
  # only when P <= 0.05
  if (!is.na(p_value) && p_value <= 0.05) {

    # Generate x values
    x_range <- seq(
      min(df_original[[x]]),
      max(df_original[[x]]),
      length.out = 100
    )

    # Extract coefficients
    coef_names <- c("(Intercept)", x)

    beta <- coef(model)[coef_names]

    # Extract covariance matrix
    V <- vcov(model)[
      coef_names,
      coef_names,
      drop = FALSE
    ]

    # Construct design matrix
    X <- cbind(1, x_range)
    colnames(X) <- coef_names

    # Calculate fitted values
    predicted_y <- as.numeric(X %*% beta)

    # Calculate 95% confidence intervals
    se <- sqrt(
      pmax(
        rowSums((X %*% V) * X),
        0
      )
    )

    df_regression <- data.frame(
      x_range = x_range,
      Predicted = predicted_y,
      Lower_CI = predicted_y - 1.96 * se,
      Upper_CI = predicted_y + 1.96 * se
    )

    # Add 95% confidence interval
    p <- p +
      geom_ribbon(
        data = df_regression,
        aes(
          x = x_range,
          ymin = Lower_CI,
          ymax = Upper_CI
        ),
        fill = "#FFA07A",
        alpha = 0.25
      )

    # Add PGLS regression line
    p <- p +
      geom_line(
        data = df_regression,
        aes(
          x = x_range,
          y = Predicted
        ),
        color = "#B22222",
        linewidth = 0.9
      )
  }

  # Add scatter points for all models
  p <- p +
    geom_point(
      data = df_original,
      aes(
        x = .data[[x]],
        y = .data[[y]]
      ),
      color = "#4682B4",
      alpha = 0.6,
      size = 1.8,
      shape = 19
    ) +

    # Add statistics
    annotate(
      "text",
      x = Inf,
      y = Inf,
      label = stats_label,
      hjust = 1.08,
      vjust = 1.15,
      color = "#333333",
      size = 3.5,
      fontface = "bold",
      lineheight = 0.9
    ) +

    # Axis labels
    labs(
      x = x,
      y = y
    ) +

    # Plot theme
    theme_classic(base_size = 10) +

    theme(
      axis.title = element_text(
        size = 10,
        face = "bold",
        color = "#222222"
      ),
      axis.text = element_text(
        size = 8,
        color = "#444444"
      ),
      axis.ticks = element_line(
        linewidth = 0.4
      ),
      axis.line = element_line(
        linewidth = 0.5
      ),
      panel.background = element_rect(
        fill = "#F9F9F9",
        color = NA
      ),
      plot.margin = margin(5, 5, 5, 5)
    )

  return(p)
}

#---------------------------------------------------------
#      Step 3: Generate the pairwise regression plots
#---------------------------------------------------------

groups <- c(
  "mammal",
  "bird",
  "reptile"
)

### 6 Create all PGLS plots
pgls_plots <- list()
pgls_figures <- list()

for (group in groups) {

  # Get corrected data
  dat <- data_list[[group]]

  # Create 10 plots
  pgls_plots[[group]] <- lapply(
    seq_along(trait_pairs),
    function(i) {

      # Get PGLS model
      model <- get(
        paste0(group, "_pgls", i, "_OU")
      )

      # Get trait names
      x <- trait_pairs[[i]][2]
      y <- trait_pairs[[i]][1]

      # Create plot
      plot_pgls(
        model = model,
        data = dat,
        x = x,
        y = y
      )
    }
  )

  # Name individual plots
  names(pgls_plots[[group]]) <- paste0(
    "p",
    seq_along(trait_pairs)
  )

  # Combine plots: 5 columns and 2 rows
  pgls_figures[[group]] <-
    wrap_plots(
      pgls_plots[[group]],
      ncol = 5
    )

}

#-------------------------------------------#
#               Figures S5-S7               #
#-------------------------------------------#

### 7 Display combined plots
figS5 <- pgls_figures$mammal
figS6 <- pgls_figures$bird
figS7 <- pgls_figures$reptile

print(figS5)
print(figS6)
print(figS7)

#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#
#                                                                           #
#                      4. pPCA: Scree plots (Figure S8)                     #
#                                                                           #
#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#

# Description: Visualize the variance explained by the phylogenetic principal components.

# Data, trees and pPCA objects loaded here are also used in Section 5.

#-----------------------------------------------------------------
#      Step 1: Load data, trees and pre-computed pPCA results
#-----------------------------------------------------------------

### 1 Load original data
mammal_data <- read.csv("Data/all_mammal_data.csv", row.names = 1)
bird_data <- read.csv("Data/all_bird_data.csv", row.names = 1)
reptile_data <- read.csv("Data/all_reptile_data.csv", row.names = 1)

mammal_tree <- read.tree("Data/last_mammal_tree.tre")
bird_tree <- read.tree("Data/last_bird_tree.tre")
reptile_tree <- read.tree("Data/last_reptile_tree.tre")

### 2 Load corrected data
mammal_data_corrected <- read.csv("Data/mammal_data_corrected.csv", row.names = 1)
bird_data_corrected <- read.csv("Data/bird_data_corrected.csv", row.names = 1)
reptile_data_corrected <- read.csv("Data/reptile_data_corrected.csv", row.names = 1)

### 3 Add classification information
mammal_data_corrected$Order <- mammal_data[
  match(rownames(mammal_data_corrected), rownames(mammal_data)), "Order"
]

bird_data_corrected$Order <- bird_data[
  match(rownames(bird_data_corrected), rownames(bird_data)), "Order"
]

reptile_data_corrected$Family <- reptile_data[
  match(rownames(reptile_data_corrected), rownames(reptile_data)), "Family"
]

### 4 Load pPCA results (Lambda and BM)
load("result/pPCA/mammal_pPCA_lambda.RData")
load("result/pPCA/bird_pPCA_lambda.RData")
load("result/pPCA/reptile_pPCA_lambda.RData")

load("result/pPCA/mammal_pPCA_BM.RData")
load("result/pPCA/bird_pPCA_BM.RData")
load("result/pPCA/reptile_pPCA_BM.RData")

### 5 Use original PPCA results
# Lambda
ppca_mammal_lambda <- pPCA_mammal_lambda
ppca_bird_lambda <- pPCA_bird_lambda
ppca_reptile_lambda <- pPCA_reptile_lambda

# BM
ppca_mammal_BM <- pPCA_mammal_BM
ppca_bird_BM <- pPCA_bird_BM
ppca_reptile_BM <- pPCA_reptile_BM

#-------------------------------------------------
#      Step 2: Define the scree plot function
#-------------------------------------------------

plot_scree <- function(ppca, group_name) {

  ppca_scree <- as.princomp(ppca)

  p <- fviz_eig(ppca_scree, addlabels = TRUE, ylim = c(0, 50)) +
    labs(
      title = paste0(group_name),
      x = "Principal Components",
      y = "Percentage of Variance"
    ) +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      axis.title = element_text(size = 12, face = "bold"),
      axis.text = element_text(size = 10),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)
    )

  print(p)
  return(p)
}

#---------------------------------------
#      Step 3: Generate scree plots
#---------------------------------------

# Lambda
mammal_scree_lambda <- plot_scree(ppca_mammal_lambda, "(a) Mammals")
bird_scree_lambda <- plot_scree(ppca_bird_lambda, "(b) Birds")
reptile_scree_lambda <- plot_scree(ppca_reptile_lambda, "(c) Reptiles")

#-------------------------------------------#
#                 Figure S8                 #
#-------------------------------------------#

figS8 <- mammal_scree_lambda | bird_scree_lambda | reptile_scree_lambda
print(figS8)

# Additional BM scree plots
mammal_scree_BM <- plot_scree(ppca_mammal_BM, "Mammals (BM)")
bird_scree_BM <- plot_scree(ppca_bird_BM, "Birds (BM)")
reptile_scree_BM <- plot_scree(ppca_reptile_BM, "Reptiles (BM)")

#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#
#                                                                           #
#              5. pPCA: Taxonomic biplots (Figures S9 and S12)              #
#                                                                           #
#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#

# Description: Visualize taxonomic groups using pPCA under Pagel's lambda and BM.

# Run Section 4 first to load the required data and pPCA objects.

#---------------------------------------------------------------
#      Step 1: Define the filtered pPCA and biplot function
#---------------------------------------------------------------

plot_filtered_ppca <- function(data, tree, original_ppca, group_var,
                               min_count, group_name, figure_title,
                               ppca_method) {
  
  original_scree <- as.princomp(original_ppca)
  
  original_variance <- original_scree$sdev^2 /
    sum(original_scree$sdev^2) * 100
  
  pc1_var <- round(original_variance[1], 1)
  pc2_var <- round(original_variance[2], 1)
  
  trait_names <- names(data)[
    names(data) %in% c("OS", "DT", "AL", "CS", "CF")
  ]
  
  group_counts <- table(data[[group_var]])
  
  major_groups <- names(
    group_counts[group_counts > min_count]
  )
  
  filtered_data <- data[
    data[[group_var]] %in% major_groups, , drop = FALSE
  ]
  
  filtered_tree <- ape::drop.tip(
    tree,
    setdiff(tree$tip.label, rownames(filtered_data))
  )
  
  trait_data <- as.matrix(
    filtered_data[, trait_names, drop = FALSE]
  )
  
  ppca_filtered <- phytools::phyl.pca(
    filtered_tree,
    trait_data,
    method = ppca_method,
    mode = "cov"
  )
  
  ppca_filtered_scree <- as.princomp(ppca_filtered)
  
  scores <- factoextra::get_pca_ind(
    ppca_filtered_scree
  )$coord
  
  filtered_data <- filtered_data[
    rownames(scores), , drop = FALSE
  ]
  
  filtered_data$Group <- factor(
    filtered_data[[group_var]],
    levels = major_groups
  )
  
  shape_pool <- c(16, 17, 18, 2, 15, 3, 7, 8, 0, 1, 4, 5)
  
  shape_values <- setNames(
    rep(shape_pool, length.out = length(major_groups)),
    major_groups
  )
  
  biplot <- fviz_pca_biplot(
    ppca_filtered_scree,
    geom.ind = "point",
    habillage = filtered_data$Group,
    shape.ind = filtered_data$Group,
    palette = "Set2",
    pointsize = 3,
    addEllipses = TRUE,
    ellipse.level = 0.95,
    ellipse.type = "t",
    ellipse.alpha = 0.20,
    geom.var = c("arrow", "text"),
    col.var = "black",
    arrowsize = 1.0,
    labelsize = 5,
    repel = TRUE,
    title = figure_title,
    legend.title = group_name,
    mean.point = FALSE,
    ggtheme = theme_minimal()
  ) +
    
    scale_shape_manual(values = shape_values) +
    
    labs(
      x = paste0("PC1 (", pc1_var, "%)"),
      y = paste0("PC2 (", pc2_var, "%)")
    ) +
    
    theme(
      legend.position = "right",
      legend.text = element_text(size = 9),
      
      panel.border = element_rect(
        color = "black",
        fill = NA,
        linewidth = 1
      ),
      
      axis.title.x = element_text(size = 14),
      axis.title.y = element_text(size = 14),
      
      axis.text.x = element_text(size = 12),
      axis.text.y = element_text(size = 12),
      
      plot.title = element_text(
        size = 18,
        face = "bold"
      ),
      
      aspect.ratio = 1
    )
  
  print(biplot)
  
  return(list(
    data = filtered_data,
    tree = filtered_tree,
    ppca = ppca_filtered,
    ppca_scree = ppca_filtered_scree,
    original_scree = original_scree,
    scores = scores,
    biplot = biplot,
    major_groups = major_groups
  ))
}

#------------------------------------------------------------
#      Step 2: Generate biplots for each taxonomic group
#------------------------------------------------------------

#-------------------------------#
#             Mammal            #
#-------------------------------#

# figS9a: Lambda
mammal_PPCA_lambda <- plot_filtered_ppca(
  data = mammal_data_corrected,
  tree = mammal_tree,
  original_ppca = ppca_mammal_lambda,
  group_var = "Order",
  min_count = 51,
  group_name = "Major orders",
  figure_title = "(a) Mammals",
  ppca_method = "lambda"
)

# figS12a: BM
mammal_PPCA_BM <- plot_filtered_ppca(
  data = mammal_data_corrected,
  tree = mammal_tree,
  original_ppca = ppca_mammal_BM,
  group_var = "Order",
  min_count = 51,
  group_name = "Major orders",
  figure_title = "(a) Mammals",
  ppca_method = "BM"
)

#-------------------------------#
#              Bird             #
#-------------------------------#

# figS9b: Lambda
bird_PPCA_lambda <- plot_filtered_ppca(
  data = bird_data_corrected,
  tree = bird_tree,
  original_ppca = ppca_bird_lambda,
  group_var = "Order",
  min_count = 4,
  group_name = "Major orders",
  figure_title = "(b) Birds",
  ppca_method = "lambda"
)

# figS12b: BM
bird_PPCA_BM <- plot_filtered_ppca(
  data = bird_data_corrected,
  tree = bird_tree,
  original_ppca = ppca_bird_BM,
  group_var = "Order",
  min_count = 4,
  group_name = "Major orders",
  figure_title = "(b) Birds",
  ppca_method = "BM"
)

#-------------------------------#
#            Reptile            #
#-------------------------------#

# figS9c: Lambda
reptile_PPCA_lambda <- plot_filtered_ppca(
  data = reptile_data_corrected,
  tree = reptile_tree,
  original_ppca = ppca_reptile_lambda,
  group_var = "Family",
  min_count = 28,
  group_name = "Major families",
  figure_title = "(c) Reptiles (Squamata)",
  ppca_method = "lambda"
)

# figS12c: BM
reptile_PPCA_BM <- plot_filtered_ppca(
  data = reptile_data_corrected,
  tree = reptile_tree,
  original_ppca = ppca_reptile_BM,
  group_var = "Family",
  min_count = 28,
  group_name = "Major families",
  figure_title = "(c) Reptiles (Squamata)",
  ppca_method = "BM"
)

#-------------------------------------------------------------
#      Step 3: Collect biplot panels (Figures S9 and S12)
#-------------------------------------------------------------

# Lambda
figS9a <- mammal_PPCA_lambda$biplot
figS9b <- bird_PPCA_lambda$biplot
figS9c <- reptile_PPCA_lambda$biplot

# BM
figS12a <- mammal_PPCA_BM$biplot
figS12b <- bird_PPCA_BM$biplot
figS12c <- reptile_PPCA_BM$biplot

#-------------------------------------------#
#                 Figure S9                 #
#-------------------------------------------#

figS9 <- figS9a | figS9b | figS9c
print(figS9)

#-------------------------------------------#
#                 Figure S12                #
#-------------------------------------------#

figS12 <- figS12a | figS12b | figS12c
print(figS12)

# Trait abbreviations were replaced with their full names in the final versions of Figures S9 and S12.

#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#
#                                                                           #
#             6. PPA: Candidate model set (Figure S10; Table S4)            #
#                                                                           #
#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#

# Description: Visualize the pre-defined candidate phylogenetic path models.

#-----------------------------------------------
#      Step 1: Load the candidate model set
#-----------------------------------------------

load("result/PPA/candidate_models.RData")

#---------------------------------------------
#      Step 2: Visualization (Figure S10)
#---------------------------------------------

figS10 <- plot_model_set(models)

print(figS10)

#-------------------------------------------#
#                  Table S4                 #
#-------------------------------------------#

# The candidate model information is copied into Table S4.

#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#
#                                                                           #
#                  7. PPA and PGLS under OU (Tables S5-S6)                  #
#                                                                           #
#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#

# Description: Summarize phylogenetic path and regression models under OU.

#--------------------------------------------------------
#      Step 1: Export PPA model summaries (Table S5)
#--------------------------------------------------------

load("result/PPA/mammal_PPA_results.RData")
load("result/PPA/bird_PPA_results.RData")
load("result/PPA/reptile_PPA_results.RData")

summary(PPA_mammals)
summary(PPA_birds)
summary(PPA_reptiles)

write.csv(summary(PPA_mammals), file = "tableS5_summary_PPA_mammals_OU.csv", row.names = FALSE)
write.csv(summary(PPA_birds), file = "tableS5_summary_PPA_birds_OU.csv", row.names = FALSE)
write.csv(summary(PPA_reptiles), file = "tableS5_summary_PPA_reptiles_OU.csv", row.names = FALSE)

# Summarize PPA model selection under the OU model for Table S5

#---------------------------------------------------------------------
#      Step 2: Extract model-averaged PPA coefficients (Table S6)
#---------------------------------------------------------------------

# Full model averaging
average_mammals_OU <- phylopath::average(PPA_mammals, cut_off = 2, avg_method = "full")
average_birds_OU <- phylopath::average(PPA_birds, cut_off = 2, avg_method = "full")
average_reptiles_OU <- phylopath::average(PPA_reptiles, cut_off = 2, avg_method = "full")

# Trait relationships
relationships <- c("DT ~ OS", "CS ~ OS", "CF ~ OS", "AL ~ OS",
                   "DT ~ CS", "CF ~ CS", "AL ~ CS", "AL ~ DT",
                   "CF ~ DT", "AL ~ CF")

# Extract model-averaged path coefficients
extract_ppa <- function(fit) {
  idx <- cbind(sub(".* ~ ", "", relationships), sub(" ~ .*", "", relationships))

  tibble(Association = relationships, Estimate = fit$coef[idx],
         SE = fit$se[idx], lower = fit$lower[idx], upper = fit$upper[idx],
         Model = "Multivariate")
}

# Extract estimates for each taxonomic group
PPA_mammals_OU_combined <- extract_ppa(average_mammals_OU)
PPA_birds_OU_combined <- extract_ppa(average_birds_OU)
PPA_reptiles_OU_combined <- extract_ppa(average_reptiles_OU)

# Combine PPA results
PPA_OU_combined <- bind_rows(
  Mammals = PPA_mammals_OU_combined,
  Birds = PPA_birds_OU_combined,
  Reptiles = PPA_reptiles_OU_combined, .id = "Group"
) %>%
  transmute(Association, Estimate, SE, lower, upper,
            Model, p.value = NA_real_,
            Sig = if_else(lower > 0 | upper < 0, "*", "ns"), Class = Group)

# Export results
print(PPA_OU_combined, n = Inf)
write.csv(PPA_OU_combined, "tableS6_PPA_OU.csv", row.names = FALSE)

# Extract and combine model-averaged PPA coefficients under the OU model for Table S6

#-------------------------------------------------------
#      Step 3: Extract PGLS coefficients (Table S6)
#-------------------------------------------------------

load("result/PGLS/mammal_PGLS_OU.RData")
load("result/PGLS/bird_PGLS_OU.RData")
load("result/PGLS/reptile_PGLS_OU.RData")

# Trait relationships
relationships <- c("DT ~ OS", "CS ~ OS", "CF ~ OS", "AL ~ OS",
                   "DT ~ CS", "CF ~ CS", "AL ~ CS", "AL ~ DT",
                   "CF ~ DT", "AL ~ CF")

# Extract PGLS coefficients
extract_pgls <- function(fit, relationship) {
  s <- summary(fit)
  term <- sub(".* ~ ", "", relationship)
  
  stopifnot(identical(all.vars(fit$formula), all.vars(as.formula(relationship))),
            nrow(s$coefficients) == 2, term %in% rownames(s$coefficients))
  
  b <- s$coefficients[term, ]
  
  tibble(Association = relationship,
         Estimate = b[["Estimate"]], StdErr = b[["StdErr"]],
         p.value = b[["p.value"]])
}

# Extract results across taxonomic groups
groups <- c(Mammals = "mammal", Birds = "bird", Reptiles = "reptile")

# Calculate 95% Wald confidence intervals
PGLS_OU_combined <- bind_rows(lapply(groups, function(g) {
  fits <- mget(paste0(g, "_pgls", 1:10, "_OU"), envir = .GlobalEnv)
  bind_rows(Map(extract_pgls, fits, relationships))
}), .id = "Group") %>%
  transmute(Association, Estimate, SE = StdErr,
            lower = Estimate - 1.96 * StdErr,
            upper = Estimate + 1.96 * StdErr,
            Model = "Univariate", p.value,
            Sig = if_else(lower > 0 | upper < 0, "*", "ns"), Class = Group)

# Export regression summaries
print(PGLS_OU_combined, n = Inf)
write.csv(PGLS_OU_combined, "tableS6_PGLS_OU.csv", row.names = FALSE)

# Extract and combine PGLS regression estimates under the OU model for Table S6

#--------------------------------------------------------
#      Step 4: Combine PPA and PGLS results under OU
#--------------------------------------------------------

# Combine PPA and PGLS results
combined_data_OU <- bind_rows(PPA_OU_combined, PGLS_OU_combined) %>%
  arrange(match(Class, c("Mammals", "Birds", "Reptiles")),
          match(Model, c("Multivariate", "Univariate")),
          match(Association, relationships))

# View and export combined results
print(combined_data_OU, n = Inf)
write.csv(combined_data_OU, "result/PPA/combined_data_OU.csv", row.names = FALSE)

# Combine PPA and PGLS results under the OU model for the forest plot in Figure 4

#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#
#                                                                           #
#            8. PPA and PGLS under BM (Figure S11; Tables S5-S6)            #
#                                                                           #
#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#

# Description: Summarize and visualize phylogenetic path and regression models under BM.

#-------------------------------------------------------------------------
#      Step 1: Load PPA results and export model summaries (Table S5)
#-------------------------------------------------------------------------

load("result/PPA/mammal_PPA_BM.RData")
load("result/PPA/bird_PPA_BM.RData")
load("result/PPA/reptile_PPA_BM.RData")

summary(PPA_mammals_BM)
summary(PPA_birds_BM)
summary(PPA_reptiles_BM)

## table S5: BM output
write.csv(summary(PPA_mammals_BM), file = "tableS5_summary_PPA_mammals_BM.csv", row.names = FALSE)
write.csv(summary(PPA_birds_BM), file = "tableS5_summary_PPA_birds_BM.csv", row.names = FALSE)
write.csv(summary(PPA_reptiles_BM), file = "tableS5_summary_PPA_reptiles_BM.csv", row.names = FALSE)

# Summarize PPA model selection under the BM model for Table S5

#---------------------------------------------------------------------
#      Step 2: Extract model-averaged PPA coefficients (Table S6)
#---------------------------------------------------------------------

average_mammals_BM <- phylopath::average(PPA_mammals_BM, avg_method = "full")
average_birds_BM <- phylopath::average(PPA_birds_BM, avg_method = "full")
average_reptiles_BM <- phylopath::average(PPA_reptiles_BM, avg_method = "full")

# Trait relationships
relationships <- c("DT ~ OS", "CS ~ OS", "CF ~ OS", "AL ~ OS",
                   "DT ~ CS", "CF ~ CS", "AL ~ CS", "AL ~ DT",
                   "CF ~ DT", "AL ~ CF")

# Extract model-averaged path coefficients
extract_ppa <- function(fit) {
  idx <- cbind(sub(".* ~ ", "", relationships), sub(" ~ .*", "", relationships))

  tibble(Association = relationships, Estimate = fit$coef[idx],
         SE = fit$se[idx], lower = fit$lower[idx], upper = fit$upper[idx],
         Model = "Multivariate")
}

# Extract estimates for each taxonomic group
PPA_mammals_BM_combined <- extract_ppa(average_mammals_BM)
PPA_birds_BM_combined <- extract_ppa(average_birds_BM)
PPA_reptiles_BM_combined <- extract_ppa(average_reptiles_BM)

# Combine PPA results
PPA_BM_combined <- bind_rows(
  Mammals = PPA_mammals_BM_combined,
  Birds = PPA_birds_BM_combined,
  Reptiles = PPA_reptiles_BM_combined, .id = "Group"
)%>%
  transmute(Association, Estimate, SE, lower, upper,
            Model, p.value = NA_real_,
            Sig = if_else(lower > 0 | upper < 0, "*", "ns"), Class = Group)

# Export results
print(PPA_BM_combined, n = Inf)

## table S6: BM output
write.csv(PPA_BM_combined, "tableS6_PPA_BM.csv", row.names = FALSE)

# Extract and combine model-averaged PPA coefficients under the BM model for Table S6

#----------------------------------------------------------------
#      Step 3: Visualize model-averaged BM path coefficients
#----------------------------------------------------------------

manual_layout_data <- data.frame(
  name = c("OS", "CS", "DT", "CF", "AL"),
  x = c(8, 20, 8, 20, 14),
  y = c(9, 9, 7, 7, 5.5)
)

#-------------------------------#
#             Mammal            #
#-------------------------------#

PPA_mammal_BM <- plot(
  average_mammals_BM,
  type = "width",
  labels = NULL,
  algorithm = "sugiyama",
  manual_layout = manual_layout_data,
  text_size = 10,
  box_x = 18,
  box_y = 14,
  edge_width = 20,
  curvature = 0,
  rotation = 0,
  flip_x = FALSE,
  flip_y = FALSE,
  arrow = grid::arrow(type = "closed", 18, grid::unit(15, "points")),
  colors = c("#2E5A87FF", "#A90C38FF"),
  show.legend = TRUE
) + theme(legend.position = "none") +
  theme(aspect.ratio = 0.7)

print(PPA_mammal_BM)

#-------------------------------#
#              Bird             #
#-------------------------------#

PPA_bird_BM <- plot(
  average_birds_BM,
  type = "width",
  labels = NULL,
  algorithm = "sugiyama",
  manual_layout = manual_layout_data,
  text_size = 10,
  box_x = 18,
  box_y = 14,
  edge_width = 20,
  curvature = 0,
  rotation = 0,
  flip_x = FALSE,
  flip_y = FALSE,
  arrow = grid::arrow(type = "closed", 18, grid::unit(15, "points")),
  colors = c("#2E5A87FF", "#A90C38FF"),
  show.legend = TRUE
) + theme(legend.position = "none") +
  theme(aspect.ratio = 0.7)

print(PPA_bird_BM)

#-------------------------------#
#            Reptile            #
#-------------------------------#

PPA_reptile_BM <- plot(
  average_reptiles_BM,
  type = "width",
  labels = NULL,
  algorithm = "sugiyama",
  manual_layout = manual_layout_data,
  text_size = 10,
  box_x = 18,
  box_y = 14,
  edge_width = 20,
  curvature = 0,
  rotation = 0,
  flip_x = FALSE,
  flip_y = FALSE,
  arrow = grid::arrow(type = "closed", 18, grid::unit(15, "points")),
  colors = c("#2E5A87FF", "#A90C38FF"),
  show.legend = TRUE
) + theme(legend.position = "none") +
  theme(aspect.ratio = 0.7)

print(PPA_reptile_BM)

PPA_all_BM <- PPA_mammal_BM | PPA_bird_BM | PPA_reptile_BM

#------------------------------------------------------------------------------
#      Step 4: Extract PGLS coefficients and combine BM results (Table S6)
#------------------------------------------------------------------------------

load("result/PGLS/mammal_PGLS_BM.RData")
load("result/PGLS/bird_PGLS_BM.RData")
load("result/PGLS/reptile_PGLS_BM.RData")

# Trait relationships
relationships <- c("DT ~ OS", "CS ~ OS", "CF ~ OS", "AL ~ OS",
                   "DT ~ CS", "CF ~ CS", "AL ~ CS", "AL ~ DT",
                   "CF ~ DT", "AL ~ CF")

# Extract PGLS coefficients
extract_pgls <- function(fit, relationship) {
  s <- summary(fit)
  term <- sub(".* ~ ", "", relationship)

  stopifnot(identical(all.vars(fit$formula), all.vars(as.formula(relationship))),
            nrow(s$coefficients) == 2, term %in% rownames(s$coefficients))

  b <- s$coefficients[term, ]

  tibble(Association = relationship,
         Estimate = b[["Estimate"]], StdErr = b[["StdErr"]],
         p.value = b[["p.value"]])
}

# Extract results across taxonomic groups
groups <- c(Mammals = "mammal", Birds = "bird", Reptiles = "reptile")

PGLS_BM_combined <- bind_rows(lapply(groups, function(g) {
  fits <- mget(paste0(g, "_pgls", 1:10, "_BM"), envir = .GlobalEnv)
  bind_rows(Map(extract_pgls, fits, relationships))
}), .id = "Group") %>%
  transmute(Association, Estimate, SE = StdErr,
            lower = Estimate - 1.96 * StdErr,
            upper = Estimate + 1.96 * StdErr,
            Model = "Univariate", p.value,
            Sig = if_else(lower > 0 | upper < 0, "*", "ns"), Class = Group)

# Export regression summaries
print(PGLS_BM_combined, n = Inf)

# Combine PPA and PGLS results
combined_data_BM <- bind_rows(PPA_BM_combined, PGLS_BM_combined) %>%
  arrange(match(Class, c("Mammals", "Birds", "Reptiles")),
          match(Model, c("Multivariate", "Univariate")),
          match(Association, relationships))

# View and export combined results
print(combined_data_BM, n = Inf)
write.csv(combined_data_BM, "result/PPA/combined_data_BM.csv", row.names = FALSE)

# Combine PPA and PGLS results under the BM model for the forest plot in Figure S11

#------------------------------------------------------
#      Step 5: Prepare data for the BM forest plot
#------------------------------------------------------

combined_data_BM <- read.csv("result/PPA/combined_data_BM.csv")

combined_data_BM$Class <- factor(
  combined_data_BM$Class,
  levels = c("Mammals", "Birds", "Reptiles")
)

combined_data_BM$Model <- factor(
  combined_data_BM$Model,
  levels = c("Multivariate", "Univariate")
)

relationships <- c(
  "AL ~ CF", "AL ~ CS", "DT ~ CS", "AL ~ DT",
  "CF ~ DT", "AL ~ OS", "CF ~ OS", "CS ~ OS",
  "DT ~ OS", "CF ~ CS"
)

plot_combined_data_BM <- combined_data_BM %>%
  mutate(
    Association = factor(Association, levels = rev(unique(relationships))),
    id = as.numeric(Association),
    bg_fill = ifelse(id %% 2 == 0, "gray95", "white"),

    color_by_CI = case_when(
      lower > 0 & upper > 0 ~ "#A90C38FF",
      lower < 0 & upper < 0 ~ "#2E5A87FF",
      TRUE ~ "grey70"
    )
  )

#----------------------------------------------
#      Step 6: Generate the BM forest plot
#----------------------------------------------

forest_BM <- ggplot(
  plot_combined_data_BM,
  aes(
    x = Association,
    y = Estimate,
    shape = Model,
    color = color_by_CI
  )
) +

  geom_rect(
    data = distinct(plot_combined_data_BM, Association, id, bg_fill),
    aes(
      xmin = id - 0.5,
      xmax = id + 0.5,
      ymin = -Inf,
      ymax = Inf,
      fill = bg_fill
    ),
    color = NA,
    alpha = 0.4,
    inherit.aes = FALSE
  ) +

  scale_fill_identity() +

  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "grey40",
    linewidth = 0.8
  ) +

  geom_pointrange(
    aes(ymin = lower, ymax = upper),
    position = position_dodge(width = 0.6),
    size = 1.1,
    linewidth = 1
  ) +

  coord_flip() +

  scale_color_identity() +

  scale_shape_manual(
    values = c(
      "Multivariate" = 16,
      "Univariate" = 17
    )
  ) +

  facet_wrap(
    ~ Class,
    nrow = 1,
    strip.position = "top"
  ) +

  labs(
    x = "Correlation",
    y = "Coefficient (β) with 95% CI",
    shape = "Model"
  ) +

  theme_bw(base_size = 15) +

  theme(
    strip.text = element_text(size = 30, face = "bold"),
    strip.background = element_rect(fill = "white", color = "black"),
    axis.text.y = element_text(size = 22),
    axis.text.x = element_text(size = 22),
    axis.title.x = element_text(size = 20),
    axis.title.y = element_text(size = 20),
    legend.title = element_text(size = 15),
    legend.text = element_text(size = 13),
    plot.title = element_text(size = 16, face = "bold"),
    legend.position = "right"
  )

#---------------------------------------------------------------------
#      Step 7: Combine path diagrams and forest plot (Figure S11)
#---------------------------------------------------------------------

figS11 <- PPA_all_BM / forest_BM

print(figS11)

# Arrowheads were manually removed to indicate associations rather than causal relationships.
# Non-significant associations were manually colored grey in the final figure.

#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#
#                                                                           #
#                  9. PPA and PGLS: OU vs. BM (Figure S13)                  #
#                                                                           #
#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#

# Description: Compare PPA and PGLS coefficient estimates under OU and BM.

#--------------------------------------------
#      Step 1: Combine OU and BM results
#--------------------------------------------

combined_data_OU_BM <- bind_rows(
  BM = combined_data_BM,
  OU = combined_data_OU, .id = "model_evolution"
) %>%
  arrange(match(model_evolution, c("BM", "OU")),
          match(Class, c("Mammals", "Birds", "Reptiles")),
          match(Model, c("Multivariate", "Univariate")),
          match(Association, relationships))

# Export combined result
write.csv(combined_data_OU_BM, "result/PPA/combined_data_OU_BM.csv", row.names = FALSE)

# Combine PPA and PGLS results under both BM and OU models for the forest plot in Figure S13

#------------------------------------------------------------
#      Step 2: Prepare data for the OU and BM comparison
#------------------------------------------------------------

combined_data_OU_BM <- read.csv("result/PPA/combined_data_OU_BM.csv")

combined_data_OU_BM$Class <- factor(
  combined_data_OU_BM$Class,
  levels = c("Mammals", "Birds", "Reptiles")
)

combined_data_OU_BM$Model <- factor(
  combined_data_OU_BM$Model,
  levels = c("Multivariate", "Univariate")
)

combined_data_OU_BM$model_evolution <- factor(
  combined_data_OU_BM$model_evolution,
  levels = c("OU", "BM")
)

relationships <- c(
  "AL ~ CF", "AL ~ CS", "CF ~ CS", "DT ~ CS",
  "AL ~ DT", "CF ~ DT", "AL ~ OS", "CF ~ OS",
  "CS ~ OS", "DT ~ OS"
)

plot_combined_data_OU_BM <- combined_data_OU_BM %>%
  mutate(
    Association = factor(
      Association,
      levels = rev(relationships)
    ),
    id = as.numeric(Association),
    bg_fill = ifelse(id %% 2 == 0, "gray95", "white"),
    
    color_by_CI = case_when(
      lower > 0 & upper > 0 ~ "#A90C38FF",
      lower < 0 & upper < 0 ~ "#2E5A87FF",
      TRUE ~ "grey70"
    )
  )
#-------------------------------------------------------------------
#      Step 3: Generate the comparison forest plot (Figure S13)
#-------------------------------------------------------------------

figS13 <- ggplot(plot_combined_data_OU_BM,
                 aes(x = Association, y = Estimate, shape = Model,
                     color = color_by_CI, linetype = model_evolution,
                     group = interaction(Model, model_evolution))) +
  
  geom_rect(data = distinct(plot_combined_data_OU_BM, Association, id, bg_fill),
            aes(xmin = id - 0.5, xmax = id + 0.5,
                ymin = -Inf, ymax = Inf, fill = bg_fill),
            inherit.aes = FALSE, alpha = 0.4) +
  scale_fill_identity() +
  
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  
  geom_pointrange(aes(ymin = lower, ymax = upper),
                  position = position_dodge(width = 0.65),
                  linewidth = 1,
                  key_glyph = function(data, params, size) {
                    if (is.null(data$shape) || all(is.na(data$shape))) {
                      ggplot2::draw_key_path(data, params, size)
                    } else {
                      ggplot2::draw_key_pointrange(data, params, size)
                    }
                  }) +
  coord_flip() +
  
  scale_shape_manual(values = c(Multivariate = 16, Univariate = 17)) +
  scale_color_identity(guide = "none") +
  scale_linetype_manual(values = c(OU = "solid", BM = "dashed")) +
  
  guides(shape = guide_legend(order = 1,
                              override.aes = list(linetype = "solid", colour = "black")),
         linetype = guide_legend(order = 2,
                                 override.aes = list(shape = NA, colour = "black"))) +
  
  facet_wrap(~ Class, nrow = 1, strip.position = "top") +
  
  labs(x = "Correlation", y = "Coefficient (β) with 95% CI") +
  
  theme_bw(base_size = 15) +
  theme(
    strip.text = element_text(size = 30, face = "bold"),
    strip.background = element_rect(fill = "white", color = "black"),
    axis.text.y = element_text(size = 22),
    axis.text.x = element_text(size = 22),
    axis.title = element_text(size = 20),
    legend.title = element_blank(),
    legend.text = element_text(size = 13),
    legend.position = "right"
  )

print(figS13)


#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#
#                                                                           #
#              10. Univariate vs. multivariate PGLS (Table S3)              #
#                                                                           #
#-----*****-----*****-----*****-----*****-----*****-----*****-----*****-----#

# Description: Compare univariate and multivariate PGLS models based on AICc.

#---------------------------------------------------------
#      Step 1: Load trait data and phylogenetic trees
#---------------------------------------------------------

mammal_data <- read.csv("Data/mammal_data_corrected.csv", row.names = 1)
bird_data <- read.csv("Data/bird_data_corrected.csv", row.names = 1)
reptile_data <- read.csv("Data/reptile_data_corrected.csv", row.names = 1)

mammal_tree <- read.tree("Data/last_mammal_tree.tre")
bird_tree <- read.tree("Data/last_bird_tree.tre")
reptile_tree <- read.tree("Data/last_reptile_tree.tre")

traits <- c("AL", "CF", "CS", "DT", "OS")

#------------------------------------------------------------
#      Step 2: Define the PGLS model comparison function
#------------------------------------------------------------

# Model rankings were identical under OUfixedRoot and OUrandomRoot.

pgls_model_comparison <- function(data, tree, traits, model = "OUfixedRoot") {

  map_dfr(traits, function(response) {

    # Generate all possible predictor combinations
    predictors <- setdiff(traits, response)
    combinations <- unlist(lapply(1:length(predictors), function(k) {
      combn(predictors, k, simplify = FALSE)
    }), recursive = FALSE)

    # Fit univariate and multivariate PGLS models
    results <- map_dfr(combinations, function(preds) {

      formula <- reformulate(preds, response = response)
      fit <- phylolm(formula, data = data, phy = tree, model = model, REML = FALSE)
      b <- coef(fit)

      # Extract regression coefficients and model statistics
      tibble(
        `Response variable` = response,
        Model = ifelse(length(preds) == 1, "univariate", "multivariate"),
        `(Intercept)` = unname(b["(Intercept)"]),
        AL = unname(b["AL"]),
        CF = unname(b["CF"]),
        CS = unname(b["CS"]),
        DT = unname(b["DT"]),
        OS = unname(b["OS"]),
        df = attr(logLik(fit), "df"),
        logLik = as.numeric(logLik(fit)),
        AICc = MuMIn::AICc(fit)
      )
    })

    # Rank candidate models by AICc
    results %>%
      arrange(AICc) %>%
      mutate(delta = AICc - min(AICc),
             weight = exp(-delta / 2) / sum(exp(-delta / 2)))
  })
}

#----------------------------------------------------------------
#      Step 3: Fit candidate models for each taxonomic group
#----------------------------------------------------------------

mammal_results <- pgls_model_comparison(mammal_data, mammal_tree, traits)
bird_results <- pgls_model_comparison(bird_data, bird_tree, traits)
reptile_results <- pgls_model_comparison(reptile_data, reptile_tree, traits)

#-------------------------------------------------------------
#      Step 4: Export model comparison results (Table S3)
#-------------------------------------------------------------

write.csv(mammal_results, "TableS3_mammals.csv", row.names = FALSE)
write.csv(bird_results, "TableS3_birds.csv", row.names = FALSE)
write.csv(reptile_results, "TableS3_reptiles.csv", row.names = FALSE)

# Combine PGLS model comparison results across taxonomic groups into Table S3


