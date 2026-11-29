#### 04_multivariate.R ####
# Question (teacher's request): how are the response variables correlated,
#           and which of them best separate the groups (variety x treatment)?
# Input:    data/clean/Foa4_gh_clean.csv (made by 01_clean_data.R)
# Packages: base R + MASS (installed with R) for lda().

#### Decisions, made BEFORE looking at the results ####
#   Plants:     all 208 plants, controls and inoculated, keeping only plants
#               with a value for all five variables (complete cases).
#   Variables:  height at 41 dai, final height, total weight, root weight,
#               discoloration (%).
#   Correlation: Spearman (rank-based), because the variables are not normal
#               and contain many zeros (dead plants).
#   PCA:        on standardized variables (scale = TRUE), because the
#               variables are in different units (cm, g, %).
#   Discrimination: linear discriminant analysis (LDA) with the 8
#               variety x treatment groups; accuracy checked by leave-one-out
#               cross-validation.
#   Alpha:      0.05.
library(MASS)   # lda()

vars <- c("height_41dai_cm", "height_final_cm", "total_weight_g",
          "root_weight_g", "discoloration_pct")


#### 1. Data ####
dat <- read.csv("data/clean/Foa4_gh_clean.csv")

# Group label for each plant, e.g. "C26 Inoculated"
dat$group <- factor(paste(dat$variety, dat$treatment),
                    levels = c("C26 Control", "C26 Inoculated",
                               "C42 Control", "C42 Inoculated",
                               "Curly Control", "Curly Inoculated",
                               "Italian Control", "Italian Inoculated"))

# Keep plants with all five values. complete.cases() is TRUE for rows with
# no NA in the chosen columns.
d <- dat[complete.cases(dat[, vars]), ]
nrow(dat) - nrow(d)   # plants dropped
table(d$group)        # plants left per group


#### 2. Correlation ####
# Spearman correlation: correlation of the ranks. +1 = both variables rise
# together, -1 = one rises as the other falls, 0 = no monotonic relation.
round(cor(d[, vars], method = "spearman"), 2)

# Scatterplot of every pair of variables, coloured by treatment
pairs(d[, vars], col = ifelse(d$treatment == "Control", "grey60", "red"),
      pch = 16, cex = 0.6, main = "Grey = control, red = inoculated")

# p-value for one pair, as an example (H0: no correlation)
cor.test(d$total_weight_g, d$discoloration_pct, method = "spearman", exact = FALSE)

# Caution: across all plants, much of the correlation comes from the
# treatment itself (inoculated plants are small AND discolored). Within
# inoculated plants only, the correlations show whether more disease goes
# with less growth among infected plants.
inoc <- d[d$treatment == "Inoculated", ]
round(cor(inoc[, vars], method = "spearman"), 2)


#### 3. Principal component analysis (PCA) ####
# PCA replaces the 5 correlated variables by new uncorrelated axes
# (principal components, PC1, PC2...), each a weighted sum of the variables.
# PC1 captures the most variation, PC2 the most of what is left, etc.
# scale = TRUE puts every variable on the same footing (mean 0, SD 1).
pca <- prcomp(d[, vars], scale. = TRUE)

# Proportion of variance explained by each component
summary(pca)

# Loadings: the weight of each variable in each component. Large values
# (positive or negative) = the variable matters for that component.
round(pca$rotation[, 1:2], 2)

# Scores plot: each plant placed on PC1 and PC2, coloured by group
cols <- c("lightblue", "steelblue", "lightgreen", "darkgreen",
          "burlywood2", "darkorange", "thistle", "purple")
plot(pca$x[, 1], pca$x[, 2], col = cols[d$group], pch = 16,
     xlab = "PC1", ylab = "PC2", main = "PCA of the five response variables")
legend("bottomleft", legend = levels(d$group), col = cols, pch = 16, cex = 0.7)

# Biplot: plants as points plus arrows for the variables. Arrows pointing
# the same way = positively correlated variables.
biplot(pca, cex = 0.6, col = c("grey60", "red"))


#### 4. Linear discriminant analysis (LDA) ####
# LDA finds the combinations of variables that best separate known groups.
# The standardized coefficients show which variables do the separating.
# LDA assumes normal variables with similar spread in every group; our data
# break this (zeros, skew), so treat it as descriptive.
d_std <- d
d_std[, vars] <- scale(d[, vars])   # standardize so coefficients are comparable

lda_fit <- lda(group ~ height_41dai_cm + height_final_cm + total_weight_g +
                 root_weight_g + discoloration_pct, data = d_std)

# Proportion of the between-group separation captured by each discriminant
# function (LD1, LD2...)
round(lda_fit$svd^2 / sum(lda_fit$svd^2), 2)

# Standardized coefficients: larger absolute value = more important
round(lda_fit$scaling[, 1:2], 2)

# How well do the five variables identify a plant's group? Leave-one-out
# cross-validation: each plant is classified by a model fitted without it.
lda_cv <- lda(group ~ height_41dai_cm + height_final_cm + total_weight_g +
                root_weight_g + discoloration_pct, data = d_std, CV = TRUE)
confusion <- table(observed = d$group, predicted = lda_cv$class)
confusion
mean(lda_cv$class == d$group)   # overall proportion correctly classified
# Chance level with 8 groups is about 1/8 = 0.125

# Plants on the first two discriminant functions
lda_scores <- predict(lda_fit)$x
plot(lda_scores[, 1], lda_scores[, 2], col = cols[d$group], pch = 16,
     xlab = "LD1", ylab = "LD2", main = "LDA: separation of the 8 groups")
legend("bottomleft", legend = levels(d$group), col = cols, pch = 16, cex = 0.7)


#### 5. Conclusion (fill in after running) ####
# Correlations (all plants): ...
# Correlations (inoculated only): ...
# PCA: PC1 explains ...%, PC2 ...%; PC1 is mostly ...; PC2 is mostly ...
# LDA: LD1 explains ...% of the separation; most important variables: ...
# Cross-validated accuracy: ... (chance = 0.125); groups most often confused: ...
# Conclusion: ...
