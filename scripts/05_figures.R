#### 05_figures.R ####
# Saves the key figures of our analysis (scripts 01-04) as PNG files, so they
# can be checked and shared. Each figure is made from the clean data, so this
# script can run on its own.
#   Input:  data/clean/Foa4_gh_clean.csv (made by 01_clean_data.R)
#   Output: results/figures/fig1 ... fig7 (.png)
# Packages: base R + MASS (installed with R).
library(MASS)   # lda()

dat <- read.csv("data/clean/Foa4_gh_clean.csv")
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

# Group label and fixed order, used in every figure
dat$group <- factor(paste(dat$variety, dat$treatment),
                    levels = c("C26 Control", "C26 Inoculated",
                               "C42 Control", "C42 Inoculated",
                               "Curly Control", "Curly Inoculated",
                               "Italian Control", "Italian Inoculated"))
# One colour per variety: light = control, dark = inoculated
cols <- c("lightblue", "steelblue", "lightgreen", "darkgreen",
          "burlywood2", "darkorange", "thistle", "purple")
short <- c("C26\nCtrl", "C26\nInoc", "C42\nCtrl", "C42\nInoc",
           "Curly\nCtrl", "Curly\nInoc", "Ital.\nCtrl", "Ital.\nInoc")

vars <- c("height_41dai_cm", "height_final_cm", "total_weight_g",
          "root_weight_g", "discoloration_pct")
labels <- c("Height 41 dai (cm)", "Final height (cm)", "Total weight (g)",
            "Root weight (g)", "Discoloration (%)")


#### Fig 1. All responses by group (data overview, from 01) ####
# Every plant shown as a point on top of the boxplot.
png("results/figures/fig1_responses_by_group.png", width = 2400, height = 1500, res = 200)
par(mfrow = c(2, 3), mar = c(4, 4, 2, 1))
for (i in seq_along(vars)) {
  boxplot(dat[[vars[i]]] ~ dat$group, col = cols, names = short, las = 1,
          xlab = "", ylab = labels[i], main = labels[i], outline = FALSE,
          cex.axis = 0.75)
  stripchart(dat[[vars[i]]] ~ dat$group, vertical = TRUE, method = "jitter",
             add = TRUE, pch = 16, cex = 0.5, col = "grey30")
}
dev.off()


#### Fig 2. Dead plants and missing values per group (data quality, from 01) ####
# dead = final height and weight both 0 (see 01_clean_data.R)
dead    <- tapply(dat$dead %in% TRUE, dat$group, sum)
missing <- sapply(vars, function(v) tapply(is.na(dat[[v]]), dat$group, sum))

png("results/figures/fig2_dead_and_missing.png", width = 2400, height = 1000, res = 200)
par(mfrow = c(1, 2), mar = c(5, 4, 2, 1))
bp <- barplot(dead, col = cols, names.arg = short, las = 1, cex.names = 0.7,
              ylim = c(0, 26), ylab = "Plants (of 26)", main = "Dead plants per group")
text(bp, dead, dead, pos = 3, cex = 0.8)
barplot(t(missing), beside = TRUE, names.arg = short, las = 1, cex.names = 0.7,
        col = gray.colors(5), ylim = c(0, 9), ylab = "Plants",
        main = "Missing values per group")
legend("topleft", legend = labels, fill = gray.colors(5), cex = 0.6, bty = "n")
dev.off()


#### Fig 3. t-test, celery cultivars (from 02) ####
celery <- subset(dat, crop == "Celery" & treatment == "Inoculated" & !is.na(discoloration_pct))
celery$variety <- factor(celery$variety)
res02 <- residuals(lm(discoloration_pct ~ variety, data = celery))

png("results/figures/fig3_ttest_celery.png", width = 2000, height = 1000, res = 200)
par(mfrow = c(1, 2), mar = c(5, 4, 2, 1))
boxplot(discoloration_pct ~ variety, data = celery, col = c("steelblue", "darkgreen"),
        ylim = c(0, 100), xlab = "Cultivar", ylab = "Discoloration (%)",
        main = "Inoculated celery (02)", outline = FALSE)
stripchart(discoloration_pct ~ variety, data = celery, vertical = TRUE,
           method = "jitter", add = TRUE, pch = 16, cex = 0.6, col = "grey30")
qqnorm(res02, main = "Q-Q plot of residuals (02)", pch = 16, cex = 0.6)
qqline(res02)
dev.off()


#### Fig 4. ANOVA, celery vs Curly vs Italian (from 03) ####
inoc <- subset(dat, treatment == "Inoculated" & !is.na(discoloration_pct))
inoc$crop_group <- factor(ifelse(inoc$crop == "Celery", "Celery", inoc$variety),
                          levels = c("Celery", "Curly", "Italian"))
model03 <- aov(discoloration_pct ~ crop_group, data = inoc)
res03 <- residuals(model03)

png("results/figures/fig4_anova_crops.png", width = 2700, height = 900, res = 200)
par(mfrow = c(1, 3), mar = c(4, 4, 2, 1))
boxplot(discoloration_pct ~ crop_group, data = inoc,
        col = c("steelblue", "darkorange", "purple"), ylim = c(0, 100),
        xlab = "", ylab = "Discoloration (%)", main = "Inoculated plants (03)",
        outline = FALSE)
stripchart(discoloration_pct ~ crop_group, data = inoc, vertical = TRUE,
           method = "jitter", add = TRUE, pch = 16, cex = 0.6, col = "grey30")
qqnorm(res03, main = "Q-Q plot of residuals (03)", pch = 16, cex = 0.6)
qqline(res03)
# Similar vertical spread in each column = similar variances
plot(jitter(fitted(model03), amount = 1), res03, pch = 16, cex = 0.6,
     xlab = "Fitted value (group mean)", ylab = "Residual",
     main = "Residuals vs fitted (03)")
abline(h = 0, lty = 2)
dev.off()


#### Fig 5. Correlations (from 04) ####
d <- dat[complete.cases(dat[, vars]), ]
cor_all  <- cor(d[, vars], method = "spearman")
cor_inoc <- cor(d[d$treatment == "Inoculated", vars], method = "spearman")

# Draws a correlation matrix as coloured squares with the value written in
draw_cor <- function(m, title) {
  k <- ncol(m)
  pal <- colorRampPalette(c("firebrick", "white", "steelblue"))(21)
  image(1:k, 1:k, m[, k:1], zlim = c(-1, 1), col = pal, axes = FALSE,
        xlab = "", ylab = "", main = title)
  axis(1, at = 1:k, labels = c("H41", "Hfin", "TotW", "RootW", "Disc"), cex.axis = 0.8)
  axis(2, at = 1:k, labels = rev(c("H41", "Hfin", "TotW", "RootW", "Disc")), las = 1, cex.axis = 0.8)
  text(rep(1:k, k), rep(k:1, each = k), sprintf("%.2f", m), cex = 0.8)
}
png("results/figures/fig5_correlations.png", width = 2000, height = 1000, res = 200)
par(mfrow = c(1, 2), mar = c(3, 4, 3, 1))
draw_cor(cor_all, "Spearman, all plants (04)")
draw_cor(cor_inoc, "Spearman, inoculated only (04)")
dev.off()


#### Fig 6. PCA (from 04) ####
pca <- prcomp(d[, vars], scale. = TRUE)
pct <- round(100 * pca$sdev^2 / sum(pca$sdev^2))

png("results/figures/fig6_pca.png", width = 3000, height = 1000, res = 200)
par(mfrow = c(1, 3), mar = c(5, 4, 2, 1))
barplot(pct, names.arg = paste0("PC", 1:5), ylim = c(0, 100),
        ylab = "Variance explained (%)", main = "Variance per component (04)")
plot(pca$x[, 1], pca$x[, 2], col = cols[d$group], pch = 16, cex = 0.8,
     xlab = paste0("PC1 (", pct[1], "%)"), ylab = paste0("PC2 (", pct[2], "%)"),
     main = "PCA scores (04)")
legend("bottomleft", legend = levels(d$group), col = cols, pch = 16, cex = 0.6, bty = "n")
# Loadings: weight of each variable in PC1 and PC2. Long bar = important.
barplot(t(pca$rotation[, 1:2]), beside = TRUE, names.arg = c("H41", "Hfin", "TotW", "RootW", "Disc"),
        col = c("grey40", "grey80"), ylim = c(-1, 1), ylab = "Loading",
        main = "Variable weights (loadings) (04)")
abline(h = 0)
legend("topleft", legend = c("PC1", "PC2"), fill = c("grey40", "grey80"), bty = "n", cex = 0.8)
dev.off()


#### Fig 7. LDA (from 04) ####
d_std <- d
d_std[, vars] <- scale(d[, vars])
form <- group ~ height_41dai_cm + height_final_cm + total_weight_g +
  root_weight_g + discoloration_pct
lda_fit <- lda(form, data = d_std)
lda_cv  <- lda(form, data = d_std, CV = TRUE)
scores  <- predict(lda_fit)$x
# Proportion of plants of each group classified correctly (cross-validated)
correct <- tapply(lda_cv$class == d$group, d$group, mean)

png("results/figures/fig7_lda.png", width = 2400, height = 1100, res = 200)
par(mfrow = c(1, 2), mar = c(5, 4, 2, 1))
plot(scores[, 1], scores[, 2], col = cols[d$group], pch = 16, cex = 0.8,
     xlab = "LD1", ylab = "LD2", main = "LDA scores (04)")
legend("bottomleft", legend = levels(d$group), col = cols, pch = 16, cex = 0.6, bty = "n")
bp <- barplot(100 * correct, col = cols, names.arg = short, las = 1, cex.names = 0.7,
              ylim = c(0, 100), ylab = "Correctly classified (%)",
              main = "LDA cross-validated accuracy (04)")
abline(h = 100 / 8, lty = 2)   # chance level with 8 groups
text(bp, 100 * correct, round(100 * correct), pos = 3, cex = 0.8)
dev.off()

# List the saved files
list.files("results/figures")
