#### 03_anova_crops.R ####
# Question: does susceptibility differ between celery, Curly parsley and
#           Italian parsley?
# Input:    data/clean/Foa4_gh_clean.csv (made by 01_clean_data.R)
# Only base R is used.

#### Decisions, made BEFORE looking at the results ####
#   Plants:   inoculated plants only.
#   Groups:   Celery (C26 and C42 together), Curly, Italian.
#             The two celery cultivars are pooled because 02_ttest_celery.R
#             found no difference between them (planned in the proposal:
#             "if celery has similar susceptibility").
#   Variable: vascular discoloration (%), as in 02_ttest_celery.R.
#   Test:     one-way ANOVA, then Tukey's post-hoc test to find which groups
#             differ.
#   Checks:   normality of the residuals (Shapiro-Wilk + Q-Q plot) and
#             equality of variances (Bartlett test). If they fail, we also
#             report Welch's ANOVA and the Kruskal-Wallis test.
#   Alpha:    0.05.
response <- "discoloration_pct"   # to test another variable, change only this line
alpha    <- 0.05


#### 1. Data ####
dat <- read.csv("data/clean/Foa4_gh_clean.csv")

# Keep inoculated plants with a value for the response.
inoc <- subset(dat, treatment == "Inoculated" & !is.na(dat[[response]]))

# Make the 3 groups: "Celery" for both celery cultivars, the variety name for
# parsley. ifelse(condition, value if TRUE, value if FALSE).
# factor() turns the text into categories and sets their order in tables
# and plots.
inoc$group <- ifelse(inoc$crop == "Celery", "Celery", inoc$variety)
inoc$group <- factor(inoc$group, levels = c("Celery", "Curly", "Italian"))

# Plants, means and standard deviations per group.
table(inoc$group)
tapply(inoc[[response]], inoc$group, mean)
tapply(inoc[[response]], inoc$group, sd)

# Look at the data before testing.
boxplot(inoc[[response]] ~ inoc$group,
        xlab = "Group", ylab = response, main = "Inoculated plants")
stripchart(inoc[[response]] ~ inoc$group, vertical = TRUE,
           method = "jitter", add = TRUE, pch = 16, col = "grey40")


#### 2. ANOVA ####
# H0: all three groups have the same mean.
# aov() fits the model; summary() gives the ANOVA table (F and p-value).
model <- aov(inoc[[response]] ~ group, data = inoc)
summary(model)


#### 3. Assumptions ####
# ANOVA assumes normal residuals and similar variances in all groups.
res <- residuals(model)

# Shapiro-Wilk. H0: the residuals are normal. p < 0.05 = not normal.
shapiro.test(res)
qqnorm(res, main = "Q-Q plot of the residuals")
qqline(res)

# Bartlett test. H0: all groups have the same variance. p < 0.05 = they differ.
bartlett.test(inoc[[response]] ~ inoc$group)

# Residuals vs fitted values: a similar vertical spread in each group means
# similar variances.
plot(fitted(model), res, xlab = "Fitted values (group means)", ylab = "Residuals")
abline(h = 0, lty = 2)


#### 4. Post-hoc test ####
# A significant ANOVA says that at least one group differs, not which one.
# TukeyHSD() compares every pair of groups and adjusts the p-values for
# making several comparisons (otherwise false positives become more likely).
# "diff" is the difference in means, "lwr"/"upr" its 95% confidence interval,
# "p adj" the adjusted p-value.
TukeyHSD(model)


#### 5. Robust alternatives (if the assumptions fail) ####
# Welch's ANOVA: like the ANOVA but does not assume equal variances.
oneway.test(inoc[[response]] ~ inoc$group)

# Kruskal-Wallis: compares the groups using ranks, without assuming normality.
kruskal.test(inoc[[response]] ~ inoc$group)

# Its post-hoc test: pairwise Wilcoxon tests, with Holm's correction for
# multiple comparisons.
pairwise.wilcox.test(inoc[[response]], inoc$group,
                     p.adjust.method = "holm", exact = FALSE)


#### 6. Conclusion ####
# ANOVA: F = 33.9, df = 2 and 92, p < 0.001
# Shapiro-Wilk p = 0.007 (not normal); Bartlett p < 0.001 (variances differ)
# Tukey: all pairs differ (Celery-Curly p = 0.015, others p < 0.001)
# Welch's ANOVA p < 0.001; Kruskal-Wallis p < 0.001
# Wilcoxon pairs (Holm): Celery-Curly p = 0.23, Celery-Italian p < 0.001,
#   Curly-Italian p = 0.021
# Both assumptions fail, so the robust tests are preferred.
# Conclusion: Italian parsley has much less discoloration than celery and
# Curly parsley (all tests agree). Celery vs Curly is not clear: Tukey finds a
# difference but the robust test does not, because Curly plants are split
# between dead (100%) and survivors with little discoloration (5-10%).

