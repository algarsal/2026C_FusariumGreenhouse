#### 02_ttest_celery.R ####
# Question: are the two celery cultivars (C26 and C42) equally susceptible
#           to Fusarium oxysporum f. sp. apii?
# Input:    data/clean/Foa4_gh_clean.csv (made by 01_clean_data.R)
# Only base R is used.

#### Decisions, made BEFORE looking at the results ####
# Writing these down first keeps the analysis unbiased: we cannot change the
# variable or the test after seeing which one gives a "better" p-value.
#   Plants:   inoculated celery plants only (C26 and C42).
#   Variable: vascular discoloration (%), a direct measure of disease.
#   Test:     Welch two-sample t-test (does not assume equal variances).
#   Checks:   normality of the residuals (Shapiro-Wilk + Q-Q plot) and
#             equality of variances (F test).
#   Alpha:    0.05.
response <- "discoloration_pct"   # to test another variable, change only this line
alpha    <- 0.05


#### 1. Data ####
dat <- read.csv("data/clean/Foa4_gh_clean.csv")

# Keep inoculated celery plants with a value for the response.
# subset() keeps the rows where the condition is TRUE.
celery <- subset(dat, crop == "Celery" & treatment == "Inoculated" & !is.na(dat[[response]]))

# Plants per cultivar, and a first look at the numbers per cultivar.
# tapply() applies a function (mean, sd...) to the response for each cultivar.
table(celery$variety)
tapply(celery[[response]], celery$variety, mean)
tapply(celery[[response]], celery$variety, sd)

# Always look at the data before testing.
boxplot(celery[[response]] ~ celery$variety,
        xlab = "Cultivar", ylab = response, main = "Inoculated celery")
stripchart(celery[[response]] ~ celery$variety, vertical = TRUE,
           method = "jitter", add = TRUE, pch = 16, col = "grey40")


#### 2. Assumptions ####
# A t-test assumes that, within each group, the values are roughly normal.
# We check this on the residuals: each value minus the mean of its own group.
# lm() fits the group means; residuals() returns the distances from them.
model <- lm(celery[[response]] ~ celery$variety)
res   <- residuals(model)

# Shapiro-Wilk test. H0: the residuals are normally distributed.
# p < 0.05 means they are not normal.
shapiro.test(res)

# Q-Q plot: points close to the line = roughly normal.
qqnorm(res, main = "Q-Q plot of the residuals")
qqline(res)

# F test for equal variances. H0: both cultivars have the same variance.
# The Welch t-test below does not need equal variances, so this is only
# reported, not used to choose the test.
var.test(celery[[response]] ~ celery$variety)


#### 3. t-test ####
# H0: the mean of C26 equals the mean of C42.
# t.test() uses Welch's version by default (var.equal = FALSE).
tt <- t.test(celery[[response]] ~ celery$variety)
tt

# If the residuals are clearly not normal, the Wilcoxon (Mann-Whitney) test
# compares the two cultivars without assuming normality. We report it too,
# so the conclusion does not depend on that assumption.
wilcox.test(celery[[response]] ~ celery$variety, exact = FALSE)


#### 4. Power ####
# A non-significant t-test does not prove the cultivars are equal: the
# experiment may be too small to detect a difference. power.t.test() answers:
# with this many plants and this much variation, what is the smallest
# difference we had an 80% chance of detecting?
# (Power calculated from the observed p-value, "observed power", is not used:
# it adds no information beyond the p-value itself.)
n_per_group <- min(table(celery$variety))
pooled_sd   <- sqrt(mean(tapply(celery[[response]], celery$variety, var)))
power.t.test(n = n_per_group, sd = pooled_sd, sig.level = alpha, power = 0.80)
# "delta" in the output is that smallest detectable difference, in the units
# of the response. A real difference smaller than delta could easily be missed.


#### 5. Conclusion ####
# Shapiro-Wilk p < 0.001  -> residuals not normal (many plants at 100%)
# Variances similar: F test p = 0.78
# Welch t-test: t = -0.10, df = 45.8, p = 0.92
#   mean C26 = 77.7%, mean C42 = 78.4%, difference 95% CI: -14.7 to 13.3 points
# Wilcoxon p = 1.00 (same conclusion without assuming normality)
# Smallest detectable difference (80% power): about 20 percentage points
# Conclusion: no evidence that the two celery cultivars differ in vascular
# discoloration. Normality is violated, but the t-test and the Wilcoxon test
# agree. A real difference smaller than about 20 points could have been missed.
