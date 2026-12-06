#### 06_mortality.R ####
# Question: does inoculation increase mortality in each variety?
# Input:    data/clean/Foa4_gh_clean.csv (made by 01_clean_data.R)
# Only base R is used.

#### Decisions, made BEFORE looking at the results ####
#   Plants:   all plants with a known status (dead = final height AND total
#             weight both 0, see 01_clean_data.R; plants with a missing value
#             are left out).
#   Test:     Fisher's exact test, control vs inoculated, within each variety.
#             Fisher's test suits small counts (many groups have 0-6 deaths),
#             where the chi-square test is unreliable.
#   Multiple comparisons: 4 tests (one per variety), Holm correction.
#   Alpha:    0.05.

#### 1. Data ####
dat <- read.csv("data/clean/Foa4_gh_clean.csv")
dat$variety <- factor(dat$variety, levels = c("C26", "C42", "Curly", "Italian"))
d <- subset(dat, !is.na(dead))

# Dead plants and plants with a known status, per group
table(d$variety, d$treatment, d$dead)

# Proportion dead per group
round(tapply(d$dead, list(d$variety, d$treatment), mean), 2)


#### 2. Fisher's exact test within each variety ####
# H0: the proportion of dead plants is the same in control and inoculated plants.
# fisher.test() works on a 2 x 2 table: treatment x dead (TRUE/FALSE).
p_raw <- sapply(levels(d$variety), function(v) {
  s <- d[d$variety == v, ]
  fisher.test(table(s$treatment, s$dead))$p.value
})

# Holm correction for the 4 tests
data.frame(variety = names(p_raw),
           p_raw   = signif(p_raw, 2),
           p_holm  = signif(p.adjust(p_raw, method = "holm"), 2),
           row.names = NULL)


#### 3. Conclusion ####
# Dead plants (inoculated vs control): C26 5 vs 0, C42 6 vs 0, Curly 13 vs 3,
#   Italian 4 vs 0 (plants with a known status: 24-26 per group).
# Fisher's exact test, Holm-adjusted: Curly p = 0.008, C42 p = 0.025,
#   C26 p = 0.045, Italian p = 0.050 (just above alpha).
# Conclusion: inoculation increased mortality in every variety; the increase is
#   significant in Curly, C42 and C26 and borderline in Italian parsley, where
#   only 4 of 24 inoculated plants died. Curly lost the most plants (54%), and
#   also 3 of its 26 controls died.

