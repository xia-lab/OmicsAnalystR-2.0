# Metadata-metadata heatmap on the Harmonization page (.meta.assoc): Spearman for two numeric columns, the correlation
# ratio for groups vs numbers (equals |r| with two groups), Cramer's V for two group columns, NA for a constant column.
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_meta_assoc.R
source("R/metadata_utils.R")
set.seed(1); n <- 60
g3 <- rep(c("a", "b", "c"), each = 20); x <- rnorm(n) + (g3 == "c") * 2
m <- data.frame(Age = x, Dose = -x^3, Grp = g3, Grp2 = c(b = "y", a = "x", c = "z")[g3], Sex = rep(c("F", "M"), 30),
                Site = "one", BMI = c(NA, "NA", rnorm(n - 2)))
types <- c(Age = "cont", Dose = "cont", Grp = "disc", Grp2 = "disc", Sex = "disc", Site = "disc", BMI = "cont")
a <- .meta.assoc(m, types)
print(round(a, 2))
stopifnot(isSymmetric(a), a["Age", "Dose"] == -1,                                    # monotone, decreasing
          abs(a["Grp", "Grp2"] - 1) < 1e-12,                                           # same groups, other labels
          abs(a["Sex", "Age"] - abs(cor(x, m$Sex == "M"))) < 1e-12,                    # two groups: |r|
          abs(a["Grp", "Age"]^2 - summary(lm(x ~ g3))$r.squared) < 1e-12,              # eta^2 = ANOVA R2
          all(is.na(a["Site", -6])), !is.na(a["BMI", "Age"]))                          # constant column; NAs dropped
# adjust (the Harmonization list's closely related columns): numbers vs numbers unchanged; a random 20-group column against
# a number in 40 samples is related by chance alone without it (eta about sqrt(19/39) = 0.7), not with it; real ones stay
set.seed(2); n2 <- 40; z <- rnorm(n2); site <- factor(rep(sprintf("s%02d", 1:20), 2)); sex <- rep(c("F", "M"), 20)
m2 <- data.frame(Z = z, Site = site, Site2 = sample(site), Sex = sex, Male = c(F = "no", M = "yes")[sex], Waist = z + rnorm(n2, sd = 0.2))
t2 <- c(Z = "cont", Site = "disc", Site2 = "disc", Sex = "disc", Male = "disc", Waist = "cont")
a0 <- .meta.assoc(m2, t2); a1 <- .meta.assoc(m2, t2, adjust = TRUE)
print(round(rbind(raw = c(a0["Site", "Z"], a0["Site", "Site2"], a0["Sex", "Male"], a0["Z", "Waist"]),
                  adj = c(a1["Site", "Z"], a1["Site", "Site2"], a1["Sex", "Male"], a1["Z", "Waist"])), 2))
stopifnot(a1["Z", "Waist"] == a0["Z", "Waist"], a1["Z", "Waist"] > 0.7,                 # Spearman as is
          a1["Site", "Z"] < 0.7, a1["Site", "Site2"] < 0.7, a1["Site", "Z"] < a0["Site", "Z"],
          a1["Sex", "Male"] > 0.95)                                                      # the same groups, renamed
cat("ok\n")
