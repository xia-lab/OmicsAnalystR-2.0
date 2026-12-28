# Factor/module metadata tests with several samples per individual (.fa.meta.assoc with person, .fa.lmm.p):
# a column constant within individuals and unrelated to the score must reach p < 0.05 in about 5% of runs, and a real
# effect must still be found. Without the individual, the samples count as independent and the error rate inflates.
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_meta_assoc_lmm.R
source("R/util_factor_atlas.R")
set.seed(1)
sim <- function(effect = 0, n.id = 60, per = 3){
  id <- rep(sprintf("P%02d", seq_len(n.id)), each = per)
  grp <- rep(sample(rep(c("A", "B"), length.out = n.id)), each = per)            # between-individual column (like diet)
  time <- rep(paste0("T", seq_len(per)), n.id)                                  # within-individual column (like age)
  s <- rep(rnorm(n.id, sd = 1), each = per) + rnorm(n.id * per, sd = 0.5) + effect * (grp == "B")
  meta <- data.frame(grp = grp, time = time, row.names = paste0(id, "_", time))
  scores <- matrix(s, ncol = 1, dimnames = list(rownames(meta), "F1"))
  types <- c(grp = "disc", time = "disc")
  list(free = .fa.meta.assoc(scores, meta, types), mixed = .fa.meta.assoc(scores, meta, types, person = id),
       adj = .fa.meta.assoc(scores, meta, types, covs = "time", person = id))
}
null <- replicate(200, { r <- sim(); c(free = r$free$p[r$free$meta == "grp"], mixed = r$mixed$p[r$mixed$meta == "grp"],
                                      adj = r$adj$p[r$adj$meta == "grp"]) })
rate <- rowMeans(null < 0.05)
print(round(rate, 3))
stopifnot(rate["free"] > 0.15,                       # samples counted as independent: inflated
          rate["mixed"] < 0.09, rate["adj"] < 0.09)  # individual as random intercept: near 5%, also with a covariate
r <- sim(effect = 1.5)
stopifnot(r$mixed$p[r$mixed$meta == "grp"] < 0.01,                       # a real between-individual effect is still found
          all.equal(r$mixed$r2, r$free$r2))                               # R2 is unchanged; only the p differs
cat("ok\n")
