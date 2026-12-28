# Overview PERMANOVA with several samples per individual (.var.permanova with person, .var.perm.p): a column constant within
# individuals and unrelated to the data must reach p < 0.05 in about 5% of runs (free permutations: far more), also after a
# covariate; a column that varies within individuals stays near 5%; real effects are still found; R2 and F are adonis2's.
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_var_permanova.R
source("R/util_variation.R"); source("R/util_study_design.R")
set.seed(1)
sim <- function(effect = 0, n.id = 30, per = c(1, 2, 3, 4), p = 20){
  k <- rep(per, length.out = n.id)                                              # unequal samples per individual
  id <- rep(sprintf("P%02d", seq_len(n.id)), k)
  grp <- rep(sample(rep(c("A", "B"), length.out = n.id)), k)                    # between-individual column (like diet)
  time <- unlist(lapply(k, function(j) paste0("T", seq_len(j))))               # within-individual column (like age)
  x <- matrix(rnorm(n.id * p), n.id)[match(id, unique(id)), ] + matrix(rnorm(length(id) * p, sd = 0.5), length(id))
  x[grp == "B", 1:3] <- x[grp == "B", 1:3] + effect
  smpl <- paste0(id, "_", time)
  rownames(x) <- smpl
  list(d = dist(x), meta = data.frame(grp = grp, time = time, row.names = smpl), smpl = smpl, id = id)
}
run <- function(s, f, covs = character(0), person = s$id, perm = 199) .var.permanova(s$d, s$meta, s$smpl, f, "group", covs, perm, person)
null <- replicate(200, { s <- sim()
  c(free = run(s, "grp", person = NULL)$p, between = run(s, "grp")$p, adj = run(s, "grp", "time")$p, within = run(s, "time")$p) })
rate <- rowMeans(null < 0.05)
print(round(rate, 3))
stopifnot(rate["free"] > 0.15,                                           # samples counted as independent: inflated
          rate["between"] < 0.09, rate["adj"] < 0.09, rate["within"] < 0.09)
s <- sim(effect = 1.5)
r <- run(s, "grp"); r0 <- run(s, "grp", person = NULL)
stopifnot(r$p < 0.01, r$shuffle == "individuals", run(s, "time")$shuffle == "within",
          r$r2 == r0$r2, r$f == r0$f)                                     # R2 and F unchanged; only the p differs
# the F the permutations use is adonis2's, also after a covariate
m <- s$meta; m$grp <- factor(m$grp); m$time <- factor(m$time)
fit <- vegan::adonis2(s$d ~ time + grp, data = m, permutations = 0, by = "terms")
stopifnot(isTRUE(all.equal(.var.perm.p(as.matrix(s$d), m, "grp", s$id, 9)$f, fit$F[2])))
# the individual's column: Subject when infants repeat; none with one sample per infant, where a 3-group column with a nested
# column and columns of one value (one age) had been taken for it, and its groups were then shuffled as whole "individuals"
s1 <- data.frame(Diet = rep(c("BM", "F1", "F2"), each = 20), Feeding = rep(c("BM", "F", "F"), each = 20), Timepoint = "Baseline",
                 Subject = sprintf("S%02d", 1:60), Sex = rep(c("F", "M"), 30))
stopifnot(is.null(.study.design.facts(s1)$person))
s4 <- s1[rep(1:60, each = 3), ]; s4$Timepoint <- rep(c("T1", "T2", "T3"), 60)
stopifnot(identical(.study.design.facts(s4)$person, "Subject"))
cat("ok\n")
