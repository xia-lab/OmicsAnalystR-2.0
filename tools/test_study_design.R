## Self-check of the study design detection (util_study_design.R): a batch column whose values look like time points (an
## acquisition day) is not taken for the time column; a visit column with the same values still is.
## Rscript tools/test_study_design.R (from OmicsAnalystR/)
source("R/util_study_design.R")
set.seed(1)
m <- data.frame(Group = rep(c("a", "b"), 20), Batch_urineNMR = sample(c("Day1", "Day2"), 40, TRUE), row.names = sprintf("S%02d", 1:40))
stopifnot(is.null(.study.design.facts(m)$time))
m$Visit <- rep(c("Day1", "Day2"), each = 20)
stopifnot(identical(.study.design.facts(m)$time, "Visit"))
cat("ok\n")
