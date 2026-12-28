# Self-check of .group.levels (correlation_utils.R): the order of the differential network's groups (its panels and 3D
# layers). Numbered groups follow their numbers; an order set in the metadata editor (factor levels) is kept.
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_group_levels.R
source("R/correlation_utils.R")
f <- .group.levels
stopifnot(identical(f(factor(c("Month_12", "Baseline", "Month_4", "Month_6", "Month_4"))), c("Baseline", "Month_4", "Month_6", "Month_12")),
          identical(f(c("Day 10", "Day 2", "Day 1")), c("Day 1", "Day 2", "Day 10")),
          identical(f(c("T1.5", "T1", "T10")), c("T1", "T1.5", "T10")),
          identical(f(c("Standard_formula", "Breast_milk", "MFGM_formula")), c("Breast_milk", "MFGM_formula", "Standard_formula")),
          identical(f(factor(c("b", "a"), levels = c("b", "a"))), c("b", "a")))   # set by the user: kept
cat("test_group_levels: OK\n")
