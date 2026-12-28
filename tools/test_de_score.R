#!/usr/bin/env Rscript
# Self-check for the Integration Explorer's Differential analysis feature sets (R/util_layered.R .de.score): the comparison
# as each sample's score, the score .fa.enrich.factor's sample-shuffle test correlates the features with.
#   Rscript tools/test_de_score.R      (from rscripts/OmicsAnalystR)
source("R/util_layered.R")
ok <- function(cond, what){ if(!isTRUE(cond)) stop("FAILED: ", what, call. = FALSE); cat("ok  ", what, "\n") }

v <- c("COVID", "Control", "COVID", NA, "Control")
ok(identical(.de.score(v, "COVID vs Control"), c(1, 0, 1, NA, 0)), "two groups: B 1, A 0, missing NA")
ok(identical(.de.score(c("b", "a", "b")), c(1, 0, 1)), "no contrast named: the second level 1")
g <- c("Neural", "Classical", "Mesenchymal", "Classical")
ok(identical(.de.score(g, c("Mesenchymal vs Classical", "Neural vs Classical"), "Neural vs Classical"), c(1, 0, NA, 0)),
   "several groups: the contrast picked, the others left out")
ok(identical(.de.score(g, c("Mesenchymal vs Classical", "Neural vs Classical")), c(NA, 0, 1, 0)), "several groups: the first contrast by default")
ok(identical(.de.score(c("Type 1", "Type 2"), "Type.2 vs Type.1"), c(0, 1)), "group names as limma writes them (make.names)")
ok(identical(.de.score(c(2.5, 1, NA)), c(2.5, 1, NA)), "a number column as it is")
ok(all(is.na(.de.score(c("a", "b", "c")))), "three groups, no contrast: none")
cat("all passed\n")
