#!/usr/bin/env Rscript
# Regression test for .OmicsLayerState (Auto normalization): 47 tables of known state built from the
# example data (raw files; their log2; their proportions; normalized files; their 2^x). A raw table must
# be called "raw"; a normalized one "normalized" or "uncertain" (left as is) - never "raw", which would
# log it a second time.
#   Rscript tools/test_layer_state.R      (from rscripts/OmicsAnalystR)
here <- normalizePath(".")
source(file.path(here, "R", "util_harmonize_norm.R"))
D <- file.path(here, "..", "..", "data", "test")
rd <- function(f){ x <- read.csv(file.path(D, f), check.names = FALSE); m <- suppressWarnings(as.matrix(sapply(x[-1], as.numeric)))
  m[, colSums(is.na(m)) < nrow(m), drop = FALSE] }
cases <- list()
add <- function(nm, m, truth) cases[[length(cases) + 1]] <<- data.frame(table = nm, truth = truth, call = .OmicsLayerState(m))
for (f in c("ik_rna.csv", "ik_mirna.csv", "preg_prot.csv", "preg_met.csv", "CRC_MIC.csv", "test_met.csv", "test_mic.csv")) {
  m <- rd(f); add(f, m, "raw"); add(paste0("log2(", f, ")"), log2(pmax(m, 0) + 1), "normalized")
  p <- pmax(m, 0); add(paste0("proportions(", f, ")"), sweep(p, 2, colSums(p, na.rm = TRUE), "/"), "raw")
}
for (f in c("covid_rna.csv", "covid_prot.csv", "covid_met.csv", "brca_mrna.csv", "brca_mirna.csv", "tcga_mirna.csv",
            "ipop_prot_normalized.csv", "ipop_met_normalized.csv", "ipop_rnaseq_normalized.csv", "hi1st_proc_prot.csv",
            "hi1st_proc_rnaseq.csv", "CRC_MET.csv", "ik_met.csv")) {
  m <- rd(f); add(f, m, "normalized"); if (max(m, na.rm = TRUE) < 40) add(paste0("2^(", f, ")"), 2^m, "raw")
}
for (k in c(10, 18)) {   # small targeted panels (e.g. 18 NMR concentrations)
  m <- rd("test_met.csv"); m <- m[rowSums(!is.na(m)) > 0, ][seq_len(k), ]
  add(sprintf("test_met.csv, %d features", k), m, "raw"); add(sprintf("log2(test_met.csv, %d features)", k), log2(pmax(m, 0) + 1), "normalized")
}
d <- do.call(rbind, cases)
d$ok <- ifelse(d$truth == "raw", d$call == "raw", d$call %in% c("normalized", "uncertain"))
print(d, row.names = FALSE)
cat(sprintf("\n%d of %d correct; %d left as is with a warning (uncertain)\n", sum(d$ok), nrow(d), sum(d$call == "uncertain")))
stopifnot(all(d$ok))
