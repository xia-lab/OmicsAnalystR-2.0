#!/usr/bin/env Rscript
# Self-check for Harmonization's transcriptomics normalization menu (R/util_harmonize_norm.R): count tables offer
# ExpressAnalyst's methods (TMM, RLE, upper quartile, plain log2-CPM) besides VST and log2, other expression values VSN
# too; each gives finite log2 values, and RLE says so when it finds no scaling factor.
#   Rscript tools/test_rna_norm_methods.R      (from rscripts/OmicsAnalystR)
suppressMessages(source("R/util_harmonize_norm.R"))
ok <- function(cond, what){ if(!isTRUE(cond)) stop("FAILED: ", what, call. = FALSE); cat("ok  ", what, "\n") }

set.seed(1)
cnt <- matrix(rnbinom(6000, mu = 50, size = 3), 1000, 6, dimnames = list(paste0("g", 1:1000), paste0("s", 1:6)))
cnt[, 2] <- cnt[, 1] * 2   # sample 2: sample 1 sequenced twice as deep
ch <- .norm.choices(cnt, "rna_b")
ok(identical(ch, c("logcpm", "rle", "uq", "cpm", "vst", "log")), "counts: TMM, RLE, upper quartile, log2-CPM, VST, log2")
ok(all(ch %in% names(.norm.menu)) && all(ch %in% names(.norm.labs)), "every count method has a menu name and a label")
for(tg in c("logcpm", "rle", "uq", "cpm")){
  out <- .OmicsApplyNorm(cnt, tg, impute = "none")
  ok(identical(dim(out), dim(cnt)) && all(is.finite(out)) && identical(dimnames(out), dimnames(cnt)), paste(tg, "gives finite values, same shape"))
  ok(max(abs(out[, 1] - out[, 2])) < 0.05, paste(tg, "removes a sample's sequencing depth"))
}
ok(max(abs(.OmicsApplyNorm(cnt, "rle", "none") - .OmicsApplyNorm(cnt, "logcpm", "none"))) > 1e-6, "RLE and TMM differ")

z <- cnt; z[cbind(1:1000, rep(1:6, length.out = 1000))] <- 0   # every gene zero in one sample
msg <- tryCatch({ .OmicsApplyNorm(z, "rle", "none"); "" }, error = conditionMessage)
ok(grepl("no scaling factor", msg) && grepl("TMM", msg), "RLE with a zero in every gene: says so and points to TMM")

arr <- 2^matrix(rnorm(6000, 8, 2), 1000, 6)   # array-like intensities
ok(identical(.norm.choices(arr, "rna_b"), c("log", "log_quantile_qrilc", "vsn")), "non-count expression: log2, log2 quantile, VSN")
ok(all(is.finite(.OmicsApplyNorm(arr, "vsn"))), "VSN gives finite values")
cat("all passed\n")
