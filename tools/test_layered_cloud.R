#!/usr/bin/env Rscript
# Self-check for the Integration Explorer's point cloud (util_layered.R .layered.cloud): every feature not sent in full, its r
# with each factor score as cor() gives it, its loadings and its test's p and FDR by feature, and none for a clinical layer.
#   Rscript tools/test_layered_cloud.R      (from rscripts/OmicsAnalystR)
l <- readLines("R/util_layered.R"); i <- which(startsWith(l, ".layered.cloud <- ")); j <- i - 1 + which(l[i:length(l)] == "}")[1]
eval(parse(text = l[i:j]))   # the function alone; its helpers stubbed below
.is.clin <- function(type) grepl("^clin[0-9]*$", type)
.layered.vals <- function(ds, ids, samples) ds$X[ids, samples, drop = FALSE]
set.seed(5)
n <- 30; smp <- paste0("s", 1:n); ids <- paste0("g", 1:12)
X <- matrix(rnorm(12 * n), 12, n, dimnames = list(ids, smp)); S <- cbind(F1 = rnorm(n), F2 = rnorm(n)); rownames(S) <- smp
L <- matrix(rnorm(24), 12, 2)
sub <- data.frame(ids = ids, label = paste0("Gene ", 1:12))
de <- list(res = data.frame(P.Value = seq(0.001, 0.9, length.out = 12), adj.P.Val = seq(0.01, 0.95, length.out = 12), logFC = rnorm(12), row.names = ids), hasFC = TRUE, fc = NULL)
cl <- .layered.cloud(list(type = "rna_b", X = X), sub, L, keep = c(1, 2, 3), samples = smp, scores = S, de = de)
stopifnot(identical(as.character(cl$id), ids[4:12]), length(cl$r) == 2, length(cl$loading) == 2)
stopifnot(isTRUE(all.equal(unclass(cl$r[[1]]), signif(unname(cor(t(X[4:12, ]), S[, 1])[, 1]), 3))), isTRUE(all.equal(unclass(cl$loading[[2]]), signif(L[4:12, 2], 3))))
stopifnot(isTRUE(all.equal(unclass(cl$fdr), signif(de$res$adj.P.Val[4:12], 3))), is.null(cl$fc), length(cl$logFC) == 9)
stopifnot(is.null(.layered.cloud(list(type = "clin", X = X), sub, L, 1, smp, S, de)), is.null(.layered.cloud(list(type = "prot", X = X), sub, L, 1:12, smp, S, de)))
cat("ok: cloud of", length(cl$id), "features\n")
