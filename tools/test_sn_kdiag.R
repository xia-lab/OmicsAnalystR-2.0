#!/usr/bin/env Rscript
# Self-check for the explorer's "Choosing K" table (util_samplenet.R .sn.kdiag): on a fused network of three clear blocks the
# rule (eigengap; NEMO: gap x K) picks 3, the silhouette is highest at 3, the smallest cluster at 3 is a block, and the ARI with
# the true groups is 1 at 3; with only some samples in every layer (NEMO), the clusters are the whole network's.
#   Rscript tools/test_sn_kdiag.R      (from rscripts/OmicsAnalystR)
grab <- function(f, nm){ l <- readLines(f); i <- which(startsWith(l, paste0(nm, " <- "))); j <- i - 1 + which(l[i:length(l)] == "}")[1]; eval(parse(text = l[i:j]), globalenv()) }
grab("R/util_samplenet.R", ".sn.kdiag"); grab("R/util_samplenet.R", ".sn.simsil"); grab("R/clustering_utils.R", "estimateClusters"); grab("R/util_cluster_eval.R", ".ce.ari")
for(nm in c(".discretisation", ".discretisationEigenVectorData")) for(f in Sys.glob("R/*.R")) if(any(startsWith(readLines(f), paste0(nm, " <- ")))) grab(f, nm)
set.seed(4)
g <- rep(c("a", "b", "c"), c(14, 12, 10)); n <- length(g)
W <- outer(g, g, function(x, y) ifelse(x == y, 0.8, 0.05)) + matrix(runif(n * n, 0, 0.05), n); W <- (W + t(W)) / 2; diag(W) <- 0
meta <- data.frame(Group = g, row.names = paste0("s", 1:n)); types <- c(Group = "disc")
d <- .sn.kdiag(W, 1:n, "snf", meta, types)
i3 <- which(d$k == 3)
stopifnot(d$auto == 3, which.max(d$sil) == i3, d$small[i3] == 10, d$ari$Group[i3] == 1, .sn.kdiag(W, 1:n, "nemo", meta, types)$auto == 3)
ish <- c(1:3, 15:16, 27)   # the samples in every layer: too few to cluster alone
p <- .sn.kdiag(W, ish, "nemo", meta[ish, , drop = FALSE], types)
stopifnot(p$auto == 3, p$small[i3] == 10, p$ari$Group[i3] == 1)
cat("ok: K", paste(d$k, collapse = ","), "| silhouette", paste(d$sil, collapse = ","), "| auto", d$auto, "\n")
