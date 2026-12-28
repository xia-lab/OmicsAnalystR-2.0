#!/usr/bin/env Rscript
# Self-check for the Integration Explorer's PCA view (util_layered.R .layers.pca): a layer whose features are the other's turned and
# mirrored keeps its own PC1 and PC2 (no turn), signs matched to the consensus, a sample missing from one layer still placed on the
# others, a gap filled, a 3-column layer kept, one layer alone its own consensus, and too few shared samples refused.
#   Rscript tools/test_layer_pca.R      (from rscripts/OmicsAnalystR)
source("R/util_consensus_pca.R")
l <- readLines("R/util_layered.R"); i <- which(startsWith(l, ".layers.pca <- ")); j <- i - 1 + which(l[i:length(l)] == "}")[1]
eval(parse(text = l[i:j]))   # the function alone: the file's others need the app's session
set.seed(3)
n <- 40; smp <- paste0("s", seq_len(n))
Z <- cbind(rep(c(-2, 2), each = n / 2) + rnorm(n, sd = 0.4), seq(-1.5, 1.5, length.out = n) + rnorm(n, sd = 0.3))   # groups, a gradient
lay <- function(Z, k, pre) { x <- Z %*% matrix(rnorm(2 * k), 2, k) + matrix(rnorm(n * k, sd = 0.3), n, k); dimnames(x) <- list(smp, paste0(pre, seq_len(k))); x }
a <- 70 * pi / 180; turn <- matrix(c(cos(a), sin(a), -sin(a), cos(a)), 2) %*% diag(c(1, -1))   # turned 70 degrees and mirrored
A <- lay(Z, 100, "a"); B <- lay(Z %*% turn, 80, "b"); C <- lay(Z, 3, "c")
A[5, 7] <- NA   # a gap

res <- .layers.pca(list(A = A, B = B, C = C))
stopifnot(!is.null(res), nrow(res$consensus) == n)
sa <- res$layers$A$s; sb <- res$layers$B$s
for (k in 1:2) stopifnot(cor(sa[smp, k], sb[smp, k]) > 0.9, cor(sb[smp, k], res$consensus[smp, k]) > 0.9)
stopifnot(all(sapply(res$layers, `[[`, "r") > 0.9), all(res$layers$A$pct > 0), ncol(res$layers$C$s) == 2)
# the consensus is one PCA of the layers side by side, each weighted equally: its PC1 and PC2 shares, below 100 together
stopifnot(length(res$pct) == 2, res$pct[1] >= res$pct[2], res$pct[2] > 0, sum(res$pct) < 100)
# the axes stay each layer's own components (signs only): B's PCs, centred, up to sign
pb <- prcomp(B, rank. = 2)$x
for (k in 1:2) stopifnot(abs(cor(sb[smp, k], pb[smp, k])) > 0.9999, abs(sd(sb[smp, k]) - sd(pb[smp, k])) < 1e-8)

# B lacks 5 samples: the consensus on the 35 shared, A's 40 still placed and still lined up with B's
res2 <- .layers.pca(list(A = A, B = B[-(1:5), ]))
stopifnot(nrow(res2$consensus) == 35, nrow(res2$layers$A$s) == 40, nrow(res2$layers$B$s) == 35,
          cor(res2$layers$A$s[smp[-(1:5)], 1], res2$layers$B$s[smp[-(1:5)], 1]) > 0.9)

stopifnot(res$layers$A$r <= 1, .layers.pca(list(A = A))$layers$A$r > 0.999)   # one layer: its own consensus
stopifnot(identical(names(.layers.pca(list(A = A[1:2, ], B = B))$layers), "B"), is.null(.layers.pca(list(A = A[1:20, ], B = B[21:40, ]))))   # a layer of 2 samples left out; none shared: refused
cat("ok: r =", paste(names(res$layers), sapply(res$layers, `[[`, "r"), collapse = ", "), "\n")
# the consensus of A alone (C left out): A's own components, unturned
res3 <- .layers.pca(list(A = A, C = C), inC = "A")
stopifnot(abs(cor(res3$layers$A$s[, 1], prcomp(replace(A, is.na(A), mean(A[, 7], na.rm = TRUE)))$x[, 1])) > 0.999, res3$layers$A$r > 0.999)
cat("ok: a layer left out of the consensus\n")
