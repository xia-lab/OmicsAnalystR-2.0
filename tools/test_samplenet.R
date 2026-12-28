#!/usr/bin/env Rscript
# Self-check for the Integration Explorer's SNF and NEMO sample networks (R/util_samplenet.R): each sample's k most similar
# become one link per pair with its better rank, and a fused link's supporting layers follow SNF's 10% rule on the share of
# each sample's similarity, a layer lacking a sample supporting none of its links.
#   Rscript tools/test_samplenet.R      (from rscripts/OmicsAnalystR)
source("R/util_samplenet.R")
ok <- function(cond, what){ if(!isTRUE(cond)) stop("FAILED: ", what, call. = FALSE); cat("ok  ", what, "\n") }

# 5 samples: 1-2 and 3-4 close, 5 apart
M <- matrix(0.1, 5, 5); M[1, 2] <- M[2, 1] <- 0.9; M[3, 4] <- M[4, 3] <- 0.8; M[1, 3] <- M[3, 1] <- 0.5; diag(M) <- 1
e <- .sn.knn(M, 2)
ok(all(e$from < e$to), "links as from < to")
ok(!anyDuplicated(paste(e$from, e$to)), "one link per pair")
r <- function(a, b) e$rank[e$from == a & e$to == b]
ok(r(1, 2) == 1 && r(3, 4) == 1, "a sample's most similar: rank 1")
ok(r(1, 3) == 2, "1-3: second for both ends, rank 2")
ok(!any(e$from == e$to), "no self links")
ok(r(1, 2) == 1 && e$rank2[e$from == 1 & e$to == 2] == 1, "1-2: each the other's most similar, so mutual at 1")
m5 <- e$rank2[e$from == 5]; ok(all(m5 == 0 | m5 > 2), "5 is nobody's top 2: its links not mutual at 2")

# two layers over the 5 samples: 1-2 similar in layer 1 only, 3-4 in both alike; layer 2 lacks sample 5
A1 <- M
A2 <- A1[1:4, 1:4]; A2[1, 2] <- A2[2, 1] <- 0.1
at <- rbind(c(1, 2), c(3, 4), c(4, 5))
s <- .sn.sup(list(A1, A2), list(1:5, 1:4), at, 5)
ok(s[1] == 1, "1-2: layer 1 alone (bit 1)")
ok(s[2] == 3, "3-4: both layers within 10% (bits 1 and 2)")
ok(s[3] == 1, "4-5: layer 2 lacks sample 5, so layer 1 alone")
# layer support: layer 1 puts 1-2 together and 3-4 together, as clusters 1 and 2; layer 2 (lacking 5) pairs 1 with 3
source("R/util_cluster_eval.R")
cl <- c(1L, 1L, 2L, 2L, 2L)
B <- A1[1:4, 1:4]; B[1, 2] <- B[2, 1] <- 0.1; B[1, 3] <- B[3, 1] <- 0.9
sp <- .sn.support(list(A1, B), list(1:5, 1:4), cl)
ok(bitwAnd(sp[4], 1) == 1 && bitwAnd(sp[4], 2) == 2, "4: both layers keep it in its cluster")
ok(bitwAnd(sp[1], 1) == 1 && bitwAnd(sp[1], 2) == 0, "1: layer 1 holds it in its cluster, layer 2 pulls it to cluster 2")
ok(bitwAnd(sp[5], 2) == 0, "5: not in layer 2, no bit for it")
# each cluster against the rest (.sn.de): feature a up in cluster 1, b flat, c with one value; samples without a cluster left out
set.seed(1)
X <- rbind(a = c(rnorm(6, 5, 0.2), rnorm(6, 2, 0.2), 9, 9), b = rnorm(14, 3, 0.2), c = c(1, rep(NA, 13)))
d <- .sn.de(X, c(rep(1L, 6), rep(2L, 6), 0L, 0L), 2)
ok(identical(as.character(d$ids), c("a", "b")), "a feature with under 3 values is not tested")
ok(d$r[[1]]$fc[1] > 2.5 && d$r[[2]]$fc[1] < -2.5, "a: log2FC about +3 in cluster 1 against the rest, -3 in cluster 2")
ok(d$r[[1]]$p[1] < 1e-6 && d$r[[1]]$p[2] > 0.01, "a passes, b does not")
ok(d$r[[1]]$pCut >= d$r[[1]]$p[1] && d$r[[1]]$pCut < d$r[[1]]$p[2], "pCut: the largest p passing at FDR 0.05")
ok(is.null(.sn.de(X, c(1L, rep(2L, 11), 0L, 0L), 2)$r[[1]]), "a cluster of one sample: not tested")
cat("all passed\n")
