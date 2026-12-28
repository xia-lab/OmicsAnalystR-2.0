# Consensus PCA with a layer of fewer features than K (3 clinical variables, K = 5): every layer's scores and loadings get
# K columns (zeros past the short layer's own), whether the short layer comes last or first; contributions have no NA.
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_consensus_pca.R
source("R/util_consensus_pca.R")
set.seed(1); n <- 40
dl <- list(a = matrix(rnorm(n * 50), n), b = matrix(rnorm(n * 30), n), clin = matrix(rnorm(n * 3), n))
dl <- lapply(names(dl), function(v){ m <- dl[[v]]; dimnames(m) <- list(paste0("s", 1:n), paste0(v, seq_len(ncol(m)))); m }); names(dl) <- c("a", "b", "clin")
for(o in list(1:3, c(3, 1, 2))){
  r <- suppressWarnings(PerformConsensusPCA(dl[o], 5))
  stopifnot(all(dim(r$consensus_scores) == c(n, 5)), all(sapply(r$loadings, ncol) == 5), !anyNA(r$omics_contribution),
            all(r$loadings$clin[, 4:5] == 0), identical(colnames(r$loadings$clin), colnames(r$loadings$a)))
}
cat("ok\n")
