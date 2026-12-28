# The functions that took the place of code copied from other packages, against those packages (needs SNFtool and omicade4):
# Rscript tools/test_own_code.R (from rscripts/OmicsAnalystR)
get.fun <- function(f, nm) for (e in parse(f)) if (is.call(e) && length(e) == 3 && as.character(e[[2]])[1] %in% nm) eval(e, globalenv())
get.fun("R/clustering_utils.R", c("estimateClusters", ".calNMI")); source("R/util_mcia.R"); get.fun("R/net_utils.R", "saveNetworkInSIF")
near <- function(a, b, tol = 1e-8) isTRUE(all.equal(as.vector(as.matrix(a)), as.vector(as.matrix(b)), tolerance = tol))
suppressPackageStartupMessages(library(SNFtool)); set.seed(1)
for (r in 1:20) {
  n <- sample(c(15, 40, 90), 1); g <- sample(3, n, TRUE); X <- matrix(rnorm(n * 30), n) + g * runif(1, 0, 2)
  W <- SNF(lapply(1:2, function(i) affinityMatrix(dist2(X + rnorm(n * 30), X)^(1/2), 7, 0.5)), 7, 10)
  a <- estimateClusters(W, 2:10); b <- estimateNumberOfClustersGivenGraph(W, 2:10)
  stopifnot(a[[1]] == b[[1]], a[[2]] == b[[2]])
  h <- sample(4, n, TRUE); stopifnot(near(.calNMI(g, h), calNMI(g, h)), near(.calNMI(g, g), 1), .calNMI(g, rep(1, n)) == 0)
}
if (requireNamespace("omicade4", quietly = TRUE)) {
  L <- lapply(c(a = 60, b = 25, c = 200), function(p) { m <- matrix(rnorm(p * 24), p, dimnames = list(paste0("f", 1:p), paste0("s", 1:24))); m + rep(rnorm(24), each = p) * rnorm(p) })
  m <- perform_mcia(L, 4)$mcoa; v <- perform_mcia(L, 4, svd = FALSE)$mcoa
  stopifnot(near(abs(m$SynVar), abs(v$SynVar)), near(abs(m$Tco), abs(v$Tco)), near(m$cov2, v$cov2), near(m$RV, t(m$RV)), near(diag(m$RV), rep(1, 3)),
            inherits(try(perform_mcia(list(L$a, L$b[, -1])), silent = TRUE), "try-error"))
}
d <- tempfile(); dir.create(d); o <- setwd(d)
g <- igraph::make_ring(4); igraph::V(g)$name <- letters[1:4]; igraph::V(g)$size <- 1:4; igraph::E(g)$w <- c(.5, 1, 2, 3)
invisible(capture.output(saveNetworkInSIF(g, "net")))
stopifnot(identical(sort(dir()), c("net_name.NA", "net_sif.zip", "net_size.NA", "net_w.EA", "net.sif")), readLines("net.sif")[1] == "a\tpp\tb",
          identical(readLines("net_w.EA")[1:2], c("w (class=java.lang.Double)", "a (pp) b = 0.5")), identical(readLines("net_size.NA")[2], "a = 1"))
setwd(o); cat("own code: all checks pass\n")
