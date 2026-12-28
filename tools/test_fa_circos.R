## Self-check of the factor page's circos plot (.fa.circos, util_factor_atlas.R): of each layer it takes the features
## that follow the factor, its high end first; features on the same end link positively, on opposite ends negatively;
## a feature's values come back in SD units, in the order of the samples, missing where its layer lacks a sample;
## on noise nothing links.
## Rscript tools/test_fa_circos.R (from OmicsAnalystR/)
source("R/util_factor_atlas.R")
set.seed(7); n <- 60; smp <- paste0("s", 1:n); z <- rnorm(n)
lay <- function(p, pre, b){
  X <- matrix(rnorm(p * n), p, dimnames = list(paste0(pre, 1:p), smp))
  X[1:6, ] <- X[1:6, ] + outer(rep(b, 6), z)        # the high end
  X[7:12, ] <- X[7:12, ] - outer(rep(b, 6), z)      # the low end
  X
}
X <- list(lay(200, "g", 1.5), lay(150, "m", 1.5)[, -(1:5)])   # the second layer lacks 5 samples
S <- cbind(z); rownames(S) <- smp
ly <- lapply(X, function(x){ s <- S[colnames(x), , drop = FALSE]; list(X = x, L = x %*% s / ncol(x), ids = rownames(x), labels = rownames(x)) })
f <- .fa.circos(ly, S)$factors[[1]]
lab <- vapply(f$feats, `[[`, "", "label"); r <- vapply(f$feats, `[[`, 0, "r"); lay0 <- vapply(f$feats, `[[`, 0L, "layer")
stopifnot(length(f$feats) == 24, f$pairs == 144,
          all(tapply(r, lay0, function(v) !is.unsorted(rev(v)))),                       # high end first in each layer
          setequal(lab[lay0 == 0], paste0("g", 1:12)), setequal(lab[lay0 == 1], paste0("m", 1:12)))
L <- do.call(rbind, f$links)
stopifnot(nrow(L) >= 100, all(sign(L[, 3]) == sign(r[L[, 1] + 1] * r[L[, 2] + 1])), all(L[, 4] < 0.05))
v <- unlist(f$feats[[which(lab == "m1")]]$vals)
stopifnot(length(v) == n, all(is.na(v[1:5])), abs(mean(v, na.rm = TRUE)) < 0.01, abs(sd(v, na.rm = TRUE) - 1) < 0.01,
          abs(cor(v[-(1:5)], X[[2]]["m1", ]) - 1) < 1e-3)                                # the sample order kept
X0 <- lapply(X, function(x) { x[] <- rnorm(length(x)); x })
ly0 <- lapply(X0, function(x){ s <- S[colnames(x), , drop = FALSE]; list(X = x, L = x %*% s / ncol(x), ids = rownames(x), labels = rownames(x)) })
nNull <- length(.fa.circos(ly0, S)$factors[[1]]$links)
stopifnot(nNull <= 2)
cat("OK:", nrow(L), "of", f$pairs, "pairs linked, signs follow the ends; noise:", nNull, "links\n")
