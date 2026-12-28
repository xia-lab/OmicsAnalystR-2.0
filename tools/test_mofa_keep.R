# MOFA is fitted with .mofa.fit.k factors and .mofa.keep.factors keeps up to k of those explaining >= 1% of a layer and
# more than its noise floor (at least 3): two planted factors come first and are found; asking for 3 keeps 3; the kept
# factors are renamed in order.
# Before that, .dr.top.var (util_dimreduction.R, every joint method) keeps a large layer's most variable features in order.
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_mofa_keep.R   (runs mofapy2, ~1 min)
suppressMessages({ source("R/util_mofa.R"); library(MOFA2) })
source("R/util_dimreduction.R"); .dr.max.feats <- 5L
set.seed(3)   # the top 3 by variance is g2, g4, g5 only by chance with 10 values a row (g5 x7, g7 x6)
big <- matrix(rnorm(80), 8, dimnames = list(paste0("g", 1:8), NULL)) * c(1, 9, 1, 8, 7, 1, 6, 5); big[2, 1] <- NA
sc <- t(scale(t(big)))                                              # scaled: every row has variance 1, so rank by big's
tv <- .dr.top.var(list(a = sc, b = sc[1:4, ]), list(a = apply(big, 1, var, na.rm = TRUE), b = apply(big[1:4, ], 1, var, na.rm = TRUE)))
stopifnot(identical(rownames(tv$a), c("g2", "g4", "g5", "g7", "g8")), identical(tv$b, sc[1:4, ]))
# a layer's own cap (Harmonization's Feature selection, .dr.cap): a keeps its 3 most variable, b keeps 2
tv <- .dr.top.var(list(a = sc, b = sc[1:4, ]), list(a = apply(big, 1, var, na.rm = TRUE), b = apply(big[1:4, ], 1, var, na.rm = TRUE)), list(a = 3L, b = .dr.cap(list(max.feat = 2))))
stopifnot(identical(rownames(tv$a), c("g2", "g4", "g5")), identical(rownames(tv$b), c("g2", "g4")), .dr.cap(list()) == 5L)
set.seed(1); n <- 60
z <- matrix(rnorm(n * 2), n)                                        # two shared factors
lay <- function(p, sd) t(z %*% matrix(rnorm(2 * p, sd = 2), 2) + matrix(rnorm(n * p, sd = sd), n))
dl <- list(a = lay(80, 1), b = lay(50, 1.5))
dl <- lapply(names(dl), function(v){ m <- dl[[v]]; dimnames(m) <- list(paste0(v, seq_len(nrow(m))), paste0("s", seq_len(n))); m })
names(dl) <- c("a", "b")
fit <- suppressMessages(.mofa.fit(dl, outfile = tempfile(fileext = ".hdf5")))
r2 <- fit@cache$variance_explained$r2_per_factor[[1]]
print(round(r2, 1))
m5 <- .mofa.keep.factors(fit, 5); m3 <- .mofa.keep.factors(fit, 3)
K5 <- m5@dimensions$K
cat("kept with k = 5:", K5, " with k = 3:", m3@dimensions$K, "\n")
stopifnot(K5 >= 3, K5 <= 5, m3@dimensions$K == 3,
          identical(factors_names(m5), paste0("Factor", seq_len(K5))),
          nrow(m5@cache$variance_explained$r2_per_factor[[1]]) == K5)
# the two planted factors are the first two kept, and every kept factor past the third explains >= 1% of a layer
Z <- get_factors(m5)[[1]]
stopifnot(max(abs(cor(Z[, 1], z))) > 0.9, max(abs(cor(Z[, 2], z))) > 0.9,
          K5 == 3 || all(apply(m5@cache$variance_explained$r2_per_factor[[1]][-(1:3), , drop = FALSE], 1, max) >= 1))
# a layer's noise floor (.layer.noise.floor) raises its bar: at 100% no factor passes and the first 3 stay; the
# floors of these layers keep the two planted factors; no floor = 1% as before
stopifnot(.mofa.keep.factors(fit, 5, c(a = 1, b = 1))@dimensions$K == 3,
          .mofa.keep.factors(fit, 5, NULL)@dimensions$K == K5)
fl <- .layer.noise.floor(dl); print(round(100 * fl, 2))
mfl <- .mofa.keep.factors(fit, 5, fl); Zf <- get_factors(mfl)[[1]]
stopifnot(mfl@dimensions$K <= K5, max(abs(cor(Zf[, 1], z))) > 0.9, max(abs(cor(Zf[, 2], z))) > 0.9)
cat("ok\n")
