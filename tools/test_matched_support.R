## Self-checks of .sg.matched (util_sysgen.R) and .fg.tissue.shift: support driven by expression level alone must not look enriched
## among level-driven selections, and a real excess must be found. Rscript tools/test_matched_support.R (from OmicsAnalystR/)
source("R/util_kg.R"); source("R/util_sysgen.R")
set.seed(2); n <- 3000; mean <- rnorm(n); sd <- runif(n); layer <- rep(c("a", "b"), each = n / 2)
sup <- runif(n) < plogis(2 * mean)
sel <- runif(n) < plogis(2 * mean - 3)
stopifnot(mean(sup[sel]) - mean(sup[!sel]) > 0.3)                       # naive comparison is confounded
m <- .sg.matched(sup, sel, .sg.strata(layer, mean, sd));
stopifnot(m$p > 0.05, abs(m$fold - 1) < 0.1)
m2 <- .sg.matched(sup, sel | (sup & runif(n) < 0.1), .sg.strata(layer, mean, sd));
stopifnot(m2$p < 0.01, m2$fold > 1)
# .fg.tissue.shift (util_factor_genetics.R): weights and tissue eQTLs both following level must give no shift; a planted one is found
source("R/util_factor_genetics.R")
st <- .sg.strata(layer, mean, sd); aw <- abs(rnorm(n, mean))
TS <- cbind(lvl = sup, real = sup); TS[, "real"] <- sup | (rank(aw) > 0.8 * n & runif(n) < 0.5)
r <- .fg.tissue.shift(aw, layer, st, TS)
stopifnot(r[[1]]$p > 0.05, r[[2]]$p < 1e-3, r[[2]]$shift > 2)
cat("ok\n")
