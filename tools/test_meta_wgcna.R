#!/usr/bin/env Rscript
# Self-check for consensus WGCNA (util_meta_wgcna.R .mw.consensus): three studies of different sizes and scales share three
# planted modules, the first raised in Case in every study; the modules come back, the first is the one whose eigengene
# separates the groups in every study and combined, the others not; a study offset (a different scale) changes nothing.
#   Rscript tools/test_meta_wgcna.R      (from rscripts/OmicsAnalystR)
suppressMessages(library(WGCNA))
source("R/util_meta_wgcna.R")
set.seed(1)
G <- 400; planted <- rep(c(1:3, 0), c(60, 60, 60, 220))
sim <- function(n, offset, sc){
  grp <- rep(c("Reference", "Case"), c(n %/% 2, n - n %/% 2));
  L <- matrix(rnorm(3 * n), 3); L[1, grp == "Case"] <- L[1, grp == "Case"] + 1.5;   # module 1's driver higher in Case
  X <- matrix(rnorm(G * n), G);
  for(m in 1:3) X[planted == m, ] <- X[planted == m, ] + 1.2 * matrix(L[m, ], sum(planted == m), n, byrow = TRUE);
  X <- offset + sc * X; dimnames(X) <- list(paste0("g", 1:G), paste0("s", 1:n));
  list(X = X, grp = grp);
}
st <- list(A = sim(30, 0, 1), B = sim(40, 8, 3), C = sim(25, -2, 0.5));
res <- .mw.consensus(lapply(st, `[[`, "X"), lapply(st, `[[`, "grp"), list(n = 400, min = 20));
stopifnot(is.list(res), res$K >= 3, identical(res$studies, c("A", "B", "C")), all(res$n == c(30, 40, 25)))
lab <- res$labels[paste0("g", 1:G)]
tab <- table(planted, lab)
best <- apply(tab[as.character(1:3), , drop = FALSE], 1, function(r) as.integer(names(r)[which.max(r)]))
stopifnot(length(unique(best)) == 3, all(best > 0))   # each planted module mostly in a module of its own
pur <- sapply(1:3, function(m) tab[as.character(m), as.character(best[m])] / sum(planted == m))
stopifnot(all(pur >= 0.8))
m1 <- best[1]; others <- setdiff(best, m1)
stopifnot(res$combined$p[m1] < 1e-6, all(res$combined$p[others] > 0.01), res$combined$agree[m1] == 3,
          all(sapply(res$per, function(q) q$r[m1]) > 0.3))   # raised in Case, in every study
stopifnot(all(res$kme[paste0("g", 1:G), m1][planted == 1 & lab == m1] > 0.5))   # members' consensus kME
# a study's offset and scale do not matter: the same modules with study B shifted and stretched again
st2 <- st; st2$B$X <- 100 + 10 * st2$B$X
res2 <- .mw.consensus(lapply(st2, `[[`, "X"), lapply(st2, `[[`, "grp"), list(n = 400, min = 20))
stopifnot(identical(res2$labels, res$labels))
# one study large enough: refused
stopifnot(is.character(.mw.consensus(list(A = st$A$X), list(A = st$A$grp))))
cat(sprintf("test_meta_wgcna: OK (%d modules, power %d, purity %s, module %d combined p %.1e)\n", res$K, res$power,
            paste(round(pur, 2), collapse = "/"), m1, res$combined$p[m1]))
