#!/usr/bin/env Rscript
# Self-check for WGCNA's settings on the Integration Explorer's method card (R/util_dimreduction.R .dr.wgcna, SetWgcnaPars):
# the defaults (2000 features, Pearson, unsigned, modules of 20 or more) and the others (bicor, signed hybrid, 1000, 30) both
# give modules, and each run returns the settings it used (the card shows them as run) and each module's coherence; the fit puts
# WGCNA's collectGarbage back after skipping it, and the noise floor's key follows the data. Synthetic: 3 modules per layer.
#   Rscript tools/test_wgcna_pars.R      (from rscripts/OmicsAnalystR)
e <- new.env(); sys.source("R/util_dimreduction.R", envir = e)
set.seed(1); n <- 40
mk <- function(p){ z <- matrix(rnorm(3 * n), 3); M <- t(sapply(1:p, function(i) z[(i %% 3) + 1, ] * sample(c(-1, 1), 1) + rnorm(n, sd = .6)));
  dimnames(M) <- list(paste0("f", 1:p, "_", p), paste0("S", 1:n)); M }
dl <- list(rna = mk(300), prot = mk(150))
a <- e$.dr.wgcna(dl, 5)
b <- suppressWarnings(e$.dr.wgcna(dl, 5, "", list(n = 1000L, cor = "bicor", type = "signed hybrid", min = 30L)))   # its first try: one module, so half the size again
for (r in list(a, b)) { m <- attr(r, "modules"); stopifnot(is.matrix(r), ncol(r) >= 3)
  # coherence: each module's members' variance its eigengene explains; these modules' members follow one signal at noise sd 0.6 (r² about 0.7)
  stopifnot(length(m$coherence) == ncol(r), all(m$coherence > 0.5 & m$coherence <= 1))
  cat(ncol(r), "modules; settings", unlist(m$pars), "; power", m$power, "; coherence", round(m$coherence, 2), "\n") }
stopifnot(identical(attr(a, "modules")$pars, list(n = 2000L, cor = "pearson", type = "unsigned", min = 20L)),
          identical(attr(b, "modules")$pars, list(n = 1000L, cor = "bicor", type = "signed hybrid", min = 30L)))
# the fit skips WGCNA's collectGarbage, and puts it back after: the same modules either way
cg <- get("collectGarbage", envir = asNamespace("WGCNA"))
stopifnot(identical(get("collectGarbage", envir = asNamespace("WGCNA")), cg), identical(unclass(e$.dr.wgcna(dl, 5)), unclass(a)))
# the noise floor's key (kept while the layers are unchanged): the same data the same key, one value changed another
k <- e$.layer.floor.key(dl); dl2 <- dl; dl2$rna[1, 1] <- dl2$rna[1, 1] + 1
stopifnot(identical(e$.layer.floor.key(dl), k), !identical(e$.layer.floor.key(dl2), k))
cat("ok\n")
