## Self-check of the factor summary's gene set libraries (.fa.enrich.factor, util_factor_atlas.R): with "Cell types", a
## factor that T-cell and neutrophil marker genes follow in opposite directions is labelled with them at its two ends;
## a random score names none; a short panel is not tested; the library list offers only the libraries the layers can
## use, KEGG by default. Rscript tools/test_factor_cells.R (from OmicsAnalystR/)
source("R/util_kg.R"); source("R/util_factor_atlas.R")
lib.path <- "../../data/"; .oa.lib.file <- function(rel) paste0(lib.path, rel)
sets <- readRDS(.oa.lib.file("hsa/cell_type_groups.rds"))$sets
set.seed(1); n <- 60; s <- rnorm(n)
ids <- unique(c(sample(sets[["T-cells"]], 40), sample(sets[["Neutrophils"]], 40), sample(unlist(sets), 1500)))
X <- matrix(rnorm(length(ids) * n), length(ids), dimnames = list(ids, paste0("s", 1:n)))
tc <- ids %in% sets[["T-cells"]]; ne <- ids %in% sets[["Neutrophils"]]
X[tc, ] <- X[tc, ] + outer(rep(0.8, sum(tc)), s); X[ne, ] <- X[ne, ] - outer(rep(0.8, sum(ne)), s)
ly <- function(X) list(name = "RNA", ids = rownames(X), labels = rownames(X), X = X, L = matrix(rnorm(nrow(X)), nrow(X)))
cells <- function(X, z, lib = "Cell types", B = 200) .fa.enrich.factor(list(ly(X)), 1, "hsa", matrix(z, dimnames = list(colnames(X), NULL)), lib, B = B)[[1]]
r <- cells(X, s)
lab <- .fa.label(list(list(r2 = 1, enrich = r, top = list(pos = 1, neg = 1))), data.frame(), "Cell types")
stopifnot(startsWith(lab$pos$text, "T-cells"), startsWith(lab$neg$text, "Neutrophils"))
r0 <- cells(X, rnorm(n))
stopifnot(!any(vapply(c(r0$pos, r0$neg), `[[`, TRUE, "pass")))     # random score: no cell type
stopifnot(isTRUE(cells(X[1:200, ], s)$short))                      # under 300 genes: not tested
stopifnot(isTRUE(cells(X, s, "SMPDB pathways")$na))                  # a metabolite library on genes: not available
av <- .fa.libs.avail(list(ly(X)), "hsa"); stopifnot(av$default == "KEGG", identical(av$libs, c("Cell types", "KEGG", "Reactome", "WikiPathways", "GO BP", "GO CC", "GO MF")))
stopifnot(!("Cell types" %in% .fa.libs.avail(list(ly(X[1:200, ])), "hsa")$libs), .fa.libs.avail(list(ly(X)), NA)$default == "")
# signed sets (TF regulons): activated targets rising and repressed ones falling with the score put the TF at the high
# end, although its targets' plain mean does not move; a random score calls none
tg <- sample(ids, 40); wt <- stats::setNames(rep(c(1, -1), each = 20), tg)
Y <- X; Y[tg, ] <- Y[tg, ] + outer(0.8 * wt, s)
sg <- .fa.perm.sets(Y, s, list("TF\tTFX" = wt, "TF\tother" = stats::setNames(rep(1, 30), sample(ids, 30))), minSize = 10, maxSize = Inf, B = 200)$res
stopifnot(sg$d[sg$term == "TFX" & sg$side == "pos"] > 0.3, sg$p[sg$term == "TFX" & sg$side == "pos"] < 0.01)
stopifnot(abs(.fa.perm.sets(Y, s, list("x\tTFX" = tg), minSize = 10, maxSize = Inf, B = 200)$res$d[1]) < 0.1)   # unsigned: cancels
z <- rnorm(n); s0 <- .fa.perm.sets(Y, z, list("TF\tTFX" = wt), minSize = 10, maxSize = Inf, B = 200)$res
stopifnot(min(s0$p) > 0.01)
stopifnot(identical(.fa.distinct(list(c("a", "b", "c"), c("a", "b", "c", "d"), c("x", "y", "z")), 2), c(1L, 3L)))   # a repeat folds
cat("T-cells d", r$pos[[1]]$d, "| neutrophils d", r$neg[[1]]$d, "| signed TF d", round(sg$d[1], 2), "\nok\n")
