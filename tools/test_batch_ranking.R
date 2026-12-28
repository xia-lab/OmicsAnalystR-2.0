#!/usr/bin/env Rscript
# Self-check for batch-aware feature ranking (multi_omics.R). MOFA's FAQ: remove technical factors before picking the
# most variable features, or features varying mostly between batches take the places of biological ones. Checks the
# Harmonization variance filter (FilterDataMultiOmicsHarmonization's tech/keep), the integration cap's ranking
# (.int.feature.var), that RemoveTechnicalEffects behaves as before, and its note on a column that does not look technical.
#   Rscript tools/test_batch_ranking.R      (from rscripts/OmicsAnalystR)
suppressMessages(library(limma))
set.seed(1)
smp <- paste0("s", 1:20)
batch <- rep(c("B1", "B2"), each = 10); grp <- rep(rep(c("Ctrl", "Case"), each = 5), 2)
noise <- function(k) matrix(rnorm(k * 20, sd = 0.3), k, 20)
X <- rbind(noise(5) + outer(rep(1, 5), 4 * (batch == "B2")),   # varies between batches only
           noise(5) + outer(rep(1, 5), 2 * (grp == "Case")),   # varies with the groups only
           noise(10))
dimnames(X) <- list(c(paste0("bat", 1:5), paste0("bio", 1:5), paste0("n", 1:10)), smp)

store <- list(a = list(name = "a", type = "a", readableType = "Metabolomics", data.proc.origin = X, data.annotated.path = tempfile(fileext = ".qs")))
qs::qsave(X, store$a$data.annotated.path)
mdata.all <- list(a = 1)
readDataset <- function(nm) store[[nm]]
RegisterData <- function(ds) store[[ds$name]] <<- ds
rdt <- list(dataSet = list(meta.info = data.frame(Batch = batch, Group = grp, Age = seq(30, 68, 2), row.names = smp),
                           meta.types = c(Batch = "disc", Group = "disc", Age = "cont")))
.get.rdt.set <- function() rdt
.set.rdt.set <- function(x) rdt <<- x
source(file.path("R", "util_harmonize_norm.R"))
source(file.path("R", "multi_omics.R"))
top <- function(v, k = 5) names(sort(v, decreasing = TRUE))[seq_len(k)]

# 1. the variance filter keeping a quarter: without batch columns the batch features win, with them the biology does
stopifnot(FilterDataMultiOmicsHarmonization("a", "variance", 75) == 1)
stopifnot(setequal(rownames(store$a$data.filt), paste0("bat", 1:5)))
stopifnot(FilterDataMultiOmicsHarmonization("a", "variance", 75, tech = "Batch") == 1)
stopifnot(setequal(rownames(store$a$data.filt), paste0("bio", 1:5)),
          identical(store$a$data.filt, X[rownames(store$a$data.filt), ]))   # values stay uncorrected
# a column not in the metadata, or 0%: as before
stopifnot(FilterDataMultiOmicsHarmonization("a", "variance", 75, tech = "Plate") == 1, setequal(rownames(store$a$data.filt), paste0("bat", 1:5)))
stopifnot(FilterDataMultiOmicsHarmonization("a", "variance", 0, tech = "Batch") == 1, identical(store$a$data.filt, X))

# 2. the integration cap's ranking: after RemoveTechnicalEffects, biology first; the copy going stale falls back
store$a$data.filt <- X; store$a$data.proc <- X; store$a$scale.opt <- "NA"
stopifnot(identical(top(.int.feature.var(store$a)), paste0("bat", 1:5)[order(-apply(X[1:5, ], 1, var))]))   # nothing removed yet
stopifnot(RemoveTechnicalEffects("Batch", "Group") == 1)
dif <- function(v, f, hi) mean(v[f == hi]) - mean(v[f != hi]); Xc <- .int.data(store$a)
stopifnot(setequal(top(.int.feature.var(store$a)), paste0("bio", 1:5)),
          abs(dif(Xc["bio1", ], grp, "Case") - dif(X["bio1", ], grp, "Case")) < 1e-8,   # group difference kept
          abs(dif(Xc["bat1", ], batch, "B2")) < 1e-8)                                    # batch shift gone
stale <- store$a; stale$data.proc <- X * 2
stopifnot(setequal(top(.int.feature.var(stale)), paste0("bat", 1:5)))
stopifnot(!grepl("does not look technical", tech.removal.msg))

# 3. a biological column ticked: removed as asked, with a note
stopifnot(RemoveTechnicalEffects("Batch,Age", "Group") == 1, grepl("Age does not look technical", tech.removal.msg))

# 4. the kept (primary) column with a gap or one group in the layer: removed without protecting it, no refusal
rdt$dataSet$meta.info$Gap <- replace(grp, 3, NA); rdt$dataSet$meta.info$One <- "x"; rdt$dataSet$meta.types[c("Gap", "One")] <- "disc"
stopifnot(RemoveTechnicalEffects("Batch", "Gap") == 1, RemoveTechnicalEffects("Batch", "One") == 1, abs(dif(.int.data(store$a)["bat1", ], batch, "B2")) < 1e-8)

# 5. unchanged refusals: a batch confounded with the kept group, and undoing the removal clears the ranking too
rdt$dataSet$meta.info$Conf <- grp; rdt$dataSet$meta.types["Conf"] <- "disc"
stopifnot(RemoveTechnicalEffects("Conf", "Group") == 0, grepl("cannot be separated", tech.removal.msg))
stopifnot(RemoveTechnicalEffects("", "") == 1, is.null(store$a$data.nobatch), is.null(store$a$nobatch.var),
          setequal(top(.int.feature.var(store$a)), paste0("bat", 1:5)))
cat("test_batch_ranking: all passed\n")
