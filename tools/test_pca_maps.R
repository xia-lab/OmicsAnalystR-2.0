#!/usr/bin/env Rscript
# Self-check for the interactive sample maps' JSON (oa_pca_maps.js): .qc.pca.spec (multi_omics.R, also written by PlotMultiPCA)
# keeps group levels in order and numbers with many values as numbers, and the meta-analysis integrity check
# (util_meta_horizontal.R) adds a map per study and the pooled before / after ComBat maps, linked by sample.
#   Rscript tools/test_pca_maps.R      (from rscripts/OmicsAnalystR; writes meta.set.qs and a JSON file in a temp folder)
R <- normalizePath("R"); d <- normalizePath("../../data/test/meta_helminth")
setwd(tempdir()); unlink(c("meta.set.qs", "m.json"))
for (e in parse(file.path(R, "multi_omics.R")))   # only the two helpers: the rest needs a full session
  if (is.call(e) && identical(as.character(e[[1]]), "<-") && as.character(e[[2]]) %in% c(".qc.pca.spec", ".qc.pca.json")) eval(e, globalenv())
md <- data.frame(Cond = factor(rep(c("b", "a"), 6), levels = c("b", "a")), Age = as.character(20:31), Site = rep(c("x", "y", "z"), 4),
                 row.names = paste0("s", 1:12))
sp <- .qc.pca.spec(list(list(name = "L", pct = c(30, 20), id = rownames(md), x = rnorm(12), y = rnorm(12))), md)
stopifnot(identical(unclass(sp$meta$levels$Cond), c("b", "a")), is.null(sp$meta$levels$Age), is.numeric(sp$meta$rows$s1[[2]]),
          identical(unclass(sp$meta$levels$Site), c("x", "y", "z")))

source(file.path(R, "util_meta_horizontal.R")); source(file.path(R, "util_meta_stats.R"))
for (f in c("E-GEOD-25713.txt", "E-GEOD-59276.txt", "GSE69588.txt")) stopifnot(MetaAddStudy("", file.path(d, f), "") == 1)
stopifnot(MetaAnnotate("rna_b", "NA", "NA") == 1, MetaIntegrityCheck("m.json") == 1)
m <- jsonlite::fromJSON("m.json", simplifyVector = FALSE)$maps
stopifnot(length(m$studies$panels) == 3, length(m$pooled$panels) == 2, m$studies$color == "Group", m$pooled$color == "Study")
ids <- unlist(lapply(m$studies$panels, function(p) unlist(p$id)))
stopifnot(setequal(ids, unlist(m$pooled$panels[[1]]$id)), all(ids %in% names(m$studies$meta$rows)),
          identical(unlist(m$studies$meta$levels$Group), c("Reference", "Case")))
cat("test_pca_maps: OK\n")
