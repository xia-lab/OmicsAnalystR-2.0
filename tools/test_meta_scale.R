#!/usr/bin/env Rscript
# Self-check for the meta-analysis Harmonization page's "Values are" (util_meta_horizontal.R MetaSetStudyScale): a scale set for
# a study replaces the detected one in the summary and in the integrity check, "auto" goes back to the detected one, negative
# values cannot be read counts, and an unknown scale is refused.
#   Rscript tools/test_meta_scale.R      (from rscripts/OmicsAnalystR; writes meta.set.qs and two JSON files in a temp folder)
R <- normalizePath("R"); d <- normalizePath("../../data/test/meta_helminth")
setwd(tempdir()); unlink(c("meta.set.qs", "a.json", "b.json", "d_dpi72.png", "p_dpi72.png", "o_dpi72.png"))
source(file.path(R, "util_meta_horizontal.R")); source(file.path(R, "util_meta_stats.R"))
for (f in c("E-GEOD-25713.txt", "E-GEOD-59276.txt", "GSE69588.txt")) stopifnot(MetaAddStudy("", file.path(d, f), "") == 1)
stopifnot(MetaAnnotate("rna_b", "NA", "NA") == 1)
s <- jsonlite::fromJSON(MetaGetSummaryJson())$studies
stopifnot(all(s$scaleSet == "auto"), identical(s$scale, s$scaleDetected), MetaIntegrityCheck("a.json") == 1)
stopifnot(MetaSetStudyScale(s$name[1], "counts") == 0)   # centered values: negative
nm <- s$name[3]
stopifnot(MetaSetStudyScale(nm, "unlogged intensity") == 1)
s2 <- jsonlite::fromJSON(MetaGetSummaryJson())$studies
stopifnot(s2$scale[3] == "unlogged intensity", s2$scaleDetected[3] == s$scaleDetected[3], MetaIntegrityCheck("b.json") == 1)
stopifnot(jsonlite::fromJSON("b.json")$distributions$scale[3] == "unlogged intensity")
suppressMessages(source(file.path(R, "multi_omics.R")))
stopifnot(PlotMetaDensity("d_", "png", 72) == 1, file.exists("d_dpi72.png"))   # the study drawn on log2 of its intensities
stopifnot(PlotMetaStudyPCA("p_", "png", 72) == 1, file.exists("p_dpi72.png"), PlotMetaOverlap("o_", "png", 72) == 1, file.exists("o_dpi72.png"))   # the downloads
stopifnot(MetaSetStudyScale(nm, "auto") == 1, jsonlite::fromJSON(MetaGetSummaryJson())$studies$scale[3] == s$scale[3])
stopifnot(MetaSetStudyScale(nm, "bogus") == 0)
cat("test_meta_scale: OK\n")
