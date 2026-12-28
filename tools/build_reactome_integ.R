#!/usr/bin/env Rscript
# =============================================================================
# The combined gene + metabolite Reactome library (resources/data/hsa/reactome_integ.rds, MOGSA):
# the gene library's sets (reactome.rds, by name) joined with the metabolite library's (reactomem.rds) by pathway name,
# as integ.rds joins kegg and keggm (build_kegg_lib.R). A plain named list, pathway name -> Entrez ids + compound ids.
#
# Usage:  Rscript build_reactome_integ.R <resources/data dir> [org]   (rebuild after either library changes)
# =============================================================================
args <- commandArgs(TRUE)
D <- if (length(args) >= 1) args[1] else "../../../data"
org <- if (length(args) >= 2) args[2] else "hsa"
g <- readRDS(file.path(D, org, "reactome.rds")); g <- stats::setNames(lapply(g$sets, as.character), g$term)
m <- lapply(readRDS(file.path(D, org, "reactomem.rds")), as.character)
nm <- union(names(g), names(m))
integ <- stats::setNames(lapply(nm, function(n) union(g[[n]], m[[n]])), nm)
saveRDS(integ, file.path(D, org, "reactome_integ.rds"))
cat(length(integ), "pathways (", sum(nm %in% names(g) & nm %in% names(m)), "with genes and metabolites ) ->", file.path(D, org, "reactome_integ.rds"), "\n")
