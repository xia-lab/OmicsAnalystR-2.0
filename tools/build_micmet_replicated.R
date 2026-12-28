#!/usr/bin/env Rscript
# Builds resources/data/microbiome/micmet_replicated.rds: the genus-metabolite associations consistent across stool
# microbiome-metabolome studies, from Supplementary Table S4 of Muller, Algavi & Borenstein 2022 (npj Biofilms Microbiomes
# 8:79, doi:10.1038/s41522-022-00345-5; random-effects meta-analysis of 3-10 datasets per pair, consistent = FDR with
# Hartung-Knapp correction <= 0.1). Source: github.com/borenstein-lab/microbiome-metabolome-curated-data,
# docs/Supplementary Tables.xlsx (MIT licence).
#   Rscript tools/build_micmet_replicated.R "<Supplementary Tables.xlsx>" [out.rds]
# Keeps the consistent pairs (genus lineage as GTDB gives it, HMDB id, name, number of datasets, pooled effect, FDR) and,
# so a page can say how much of the user's data the studies could have seen, every genus and metabolite tested.
args <- commandArgs(TRUE)
out <- if (length(args) > 1) args[2] else "../../data/microbiome/micmet_replicated.rds"
d <- as.data.frame(readxl::read_excel(args[1], "Table S4", skip = 1))
names(d) <- c("hmdb", "metabolite", "genus", "n", "effect", "ci", "i2", "p", "fdr", "p_hakn", "fdr_hakn", "consistent")
stopifnot(is.logical(d$consistent), !anyNA(d$genus), !anyNA(d$hmdb))
ok <- d$consistent %in% TRUE
x <- list(pairs = d[ok, c("genus", "hmdb", "metabolite", "n", "effect", "fdr_hakn")],
          tested = list(genus = unique(d$genus), hmdb = unique(d$hmdb), metabolite = unique(d$metabolite)),
          source = "Muller, Algavi & Borenstein 2022, npj Biofilms Microbiomes 8:79 (Table S4, MIT licence)")
rownames(x$pairs) <- NULL
saveRDS(x, out)
cat("pairs", nrow(x$pairs), "| genera", length(unique(x$pairs$genus)), "| metabolites", length(unique(x$pairs$hmdb)),
    "| tested pairs", nrow(d), "->", out, "\n")
