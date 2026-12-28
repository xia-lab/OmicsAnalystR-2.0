# Self-check of .cor.link.evidence (util_correlation_filter.R): microbe-metabolite links of a correlation network matched
# to the associations replicated across stool studies (Muller et al. 2022). Taxa as SILVA lineages and GTDB-style names,
# metabolites by common name (Butyrate = Butyric acid through the compound database's synonyms): a link in the studies'
# direction is "same", against it "opposite", a pair they did not find gets no note.
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_micmet_evidence.R
suppressMessages(library(igraph))
source("R/proc_utils.R"); source("R/util_correlation_filter.R"); source("R/util_factor_atlas.R")
.oa.lib.file <- function(rel) paste0("../../data/", rel)
tx <- c("Bacteria;Firmicutes;Clostridia;Lachnospirales;Lachnospiraceae;Roseburia",
        "d__Bacteria;p__Firmicutes_A;c__Clostridia;o__Oscillospirales;f__Ruminococcaceae;g__Faecalibacterium",
        "Bacteria;Bacteroidota;Bacteroidia;Bacteroidales;Bacteroidaceae;Bacteroides")
mt <- c("Butyrate", "Acetate", "Phenylacetate")
v <- data.frame(name = c(paste0(tx, "_mic_m"), paste0(mt, "_met_t")), type = rep(c("mic_m", "met_t"), each = 3), featureId = c(tx, mt))
e <- data.frame(from = v$name[c(1, 2, 3, 1)], to = v$name[c(4, 4, 5, 6)], correlation = c(0.5, -0.4, -0.3, 0.6))
g <- graph_from_data_frame(e, FALSE, vertices = v)
s <- .cor.link.evidence(g, list(list(type = "mic_m"), list(type = "met_t", enrich_ids = setNames(mt, mt))))
print(s$edge); cat(s$msg, "\n")
stopifnot(startsWith(s$edge[1], "Same direction in 7 stool studies (Roseburia and Butyric acid"),
          startsWith(s$edge[2], "Opposite direction"), startsWith(s$edge[3], "Same direction"), s$edge[4] == "",
          identical(s$same, c(1L, 0L, 1L, 0L)), grepl("^3 of the 4 microbe", s$msg))
cat("test_micmet_evidence: OK\n")
