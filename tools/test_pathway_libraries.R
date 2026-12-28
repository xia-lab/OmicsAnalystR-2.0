## Self-check of the pathway pages' library menu (PathwayLibraries, gsea_utils.R): only libraries with sets for the omics
## types the method uses on the data. Human: genes + metabolites -> KEGG, Reactome, WikiPathways for both, GO BP for genes;
## metabolites only -> no GO BP. Rscript tools/test_pathway_libraries.R (from OmicsAnalystR/)
source("R/gsea_utils.R"); source("R/util_factor_atlas.R")
.oa.lib.file <- function(rel) paste0("../../data/", rel)
data.org <- "hsa"; DS <- list(rna = list(type = "rna_b"), met = list(type = "met_t"))
readDataset <- function(nm) DS[[nm]]
mdata.all <- list(rna = 1, met = 1)
both <- c("kegg|KEGG (genes/proteins and metabolites)", "reactome|Reactome (genes/proteins and metabolites)",
          "go_bp|GO BP (genes/proteins)", "wikipathways|WikiPathways (genes/proteins and metabolites)")
stopifnot(identical(PathwayLibraries("multigsea"), both), identical(PathwayLibraries("mogsa"), both))
mdata.all <- list(met = 1)
stopifnot(identical(PathwayLibraries("multigsea"), c("kegg|KEGG (metabolites)", "reactome|Reactome (metabolites)", "wikipathways|WikiPathways (metabolites)")))
data.org <- "rno"; mdata.all <- list(rna = 1, met = 1)   # no Reactome or WikiPathways for rat
stopifnot(identical(PathwayLibraries("multigsea"), both[c(1, 3)]))
# a microbiome layer: MicrobiomeAnalyst's taxon sets, multiGSEA only, tested on that layer alone; a set whose genera all
# rise is found
L <- .fa.taxon.lib()$genus[["Host-intrinsic taxon sets"]]; up <- L[[which(lengths(L) >= 15)[1]]][1:15]
others <- setdiff(unique(unlist(L)), unlist(L[lengths(L) > 0 & sapply(L, function(s) any(up %in% s))]))[1:60]
set.seed(1); g <- c(up, others)
DS$mic <- list(type = "mic_m", comp.res = data.frame(ids = paste0("Bacteria;", g), logFC = c(rep(1, 15), rnorm(60)),
                                                     P.Value = c(runif(15, 0, 1e-3), runif(60))))
data.org <- "hsa"; mdata.all <- list(met = 1, mic = 1)
libs <- PathwayLibraries("multigsea")
stopifnot("tsea_host_int|Host-intrinsic taxon sets (microbiome)" %in% libs, !any(grepl("^tsea_", PathwayLibraries("mogsa"))))
fast.write <- function(x, file) NULL; setwd(tempdir())
stopifnot(PerformMultiGSEA("t", database = "tsea_host_int") == 1, identical(pathway.emap.data$layers, "mic"),
          pathway.res.mat$Padj[1] < 0.05)
cat("test_pathway_libraries: OK\n")
