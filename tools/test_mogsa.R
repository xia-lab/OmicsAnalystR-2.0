## Self-check of the per-sample pathway scores (PerformMogsa, gsea_utils.R): a pathway shifted between two groups in
## both layers is linked to the group column, with both layers carrying its score; a pathway shifted in the proteomics
## layer only is carried mostly by that layer; pathways of unchanged genes and a random number column are not linked;
## a layer whose features map to no pathway is left out. Rscript tools/test_mogsa.R (from OmicsAnalystR/)
source("R/gsea_utils.R")
source("R/util_factor_atlas.R")
fast.write <- function(x, file) utils::write.csv(x, file)
data.org <- "hsa"; current.msg <- ""
old <- setwd(tempdir())

set.seed(11)
n <- 30; smpl <- paste0("s", 1:n); grp <- rep(c("A", "B"), each = n / 2)
g <- as.character(1:600)
lib <- c(list(both = g[1:25], protonly = g[26:50]), stats::setNames(lapply(1:20, function(i) g[50 + (i - 1) * 25 + 1:25]), paste0("null", 1:20)))
mk <- function(shift) { m <- matrix(stats::rnorm(600 * n), 600, dimnames = list(g, smpl)); m[shift, grp == "B"] <- m[shift, grp == "B"] + 1.2; m }
DS <- list(rna = list(type = "rna_b", readableType = "Transcriptomics", data.proc = mk(1:25)),
           prot = list(type = "prot", readableType = "Proteomics", data.proc = mk(1:50)),
           mic = list(type = "mic_m", readableType = "Microbiome", data.proc = matrix(stats::rnorm(40 * n), 40, dimnames = list(paste0("taxon", 1:40), smpl))))
mdata.all <- list(rna = 1, prot = 1, mic = 1)
readDataset <- function(nm) DS[[nm]]
.int.data <- function(ds) ds$data.proc
.loadEnrichLib <- function(lib.nm, org) list(current.geneset = lib)
meta <- data.frame(Group = factor(grp), Age = stats::rnorm(n), row.names = smpl)
.get.rdt.set <- function() list(dataSet = list(meta.info = meta, meta.types = c(Group = "disc", Age = "cont")))
.id.columns <- function(rdt) character()
.person.of <- function(smpl, rdt) NULL

stopifnot(PerformMogsa("mg_test") == 1)
r <- pathway.res.mat
print(head(r, 4), row.names = FALSE)
share <- function(set, layer) as.numeric(sub(paste0(".*", layer, " ([0-9]+)%.*"), "\\1", r$Hits[r$Name == set]))
stopifnot(r$Name[1] %in% c("both", "protonly"), all(c("both", "protonly") %in% r$Name[r$Padj < 0.05]),
          grepl("^Group", r$Id[r$Name == "both"]),
          share("both", "Transcriptomics") >= 25, share("both", "Proteomics") >= 25,
          share("protonly", "Proteomics") >= 70,
          sum(r$Padj[grepl("^null", r$Name)] < 0.05) <= 1,
          !grepl("Microbiome", r$Hits[1]))                    # the microbiome layer maps to no pathway
e <- pathway.emap.data   # the page's pathway map: shares sum to 1, members are the measured ids
stopifnot(identical(e$score.type, "share"), abs(sum(unlist(e$layer_scores$both)) - 1) < 1e-8,
          setequal(e$members$both, g[1:25]), e$pathways$fdr[e$pathways$id == "both"] < 0.05)
j <- RJSONIO::fromJSON("mg_test_mogsa.json")
stopifnot(length(j$samples) == n, length(j$score[[1]]) == n, j$first == "Group")
setwd(old)
cat("test_mogsa: OK\n")
