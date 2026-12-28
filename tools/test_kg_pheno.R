# .kg.pheno.ids (util_list_tests.R): the genes that follow a clinical variable for "Explain with knowledge", within the
# groups of the first metadata column: a gene that rises with the variable inside the groups is in (up), one that falls is
# in (down), one tied to it only through the group difference is out, non-gene layers are skipped.
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_kg_pheno.R
source("R/util_list_tests.R"); source("R/util_layered.R"); source("R/metadata_utils.R")
setwd(tempdir()); file.create("rdt.set.qs")
set.seed(5)
n <- 60; smp <- paste0("S", 1:n); grp <- rep(c("A", "B"), each = 30)
crp <- rnorm(n) + (grp == "B") * 3                                   # the variable, higher in group B
G <- matrix(rnorm(20 * n), 20, n, dimnames = list(as.character(1001:1020), smp))
G["1001", ] <- crp + rnorm(n, sd = 0.5)                              # rises with it within the groups
G["1002", ] <- -crp + rnorm(n, sd = 0.5)                             # falls with it
G["1003", ] <- (grp == "B") * 3 + rnorm(n)                           # only the group difference
M <- matrix(rnorm(5 * n), 5, n, dimnames = list(paste0("met", 1:5), smp)); M["met1", ] <- crp
meta <- data.frame(Group = factor(grp), CRP_log2 = factor(as.character(round(crp, 4))), row.names = smp)
rdt <- list(dataSet = list(meta.info = meta, meta.types = c(Group = "disc", CRP_log2 = "cont")))
.get.rdt.set <- function() rdt
mdata.all <- list(rna = 1, met = 1)
readDataset <- function(nm) list(type = if(nm == "rna") "rna_b" else "met_t", data.proc = as.data.frame(if(nm == "rna") G else M))
got <- .kg.pheno.ids("CRP_log2", 100)
fc <- stats::setNames(got$fc, got$id)
stopifnot(fc["1001"] > 0.8, fc["1002"] < -0.8, !"1003" %in% got$id, !any(grepl("^met", got$id)),
          grepl("within Group", got$title), grepl("up: higher with CRP_log2", got$title))
stopifnot(is.null(.kg.pheno.ids("Nope", 100)))
cat("kg pheno: ok\n")
