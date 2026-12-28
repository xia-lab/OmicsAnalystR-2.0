# Knowledge network seeds (QueryNetTop, OmicsNetR/R/NetworkUtils.R): the top n of a list by |log fold change| reach QueryNet,
# ties (no values) keep the list order, n = 0 or a longer n uses all, and the full list is put back. QueryNet is a stub here.
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_query_net_top.R
source("../OmicsNetR/R/NetworkUtils.R")
seen <- NULL
QueryNet <- function(dataSetObj, type, dbType, inputType) { seen <<- rownames(dataSet$exp.mat[[inputType]]); dataSet <<- dataSet; c(1L, 1L, 0L) }
m <- matrix(c(0.1, -3, 2, 0.5, -0.2), dimnames = list(paste0("g", 1:5), "logFC"))
dataSet <- list(exp.mat = list(gene = m, protein = matrix(NA_real_, 4, 1, dimnames = list(paste0("p", 1:4), "v"))))
QueryNetTop("gene", "innate", "gene", 2);       stopifnot(identical(seen, c("g2", "g3")), identical(dataSet$exp.mat$gene, m))
QueryNetTop("gene", "innate", "gene", 0);       stopifnot(length(seen) == 5)
QueryNetTop("gene", "innate", "gene", 10);      stopifnot(length(seen) == 5)
QueryNetTop("gene", "string", "protein", 2);    stopifnot(identical(seen, c("p1", "p2")), nrow(dataSet$exp.mat$protein) == 4)
cat("ok\n")
