# Metabolite list mapping (OmicsNetR doProteinIDMapping / GetListNameMapJson): names without a KEGG ID fall back to
# MetaboAnalyst's synonyms, the accession stays the query (PrepareInputList finds inputs by it), and the name map
# fills Name (blank for a class-level KEGG ID). Every name in the example metabolite lists matches.
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_list_met_map.R
source("../OmicsNetR/R/FunctionUtils.R"); source("../OmicsNetR/R/DataUtils.R")
lib.path <- paste0(normalizePath("../../data"), "/"); .on.public.web <- TRUE; data.org <- "hsa"
setwd(tempdir())   # GetListNameMapJson writes name_map_met.csv
nmap <- function(q, type = "name") jsonlite::fromJSON(GetListNameMapJson(paste(q, collapse = "\n"), "hsa", "met", type))$rows

q <- c("Acetone cyanohydrin", "Cholesteryl acetate", "Biotin", "Basilimoside")
db <- doProteinIDMapping(q, "name")
stopifnot(identical(as.character(db$gene_id), c("C02659", "C02530", "C00120", NA)),
          identical(as.character(db$accession[1]), "Acetone cyanohydrin"))   # synonym hit keeps the query
r <- nmap(q)
stopifnot(identical(r$matched, c(TRUE, TRUE, TRUE, FALSE)),
          identical(r$name, c("Acetone cyanhydri", "Cholesteryl acetate", "Biotin", "")))   # own entry, not CE(16:1(9Z))
r <- nmap(c("C00073", "C02530"), "kegg")
stopifnot(identical(r$name, c("L-Methionine", "")))   # C02530 is shared by 21 cholesteryl esters

for (n in c(1, 3, 4)) {
  q <- readLines(sprintf("%stest/metabolite_list_example%d.txt", lib.path, n))
  r <- nmap(q[nzchar(q)]); cat("example", n, sum(r$matched), "/", nrow(r), "\n")
  stopifnot(all(r$matched), all(nzchar(r$name)))
}
cat("ok\n")
