#!/usr/bin/env Rscript
# WikiPathways' metabolite sets (data/<org>/wikipathwaysm.rds) and its genes-and-compounds library (wikipathways_integ.rds) from a
# WikiPathways GPML release, the members keyed as .fa.met.keys keys measured metabolites: KEGG compound ids. Most metabolites in
# WikiPathways carry a ChEBI or HMDB id, few a KEGG one (2026-12-10 human release: 468 KEGG, 2352 ChEBI, 2321 HMDB, 240 PubChem
# nodes mapped), so each is taken to KEGG through compound_db.rds; the earlier build kept only the KEGG ones (103 pathways, 453
# compounds against 523 and 1089 now). Sets are named by the pathway's title, as the gene library (wikipathways.rds) and the
# diagrams' index (listPathways.json) name them; the integ library is each title's genes from wikipathways.rds and its compounds.
#   Rscript tools/build_wikipathways_met.R [org] [release]      (from rscripts/OmicsAnalystR; org hsa, release 20261210: a folder of data.wikipathways.org)
suppressMessages(library(xml2))
args <- commandArgs(TRUE)
org <- if (length(args) >= 1) args[1] else "hsa"
rel <- if (length(args) >= 2) args[2] else "20261210"
species <- c(hsa = "Homo_sapiens", mmu = "Mus_musculus", rno = "Rattus_norvegicus")[[org]]
data <- "../../data/"
zip <- file.path(tempdir(), sprintf("wikipathways-%s-gpml-%s.zip", rel, species))
if (!file.exists(zip)) download.file(sprintf("https://data.wikipathways.org/%s/gpml/wikipathways-%s-gpml-%s.zip", rel, rel, species), zip, mode = "wb", quiet = TRUE)
dir <- file.path(tempdir(), paste0("gpml_", org)); unzip(zip, exdir = dir)

# compound_db: ChEBI, HMDB (7 digits) and PubChem ids to the KEGG compound id
db <- readRDS(paste0(data, "compound_db.rds"))
kg <- gsub("[^A-Z0-9]", "", toupper(db$kegg_id)); ok <- grepl("^C[0-9]{5}$", kg)
hmdb7 <- function(x) { d <- suppressWarnings(as.integer(sub("^HMDB0*", "", toupper(x)))); ifelse(grepl("^HMDB", toupper(x)) & !is.na(d), sprintf("HMDB%07d", d), NA) }
to <- list(chebi = stats::setNames(kg[ok], sub("^CHEBI:", "", toupper(db$chebi_id[ok]))), hmdb = stats::setNames(kg[ok], hmdb7(db$hmdb_id[ok])),
           pubchem = stats::setNames(kg[ok], as.character(db$pubchem_id[ok])))
key <- function(dbn, id) {
  dbn <- tolower(dbn)
  if (grepl("kegg", dbn)) return(if (grepl("^C[0-9]{5}$", id)) id else NA)
  if (grepl("chebi", dbn)) return(unname(to$chebi[sub("^CHEBI:", "", toupper(id))]))
  if (grepl("hmdb", dbn)) return(unname(to$hmdb[hmdb7(id)]))
  if (grepl("pubchem", dbn)) return(unname(to$pubchem[sub("^CID:?", "", id)]))
  NA
}
sets <- list(); how <- c(kegg = 0, chebi = 0, hmdb = 0, pubchem = 0, unmapped = 0)
for (f in list.files(dir, pattern = "\\.gpml$", full.names = TRUE)) {
  x <- read_xml(f); ns <- xml_ns_rename(xml_ns(x), d1 = "g"); title <- xml_attr(x, "Name")
  for (n in xml_find_all(x, "//g:DataNode[@Type='Metabolite']", ns)) {
    xr <- xml_find_first(n, "g:Xref", ns); dbn <- xml_attr(xr, "Database"); id <- xml_attr(xr, "ID")
    k <- if (is.na(id) || !nzchar(id)) NA else key(dbn, id)
    if (is.na(k)) { how["unmapped"] <- how["unmapped"] + 1; next }
    src <- c("kegg", "chebi", "hmdb", "pubchem")[c(grepl("kegg", tolower(dbn)), grepl("chebi", tolower(dbn)), grepl("hmdb", tolower(dbn)), grepl("pubchem", tolower(dbn)))][1]
    how[src] <- how[src] + 1
    sets[[title]] <- union(sets[[title]], k)
  }
}
sets <- sets[order(names(sets))]
stopifnot(length(sets) > 100, all(grepl("^C[0-9]{5}$", unlist(sets))))
old <- readRDS(paste0(data, org, "/wikipathwaysm.rds")); old <- if (!is.null(old$sets)) old$sets else old
saveRDS(sets, paste0(data, org, "/wikipathwaysm.rds"))

# genes and compounds: each title's genes (the gene library) and its compounds
g <- readRDS(paste0(data, org, "/wikipathways.rds")); g <- if (!is.null(g$sets)) g$sets else g
nm <- union(names(g), names(sets))
integ <- stats::setNames(lapply(nm, function(t) unique(c(as.character(g[[t]]), sets[[t]]))), nm)
saveRDS(integ[lengths(integ) > 0], paste0(data, org, "/wikipathways_integ.rds"))
cat(sprintf("%s %s: %d pathways, %d compounds (was %d, %d); nodes by id: %s; %d titles shared with the gene library; integ %d sets\n",
            org, rel, length(sets), length(unique(unlist(sets))), length(old), length(unique(unlist(old))),
            paste(names(how), how, sep = " ", collapse = ", "), sum(names(sets) %in% names(g)), length(integ)))
