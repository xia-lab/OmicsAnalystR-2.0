# ChEBI -> KEGG compound ids, for build_graphite_lib.R (pathway sets) and build_reactome_maps.R (Reactome diagrams).
# Sourced after `cmp` (compound_db.rds) is read; defines chebiKeg(ids), ids without the "CHEBI:" prefix.
#
# ChEBI: Reactome names a small molecule by its charged form at pH 7.3 (CHEBI:58702 phosphoenolpyruvate(3-)), compound_db
# by the neutral one (44897), so only water and ions matched (392 of Reactome's 2006, 2025-10). A ChEBI id is taken with
# its conjugate acids/bases and tautomers: compound_db's KEGG ids for that group, else ChEBI's own KEGG COMPOUND links.
CHEBI <- "http://ftp.ebi.ac.uk/pub/databases/chebi/flat_files/"   # https was refused from the lab network (2026-12)
chebi <- function(f) { p <- file.path(tempdir(), f); options(timeout = 900); if (!file.exists(p)) download.file(paste0(CHEBI, f), p, quiet = TRUE)
  utils::read.delim(gzfile(p), colClasses = "character", quote = "") }
rel <- chebi("relation.tsv.gz"); rel <- rel[rel$relation_type_id %in% c("6", "7", "11"), c("init_id", "final_id")]  # conjugate acid/base, tautomer
acc <- chebi("database_accession.tsv.gz"); acc <- acc[acc$source_id == "45" & grepl("^C[0-9]{5}$", acc$accession_number), ]  # 45: KEGG COMPOUND
grp <- igraph::components(igraph::graph_from_data_frame(rel, directed = FALSE))$membership
grpOf <- function(id) { m <- grp[id]; ifelse(is.na(m), paste0("x", id), paste0("g", m)) }
cdb <- data.frame(chebi = as.character(cmp$chebi_id), kegg = as.character(cmp$kegg_id))
cdb <- cdb[!is.na(cdb$chebi) & nzchar(cdb$chebi) & cdb$chebi != "1" & !is.na(cdb$kegg) & nzchar(cdb$kegg), ]  # "1": a placeholder on 106 rows
cdbG <- split(cdb$kegg, grpOf(cdb$chebi)); accG <- split(acc$accession_number, grpOf(acc$compound_id))
chebiKeg <- function(ids) unlist(lapply(grpOf(ids), function(g) if (!is.null(cdbG[[g]])) cdbG[[g]] else accG[[g]]))
