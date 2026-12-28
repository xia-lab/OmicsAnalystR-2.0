#!/usr/bin/env Rscript
# =============================================================================
# Build Reactome / WikiPathways pathway libraries for OmicsAnalyst using graphite,
# in the SAME format as the app's KEGG libraries so PerformMultiGSEA
# can consume them with only a `database` switch:
#
#   <db>.rds         genes/proteins : list(sets = <pathway -> Entrez>, term, link)   (matches kegg.rds)
#   <db>m.rds        metabolites    : named list <pathway -> KEGG compound ids>       (matches keggm.rds)
#   <db>_integ.rds   gene+metabolite: named list <pathway -> Entrez + KEGG compound>  (matches integ.rds)
#
# Fast path: read graphite's NATIVE node ids per pathway (no slow convertIdentifiers)
# and batch-map to the app's id spaces using the app's own crosswalks:
#   genes       UNIPROT -> Entrez (entrez_uniprot.rds), ENSEMBL -> Entrez (entrez_embl_gene.rds),
#               ENTREZID used as-is; ENZYME/other dropped.
#   metabolites HMDB/CHEBI -> KEGG compound (compound_db.rds), KEGGCOMP used as-is; a ChEBI id also through its
#               conjugate acids/bases and tautomers (ChEBI's relations, downloaded); currency metabolites and ions dropped.
# Reactome: only reactomem.rds is written (reactome.rds is ProteoAnalyst's build, then run build_reactome_integ.R).
#
# Usage (from resources/data so the crosswalks are found, writing into hsa/):
#   Rscript ../rscripts/OmicsAnalystR/tools/build_graphite_lib.R  reactome wikipathways
# Env: OA_DATA_DIR (default "."), OA_ORG_DIR (default "hsa"), OA_SPECIES (default "hsapiens").
# =============================================================================

suppressMessages(library(graphite))

dbs      <- commandArgs(trailingOnly = TRUE); if (!length(dbs)) dbs <- c("reactome", "wikipathways")
DATA_DIR <- Sys.getenv("OA_DATA_DIR", ".")
ORG_DIR  <- file.path(DATA_DIR, Sys.getenv("OA_ORG_DIR", "hsa"))
SPECIES  <- Sys.getenv("OA_SPECIES", "hsapiens")
MIN_SET  <- 5L; MAX_SET <- 500L

# ---- crosswalks (app's own tables) ----
uni <- readRDS(file.path(ORG_DIR, "entrez_uniprot.rds"))    # gene_id (Entrez) <-> accession (UniProt)
ens <- readRDS(file.path(ORG_DIR, "entrez_embl_gene.rds"))  # gene_id (Entrez) <-> accession (Ensembl)
cmp <- readRDS(file.path(DATA_DIR, "compound_db.rds"))      # hmdb_id/chebi_id/kegg_id ...
uni2ent  <- setNames(as.character(uni$gene_id), as.character(uni$accession))
ens2ent  <- setNames(as.character(ens$gene_id), as.character(ens$accession))
hmdb2keg <- setNames(as.character(cmp$kegg_id), as.character(cmp$hmdb_id));  hmdb2keg <- hmdb2keg[!is.na(hmdb2keg) & nzchar(hmdb2keg)]

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))), "chebi_kegg.R"))   # chebiKeg()
# currency metabolites (as .nm.currency, util_network_modules.R) and inorganic ions: water alone was in 356 of 387
# Reactome sets, so the sets were mostly carriers, not the pathway's own metabolites
CURRENCY <- c("C00001", "C00002", "C00003", "C00004", "C00005", "C00006", "C00007", "C00008", "C00009", "C00010",
              "C00011", "C00013", "C00014", "C00015", "C00016", "C00017", "C00019", "C00020", "C00021", "C00027",
              "C00035", "C00044", "C00060", "C00075", "C00080", "C00145", "C00162", "C01352",
              "C00305", "C00076", "C00038", "C14818", "C14819", "C19610", "C00238", "C01330", "C00698", "C01328", "C01293")

pfx <- function(v) sub(":.*", "", v)
sid <- function(v) sub("^[^:]+:", "", v)
mapGenes <- function(v) { if (!length(v)) return(character(0)); p <- pfx(v); i <- sid(v)
  out <- c(i[p == "ENTREZID"], unname(uni2ent[i[p == "UNIPROT"]]), unname(ens2ent[i[p == "ENSEMBL"]]))
  unique(out[!is.na(out) & nzchar(out)]) }
mapMets  <- function(v) { if (!length(v)) return(character(0)); p <- pfx(v); i <- sid(v)
  out <- c(i[p == "KEGGCOMP"], unname(hmdb2keg[i[p == "HMDB"]]), chebiKeg(i[p == "CHEBI"]))
  unique(out[!is.na(out) & nzchar(out) & !out %in% CURRENCY]) }

LINKS <- list(reactome = "https://reactome.org/content/detail/",
              wikipathways = "https://www.wikipathways.org/pathways/")
sizeFilter <- function(l) l[vapply(l, function(x){ n <- length(unique(x)); n >= MIN_SET && n <= MAX_SET }, logical(1))]

build_db <- function(dbname) {
  cat("== building", dbname, "==\n"); flush.console()
  pl <- pathways(SPECIES, dbname)
  gene.sets <- list(); met.sets <- list()
  for (i in seq_along(pl)) {
    p <- pl[[i]]; nm <- pathwayTitle(p)
    g <- mapGenes(tryCatch(nodes(p, which = "proteins"),    error = function(e) character(0)))
    m <- mapMets( tryCatch(nodes(p, which = "metabolites"), error = function(e) character(0)))
    if (length(g)) gene.sets[[nm]] <- union(gene.sets[[nm]], g)
    if (length(m)) met.sets[[nm]]  <- union(met.sets[[nm]],  m)
    if (i %% 400 == 0) { cat("  ", dbname, i, "/", length(pl), "\n"); flush.console() }
  }
  gene.sets <- sizeFilter(gene.sets); met.sets <- sizeFilter(met.sets)
  all.nm <- union(names(gene.sets), names(met.sets))
  integ.sets <- sizeFilter(setNames(lapply(all.nm, function(nm) unique(c(gene.sets[[nm]], met.sets[[nm]]))), all.nm))
  link <- if (!is.null(LINKS[[dbname]])) LINKS[[dbname]] else ""

  if (dbname == "reactome" && SPECIES == "hsapiens")   # glycolysis keeps its intermediates (PEP, pyruvate, DHAP), not water
    stopifnot(c("C00074", "C00022", "C00111") %in% met.sets[["Glycolysis"]], !"C00001" %in% unlist(met.sets))
  f <- table(unlist(met.sets)); cat("  most frequent metabolites:", paste0(names(f), " (", f, ")")[head(order(-f), 12)], "\n")

  dir.create(ORG_DIR, showWarnings = FALSE, recursive = TRUE)
  if (dbname != "reactome") saveRDS(list(sets = gene.sets, term = names(gene.sets), link = link), file.path(ORG_DIR, paste0(dbname, ".rds")))
  saveRDS(met.sets,   file.path(ORG_DIR, paste0(dbname, "m.rds")))
  if (dbname != "reactome") saveRDS(integ.sets, file.path(ORG_DIR, paste0(dbname, "_integ.rds")))
  cat(sprintf("  %s: gene sets=%d  metabolite sets=%d  integ sets=%d\n",
              dbname, length(gene.sets), length(met.sets), length(integ.sets))); flush.console()
}

for (d in dbs) tryCatch(build_db(d), error = function(e) cat("FAILED", d, ":", conditionMessage(e), "\n"))
