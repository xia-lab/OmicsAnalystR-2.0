#!/usr/bin/env Rscript
# =============================================================================
# Reactome pathway diagrams for the pathway map viewer (kegg_network_full_viewer_cytoscape.js, source=reactome):
# each human diagram (reactome.org/download/current/diagram/<id>.json layout + <id>.graph.json entities) as a compact
# resources/data/reactome_pws/<id>.json, with the ids the app's data map to (proteins/genes -> Entrez, small molecules
# -> KEGG compound through ChEBI's charged forms, chebi_kegg.R), and index.json: every pathway -> the diagram it is
# drawn in (its own, else the parent's that holds it as a sub-pathway) and its name.
#
#   <id>.json  {id, title, w, h,
#               nodes: [{id, k: c (small molecule) | g (protein, complex, set, gene) | p (pathway box), rc (Reactome's
#                        class), x, y (centre), w, h, l (label), ids, pw (p: its pathway)}],
#               rx:    [{id, rid (reaction), x, y, l, in, out, cat, inh, act}],   node ids
#               links: [{from, to, t}],   compartments: [{l, x, y, w, h}],   sub: {pathway: [rid, ...]}}
#
# Usage (from resources/data):  Rscript ../rscripts/OmicsAnalystR/tools/build_reactome_maps.R <download cache dir>
# Reactome is CC BY 4.0. Rebuild after a Reactome release (missing files are downloaded into the cache).
# =============================================================================
suppressMessages(library(jsonlite))
args <- commandArgs(TRUE); CACHE <- if (length(args)) args[1] else "reactome_diagrams"
OUT <- "reactome_pws"; BASE <- "https://reactome.org/download/current/diagram/"
dir.create(CACHE, showWarnings = FALSE); dir.create(OUT, showWarnings = FALSE)
options(timeout = 300)

cmp <- readRDS("compound_db.rds")
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))), "chebi_kegg.R"))   # chebiKeg()
uni <- readRDS("hsa/entrez_uniprot.rds"); ens <- readRDS("hsa/entrez_embl_gene.rds")
uni2ent <- setNames(as.character(uni$gene_id), as.character(uni$accession))
ens2ent <- setNames(as.character(ens$gene_id), as.character(ens$accession))

lst <- readLines(paste0(BASE, ""), warn = FALSE)
ids <- sort(unique(regmatches(lst, regexpr("R-HSA-[0-9]+(?=\\.json\")", lst, perl = TRUE))))
get <- function(f) { p <- file.path(CACHE, f); if (!file.exists(p) || file.size(p) == 0) download.file(paste0(BASE, f), p, quiet = TRUE)
  fromJSON(p, simplifyVector = FALSE) }

# the ids of an entity's leaves (complex and set members, recursively): Entrez for gene products, KEGG for molecules
entityIds <- function(G) {
  memo <- new.env()
  leaf <- function(n) {
    idf <- n$identifier; if (is.null(idf)) return(character(0))
    if (identical(n$schemaClass, "SimpleEntity") || identical(n$referenceType, "ReferenceMolecule")) return(chebiKeg(idf))
    if (identical(n$referenceType, "ReferenceDNASequence") || grepl("^ENSG", idf)) return(unname(ens2ent[idf]))
    unname(uni2ent[sub("-[0-9]+$", "", idf)])   # UniProt, isoforms by their canonical accession
  }
  kind <- function(n) if (identical(n$schemaClass, "SimpleEntity") || identical(n$schemaClass, "ChemicalDrug")) "c" else "g"
  walk <- function(db) {
    key <- as.character(db); if (!is.null(memo[[key]])) return(memo[[key]])
    n <- G[[key]]; memo[[key]] <- list(ids = character(0), kinds = character(0))   # cycle guard
    out <- if (is.null(n)) list(ids = character(0), kinds = character(0))
           else if (length(n$children)) { r <- lapply(n$children, walk); list(ids = unlist(lapply(r, `[[`, "ids")), kinds = unlist(lapply(r, `[[`, "kinds"))) }
           else list(ids = leaf(n), kinds = kind(n))
    out$ids <- unique(out$ids[!is.na(out$ids) & nzchar(out$ids)]); memo[[key]] <- out; out
  }
  walk
}

CHEM <- c("Chemical", "ChemicalDrug"); BOX <- c("Protein", "ProteinDrug", "Gene", "RNA", "Complex", "ComplexDrug",
  "EntitySet", "EntitySetDrug", "Entity", "Cell"); PATH <- c("ProcessNode", "EncapsulatedNode")
ctr <- function(n) { p <- n$prop; c(x = round(p$x + p$width / 2), y = round(p$y + p$height / 2), w = round(p$width), h = round(p$height)) }
ref <- function(l) vapply(l, function(z) paste0("n", z$id), "")

index <- list(); nfile <- 0L
for (id in ids) {
  L <- tryCatch(get(paste0(id, ".json")), error = function(e) NULL); Gj <- tryCatch(get(paste0(id, ".graph.json")), error = function(e) NULL)
  if (is.null(L) || is.null(Gj)) { cat("skipped", id, "\n"); next }
  G <- setNames(Gj$nodes, vapply(Gj$nodes, function(n) as.character(n$dbId), ""))
  walk <- entityIds(G)
  nodes <- list()
  for (n in L$nodes) {
    rc <- n$renderableClass; if (is.null(n$prop)) next
    k <- if (rc %in% CHEM) "c" else if (rc %in% BOX) "g" else if (rc %in% PATH) "p" else next
    e <- if (k != "p") walk(n$reactomeId) else NULL
    if (k == "g" && length(e$kinds) && all(e$kinds == "c")) k <- "c"   # a set of small molecules (fatty acids, ...)
    nd <- c(list(id = paste0("n", n$id), k = k, rc = rc), as.list(ctr(n)), list(l = n$displayName))
    if (k == "p") { pw <- G[[as.character(n$reactomeId)]]; if (!is.null(pw$stId)) nd$pw <- pw$stId }
    else nd$ids <- I(as.character(e$ids))
    nodes[[length(nodes) + 1L]] <- nd
  }
  have <- vapply(nodes, `[[`, "", "id")
  keep <- function(v) I(intersect(v, have))
  rx <- lapply(L$edges, function(e) list(id = paste0("r", e$id), rid = e$reactomeId, x = round(e$position$x), y = round(e$position$y),
    l = e$displayName, `in` = keep(ref(e$inputs)), out = keep(ref(e$outputs)), cat = keep(ref(e$catalysts)),
    inh = keep(ref(e$inhibitors)), act = keep(ref(e$activators))))
  links <- unlist(lapply(L$links, function(l) { f <- intersect(ref(l$inputs), have); t <- intersect(ref(l$outputs), have)
    if (!length(f) || !length(t)) return(NULL); lapply(t, function(tt) list(from = f[1], to = tt, t = l$renderableClass)) }), recursive = FALSE)
  comps <- lapply(L$compartments, function(c) c(list(l = c$displayName), as.list(ctr(c))))
  rids <- vapply(rx, `[[`, 0, "rid")
  sub <- list()
  for (s in Gj$subpathways) { ev <- intersect(unlist(s$events), rids); if (length(ev)) sub[[s$stId]] <- I(ev)
    if (is.null(index[[s$stId]])) index[[s$stId]] <- list(id, s$displayName) }
  index[[id]] <- list(id, L$displayName)   # its own diagram beats a parent's
  out <- list(id = id, title = L$displayName, w = L$maxX - L$minX, h = L$maxY - L$minY, nodes = nodes, rx = rx,
              links = if (length(links)) links else I(list()), compartments = if (length(comps)) comps else I(list()), sub = sub)
  writeLines(toJSON(out, auto_unbox = TRUE, null = "null"), file.path(OUT, paste0(id, ".json")))
  nfile <- nfile + 1L; if (nfile %% 200 == 0) cat(" ", nfile, "/", length(ids), "\n")
}
writeLines(toJSON(index, auto_unbox = TRUE), file.path(OUT, "index.json"))

# self-check: Glycolysis is drawn in Glucose metabolism, with its intermediates as KEGG compounds and GCK as Entrez 2645
gm <- fromJSON(file.path(OUT, "R-HSA-70326.json"), simplifyVector = FALSE)
allIds <- unlist(lapply(gm$nodes, function(n) unlist(n$ids)))
stopifnot(identical(index[["R-HSA-70171"]][[1]], "R-HSA-70326"), all(c("C00074", "C00022", "C00111", "2645") %in% allIds),
          length(gm$sub[["R-HSA-70171"]]) > 10)
cat(nfile, "diagrams,", length(index), "pathways ->", OUT, "\n")
