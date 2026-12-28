#!/usr/bin/env Rscript
# =============================================================================
# The classes above each KEGG and Reactome pathway, for the Voronoi maps of gene sets (factor summary; multiGSEA
# and MOGSA pages), which group the sets they show by the most specific class two or more of them share
# (.fa.set.groups, util_factor_atlas.R), as go_bp_slim.csv does for GO BP (build_go_bp_slim.R).
#
#   kegg_classes.csv      KEGG BRITE br08901: class > subclass > pathway (Metabolism > Lipid metabolism > Fatty acid
#                         degradation), from rest.kegg.jp
#   reactome_classes.csv  Reactome's pathway hierarchy: the top-level pathways and the pathways right under them (Immune
#                         System > Innate Immune System), from reactome.org/download/current; human by name, the other
#                         species' libraries (keyed by stable ids) by id
#
# Both: term (pathway name, matched by name on the maps; the other organisms' pathways share the names), category (a
# class above it or itself), size (the pathways under the category: smaller = more specific); one row per term and
# category, the classes themselves included so a region can sit inside the one above it.
#
# Usage:  Rscript build_pathway_classes.R <resources/data dir>
# =============================================================================
args <- commandArgs(TRUE)
D <- if (length(args) >= 1) args[1] else "../../../data"
get <- function(url) { f <- tempfile(); download.file(url, f, quiet = TRUE); f }
write <- function(out, file, note) {
  out <- unique(out); out <- out[order(out$term, out$size, out$category), ]
  dest <- file.path(D, file)
  writeLines(paste0("# ", note, "; tools/build_pathway_classes.R"), dest)
  suppressWarnings(utils::write.table(out, dest, sep = ",", row.names = FALSE, append = TRUE, qmethod = "double"))
  cat(length(unique(out$term)), "terms,", length(unique(out$category)), "categories ->", dest, "\n")
}

# KEGG: the tree's leaves are "01100  Metabolic pathways"
br <- jsonlite::fromJSON(get("https://rest.kegg.jp/get/br:br08901/json"), simplifyVector = FALSE)
rows <- list()
for (cl in br$children) for (sc in cl$children) for (pw in sc$children) {
  rows[[length(rows) + 1]] <- data.frame(term = sub("^[0-9]+\\s+", "", pw$name), class = cl$name, subclass = sc$name)
}
k <- do.call(rbind, rows)
n <- function(x) as.integer(table(x)[x])
write(rbind(data.frame(term = k$term, category = k$subclass, size = n(k$subclass)),
            data.frame(term = k$term, category = k$class, size = n(k$class)),
            data.frame(term = k$subclass, category = k$subclass, size = n(k$subclass)),
            data.frame(term = k$subclass, category = k$class, size = n(k$class)),
            data.frame(term = k$class, category = k$class, size = n(k$class))),
      "kegg_classes.csv", paste("KEGG BRITE br08901,", format(Sys.Date())))

# Reactome: ancestors through the parent-child relations, in each species' own hierarchy. Rows by name from the human
# hierarchy, plus, for each library keyed by stable ids (resources/data/<org>/reactome.rds: R-MMU-...), its own set names
# by id: that covers names changed since the library's release and pathways only that species has (fly Hedgehog pathway)
P <- utils::read.delim(get("https://reactome.org/download/current/ReactomePathways.txt"), header = FALSE, quote = "", col.names = c("id", "name", "species"))
R <- utils::read.delim(get("https://reactome.org/download/current/ReactomePathwaysRelation.txt"), header = FALSE, col.names = c("parent", "child"))
R <- R[R$parent %in% P$id & R$child %in% P$id, ]
nm <- stats::setNames(P$name, P$id)
top <- setdiff(P$id, R$child); cats <- union(top, R$child[R$parent %in% top])
up <- split(R$parent, R$child)
anc.env <- new.env()
anc <- function(x) { if (is.null(anc.env[[x]])) anc.env[[x]] <- unique(c(x, unlist(lapply(up[[x]], anc)))); anc.env[[x]] }
A <- do.call(rbind, lapply(P$id, function(x) { a <- intersect(anc(x), cats); if (length(a)) data.frame(id = x, cat = a) }))
A$size <- as.integer(table(A$cat)[A$cat])   # the pathways under the category in its species
hs <- A$id %in% P$id[P$species == "Homo sapiens"]
rows <- data.frame(term = nm[A$id[hs]], category = nm[A$cat[hs]], size = A$size[hs])
for (f in Sys.glob(file.path(D, "*", "reactome.rds"))) {
  x <- readRDS(f); ids <- names(x$sets)
  if (!any(grepl("^R-[A-Z]{3}-", ids))) next   # sets keyed by name (hsa): the human rows cover them
  a <- A[A$id %in% ids, ]
  rows <- rbind(rows, data.frame(term = x$term[match(a$id, ids)], category = nm[a$cat], size = a$size))
}
ver <- tryCatch(readLines("https://reactome.org/ContentService/data/database/version", warn = FALSE), error = function(e) "?")
write(rows[!duplicated(rows[c("term", "category")]), ],   # a name in both: the human hierarchy's
      "reactome_classes.csv", paste0("Reactome release ", ver, " pathway hierarchy (each species'), top two levels"))
