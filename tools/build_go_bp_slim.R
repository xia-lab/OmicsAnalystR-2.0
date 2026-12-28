#!/usr/bin/env Rscript
# =============================================================================
# The GO slim terms above each GO BP set of the gene set libraries (resources/data/<org>/go_bp.rds), for the factor
# summary's Voronoi map, which groups the sets it shows under the most specific slim term two or more of them share
# (.fa.set.groups, util_factor_atlas.R).
#
#   go_bp_slim.csv  term (the library's set name, or a slim term), category (a GO slim BP term above it or itself),
#                   size (the category's BP terms in GO: smaller = more specific); one row per term and category
#
# Slim terms: GO's generic and AGR subsets (82 BP terms; AGR adds broad ones such as "response to stimulus" for the
# sets the generic subset misses), the root left out. Ancestors through is_a, part_of and regulates, as map2slim
# follows them ("regulation of immune response" -> immune system process). A library id that GO now lists as an
# alt_id or replaced_by takes that term's ancestors; obsolete ones without a replacement get none.
#
# Usage:  Rscript build_go_bp_slim.R <resources/data dir> [go-basic.obo]   (downloads the current release without one)
# =============================================================================
args <- commandArgs(TRUE)
D <- if (length(args) >= 1) args[1] else "../../../data"
obo <- if (length(args) >= 2) args[2] else { f <- file.path(tempdir(), "go-basic.obo"); download.file("http://purl.obolibrary.org/obo/go/go-basic.obo", f, quiet = TRUE); f }

L <- readLines(obo)
release <- sub("^data-version: ", "", grep("^data-version: ", L, value = TRUE)[1])
st <- cumsum(L == "[Term]" | L == "[Typedef]")
keep <- st %in% st[L == "[Term]"]
L <- L[keep]; st <- st[keep]
id <- sub("^id: ", "", L[startsWith(L, "id: ")]); names(id) <- st[startsWith(L, "id: ")]
tag <- function(re) { i <- grepl(re, L); data.frame(id = id[as.character(st[i])], v = sub(" !.*", "", sub(re, "", L[i])), stringsAsFactors = FALSE) }
nm <- tag("^name: "); nm <- stats::setNames(nm$v, nm$id)
ns <- tag("^namespace: "); ns <- stats::setNames(ns$v, ns$id)
par <- rbind(tag("^is_a: "), tag("^relationship: (part_of|regulates|positively_regulates|negatively_regulates) "))
par$v <- sub(" .*", "", par$v)
par <- split(par$v, par$id)
alt <- tag("^alt_id: "); rep <- tag("^replaced_by: ")
sub <- tag("^subset: ")
bp <- names(ns)[ns == "biological_process"]
cats <- setdiff(intersect(sub$id[sub$v %in% c("goslim_generic", "goslim_agr")], bp), "GO:0008150")

anc.env <- new.env()
anc <- function(x) {
  if (is.null(anc.env[[x]])) anc.env[[x]] <- unique(c(x, unlist(lapply(par[[x]], anc))))
  anc.env[[x]]
}
size <- table(unlist(lapply(bp, function(x) intersect(anc(x), cats))))   # the BP terms under each category

now <- c(stats::setNames(alt$id, alt$v), stats::setNames(rep$v, rep$id))   # library id -> current id
out <- do.call(rbind, lapply(Sys.glob(file.path(D, "*", "go_bp.rds")), function(f) {
  x <- readRDS(f)
  if (is.null(names(x))) names(x) <- c("link", "term", "sets")
  ids <- names(x$sets)
  # a library whose names are shifted against its ids (rno, bta, gga before the 2026-11-17 switch to the GO 2025-07-22 build)
  if (mean(tolower(x$term) == tolower(nm[ids]), na.rm = TRUE) < 0.5) { cat("skipped, names do not match the ids:", f, "\n"); return(NULL) }
  ids <- ifelse(ids %in% names(now) & !ids %in% bp[lengths(par[bp]) > 0], now[ids], ids)
  do.call(rbind, lapply(seq_along(ids), function(i) {
    cg <- if (ids[i] %in% bp) intersect(anc(ids[i]), cats) else character()
    if (length(cg)) data.frame(term = x$term[i], category = nm[cg], size = as.integer(size[cg]), stringsAsFactors = FALSE)
  }))
}))
# and the slim terms themselves, so a region of the map can sit inside the one above it (mitotic cell cycle in cell cycle)
out <- unique(rbind(out, do.call(rbind, lapply(cats, function(x) { cg <- intersect(anc(x), cats)
  data.frame(term = nm[[x]], category = nm[cg], size = as.integer(size[cg]), stringsAsFactors = FALSE) }))))
out <- out[order(out$term, out$size, out$category), ]
dest <- file.path(D, "go_bp_slim.csv")
writeLines(paste0("# GO ", release, " (go-basic.obo); slim BP terms of goslim_generic and goslim_agr; tools/build_go_bp_slim.R"), dest)
suppressWarnings(utils::write.table(out, dest, sep = ",", row.names = FALSE, append = TRUE, qmethod = "double"))
cat(length(unique(out$term)), "terms,", length(unique(out$category)), "categories ->", dest, "\n")
