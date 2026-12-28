#!/usr/bin/env Rscript
# =============================================================================
# Human-GEM pathway maps (Metabolic Atlas: github.com/xia-lab/MetabolicAtlas, pathways_humangem, Escher maps) for the
# pathway map viewer and the 3D overview, in the Reactome diagrams' compact format (build_reactome_maps.R) so the same
# renderers draw them: resources/data/metatlas_pws/<map>.json + index.json (map -> [map, name]). And the human set
# libraries the pathway pages test them with, each map's set being what it draws: hsa/metatlas.rds (genes, Entrez),
# hsa/metatlasm.rds (KEGG compounds) and hsa/metatlas_integ.rds (both, MOGSA).
#
#   metabolite node -> node k "c", ids: KEGG compound (Human-GEM's metabolites.tsv, by BiGG / Recon3D / MAM / HMR id;
#                      HMDB through compound_db.rds when Human-GEM has no KEGG id)
#   reaction        -> rx at its midmarker: in / out the metabolite nodes its segments join (by stoichiometry), cat an
#                      enzyme box (k "g", ids: Entrez, labelled with the symbols) at the reaction's label
#   Escher's curved segments are drawn straight.
#
# Usage (from resources/data):
#   Rscript ../rscripts/OmicsAnalystR/tools/build_metatlas_maps.R <MetabolicAtlas/pathways_humangem> <Human-GEM/model>
#   the Human-GEM dir: metabolites.tsv, genes.tsv and Human-GEM.yml (github.com/SysBioChalmers/Human-GEM, model/).
# Metabolic Atlas maps: MIT. Human-GEM: CC BY 4.0. Rebuild after either changes.
# =============================================================================
suppressMessages(library(jsonlite))
args <- commandArgs(TRUE); if (length(args) < 2) stop("usage: build_metatlas_maps.R <pathways_humangem dir> <Human-GEM model dir>")
MAPS <- args[1]; GEM <- args[2]; OUT <- "metatlas_pws"
dir.create(OUT, showWarnings = FALSE)

tsv <- function(f) utils::read.delim(file.path(GEM, f), colClasses = "character", quote = "", na.strings = "")
met <- tsv("metabolites.tsv"); gen <- tsv("genes.tsv"); cmp <- readRDS("compound_db.rds")
ens <- readRDS("hsa/entrez_embl_gene.rds")
ens2ent <- setNames(as.character(ens$gene_id), as.character(ens$accession))
gm <- !is.na(gen$geneEntrezID) & !gen$genes %in% names(ens2ent)   # Human-GEM's own Entrez for genes the app's table lacks
ens2ent <- c(ens2ent, setNames(gen$geneEntrezID[gm], gen$genes[gm]))
ens2sym <- setNames(ifelse(is.na(gen$geneSymbols), gen$genes, sub(";.*", "", gen$geneSymbols)), gen$genes)

# a metabolite's KEGG ids by every id a map may name it with (no compartment, lower case): Human-GEM's KEGG, else its
# HMDB's in compound_db
hmdb2kegg <- setNames(as.character(cmp$kegg_id), as.character(cmp$hmdb_id)); hmdb2kegg <- hmdb2kegg[!is.na(hmdb2kegg) & nzchar(hmdb2kegg)]
kegg <- lapply(seq_len(nrow(met)), function(i) {
  k <- met$metKEGGID[i]; if (!is.na(k)) return(strsplit(k, ";", fixed = TRUE)[[1]])
  h <- met$metHMDBID[i]; if (is.na(h)) return(character(0))
  unname(hmdb2kegg[intersect(strsplit(h, ";", fixed = TRUE)[[1]], names(hmdb2kegg))])
})
keys <- lapply(seq_len(nrow(met)), function(i) {
  v <- c(met$metsNoComp[i], unlist(strsplit(c(met$metBiGGID[i], met$metRecon3DID[i]), ";", fixed = TRUE)),
         sub("[a-z]$", "", met$metHMR2ID[i]))
  unique(tolower(v[!is.na(v) & nzchar(v)]))
})
key2kegg <- tapply(rep(kegg, lengths(keys)), unlist(keys), function(l) unique(unlist(l)), simplify = FALSE)
metKegg <- function(id) {   # odecoa[c], MAM01911[c], h2o_c, M00310_c, C14770_c
  b <- tolower(sub("(\\[[a-z]+\\]|_[a-z])$", "", id))
  if (grepl("^c[0-9]{5}$", b)) return(toupper(b))
  k <- key2kegg[[b]]; if (is.null(k)) character(0) else k
}

# the model's subsystem names (its YAML's "- subsystem:" items, read line-wise): a map is named by the one its file name
# spells (Acyl_CoA_hydrolysis: Acyl-CoA hydrolysis), else by its file name (7 of 60, Human-GEM 2.x merged them)
yl <- readLines(file.path(GEM, "Human-GEM.yml"))
subsys <- unique(gsub("^\\s+- |\"", "", yl[grep("^    - subsystem:", yl) + 1L]))
key <- function(s) gsub("[^a-z0-9]", "", tolower(s))

nodeBox <- function(l, primary) {   # the viewer's 10 px font: about 6 px a character
  if (primary) c(w = min(120, max(36, 6 * nchar(l) + 12)), h = 22) else c(w = min(90, max(22, 5 * nchar(l) + 8)), h = 16)
}
geneLabel <- function(sym) if (length(sym) <= 2) paste(sym, collapse = ", ") else paste0(sym[1], ", ", sym[2], " +", length(sym) - 2)

index <- list(); libG <- list(); libM <- list(); terms <- character(0); unmapped <- character(0)
for (f in sort(list.files(MAPS, "\\.json$", full.names = TRUE))) {
  id <- sub("\\.json$", "", basename(f))
  m <- fromJSON(f, simplifyVector = FALSE)[[1]]
  N <- m$nodes; R <- m$reactions
  name <- subsys[match(key(id), key(subsys))]; if (is.na(name)) name <- gsub("_", " ", id)
  nodes <- list(); mets <- character(0)
  for (k in names(N)) {
    n <- N[[k]]; if (n$node_type != "metabolite") next
    ids <- metKegg(n$bigg_id); if (!length(ids)) unmapped <- c(unmapped, n$bigg_id)
    b <- nodeBox(n$name, isTRUE(n$node_is_primary))
    nodes[[length(nodes) + 1L]] <- list(id = paste0("n", k), k = "c", rc = "Chemical", x = round(n$x), y = round(n$y),
                                        w = b[["w"]], h = b[["h"]], l = n$name, ids = I(ids))
    mets <- c(mets, ids)
  }
  rx <- list(); genes <- character(0)
  for (rk in names(R)) {
    r <- R[[rk]]
    sg <- r$segments; ends <- unique(unlist(lapply(sg, function(s) c(s$from_node_id, s$to_node_id))))
    mid <- Filter(function(e) identical(N[[e]]$node_type, "midmarker"), ends); if (!length(mid)) next
    ms <- Filter(function(e) identical(N[[e]]$node_type, "metabolite"), ends)
    coef <- setNames(vapply(r$metabolites, function(x) as.numeric(x$coefficient), 0), vapply(r$metabolites, `[[`, "", "bigg_id"))
    side <- coef[vapply(ms, function(e) N[[e]]$bigg_id, "")]
    eg <- unique(c(vapply(r$genes, `[[`, "", "bigg_id"), regmatches(r$gene_reaction_rule %||% "", gregexpr("ENSG[0-9]+", r$gene_reaction_rule %||% ""))[[1]]))   # 22 maps list them in the rule only
    ent <- unique(unname(ens2ent[eg])); ent <- ent[!is.na(ent)]
    cat <- character(0)
    if (length(eg)) {
      s <- unname(ens2sym[eg]); s[is.na(s)] <- eg[is.na(s)]; l <- geneLabel(unique(s))
      nodes[[length(nodes) + 1L]] <- list(id = paste0("g", rk), k = "g", rc = "Enzyme", x = round(r$label_x), y = round(r$label_y),
                                          w = min(110, 6 * nchar(l) + 12), h = 18, l = l, ids = I(ent))
      cat <- paste0("g", rk); genes <- c(genes, ent)
    }
    rx[[length(rx) + 1L]] <- list(id = paste0("r", rk), rid = r$bigg_id, x = round(N[[mid[1]]]$x), y = round(N[[mid[1]]]$y),
      l = paste0(r$name, " (", r$bigg_id, ")"), `in` = I(sprintf("n%s", ms[!is.na(side) & side < 0])),
      out = I(sprintf("n%s", ms[!is.na(side) & side > 0])), cat = I(cat), inh = I(character(0)), act = I(character(0)))
  }
  xs <- vapply(nodes, `[[`, 0, "x"); ys <- vapply(nodes, `[[`, 0, "y")
  out <- list(id = id, title = name, w = diff(range(xs)), h = diff(range(ys)), nodes = nodes, rx = rx,
              links = I(list()), compartments = I(list()), sub = setNames(list(), character(0)))
  writeLines(toJSON(out, auto_unbox = TRUE, null = "null"), file.path(OUT, paste0(id, ".json")))
  index[[id]] <- list(id, name)
  terms[id] <- name; libG[[id]] <- sort(unique(genes)); libM[[name]] <- sort(unique(mets))
}
writeLines(toJSON(index, auto_unbox = TRUE), file.path(OUT, "index.json"))

# the libraries in reactome.rds / reactomem.rds / reactome_integ.rds's shapes (.loadEnrichLib)
saveRDS(list(link = "https://metabolicatlas.org/explore/Human-GEM/gem-browser/subsystem/", term = terms, sets = libG), "hsa/metatlas.rds")
saveRDS(libM, "hsa/metatlasm.rds")
saveRDS(setNames(lapply(names(terms), function(i) union(libG[[i]], libM[[terms[[i]]]])), unname(terms)), "hsa/metatlas_integ.rds")

# self-check: the TCA cycle map draws citrate (C00158) and CS (Entrez 1431) and its sets have them; names are unique
tca <- grep("^Tricarboxylic", names(index), value = TRUE)
d <- fromJSON(file.path(OUT, paste0(tca, ".json")), simplifyVector = FALSE)
allIds <- unlist(lapply(d$nodes, function(n) unlist(n$ids)))
stopifnot(length(index) == length(list.files(MAPS, "\\.json$")), all(c("C00158", "1431") %in% allIds),
          "1431" %in% libG[[tca]], "C00158" %in% libM[[terms[[tca]]]], !anyDuplicated(terms), length(libG[["Bile_acid_biosynthesis"]]) > 10,   # its genes are in the rules only
          all(vapply(d$rx, function(r) length(r[["in"]]) + length(r$out) > 0, TRUE)))
hit <- unlist(lapply(file.path(OUT, paste0(names(index), ".json")), function(p)
  unlist(lapply(fromJSON(p, simplifyVector = FALSE)$nodes, function(n) if (n$k == "c") length(n$ids) > 0))))
cat(length(index), "maps ->", OUT, "; metabolite nodes with a KEGG id:", sum(hit), "/", length(hit),
    "; metabolite ids without one:", length(unique(unmapped)), "\n")
