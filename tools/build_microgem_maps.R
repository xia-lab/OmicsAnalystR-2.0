#!/usr/bin/env Rscript
# =============================================================================
# Microbial GEM pathway maps (MicrobiomeNet's subsystem maps, resources/data/gem_path/subsys*.json: the pathways of its
# 12,400 microbial genome-scale metabolic models, d3flux layout) for the 3D overview, in the Reactome diagrams' compact
# format (build_reactome_maps.R) so the same reader draws them: resources/data/microgem_pws/<map>.json + index.json
# (map -> [map, name]). And the metabolite set library the factor test uses, each map's set being the metabolites it
# draws: microbiome/microgem.rds (name -> KEGG compound ids, HMDB ids for those without one; any organism).
#
#   metabolite (not hidden)  -> node k "c", ids: its KEGG ids and HMDB id (KEGG through compound_db when it has HMDB only)
#   a reaction's cofactors   -> small nodes of their own at the positions the reaction gives them (not in the set)
#   reaction                 -> rx at its point: in / out the nodes of its metabolites by the map's stoichiometry
#                               (no genes: the maps have none). Hubs are skipped, lines drawn straight.
#
# Usage (from resources/data):
#   Rscript ../rscripts/OmicsAnalystR/tools/build_microgem_maps.R <MicrobiomeNet>/src/main/webapp/resources/data/gem_path
# Rebuild after MicrobiomeNet's maps change.
# =============================================================================
suppressMessages(library(jsonlite))
args <- commandArgs(TRUE); if (length(args) < 1) stop("usage: build_microgem_maps.R <MicrobiomeNet gem_path dir>")
MAPS <- args[1]; OUT <- "microgem_pws"; SC <- 2.5   # the maps' units are tight for named boxes (nearest metabolites ~50 apart)
unlink(OUT, recursive = TRUE); dir.create(OUT)   # maps dropped since the last build go too

cmp <- readRDS("compound_db.rds")
hmdbNorm <- function(x) { d <- suppressWarnings(as.integer(sub("^HMDB0*", "", toupper(x)))); ifelse(grepl("^HMDB[0-9]+$", toupper(x)) & !is.na(d), sprintf("HMDB%07d", d), NA) }
hmdb2kegg <- setNames(as.character(cmp$kegg_id), hmdbNorm(as.character(cmp$hmdb_id))); hmdb2kegg <- hmdb2kegg[!is.na(names(hmdb2kegg)) & !is.na(hmdb2kegg) & nzchar(hmdb2kegg)]
ok <- function(v) !is.null(v) && !is.na(v) && nzchar(v) && v != "NaN"
# a metabolite's ids: list(kegg, hmdb); the set key is KEGG, else HMDB (as .fa.met.keys keys the measured metabolites)
metIds <- function(n) {
  k <- if (ok(n$KEGG)) grep("^C[0-9]{5}$", trimws(strsplit(n$KEGG, "[;,]")[[1]]), value = TRUE) else character(0)
  h <- if (ok(n$HMDB)) hmdbNorm(trimws(strsplit(n$HMDB, "[;,]")[[1]])) else character(0); h <- h[!is.na(h)]
  if (!length(k) && length(h)) k <- unique(unname(hmdb2kegg[intersect(h, names(hmdb2kegg))]))
  list(kegg = k, hmdb = h)
}
box <- function(l, primary) {   # the reader's 9 px font: about 5.5 px a character; a long name wraps onto more lines
  w <- if (primary) min(110, max(36, 6 * nchar(l) + 12)) else min(60, max(20, 5 * nchar(l) + 8))
  n <- length(strwrap(l, max(4, floor(w / (9 * 0.55)))))
  c(w = w, h = if (primary) 11 * n + 9 else 14)
}

index <- list(); lib <- list(); unk <- 0; tot <- 0
for (f in sort(list.files(MAPS, "^subsys[0-9]+\\.json$", full.names = TRUE))) {
  id <- sub("\\.json$", "", basename(f))
  m <- fromJSON(f, simplifyVector = FALSE)
  if (identical(m$id, "lowfreq")) next   # MicrobiomeNet's bin of rare reactions, not a pathway
  nodes <- list(); nid <- character(0); set <- character(0)
  for (mt in m$metabolites) {
    mi <- mt$notes$map_info; if (is.null(mi$x) || isTRUE(mi$hidden)) next
    ids <- metIds(mt$notes); b <- box(mt$name, TRUE)
    nodes[[length(nodes) + 1L]] <- list(id = paste0("m", length(nodes)), k = "c", rc = "Chemical", x = round(SC * mi$x), y = round(SC * mi$y),
                                        w = b[["w"]], h = b[["h"]], l = mt$name, ids = I(unique(c(ids$kegg, ids$hmdb))))
    nid[mt$id] <- nodes[[length(nodes)]]$id
    key <- if (length(ids$kegg)) ids$kegg else ids$hmdb
    set <- c(set, key); tot <- tot + 1; if (!length(key)) unk <- unk + 1
  }
  byId <- setNames(m$metabolites, vapply(m$metabolites, `[[`, "", "id"))
  rx <- list()
  for (r in m$reactions) {
    mi <- r$notes$map_info; if (is.null(mi$x)) next
    end <- function(mid) {   # the node a metabolite of this reaction is drawn as: its cofactor node, else its own
      cf <- mi$cofactors[[mid]]; if (!is.null(cf) && is.null(cf$x)) return(NA_character_)   # a cofactor without a place: not drawn
      if (!is.null(cf$x)) {
        l <- cf$display_name %||% mid; b <- box(l, FALSE); ids <- if (!is.null(byId[[mid]])) metIds(byId[[mid]]$notes) else list(kegg = character(0))
        nodes[[length(nodes) + 1L]] <<- list(id = paste0("m", length(nodes)), k = "c", rc = "Chemical", x = round(SC * cf$x), y = round(SC * cf$y),
                                             w = b[["w"]], h = b[["h"]], l = sub("\\[[a-z]+\\]$", "", l), ids = I(unique(unlist(ids))))
        return(nodes[[length(nodes)]]$id)
      }
      unname(nid[mid])   # NA: not drawn (hidden, or not on this map)
    }
    s <- unlist(r$metabolites); e <- vapply(names(s), end, "")
    i <- e[s < 0 & !is.na(e)]; o <- e[s > 0 & !is.na(e)]
    if (!length(i) && !length(o)) next
    rx[[length(rx) + 1L]] <- list(id = paste0("r", length(rx)), rid = r$id, x = round(SC * mi$x), y = round(SC * mi$y),
      l = paste0(r$name, " (", r$id, ")"), `in` = I(unname(i)), out = I(unname(o)), cat = I(character(0)), inh = I(character(0)), act = I(character(0)))
  }
  if (!length(nodes)) next   # every metabolite hidden (Unassigned, Other, Drug metabolism, Cell wall biosynthesis)
  xs <- vapply(nodes, `[[`, 0, "x"); ys <- vapply(nodes, `[[`, 0, "y")
  out <- list(id = id, title = m$id, w = diff(range(xs)), h = diff(range(ys)), nodes = nodes, rx = rx,
              links = I(list()), compartments = I(list()), sub = setNames(list(), character(0)))
  writeLines(toJSON(out, auto_unbox = TRUE, null = "null"), file.path(OUT, paste0(id, ".json")))
  index[[id]] <- list(id, m$id)
  lib[[m$id]] <- sort(unique(set))
}
writeLines(toJSON(index, auto_unbox = TRUE), file.path(OUT, "index.json"))
dir.create("microbiome", showWarnings = FALSE)
saveRDS(lib, "microbiome/microgem.rds")

# self-check: the TCA cycle map draws citrate (C00158) and the set has it; glycolysis's PYK joins pep to pyr; names unique
tca <- names(index)[vapply(index, function(z) z[[2]] == "Citric acid cycle", TRUE)]
d <- fromJSON(file.path(OUT, paste0(tca, ".json")), simplifyVector = FALSE)
stopifnot(length(tca) == 1, "C00158" %in% unlist(lapply(d$nodes, `[[`, "ids")), "C00158" %in% lib[["Citric acid cycle"]],
          !anyDuplicated(names(lib)), length(index) == length(lib), all(lengths(lib) > 0),
          all(vapply(d$rx, function(r) length(r[["in"]]) + length(r$out) > 0, TRUE)))
g <- fromJSON(file.path(OUT, paste0(names(index)[vapply(index, function(z) z[[2]] == "Glycolysis/Gluconeogenesis", TRUE)], ".json")), simplifyVector = FALSE)
pyk <- Filter(function(r) r$rid == "PYK", g$rx)[[1]]; lab <- setNames(vapply(g$nodes, `[[`, "", "l"), vapply(g$nodes, `[[`, "", "id"))
stopifnot("Phosphoenolpyruvate" %in% lab[unlist(pyk[["in"]])], "Pyruvate" %in% lab[unlist(pyk$out)])
cat(length(index), "maps ->", OUT, "; drawn metabolites without a KEGG or HMDB id:", unk, "/", tot,
    "; set sizes:", paste(range(lengths(lib)), collapse = "-"), "\n")

# The maps' taxa, a microbe list's library (the stacked knowledge map): per map, the genera and the species whose models
# mostly (half or more) carry it, from MicrobiomeNet's libs/tax2pathAll.qs (each of its ~12,000 models' pathways) and
# download/MicrobiomeNet_microbe.csv (each model's genus and species; else the name's first one and two words). Names as
# the taxon sets' (their synonyms, taxon_sets.rds); placeholder species (Veillonella sp. 6_1_27) at genus level only.
# -> microbiome/microgem_taxa.rds: list(genus, species) of map name -> taxa (xz: 140 KB, 7.5 MB plain). Second argument: MicrobiomeNet's
# data folder (holding libs/ and download/; on the lab workstation /home/zgy/sqlite/microbiomenet).
if (length(args) > 1) {
  tp <- qs::qread(file.path(args[2], "libs/tax2pathAll.qs")); tp <- unique(tp[tp$subsystem %in% names(lib), c("taxname", "subsystem")])
  lin <- read.csv(file.path(args[2], "download/MicrobiomeNet_microbe.csv")); lin <- lin[!duplicated(lin$strain), ]
  syn <- readRDS("microbiome/taxon_sets.rds")$syn; can <- function(v) { y <- syn[tolower(v)]; unname(ifelse(is.na(y), v, y)) }
  g <- unique(tp$taxname); w <- strsplit(g, " ", fixed = TRUE)
  gen <- lin$genus[match(g, lin$strain)]; sp <- lin$species[match(g, lin$strain)]
  gen[is.na(gen)] <- vapply(w[is.na(gen)], `[`, "", 1); sp[is.na(sp)] <- vapply(w[is.na(sp)], function(v) paste(v[1:2], collapse = " "), "")
  sp[grepl(" (sp|bacterium)\\.?( |$)", sp)] <- NA
  carriers <- function(tx) {   # tx: each model's taxon
    tx <- can(tx); n <- table(tx)
    k <- unclass(table(tx[match(tp$taxname, g)], tp$subsystem)); k <- k / as.numeric(n[rownames(k)])
    s <- lapply(stats::setNames(colnames(k), colnames(k)), function(j) sort(rownames(k)[k[, j] >= 0.5])); s[lengths(s) > 0]
  }
  tl <- list(genus = carriers(gen), species = carriers(sp)); nm <- union(names(tl$genus), names(tl$species))
  saveRDS(tl, "microbiome/microgem_taxa.rds", compress = "xz")
  # self-check: Akkermansia degrades mucin, methanogens make methane, (nearly) every genus runs glycolysis
  stopifnot("Akkermansia muciniphila" %in% tl$species[["Mucin O-glycan degradation"]], "Methanobrevibacter" %in% tl$genus[["Methane metabolism"]],
            length(tl$genus[["Glycolysis/Gluconeogenesis"]]) > 0.9 * length(unique(can(gen))))
  cat("taxa:", length(unique(can(gen))), "genera,", length(unique(stats::na.omit(can(sp)))), "species of", length(g), "models; maps with taxa:", length(nm), "\n")
}
