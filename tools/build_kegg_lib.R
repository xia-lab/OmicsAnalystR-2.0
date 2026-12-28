#!/usr/bin/env Rscript
# =============================================================================
# Rebuild the KEGG pathway libraries under resources/data/<org>/ from the KEGG REST API.
#
#   kegg.rds   genes : list(sets = <pathway id -> gene ids>, term = <pathway names, named by id, same order>, link)
#   keggm.rds  compounds : named list <pathway name -> KEGG compound ids>   (contents kept; outdated names renamed)
#   integ.rds  gene+compound : named list <pathway name -> gene ids + compound ids>, kegg U keggm by name
#
# .loadEnrichLib (and OmicsNetR) name the sets by position: names(sets) <- term. The libraries this replaces
# (2026-11-03) had more sets than terms in a different order, so every pathway carried another pathway's
# genes (e.g. GAPDH under "ABC transporters"). Here sets and term come from the same ids, in the same order.
#
# Gene ids are KEGG's own: NCBI GeneID for most organisms, CELE_ for worm, Dmel_ for fly; microbiome uses
# KEGG orthology (K numbers) on the ko pathway maps.
#
# Usage:  Rscript build_kegg_lib.R <resources/data dir> [work dir]
# =============================================================================
args <- commandArgs(TRUE)
D <- if (length(args) >= 1) args[1] else "../../../data"
W <- if (length(args) >= 2) args[2] else tempdir()
ORGS <- c("hsa", "mmu", "rno", "bta", "cel", "dme", "dre", "gga", "gmx", "microbiome")
LINK <- "https://www.genome.jp/dbget-bin/www_bget?pathway+"
REST <- "https://rest.kegg.jp"

fetch <- function(path, file) {
  f <- file.path(W, file)
  if (!file.exists(f)) { download.file(paste0(REST, path), f, quiet = TRUE); Sys.sleep(1) }
  f
}

# old name -> pathway number, from the term vectors of the libraries being replaced (read before overwriting)
old.num <- unlist(lapply(ORGS, function(o) {
  f <- file.path(D, o, "kegg.rds"); if (!file.exists(f)) return(NULL)
  t <- readRDS(f)$term; if (is.null(names(t))) return(NULL)
  setNames(sub("^[a-z]+", "", names(t)), unname(t))
}))
old.num <- old.num[!duplicated(names(old.num))]
map.list <- read.delim(fetch("/list/pathway", "map.list"), header = FALSE, quote = "", stringsAsFactors = FALSE)
cur.name <- setNames(map.list$V2, sub("^map", "", map.list$V1))         # pathway number -> current name

for (org in ORGS) {
  ko <- org == "microbiome"
  li <- if (ko) map.list else read.delim(fetch(paste0("/list/pathway/", org), paste0(org, ".list")),
                                         header = FALSE, quote = "", stringsAsFactors = FALSE)
  id <- li$V1; nm <- sub(" - [^-]+ \\([^)]*\\)$", "", li$V2)          # drop " - Homo sapiens (human)"
  if (ko) id <- sub("^map", "ko", id)
  lk <- read.delim(fetch(if (ko) "/link/ko/pathway" else paste0("/link/", org, "/pathway"),
                         if (ko) "ko.link" else paste0(org, ".link")), header = FALSE, stringsAsFactors = FALSE)
  lk$V1 <- sub("^path:", "", lk$V1); lk$V2 <- sub("^[a-z]+:", "", lk$V2)
  if (ko) lk <- lk[startsWith(lk$V1, "ko"), ]
  sets <- lapply(split(lk$V2, lk$V1), function(g) sort(unique(g)))
  keep <- id %in% names(sets); id <- id[keep]; nm <- nm[keep]
  lib <- list(sets = sets[id], term = setNames(nm, id), link = LINK)
  dir.create(file.path(D, org), showWarnings = FALSE)
  saveRDS(lib, file.path(D, org, "kegg.rds"))

  km <- file.path(D, org, "keggm.rds")
  if (file.exists(km)) {
    m <- readRDS(km); miss <- setdiff(names(m), nm)
    for (p in miss) { n <- old.num[p]; nn <- if (is.na(n)) NA else cur.name[n]
      if (!is.na(nn) && !(nn %in% names(m))) names(m)[names(m) == p] <- nn }
    saveRDS(m, km)
    g <- setNames(lib$sets, nm); all <- union(names(g), names(m))
    saveRDS(setNames(lapply(all, function(p) unique(c(g[[p]], m[[p]]))), all), file.path(D, org, "integ.rds"))
  }
  cat(sprintf("%-10s %d pathways, %d genes\n", org, length(lib$sets), length(unique(unlist(lib$sets)))))
}
