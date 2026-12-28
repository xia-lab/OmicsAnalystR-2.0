#!/usr/bin/env Rscript
# =============================================================================
# Build resources/data/microbiome/taxon_sets.rds from MicrobiomeAnalyst's taxon set libraries (TSEA; resources/libs/tsea/
# of the MicrobiomeAnalyst web app: BugSigDB, cMD3, GMrepo, MASI, ... curated there).
#
#   list(genus   = list(<library name> = named list <set name -> member taxa>),
#        species, strain = (the same, species- and strain-level files),
#        mixed   = (the same, the original libraries: genus, species and strain names side by side),
#        syn     = named chr <lower-case name -> current NCBI name>, only the names that reach a library member,
#        source  = the MicrobiomeAnalyst commit the files came from)
#
# Members are put under their current NCBI names with MicrobiomeAnalyst's own synonym table (tsea_name_synonyms.rds), as
# its loader does (.tsea.load.lib); a set name repeated in a file is one set (members united). The libraries keep
# MicrobiomeAnalyst's names. Read by .fa.taxon.libs (util_factor_atlas.R).
#
# Usage:  Rscript build_taxon_sets.R <MicrobiomeAnalyst checkout> [resources/data dir]
# =============================================================================
args <- commandArgs(TRUE)
if (length(args) < 1) stop("Usage: Rscript build_taxon_sets.R <MicrobiomeAnalyst checkout> [resources/data dir]")
MA <- args[1]
D <- if (length(args) >= 2) args[2] else "../../../data"
src <- file.path(MA, "src/main/webapp/resources/libs/tsea")
stopifnot(dir.exists(src), dir.exists(file.path(D, "microbiome")))

LIBS <- c("Host-intrinsic taxon sets"        = "tsea_host_int",
          "Host-extrinsic taxon sets"        = "tsea_host_ext",
          "Host-diet taxon sets"             = "tsea_host_diet_lifestyle",
          "Host-medication taxon sets"       = "tsea_host_medication",
          "Host genetics taxon sets"         = "tsea_host_snps",   # mixed level: tsea_host_snps_new.csv
          "Environmental taxon sets"         = "tsea_environment",
          "Microbiome-metabolite taxon sets" = "taxon_metabolite_tsea",
          "Microbiome-intrinsic taxon sets"  = "tsea_microbiome_int",
          "Food matrix taxon sets"           = "tsea_food_matrix")

syn <- readRDS(file.path(src, "tsea_name_synonyms.rds"))
syn <- stats::setNames(syn$canonical, syn$name)
tidy <- function(x){   # as MicrobiomeAnalyst's .tidy.taxon.name
  x <- sub("^[a-z]__", "", trimws(as.character(x)))
  x <- gsub("_", " ", x, fixed = TRUE)
  x <- gsub("^[\"']+|[\"']+$", "", x)
  gsub("[[:space:]]+", " ", x)
}
canon <- function(x){ x <- tidy(x); y <- syn[tolower(x)]; ifelse(is.na(y), x, y) }

read.lib <- function(f){
  d <- utils::read.csv(f, check.names = FALSE, stringsAsFactors = FALSE, na.strings = character(0), encoding = "UTF-8")
  m <- lapply(strsplit(d$member, "; ", fixed = TRUE), function(v) unique(canon(v[nzchar(v)])))
  s <- lapply(split(m, factor(d$name, levels = unique(d$name))), function(v) unique(unlist(v, use.names = FALSE)))
  s[lengths(s) > 0]
}

out <- list(genus = list(), species = list(), strain = list(), mixed = list())
for (lv in names(out)) for (ln in names(LIBS)) {
  f <- file.path(src, if (lv != "mixed") paste0(LIBS[[ln]], "_", lv, ".csv") else if (LIBS[[ln]] == "tsea_host_snps") "tsea_host_snps_new.csv" else paste0(LIBS[[ln]], ".csv"))
  if (file.exists(f)) out[[lv]][[ln]] <- read.lib(f)
}
voc <- unique(unlist(out[c("genus", "species", "strain", "mixed")], use.names = FALSE))
out$syn <- syn[syn %in% voc & names(syn) != tolower(syn)]
out$source <- tryCatch(system2("git", c("-C", MA, "log", "-1", "--format=%h", "--", "src/main/webapp/resources/libs/tsea"), stdout = TRUE),
                       error = function(e) NA_character_)
saveRDS(out, file.path(D, "microbiome", "taxon_sets.rds"))
for (lv in c("genus", "species", "strain", "mixed")) for (ln in names(out[[lv]]))
  cat(sprintf("%-8s %-34s %5d sets\n", lv, ln, length(out[[lv]][[ln]])))
cat("synonyms:", length(out$syn), " source:", out$source, "\n")
