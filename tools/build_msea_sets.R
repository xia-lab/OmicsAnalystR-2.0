#!/usr/bin/env Rscript
# =============================================================================
# Build resources/data/metabolites/msea_sets.rds from MetaboAnalyst's metabolite set libraries (MSEA; resources/libs/msets/
# of the MetaboAnalyst web app: SMPDB, RaMP, disease signatures by biofluid, chemical classes, ...).
#
#   list(libs   = list(<library name> = named list <set name -> member keys>),
#        codes  = named chr <library name -> MetaboAnalyst's file name> (the viewers' menus send "msea_<file name>"),
#        source = the MetaboAnalyst commit the files came from)
#
# MetaboAnalyst lists members by compound name; each becomes the key a measured metabolite gets (.fa.met.keys,
# util_factor_atlas.R): its KEGG id, else its HMDB id (HMDB + 7 digits). Names are resolved with MetaboAnalyst's master
# compound table; for a compound that OmicsAnalyst's own compound_db.rds also holds (by HMDB id), that table's KEGG id
# decides, so both sides give it the same key. KEGG means a compound id (C + 5 digits): drug (D) and glycan (G) ids fall
# back to HMDB. Members with neither id are dropped, as are sets left with fewer than 3.
# KEGG and WikiPathways are not copied: OmicsAnalyst has its own per-organism keggm / wikipathwaysm libraries.
#
# Usage:  Rscript build_msea_sets.R <MetaboAnalyst checkout> [resources/data dir]
# =============================================================================
args <- commandArgs(TRUE)
if (length(args) < 1) stop("Usage: Rscript build_msea_sets.R <MetaboAnalyst checkout> [resources/data dir]")
MA <- args[1]
D <- if (length(args) >= 2) args[2] else "../../../data"
src <- file.path(MA, "src/main/webapp/resources/libs")
stopifnot(dir.exists(file.path(src, "msets")), dir.exists(file.path(D, "metabolites")))

# library name on the pages = MetaboAnalyst's menu (Secure/enrichment/EnrichParamView.xhtml), shortened
LIBS <- c("SMPDB pathways"            = "smpdb_pathway",
          "RaMP pathways"             = "RaMP_pathway",
          "Drug pathways"             = "drug",
          "Lipid pathways"            = "lipid_pathway",
          "Gut bacteria pathways"     = "kegg_gutbac",
          "Gut bacteria + host pathways" = "kegg_gutbachsa",
          "Diseases (blood)"          = "blood",
          "Diseases (urine)"          = "urine",
          "Diseases (CSF)"            = "csf",
          "Diseases (feces)"          = "fecal",
          "Chemical super classes"    = "super_class",
          "Chemical main classes"     = "main_class",
          "Chemical sub classes"      = "sub_class",
          "SNP-associated"            = "snp",
          "Exposures"                 = "exposure",
          "Predicted"                 = "predicted",
          "Locations"                 = "location",
          "Microbial transformations" = "micro_transformation_std",
          "Food groups"               = "food_composition_std")

hnorm <- function(x){
  d <- suppressWarnings(as.integer(sub("^HMDB0*", "", toupper(x))));
  ifelse(grepl("^HMDB[0-9]+$", toupper(x)) & !is.na(d), sprintf("HMDB%07d", d), NA_character_);
}
ok <- function(v) !is.na(v) & nzchar(v)
kegg <- function(x){ x <- gsub("[^A-Z0-9]", "", toupper(x)); ifelse(grepl("^C[0-9]{5}$", x), x, NA_character_) }   # compounds only (not D drugs, G glycans)

master <- qs2::qs_read(file.path(src, "master_compound_db.qs"))
own <- readRDS(file.path(D, "compound_db.rds"))   # OmicsAnalyst's: what a measured metabolite is matched with
own.kegg <- setNames(kegg(own$kegg_id), hnorm(own$hmdb_id))
hm <- hnorm(master$hmdb_id)
key <- ifelse(ok(kegg(master$kegg_id)), kegg(master$kegg_id), hm)
known <- !is.na(hm) & hm %in% names(own.kegg)
key[known] <- ifelse(is.na(own.kegg[hm[known]]), hm[known], own.kegg[hm[known]])
key.of <- setNames(key, tolower(master$name))
key.of <- key.of[!duplicated(names(key.of)) & !is.na(key.of)]

libs <- list()
for (nm in names(LIBS)) {
  x <- qs2::qs_read(file.path(src, "msets", paste0(LIBS[[nm]], ".qs")))
  mem <- strsplit(x$member, "; ", fixed = TRUE)
  k <- unname(key.of[match(tolower(trimws(unlist(mem))), names(key.of))])
  sets <- lapply(split(k, factor(rep(seq_along(mem), lengths(mem)), levels = seq_along(mem))), function(v) unique(stats::na.omit(v)))
  names(sets) <- x$name
  sets <- sets[lengths(sets) >= 3 & !is.na(names(sets)) & nzchar(names(sets))]
  sets <- tapply(sets, names(sets), function(s) unique(unlist(s)), simplify = FALSE)   # a name repeated in a file is one set
  libs[[nm]] <- lapply(sets, as.character)
  n <- length(unique(unlist(mem)))
  cat(sprintf("%-30s %5d sets  %6d of %6d member names keyed\n", nm, length(libs[[nm]]),
              sum(tolower(unique(unlist(mem))) %in% names(key.of)), n))
}
commit <- tryCatch(system2("git", c("-C", MA, "log", "-1", "--format=%h"), stdout = TRUE), error = function(e) NA_character_)
out <- list(libs = libs, codes = LIBS, source = paste("MetaboAnalyst", commit))
f <- file.path(D, "metabolites", "msea_sets.rds")
saveRDS(out, f)
cat("wrote", f, format(file.size(f) / 2^20, digits = 3), "MB\n")
