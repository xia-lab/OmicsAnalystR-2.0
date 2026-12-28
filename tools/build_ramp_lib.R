#!/usr/bin/env Rscript
# =============================================================================
# Build RaMP-DB pathway libraries for OmicsAnalyst's multi-omics pathway module.
#
# Produces three .rds files in the SAME format the app's KEGG libraries use, so
# PerformMultiGSEA can consume RaMP with no code change
# beyond the `database = "ramp"` switch already wired in gsea_utils.R:
#
#   ramp.rds        genes/proteins : list(sets = <pathway -> Entrez ids>, term, link)   (matches kegg.rds)
#   rampm.rds       metabolites    : named list <pathway -> KEGG compound ids>           (matches keggm.rds)
#   ramp_integ.rds  gene+metabolite: named list <pathway -> Entrez + KEGG compound ids>  (matches integ.rds)
#
# RaMP is human-focused, so these are written under resources/data/hsa/.
#
# --- Getting the RaMP SQLite ---------------------------------------------------
# RaMP ships a downloadable SQLite dump. Easiest route via the R package:
#   install.packages("BiocManager"); BiocManager::install("RaMP")   # or remotes::install_github("ncats/RaMP-DB")
#   RaMP::RaMP()   # downloads the latest SQLite to the RaMP cache dir; note the path it prints
# ...or download the .sqlite release directly from https://github.com/ncats/RaMP-DB (releases)
# then point RAMP_SQLITE below at it.
#
# Usage:
#   Rscript build_ramp_lib.R  /path/to/ramp.sqlite  /path/to/OmicsAnalyst/.../resources/data/hsa
# =============================================================================

suppressMessages({ library(DBI); library(RSQLite) })

args <- commandArgs(trailingOnly = TRUE)
RAMP_SQLITE <- if (length(args) >= 1) args[1] else Sys.getenv("RAMP_SQLITE", "ramp.sqlite")
OUT_DIR     <- if (length(args) >= 2) args[2] else "."

# Which RaMP pathway sources to include. RaMP aggregates several; for a KEGG-complement
# we favour the CC0 sources that carry BOTH genes and metabolites. Adjust as desired.
KEEP_SOURCES <- c("reactome", "wikipathways", "hmdb")   # lower-case; set to NULL to keep all
MIN_SET <- 5L; MAX_SET <- 500L                          # pathway size filter (features)

stopifnot(file.exists(RAMP_SQLITE))
con <- dbConnect(RSQLite::SQLite(), RAMP_SQLITE)
on.exit(dbDisconnect(con), add = TRUE)

cat("Tables:", paste(dbListTables(con), collapse = ", "), "\n")

# pathway: pathwayRampId, sourceId, type, pathwayCategory, pathwayName
pw <- dbGetQuery(con, "SELECT pathwayRampId, sourceId, type, pathwayName FROM pathway")
# analytehaspathway: rampId (analyte), pathwayRampId, pathwaySource
ahp <- dbGetQuery(con, "SELECT rampId, pathwayRampId, pathwaySource FROM analytehaspathway")
# source: rampId (analyte), sourceId (external id), IDtype, geneOrCompound
src <- dbGetQuery(con, "SELECT rampId, sourceId, IDtype, geneOrCompound FROM source")

# optional source filter
if (!is.null(KEEP_SOURCES)) {
  pw  <- pw[tolower(pw$type) %in% KEEP_SOURCES, , drop = FALSE]
}
pw$pathwayName <- trimws(pw$pathwayName)
pw <- pw[nzchar(pw$pathwayName), , drop = FALSE]

# analyte rampId -> external id, split by the ID type the app expects:
#   genes -> Entrez ; metabolites -> KEGG compound
gene.src <- src[src$geneOrCompound == "gene" & tolower(src$IDtype) == "entrez", ]
gene.src$eid <- sub("^entrez:", "", gene.src$sourceId, ignore.case = TRUE)
met.src  <- src[src$geneOrCompound == "compound" & tolower(src$IDtype) == "kegg", ]
met.src$kid <- sub("^kegg:", "", met.src$sourceId, ignore.case = TRUE)

gene.by.ramp <- split(gene.src$eid, gene.src$rampId)
met.by.ramp  <- split(met.src$kid,  met.src$rampId)

# join analyte->pathway with pathway names, keep only pathways we filtered in
ahp <- ahp[ahp$pathwayRampId %in% pw$pathwayRampId, , drop = FALSE]
ahp$pwname <- pw$pathwayName[match(ahp$pathwayRampId, pw$pathwayRampId)]

# accumulate members per pathway NAME (collapsing source-duplicated pathways)
gene.sets <- list(); met.sets <- list()
for (i in seq_len(nrow(ahp))) {
  nm <- ahp$pwname[i]; rid <- ahp$rampId[i]
  g <- gene.by.ramp[[rid]]; if (length(g)) gene.sets[[nm]] <- union(gene.sets[[nm]], g)
  m <- met.by.ramp[[rid]];  if (length(m)) met.sets[[nm]]  <- union(met.sets[[nm]],  m)
}

sizeFilter <- function(l) l[vapply(l, function(x) { n <- length(unique(x)); n >= MIN_SET && n <= MAX_SET }, logical(1))]
gene.sets <- sizeFilter(lapply(gene.sets, unique))
met.sets  <- sizeFilter(lapply(met.sets,  unique))

# combined integ set = genes (Entrez) + metabolites (KEGG) per shared pathway name
all.nm <- union(names(gene.sets), names(met.sets))
integ.sets <- setNames(lapply(all.nm, function(nm) unique(c(gene.sets[[nm]], met.sets[[nm]]))), all.nm)
integ.sets <- sizeFilter(integ.sets)

cat(sprintf("gene sets: %d | metabolite sets: %d | integ sets: %d\n",
            length(gene.sets), length(met.sets), length(integ.sets)))

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
# ramp.rds mirrors kegg.rds: list(sets=..., term=..., link=...)
saveRDS(list(sets = gene.sets, term = names(gene.sets), link = "https://rampdb.nih.gov/"),
        file.path(OUT_DIR, "ramp.rds"))
# rampm.rds mirrors keggm.rds: a plain named list of metabolite (KEGG) ids
saveRDS(met.sets, file.path(OUT_DIR, "rampm.rds"))
# ramp_integ.rds mirrors integ.rds: a plain named list of mixed gene+metabolite ids
saveRDS(integ.sets, file.path(OUT_DIR, "ramp_integ.rds"))
cat("Wrote ramp.rds, rampm.rds, ramp_integ.rds to ", OUT_DIR, "\n")
