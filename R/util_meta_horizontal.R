##################################################
## R scripts for OmicsAnalyst
## Description: Horizontal integration (meta-analysis) -- study upload, ID mapping,
##              comparison harmonization and integrity check.
##
## Unlike the vertical workflow, studies share FEATURES but not samples, and each
## study carries its own metadata. State therefore lives in its own file
## (meta.set.qs) instead of rdt.set.qs / the shared meta.info.
##
## meta.set:
##   studies   named list; each: name, file, data (features x samples, numeric matrix
##             with raw IDs), meta (samples x factors data.frame, all character),
##             mapped (features x samples with mapped IDs, or NULL), mapRate,
##             idType (per-study override; "" = use settings$idType),
##             factor, ref, case (labels of the chosen factor)
##   settings  omics, org, idType (default ID type for studies without an override)
##
## Sourced on demand (RDataUtils), not part of the compiled LoadScripts set.
###################################################

.meta.set.file <- "meta.set.qs"
.meta.pooled.file <- "meta_pooled_pca.qs"   # pooled PCA scores from the integrity check
.meta.qcplot.file <- "meta_qc_plots.qs"     # its per-study PCAs and feature overlap, for their static plots (PlotMetaStudyPCA, PlotMetaOverlap)

.meta.get <- function() {
  if (file.exists(.meta.set.file)) qs::qread(.meta.set.file)
  else list(studies = list(), settings = list(omics = "rna_b", org = "NA", idType = "NA"))
}
.meta.put <- function(ms) { qs::qsave(ms, .meta.set.file); invisible(1L) }

.meta.msg <- function(msg) { msg.vec <<- msg; invisible(0L) }

# Labels that usually denote the reference arm of a comparison.
.meta.ref.pattern <- "^(control|controls|ctrl|ctl|con|normal|healthy|hc|wt|wild[ _-]?type|baseline|untreated|vehicle|sham|mock|reference|ref|none|non[ _-]?diseased?|negative|neg)$"

# ---------------------------------------------------------------- reading
# Data table: first column = feature IDs, header = sample names. Rows whose first cell
# starts with "#" before the numeric block are metadata rows (ExpressAnalyst format,
# e.g. "#CLASS"); "#NAME" in the header cell is accepted.
.meta.read.table <- function(path) {
  suppressMessages(library(data.table))
  why <- TidyUploadFile(path)   # proc_utils.R
  if (nzchar(why)) stop(sprintf("%s: %s", basename(path), why))
  dt <- tryCatch(fread(path, header = TRUE, data.table = FALSE, check.names = FALSE,
                       colClasses = "character", na.strings = c("", "NA", "NaN", "null")),
                 error = function(e) NULL)
  if (is.null(dt) || ncol(dt) < 3)
    stop(sprintf("Could not read '%s' as a table (need a feature column plus at least 2 samples; use .csv, .txt or .tsv).",
                 basename(path)))
  ids <- as.character(dt[[1]])
  is.meta <- !is.na(ids) & startsWith(ids, "#")
  if (all(is.meta)) stop(sprintf("%s: no features were found below the header.", basename(path)))
  if (length(an <- .annot.cols(dt[!is.meta, , drop = FALSE]))) {   # a description, a chromosome: not samples
    .tidy.add(path, sprintf("text column%s not samples, left out: %s", if (length(an) > 1) "s" else "", .some(colnames(dt)[an])))
    dt <- dt[, -an, drop = FALSE]
  }
  mrows <- dt[is.meta, -1, drop = FALSE]
  mlabs <- sub("^#", "", ids[is.meta])
  dt <- dt[!is.meta, , drop = FALSE]; ids <- ids[!is.meta]
  smpl <- colnames(dt)[-1]
  if (length(dup <- .dup.samples(smpl))) stop(sprintf("%s: %s", basename(path), dup))
  X <- suppressWarnings(apply(as.matrix(dt[, -1, drop = FALSE]), 2, as.numeric))
  if (is.null(dim(X))) X <- matrix(X, nrow = 1)
  dimnames(X) <- list(ids, smpl)
  ok <- !is.na(ids) & nzchar(ids) & rowSums(is.finite(X)) > 0
  X <- X[ok, , drop = FALSE]
  if (nrow(X) < 10) stop(sprintf("'%s' has fewer than 10 numeric features.", basename(path)))
  if (anyDuplicated(rownames(X))) X <- .meta.collapse(X, rownames(X))
  meta <- NULL
  if (nrow(mrows)) {
    mlabs[toupper(mlabs) == "CLASS"] <- "Class"
    meta <- as.data.frame(t(as.matrix(mrows)), stringsAsFactors = FALSE)
    colnames(meta) <- make.unique(mlabs)
    rownames(meta) <- smpl
  }
  list(X = X, meta = meta)
}

# Average rows sharing an ID.
.meta.collapse <- function(X, ids) {
  keep <- !is.na(ids)
  X <- X[keep, , drop = FALSE]; ids <- ids[keep]
  s <- rowsum(ifelse(is.finite(X), X, 0), ids, reorder = FALSE)
  n <- rowsum(ifelse(is.finite(X), 1, 0), ids, reorder = FALSE)
  out <- s / n
  out[n == 0] <- NA
  out
}

# Metadata file: first column = sample IDs, other columns = factors.
.meta.read.meta <- function(path) {
  suppressMessages(library(data.table))
  why <- TidyUploadFile(path)
  if (nzchar(why)) stop(sprintf("%s: %s", basename(path), why))
  m <- tryCatch(fread(path, header = TRUE, data.table = FALSE, check.names = FALSE, colClasses = "character"),
                error = function(e) NULL)
  if (is.null(m) || ncol(m) < 2) stop(sprintf("Could not read metadata '%s' (need sample IDs plus at least one factor).", basename(path)))
  ids <- as.character(m[[1]])
  if (anyDuplicated(ids)) stop(sprintf("Metadata '%s' has duplicate sample IDs.", basename(path)))
  m <- m[, -1, drop = FALSE]
  rownames(m) <- ids
  m
}

.meta.add <- function(ms, name, X, meta, file) {
  if (is.null(meta) || !ncol(meta)) stop(sprintf("No metadata found for study '%s': add a #CLASS row or a metadata file.", name))
  common <- intersect(colnames(X), rownames(meta))
  if (length(common) < 4) stop(sprintf("Study '%s': only %d samples match between data and metadata.", name, length(common)))
  X <- X[, common, drop = FALSE]
  meta <- meta[common, , drop = FALSE]
  meta[] <- lapply(meta, function(v) { v <- trimws(as.character(v)); v[v %in% c("", "NA")] <- NA; v })
  name <- make.unique(c(names(ms$studies), name))[length(ms$studies) + 1]
  ms$studies[[name]] <- list(name = name, file = file, data = X, meta = meta, mapped = NULL, mapRate = NA_real_,
                             idType = "", factor = NA_character_, ref = character(0), case = character(0))
  ms
}

#' Remove all studies and settings.
MetaReset <- function() {
  if (file.exists(.meta.set.file)) file.remove(.meta.set.file)
  return(1L)
}

#' Add one study: a data table, with metadata either as #-rows inside it or as a
#' separate file (first column = sample IDs).
MetaAddStudy <- function(name, dataFile, metaFile = "") {
  ms <- .meta.get()
  res <- tryCatch({
    tb <- .meta.read.table(dataFile)
    meta <- tb$meta
    if (nzchar(metaFile)) {
      m2 <- .meta.read.meta(metaFile)
      meta <- if (is.null(meta)) m2 else {
        common <- intersect(rownames(meta), rownames(m2))
        cbind(meta[common, , drop = FALSE], m2[common, setdiff(colnames(m2), colnames(meta)), drop = FALSE])
      }
    }
    if (!nzchar(name)) name <- sub("\\.[^.]*$", "", basename(dataFile))
    .meta.add(ms, name, tb$X, meta, basename(dataFile))
  }, error = function(e) { .meta.msg(conditionMessage(e)); NULL })
  if (is.null(res)) return(0L)
  ms <- MetaSuggestContrast(res, write = FALSE)
  .meta.put(ms)
  return(1L)
}

#' Add several studies from one combined table + one metadata file whose column
#' `studyCol` says which study each sample belongs to.
MetaAddCombined <- function(dataFile, metaFile, studyCol) {
  ms <- .meta.get()
  res <- tryCatch({
    tb <- .meta.read.table(dataFile)
    meta <- .meta.read.meta(metaFile)
    if (!(studyCol %in% colnames(meta))) stop(sprintf("Column '%s' was not found in the metadata.", studyCol))
    common <- intersect(colnames(tb$X), rownames(meta))
    if (length(common) < 8) stop("Fewer than 8 samples match between the table and the metadata.")
    st <- meta[common, studyCol]
    lv <- unique(st[!is.na(st) & nzchar(st)])
    if (length(lv) < 2) stop(sprintf("Column '%s' defines fewer than 2 studies.", studyCol))
    for (s in lv) {
      smp <- common[st == s & !is.na(st)]
      Xs <- tb$X[, smp, drop = FALSE]
      Xs <- Xs[rowSums(is.finite(Xs)) > 0, , drop = FALSE]      # features absent from this study
      ms <- .meta.add(ms, s, Xs, meta[smp, setdiff(colnames(meta), studyCol), drop = FALSE], basename(dataFile))
    }
    ms
  }, error = function(e) { .meta.msg(conditionMessage(e)); NULL })
  if (is.null(res)) return(0L)
  .meta.put(MetaSuggestContrast(res, write = FALSE))
  return(1L)
}

#' Column names of a metadata file (for choosing the study column).
MetaGetMetaColumns <- function(metaFile) {
  m <- tryCatch(.meta.read.meta(metaFile), error = function(e) NULL)
  if (is.null(m)) return(character(0))
  colnames(m)
}

MetaRemoveStudy <- function(name) {
  ms <- .meta.get()
  ms$studies[[name]] <- NULL
  .meta.put(ms)
  return(1L)
}

#' Study information (results page, "Why do the studies disagree?") from a CSV: first column = study name,
#' then one column per variable. Used by the examples; users type it on the page (MetaSetStudyInfo).
MetaSetStudyInfoFile <- function(path) {
  ms <- .meta.get()
  d <- utils::read.csv(path, check.names = FALSE, colClasses = "character")
  nms <- vapply(ms$studies, function(st) st$name, character(1))
  df <- d[match(nms, d[[1]]), -1, drop = FALSE]
  df[is.na(df)] <- ""
  rownames(df) <- nms
  ms$info <- df
  .meta.put(ms)
  1L
}

# ---------------------------------------------------------------- ID mapping
# ID type a study actually uses: its own override, else the shared default.
.meta.study.idtype <- function(st, default) {
  if (!is.null(st$idType) && nzchar(st$idType)) st$idType else default
}

# Best guess of an ID type from the IDs themselves (shown as a hint only).
.meta.guess.idtype <- function(ids) {
  ids <- head(ids[!is.na(ids) & nzchar(ids)], 500)
  if (!length(ids)) return("NA")
  frac <- function(re) mean(grepl(re, ids, perl = TRUE))
  if (frac("^[0-9]+$") > 0.9) return("entrez")
  if (frac("^ENS[A-Z]*G[0-9]+") > 0.8) return("embl_gene")
  if (frac("^[NX][MR]_[0-9]+") > 0.8) return("refseq")
  if (frac("^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})(-[0-9]+)?$") > 0.8) return("uniprot")
  if (frac("^[0-9]+(_[a-z]+)?_at$|_at$|_st$") > 0.5) return("probe")
  if (frac("^[A-Za-z][A-Za-z0-9.-]*$") > 0.8) return("symbol")
  "NA"
}

.meta.idtype.label <- c(entrez = "Entrez IDs", symbol = "gene symbols", embl_gene = "Ensembl gene IDs",
                        refseq = "RefSeq IDs", uniprot = "UniProt accessions", probe = "microarray probe IDs")

#' Set one study's ID type ("" = use the shared setting).
MetaSetStudyIdType <- function(name, idType) {
  ms <- .meta.get(); st <- ms$studies[[name]]
  if (is.null(st)) return(.meta.msg("Unknown study."))
  st$idType <- if (identical(idType, "default")) "" else idType
  st$mapped <- NULL; st$mapRate <- NA_real_          # stale until IDs are mapped again
  ms$studies[[name]] <- st
  .meta.put(ms); return(1L)
}

#' Map every study's feature IDs to Entrez (genes/proteins). Each study uses its own
#' ID type when set (MetaSetStudyIdType), else the shared `idType`. ID type "NA" keeps
#' the uploaded IDs, which then have to agree with the other studies' IDs.
# Compound-DB cache (per R session). The DB and the flattened synonym lookup are built
# ONCE and reused across studies instead of re-read + re-scanned per call -- MetaAnnotate
# runs this once per study, and the old per-call 19k-compound synonym loop (recomputing
# tolower each iteration) made a 4-study annotate take ~3.6 s. Keyed on lib.path so a
# path change (unlikely mid-session) rebuilds.
if (!exists(".meta.cmpd.cache")) .meta.cmpd.cache <- new.env(parent = emptyenv())   # kept: the app sources this file again before each call
.meta.cmpd.load <- function() {
  if (!exists("lib.path")) lib.path <<- "../../data/"
  if (is.null(.meta.cmpd.cache$db) || !identical(.meta.cmpd.cache$path, lib.path)) {
    db <- tryCatch(readRDS(.oa.lib.file("compound_db.rds")), error = function(e) NULL)
    .meta.cmpd.cache$db <- db
    .meta.cmpd.cache$name.lc <- if (is.null(db)) NULL else tolower(db$name)
    # Flatten the synonym list to a lowercased synonym -> compound-index vector (first wins,
    # matching the old loop's compound-order precedence), so lookup is one match() call.
    syn <- tryCatch(readRDS(.oa.lib.file("syn_nms.rds"))$syns.list, error = function(e) NULL)
    if (is.null(syn)) {
      .meta.cmpd.cache$syn.lc <- NULL
    } else {
      idx <- rep(seq_along(syn), lengths(syn))
      nmv <- tolower(unlist(syn, use.names = FALSE))
      keep <- !duplicated(nmv)
      .meta.cmpd.cache$syn.lc <- setNames(idx[keep], nmv[keep])
    }
    .meta.cmpd.cache$path <- lib.path
  }
  .meta.cmpd.cache$db
}

# Map metabolite feature IDs to a canonical common name via the OmicsAnalyst compound DB
# (compound_db.rds; synonyms in syn_nms.rds) -- the same reference MetaboliteMappingExact uses.
# idType: name | hmdb | kegg | pubchem | chebi. Returns one canonical common name per input
# (NA where unmatched). Synonyms collapse to a single common name so the same metabolite
# lines up across studies that named it differently.
.meta.map.compounds <- function(ids, idType) {
  db <- .meta.cmpd.load()
  if (is.null(db)) return(rep(NA_character_, length(ids)))
  if (idType == "name") {
    q <- tolower(ids)
    hit <- match(q, .meta.cmpd.cache$name.lc)                  # exact name first
    todo <- is.na(hit)
    if (any(todo) && !is.null(.meta.cmpd.cache$syn.lc))        # then synonyms (single lookup)
      hit[todo] <- unname(.meta.cmpd.cache$syn.lc[q[todo]])
  } else {
    col <- switch(idType, hmdb = "hmdb_id", kegg = "kegg_id", pubchem = "pubchem_id",
                  chebi = "chebi_id", "hmdb_id")
    hit <- match(tolower(ids), tolower(db[[col]]))
  }
  db$name[hit]
}

MetaAnnotate <- function(omics, org, idType) {
  ms <- .meta.get()
  ms$settings <- list(omics = omics, org = org, idType = idType)
  if (!length(ms$studies)) return(.meta.msg("Add at least one study first."))
  is.met <- identical(omics, "met")
  types <- vapply(ms$studies, .meta.study.idtype, character(1), default = idType)
  # Organism is only needed for gene/protein -> Entrez mapping, not for compounds.
  if (!is.met && any(types != "NA") && org == "NA") return(.meta.msg("Choose the organism to map IDs."))
  data.org <<- org
  for (nm in names(ms$studies)) {
    st <- ms$studies[[nm]]
    ids <- rownames(st$data)
    it <- types[[nm]]
    if (it == "NA") {
      st$mapped <- st$data; st$mapRate <- NA_real_
    } else if (is.met) {
      canon <- .meta.map.compounds(ids, it)
      st$mapRate <- mean(!is.na(canon))
      canon[is.na(canon)] <- ids[is.na(canon)]           # keep unmatched features under their own ID
      st$mapped <- .meta.collapse(st$data, canon)
    } else {
      en <- tryCatch(doGeneIDMapping(ids, org, it), error = function(e) rep(NA_character_, length(ids)))
      en <- as.character(en)
      st$mapRate <- mean(!is.na(en))
      # zero rows (not NULL) when nothing maps: NULL means "not mapped yet"
      st$mapped <- if (any(!is.na(en))) .meta.collapse(st$data, en) else st$data[0, , drop = FALSE]
    }
    ms$studies[[nm]] <- st
  }
  .meta.put(ms)
  rates <- vapply(ms$studies, function(s) s$mapRate, numeric(1))
  # Gene/protein: a total mapping failure is an error (wrong org/ID type). Compounds keep
  # unmatched features as-is, so a low annotation rate is not fatal.
  if (!is.met && any(types != "NA") && all(is.na(rates) | rates == 0))
    return(.meta.msg("No IDs could be mapped. Check the organism and ID type."))
  return(1L)
}

# ---------------------------------------------------------------- comparison
.meta.disc.factors <- function(meta) {
  names(meta)[vapply(meta, function(v) { u <- unique(v[!is.na(v)]); length(u) >= 2 && length(u) <= max(10, length(v) / 2) },
                     logical(1))]
}

.meta.suggest.roles <- function(st, factor, preferred.case = NULL) {
  v <- st$meta[[factor]]; lv <- names(sort(table(v[!is.na(v)]), decreasing = TRUE))
  ref <- lv[grepl(.meta.ref.pattern, tolower(lv))]
  if (!length(ref)) ref <- character(0)
  rest <- setdiff(lv, ref)
  case <- if (!is.null(preferred.case) && any(tolower(rest) %in% tolower(preferred.case)))
    rest[tolower(rest) %in% tolower(preferred.case)][1] else if (length(rest)) rest[1] else character(0)
  if (!length(ref) && length(rest) == 2) { ref <- rest[2]; case <- rest[1] }
  list(ref = ref, case = case)
}

#' Fill in a factor and Reference/Case labels for every study that has none yet:
#' a factor name shared across studies wins, then control-like labels become the
#' reference and the case label most common across studies becomes the case.
MetaSuggestContrast <- function(ms = NULL, write = TRUE) {
  own <- is.null(ms)
  if (own) ms <- .meta.get()
  if (!length(ms$studies)) return(if (own) 1L else ms)
  facs <- lapply(ms$studies, function(s) .meta.disc.factors(s$meta))
  shared <- Reduce(intersect, facs)
  # case labels seen across studies (excluding control-like) -> most frequent first
  allLab <- unlist(lapply(names(ms$studies), function(nm) {
    f <- if (length(shared)) shared[1] else facs[[nm]][1]
    if (is.null(f) || is.na(f)) return(character(0))
    u <- unique(ms$studies[[nm]]$meta[[f]]); u[!is.na(u) & !grepl(.meta.ref.pattern, tolower(u))]
  }))
  pref <- if (length(allLab)) names(sort(table(tolower(allLab)), decreasing = TRUE))[1] else NULL
  for (nm in names(ms$studies)) {
    st <- ms$studies[[nm]]
    if (!is.na(st$factor) && st$factor %in% names(st$meta)) next
    f <- if (length(shared)) shared[1] else if (length(facs[[nm]])) facs[[nm]][1] else NA_character_
    st$factor <- f
    if (!is.na(f)) { r <- .meta.suggest.roles(st, f, pref); st$ref <- r$ref; st$case <- r$case }
    ms$studies[[nm]] <- st
  }
  if (own) { .meta.put(ms); return(1L) }
  ms
}

#' Change one study's factor and re-suggest its labels.
MetaSetStudyFactor <- function(name, factor) {
  ms <- .meta.get(); st <- ms$studies[[name]]
  if (is.null(st) || !(factor %in% names(st$meta))) return(.meta.msg("Unknown study or factor."))
  st$factor <- factor
  r <- .meta.suggest.roles(st, factor); st$ref <- r$ref; st$case <- r$case
  ms$studies[[name]] <- st
  .meta.put(ms); return(1L)
}

#' Set one study's Reference and Case labels (each a ";;"-joined string).
MetaSetStudyRoles <- function(name, ref, case) {
  ms <- .meta.get(); st <- ms$studies[[name]]
  if (is.null(st)) return(.meta.msg("Unknown study."))
  sp <- function(x) { x <- strsplit(x, ";;", fixed = TRUE)[[1]]; x[nzchar(x)] }
  st$ref <- sp(ref); st$case <- sp(case)
  ms$studies[[name]] <- st
  .meta.put(ms); return(1L)
}

#' The scale a study's values are on, set on the Harmonization page ("auto" = detected by .meta.scale): it decides how the
#' study is tested (counts by voom, unlogged intensities after log2, log-scale values as they are).
MetaSetStudyScale <- function(name, scale) {
  ms <- .meta.get(); st <- ms$studies[[name]]
  if (is.null(st)) return(.meta.msg("Unknown study."))
  if (!scale %in% c("auto", "counts", "unlogged intensity", "log scale")) return(.meta.msg("Unknown scale."))
  if (scale %in% c("counts", "unlogged intensity") && any(st$data < 0, na.rm = TRUE))
    return(.meta.msg(sprintf("Study '%s' has negative values, so they cannot be %s.", name, if (scale == "counts") "read counts" else "unlogged intensities")))
  st$scaleSet <- if (scale == "auto") NULL else scale
  ms$studies[[name]] <- st
  .meta.put(ms); return(1L)
}

# the scale a study is analysed on: the one set for it, else the detected one
.meta.study.scale <- function(st) if (is.null(st$scaleSet)) .meta.scale(st$data) else st$scaleSet

# ---------------------------------------------------------------- summary
.meta.scale <- function(X, omics = NULL) {
  v <- X[is.finite(X)]
  if (length(v) > 50000) v <- v[seq(1, length(v), length.out = 50000)]
  if (!length(v)) return("unknown")
  if (is.null(omics)) omics <- tryCatch(.meta.get()$settings$omics, error = function(e) NULL)
  # whole numbers are read counts only for sequencing data; MS peak heights / intensities are often integers too
  if (all(v >= 0) && all(abs(v - round(v)) < 1e-8) && max(v) > 100)
    return(if (isTRUE(omics %in% c("met", "prot"))) "unlogged intensity" else "counts")
  if (min(v) >= 0 && max(v) > 100) return("unlogged intensity")
  if (nrow(X) >= 20 && ncol(X) >= 3) {   # per-feature standardized: log fold changes are in SD units
    r <- X[seq(1, nrow(X), length.out = min(nrow(X), 2000)), , drop = FALSE]
    sds <- apply(r, 1, stats::sd, na.rm = TRUE)
    if (stats::median(abs(rowMeans(r, na.rm = TRUE)), na.rm = TRUE) < 0.05 && abs(stats::median(sds, na.rm = TRUE) - 1) < 0.1) return("z-scored")
  }
  if (any(v < 0) && abs(stats::median(v)) < 1) return("centered / log-ratio")
  "log scale"
}

# ---------------------------------------------------------------- covariates
# Metadata columns of a study that can be adjusted for: not the comparison factor, varying among the
# compared samples, and not a per-sample ID. Continuous = numeric with more than 5 distinct values.
.meta.cov.options <- function(st) {
  if (is.na(st$factor) || !(st$factor %in% names(st$meta))) return(list())
  keep <- st$meta[[st$factor]] %in% c(st$ref, st$case)
  out <- list()
  for (cn in setdiff(names(st$meta), st$factor)) {
    v <- st$meta[[cn]][keep]; u <- unique(v[!is.na(v)])
    if (length(u) < 2) next
    num <- suppressWarnings(as.numeric(u))
    isnum <- all(!is.na(num))
    # numeric columns: continuous when > 5 distinct values, unless the user set the treatment
    cont <- isnum && (if (!is.null(st$catCols)) !(cn %in% st$catCols) else length(u) > 5)
    if (!cont && length(u) == sum(!is.na(v))) next
    out[[length(out) + 1]] <- list(name = cn, type = if (cont) "cont" else "disc", numeric = isnum, nLevels = length(u), nMissing = sum(is.na(v)))
  }
  out
}

# Numeric metadata columns that vary among the compared samples: the user may treat them as
# categories (e.g. dose 0/1/2, or numeric subject IDs for a blocking factor).
.meta.cov.options.all <- function(st) {
  if (is.na(st$factor) || !(st$factor %in% names(st$meta))) return(list())
  keep <- st$meta[[st$factor]] %in% c(st$ref, st$case)
  out <- list()
  for (cn in setdiff(names(st$meta), st$factor)) {
    v <- st$meta[[cn]][keep]; u <- unique(v[!is.na(v)])
    if (length(u) < 2) next
    isnum <- all(!is.na(suppressWarnings(as.numeric(u))))
    cont <- isnum && (if (!is.null(st$catCols)) !(cn %in% st$catCols) else length(u) > 5)
    out[[length(out) + 1]] <- list(name = cn, type = if (cont) "cont" else "disc", numeric = isnum)
  }
  out
}
.meta.numeric.cols <- function(st) vapply(Filter(function(o) o$numeric, .meta.cov.options.all(st)), function(o) o$name, character(1))

# Blocking factors: discrete columns with at least 3 levels, most of them shared by >= 2 compared
# samples (subjects, litters, pairs). duplicateCorrelation cannot estimate a correlation from 2 blocks.
.meta.block.options <- function(st) {
  opts <- Filter(function(o) o$type == "disc" && o$nLevels >= 3, .meta.cov.options(st))
  if (!length(opts)) return(character(0))
  keep <- st$meta[[st$factor]] %in% c(st$ref, st$case)
  nm <- vapply(opts, function(o) o$name, character(1))
  nm[vapply(nm, function(cn) { t <- table(st$meta[[cn]][keep]); mean(t >= 2) >= 0.5 }, logical(1))]
}

#' Covariates (fixed effects) and an optional blocking factor (random effect, limma
#' duplicateCorrelation) for one study. covs: names joined by ";;" ("" = none); block: "" = none.
MetaSetStudyCovariates <- function(name, covs = "", block = "", catCols = NULL) {
  ms <- .meta.get()
  st <- ms$studies[[name]]
  if (is.null(st)) return(.meta.msg(sprintf("Unknown study '%s'.", name)))
  covs <- if (nzchar(covs)) strsplit(covs, ";;", fixed = TRUE)[[1]] else character(0)
  st$covars <- intersect(covs, names(st$meta))
  if (!is.null(catCols))   # numeric columns to treat as categories ("" = none); NULL = keep
    st$catCols <- if (nzchar(catCols)) intersect(strsplit(catCols, ";;", fixed = TRUE)[[1]], names(st$meta)) else character(0)
  st$block <- if (nzchar(block) && block %in% names(st$meta)) block else NA_character_
  ms$studies[[name]] <- st
  .meta.put(ms)
  1L
}

#' JSON summary of all studies (read by MetaUploadBean).
MetaGetSummaryJson <- function() {
  ms <- .meta.get()
  studies <- lapply(ms$studies, function(st) {
    facs <- .meta.disc.factors(st$meta)
    lv <- if (!is.na(st$factor) && st$factor %in% names(st$meta)) {
      t <- table(st$meta[[st$factor]]); lapply(names(t), function(l) list(label = l, n = as.integer(t[[l]]),
        role = if (l %in% st$ref) "ref" else if (l %in% st$case) "case" else "exclude"))
    } else list()
    X <- if (is.null(st$mapped)) st$data else st$mapped
    list(name = st$name, file = st$file, nSamples = ncol(st$data), nFeatures = nrow(st$data),
         nMapped = if (is.null(st$mapped)) NA else nrow(st$mapped),
         mapRate = if (is.na(st$mapRate)) NA else round(st$mapRate, 4),
         idType = if (is.null(st$idType) || !nzchar(st$idType)) "default" else st$idType,
         effectiveIdType = .meta.study.idtype(st, ms$settings$idType),
         guessedIdType = .meta.guess.idtype(rownames(st$data)),
         factors = I(facs), factor = if (is.na(st$factor)) "" else st$factor, levels = lv,
         nRef = if (length(lv)) sum(vapply(lv, function(l) if (l$role == "ref") l$n else 0L, integer(1))) else 0L,
         nCase = if (length(lv)) sum(vapply(lv, function(l) if (l$role == "case") l$n else 0L, integer(1))) else 0L,
         scale = .meta.study.scale(st), scaleDetected = .meta.scale(st$data), scaleSet = if (is.null(st$scaleSet)) "auto" else st$scaleSet,
         covOptions = I(vapply(.meta.cov.options(st), function(o) o$name, character(1))),
         blockOptions = I(.meta.block.options(st)),
         covariates = I(if (is.null(st$covars)) character(0) else st$covars),
         numericOptions = I(.meta.numeric.cols(st)),
         catCols = I(vapply(Filter(function(o) o$numeric && o$type == "disc", .meta.cov.options.all(st)), function(o) o$name, character(1))),
         block = if (is.null(st$block) || is.na(st$block)) "" else st$block)
  })
  jsonlite::toJSON(list(settings = ms$settings, studies = unname(studies)), auto_unbox = TRUE, na = "null", null = "null")
}

# ---------------------------------------------------------------- upload check
# Pairs of studies whose samples carry the same names (at least 3, and half of the smaller study): likely the same subjects
.meta.same.samples <- function(S) {
  out <- list()
  for (i in seq_along(S)) for (j in seq_len(i - 1)) {
    a <- colnames(S[[j]]$data); b <- colnames(S[[i]]$data); n <- length(intersect(a, b))
    if (n >= 3 && n >= 0.5 * min(length(a), length(b))) out[[length(out) + 1]] <- list(a = names(S)[j], b = names(S)[i], n = n)
  }
  out
}

#' The multi-cohort upload page's data check, as the studies are added (JSON: label, text, warn): what can be said before the
#' IDs are mapped. MetaIntegrityCheck, on Harmonization, decides. omics, idType: the page's settings.
MetaUploadCheckJson <- function(omics, idType) {
  S <- .meta.get()$studies; rows <- list()
  if (!length(S)) return("[]")
  add <- function(label, text, warn = FALSE) rows[[length(rows) + 1]] <<- list(label = label, text = text, warn = warn)
  num <- function(n) format(n, big.mark = ",")
  add("Studies", if (length(S) < 2) "One study so far: a meta-analysis needs at least two." else
    sprintf("%d studies, %s samples", length(S), num(sum(vapply(S, function(st) ncol(st$data), 1L)))), length(S) < 2)
  # each study's groups
  bad <- unlist(lapply(S, function(st) {
    v <- if (!is.na(st$factor) && st$factor %in% names(st$meta)) st$meta[[st$factor]] else character(0)
    nr <- sum(v %in% st$ref); nc <- sum(v %in% st$case)
    if (!nr || !nc) paste0(st$name, ": mark its Reference and Case groups")
    else if (min(nr, nc) < 2) sprintf("%s: %d Reference and %d Case, at least 2 of each are needed", st$name, nr, nc)
    else if (min(nr, nc) < 3) sprintf("%s: small groups (%d Reference, %d Case), so its estimates are imprecise", st$name, nr, nc)
  }))
  add("Groups", if (length(bad)) paste0(paste(bad, collapse = ". "), ".") else "Reference and Case are set in every study, at least 3 samples each", length(bad) > 0)
  # one label, opposite roles: the studies' effects would cancel
  low <- function(x) unique(tolower(trimws(x)))
  ref <- lapply(S, function(st) low(st$ref)); cs <- lapply(S, function(st) low(st$case))
  flip <- intersect(unlist(ref), unlist(cs))
  if (length(flip)) add("Direction", sprintf("%s is Reference in %s but Case in %s. Use one direction in every study.", paste0("\"", flip[1], "\""),
    paste(names(S)[vapply(ref, function(r) flip[1] %in% r, TRUE)], collapse = ", "), paste(names(S)[vapply(cs, function(r) flip[1] %in% r, TRUE)], collapse = ", ")), TRUE)
  if (length(S) > 1) {
    # features in every study: only studies with one kind of ID can be compared before the mapping
    types <- vapply(S, .meta.study.idtype, "", default = idType); types[types %in% c("", "default")] <- idType
    guess <- if (omics %in% c("rna_b", "prot")) vapply(S, function(st) .meta.guess.idtype(rownames(st$data)), "") else types
    if (length(unique(types)) > 1 || length(unique(guess)) > 1)
      add("Shared features", if (any(types == "NA")) "The studies use different feature IDs: set the ID type of each, so they can be matched." else "Counted on Harmonization, once the different IDs are mapped", any(types == "NA"))
    else {
      ids <- lapply(S, function(st) low(rownames(st$data))); n <- length(Reduce(intersect, ids)); small <- min(lengths(ids)); few <- n < 50 || n < 0.3 * small
      add("Shared features", sprintf("%s in every study (%.0f%% of the smallest)%s", num(n), 100 * n / max(1, small),
        if (few) ". Too few to combine as uploaded: check that the studies have the same omics type, organism and ID type." else ""), few)
    }
    same <- .meta.same.samples(S)
    add("Samples", if (length(same)) paste0(paste(vapply(same, function(d) sprintf("%s and %s share %d sample names", d$a, d$b, d$n), ""), collapse = "; "),
      ". If these are the same subjects, the studies are not independent: keep one.") else "No study repeats another one's samples", length(same) > 0)
  }
  sc <- vapply(S, function(st) if (is.null(st$scaleSet)) .meta.scale(st$data, omics) else st$scaleSet, "")
  add("Values", if (length(unique(sc)) == 1) paste0(if (length(S) > 1) "All studies: " else "", sc[[1]]) else
    paste0(paste(vapply(unique(sc), function(z) paste0(z, ": ", paste(names(S)[sc == z], collapse = ", ")), ""), collapse = "; "), ". Each study is tested on its own scale."))
  as.character(jsonlite::toJSON(rows, auto_unbox = TRUE))
}

# ---------------------------------------------------------------- integrity
#' Integrity check before the meta-analysis. Writes jsonName; returns 1 when the
#' studies can proceed (warnings allowed), 0 when something blocks.
# Per-sample metadata of the pooled samples, for colouring / shaping the pooled PCA: the comparison
# group (Reference / Case), the study, each study's own group label, and the metadata columns that
# every study has (same name). Columns with a single value or one value per sample are left out.
.meta.pooled.meta <- function(ms, prep, P) {
  nms <- names(prep$fits)
  lab <- unlist(lapply(nms, function(nm) {
    st <- ms$studies[[nm]]; smp <- colnames(prep$fits[[nm]]$E)
    if (!is.null(st$meta) && !is.na(st$factor) && st$factor %in% names(st$meta)) as.character(st$meta[smp, st$factor]) else rep(NA, length(smp))
  }))
  md <- data.frame(Group = as.character(P$grp), Study = as.character(P$study), check.names = FALSE, stringsAsFactors = FALSE)
  md[["Group label"]] <- lab
  common <- Reduce(intersect, lapply(nms, function(nm) names(ms$studies[[nm]]$meta)))
  for (cl in setdiff(common, names(md))) {
    v <- unlist(lapply(nms, function(nm) as.character(ms$studies[[nm]]$meta[colnames(prep$fits[[nm]]$E), cl])))
    nl <- length(unique(v[!is.na(v)]))
    dup <- any(vapply(md, function(u) identical(as.character(u), v), logical(1)))   # e.g. the shared group column
    if (!dup && nl >= 2 && (nl < length(v) || !anyNA(suppressWarnings(as.numeric(v[!is.na(v)]))))) md[[cl]] <- v
  }
  if (identical(md[["Group label"]], md$Group) || all(is.na(md[["Group label"]]))) md[["Group label"]] <- NULL
  # every study compares the same column: call the labels by its name
  fac <- unique(vapply(nms, function(nm) as.character(ms$studies[[nm]]$factor), character(1)))
  if (length(fac) == 1 && !is.na(fac) && !fac %in% names(md) && "Group label" %in% names(md))
    names(md)[names(md) == "Group label"] <- fac
  md
}

MetaIntegrityCheck <- function(jsonName = "meta_integrity.json") {
  ms <- .meta.get()
  S <- ms$studies
  checks <- list()
  add <- function(level, text, study = NA) checks[[length(checks) + 1]] <<- list(level = level, study = study, text = text)

  if (length(S) < 2) add("block", "A meta-analysis needs at least 2 studies.")
  types <- vapply(S, .meta.study.idtype, character(1), default = if (is.null(ms$settings$idType)) "NA" else ms$settings$idType)
  if (length(S) && any(types != "NA") && any(vapply(S, function(s) is.null(s$mapped), logical(1))))
    add("block", "Map the feature IDs (Check data) before the integrity check.")
  if (any(types != "NA") && any(types == "NA"))
    for (nm in names(types)[types == "NA"])
      add("warn", "Its IDs are not mapped while other studies are mapped to Entrez IDs, so few features will match. Set its ID type.", nm)

  per <- lapply(S, function(st) {
    v <- if (!is.na(st$factor) && st$factor %in% names(st$meta)) st$meta[[st$factor]] else rep(NA, ncol(st$data))
    nr <- sum(v %in% st$ref); nc <- sum(v %in% st$case)
    if (is.na(st$factor) || !length(st$ref) || !length(st$case))
      add("block", "Choose the factor and at least one Reference and one Case label.", st$name)
    else if (length(intersect(st$ref, st$case)))
      add("block", "A label cannot be both Reference and Case.", st$name)
    else if (nr < 2 || nc < 2)
      add("block", sprintf("Only %d reference and %d case samples; each group needs at least 2.", nr, nc), st$name)
    else if (nr < 3 || nc < 3)
      add("warn", sprintf("Small groups (%d reference, %d case), so its estimates are imprecise. Effect-size methods and Stouffer's method give it less weight; Fisher's method weights every study equally.", nr, nc), st$name)
    if (!is.na(st$mapRate) && st$mapRate < 0.7) {
      guess <- .meta.guess.idtype(rownames(st$data))
      used <- .meta.study.idtype(st, ms$settings$idType)
      hint <- if (guess %in% names(.meta.idtype.label) && guess != used)
        sprintf(" Its IDs look like %s; set this study's ID type.", .meta.idtype.label[[guess]]) else ""
      add(if (st$mapRate < 0.3) "block" else "warn",
          sprintf("Only %.0f%% of feature IDs were mapped.%s", 100 * st$mapRate, hint), st$name)
    }
    list(nRef = nr, nCase = nc)
  })

  # feature overlap (mapped IDs when available)
  sets <- lapply(S, function(st) {
    X <- if (!is.null(st$mapped)) st$mapped else st$data
    rownames(X)[rowSums(is.finite(X)) >= 2]
  })
  overlap <- NULL
  if (length(sets) >= 2) {
    all.f <- unique(unlist(sets))
    cnt <- table(factor(rowSums(vapply(sets, function(s) all.f %in% s, logical(length(all.f)))), levels = seq_along(sets)))
    shared <- Reduce(intersect, sets)
    smallest <- min(lengths(sets))
    overlap <- list(shared = length(shared), union = length(all.f), smallest = smallest,
                    inK = lapply(seq_along(cnt), function(k) list(k = k, n = as.integer(cnt[[k]]))),
                    perStudy = lapply(names(sets), function(nm) list(study = nm, n = length(sets[[nm]]),
                                                                    unique = length(setdiff(sets[[nm]], unlist(sets[names(sets) != nm]))))))
    if (length(shared) < 50 || length(shared) < 0.3 * smallest)
      add("block", sprintf("Only %d features are shared by all studies (%.0f%% of the smallest study). Check that the omics type, organism and ID type match.",
                           length(shared), 100 * length(shared) / max(1, smallest)))
    else if (length(shared) < 0.6 * smallest)
      add("warn", sprintf("Only the %d features measured in every study are analysed (%.0f%% of the smallest study); features found in only some studies are left out.",
                          length(shared), 100 * length(shared) / smallest))
  }

  # the same samples in two studies (e.g. one cohort measured in serum and plasma): not independent
  for (d in .meta.same.samples(S))
    add("warn", sprintf("%s and %s share %d sample names. If these are the same subjects (for example one cohort measured in two tissues or on two platforms), the two studies are not independent: their evidence is counted twice and the combined p-values will be too small. Keep one of them, or treat them as one study.",
                            d$a, d$b, d$n))

  # the scale each study is tested on (its values drawn by PlotMetaDensity)
  dist <- lapply(S, function(st) list(study = st$name, scale = .meta.study.scale(st)))
  sc <- vapply(dist, function(d) d$scale, character(1)); names(sc) <- vapply(dist, function(d) d$study, character(1))
  treat <- c("counts" = "voom", "unlogged intensity" = "log2-transformed first")
  how <- vapply(unique(sc), function(z) {
    nm <- paste(names(sc)[sc == z], collapse = ", ")
    paste0(nm, ": ", z, if (z %in% names(treat)) paste0(" (", treat[[z]], ")") else "")
  }, character(1))
  if (length(unique(sc)) > 1)
    add("info", paste0("Studies are on different scales (", paste(how, collapse = "; "),
                       "). The per-study methods test each study on its own scale and combine only p-values or standardized effect sizes, so this does not bias them; ",
                       "the average log fold change shown with the results does mix scales. If you merge the data directly, study as a covariate adjusts only each study's level, while ComBat also adjusts its spread."))
  else if (any(sc %in% names(treat)))
    add("info", paste0("All studies: ", how[[1]], "."))
  if (any(sc == "z-scored"))
    add("info", "Z-scored studies have log fold changes in standard-deviation units, not log2 ratios.")

  # pooled data for the direct-merging methods (data level: no covariates). The agreement between
  # studies is a model result and is shown in the per-study analysis step.
  nAnalysable <- NULL; pooled <- NULL; maps <- NULL; st.panels <- NULL; md <- NULL
  if (file.exists(.meta.pooled.file)) file.remove(.meta.pooled.file)
  if (!any(vapply(checks, function(c) c$level == "block", logical(1))) && exists(".meta.prepare")) {
    prep <- tryCatch(.meta.prepare(ms, adjust = FALSE), error = function(e) { add("block", conditionMessage(e)); NULL })
    if (!is.null(prep)) {
      nAnalysable <- length(prep$features)

      # all samples pooled (shared features, analysed scale): PCA before and after ComBat.
      # Used by the direct-merging methods; the per-study methods do not need it.
      P <- tryCatch(.meta.pool(prep), error = function(e) NULL)
      if (!is.null(P)) {
        before <- tryCatch(.meta.pca2(P$X), error = function(e) NULL)
        Xc <- tryCatch(.meta.combat(P), error = function(e) structure(conditionMessage(e), class = "err"))
        after <- if (inherits(Xc, "err")) NULL else tryCatch(.meta.pca2(Xc), error = function(e) NULL)
        pooled <- list(study = as.character(P$study), group = as.character(P$grp), sample = colnames(P$X),
                       before = before, after = after, combatError = if (inherits(Xc, "err")) unclass(Xc) else NULL,
                       nAdjusted = if (inherits(Xc, "err")) NULL else attr(Xc, "nAdjusted"))
        # scores for the static plot (PlotMetaPooledPCA); the JSON keeps only the notes
        pooled$meta <- .meta.pooled.meta(ms, prep, P)
        qs::qsave(pooled, .meta.pooled.file)
        # sample maps (oa_pca_maps.js, PlotMultiPCA's spec): each study's own PCA, and all samples pooled before / after
        # ComBat, linked by sample (ids as the pooled columns, study:sample)
        md <- pooled$meta; rownames(md) <- colnames(P$X)
        md$Group <- factor(md$Group, levels = c("Reference", "Case")); md$Study <- factor(md$Study, levels = names(prep$fits))
        lab <- unlist(lapply(prep$fits, function(f) colnames(f$E)), use.names = FALSE)
        st.panels <- Filter(Negate(is.null), lapply(names(prep$fits), function(nm) {
          pc <- tryCatch(.meta.study.pca(prep$fits[[nm]]), error = function(e) NULL)
          if (is.null(pc)) NULL else list(name = nm, pct = pc$var, id = paste(nm, pc$sample, sep = ":"), lab = pc$sample, x = pc$x, y = pc$y)
        }))
        pl.panels <- Filter(Negate(is.null), list(
          if (!is.null(before)) list(name = "Before ComBat", pct = before$var, id = colnames(P$X), lab = lab, x = before$x, y = before$y),
          if (!is.null(after)) list(name = "After ComBat", pct = after$var, id = colnames(P$X), lab = lab, x = after$x, y = after$y)))
        maps <- tryCatch(list(studies = .qc.pca.spec(st.panels, md, "Group"), pooled = .qc.pca.spec(pl.panels, md, "Study")),
                         error = function(e) NULL)   # the maps are optional: the check stands without them
        pooled <- list(plot = !is.null(before), combatError = pooled$combatError, nAdjusted = pooled$nAdjusted)
        tab <- table(P$study, P$grp)
        frac <- tab[, "Case"] / rowSums(tab)
        if (max(frac) - min(frac) > 0.3)
          add("info", sprintf("The share of Case samples differs a lot between studies (%.0f%% to %.0f%%). If you merge the data directly, prefer study as a covariate: ComBat with unbalanced groups can overstate significance (Nygaard et al. 2016).",
                              100 * min(frac), 100 * max(frac)))
      }
    }
  }

  blocked <- any(vapply(checks, function(c) c$level == "block", logical(1)))
  if (!blocked) {
    nsmp <- sum(vapply(per, function(p) p$nRef + p$nCase, numeric(1)))
    add("ok", if (is.null(nAnalysable)) sprintf("%d studies are ready for meta-analysis.", length(S))
              else sprintf("%d studies are ready: %s features measured in every study, %d samples in the comparison (before any covariate adjustment).",
                           length(S), format(nAnalysable, big.mark = ","), nsmp))
  }
  tryCatch(qs::qsave(Filter(function(c) c$level != "ok", checks), "meta.integrity.qs"), error = function(e) NULL)   # for the analysis summary
  res <- list(ok = !blocked, nStudies = length(S), checks = checks, overlap = overlap, distributions = unname(dist), pooled = pooled, maps = maps,
              groups = lapply(names(per), function(nm) c(list(study = nm), per[[nm]])))
  tryCatch(qs::qsave(list(studies = st.panels, meta = md, overlap = overlap, n = length(S)), .meta.qcplot.file), error = function(e) NULL)
  jsonlite::write_json(res, jsonName, auto_unbox = TRUE, na = "null", null = "null", digits = NA)
  return(if (blocked) 0L else 1L)
}
