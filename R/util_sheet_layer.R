##################################################
## R scripts for OmicsAnalyst
## Description: numeric metadata columns (blood markers, food intakes, clinical scores) as a clinical/
##   phenotype layer, so the integration methods (MOFA, correlation network, the variation
##   screen, ...) can use them next to the omics layers. Built at upload, before harmonization.
###################################################

# Columns of the sample sheet that can form a layer: numbers with at least 3 different values.
GetSheetNumberColumns <- function(){
  meta <- .get.rdt.set()$dataSet$meta.info;
  if(is.null(meta)) return(character(0));
  ok <- vapply(colnames(meta), function(c){
    v <- as.character(meta[[c]]); v <- v[!is.na(v) & v != "" & v != "NA"];
    num <- suppressWarnings(as.numeric(v));
    length(v) > 0 && all(!is.na(num)) && length(unique(num)) >= 3;
  }, TRUE);
  return(colnames(meta)[ok]);
}

# Writes the chosen columns as a features x samples table (first column = feature names), each column z-scored (the
# columns have different units). A column missing in more than half the samples is left out (named in sheet.dropped);
# the other gaps are filled from the 10 samples most alike on the other columns (kNN), not with the median, which piles
# the missing samples at the centre and weakens real correlations. MOFA gets the gaps back as missing (util_dimreduction.R).
# Returns the number of columns written, 0 with a message if fewer than 2 are usable.
WriteSheetLayer <- function(cols, fileName){
  meta <- .get.rdt.set()$dataSet$meta.info;
  cols <- intersect(cols, GetSheetNumberColumns());
  X <- sapply(cols, function(c) suppressWarnings(as.numeric(as.character(meta[[c]]))));
  if(is.null(dim(X))) X <- matrix(X, ncol = length(cols), dimnames = list(NULL, cols));
  rownames(X) <- rownames(meta);
  .sheet.write(X, fileName);
}

# X: samples x variables. Leaves out the columns missing in more than half the samples (sheet.dropped) or constant,
# z-scores, fills the other gaps (kNN) and writes fileName as features x samples. The number of columns written.
.sheet.write <- function(X, fileName){
  miss <- colMeans(is.na(X));
  sheet.dropped <<- colnames(X)[miss > 0.5];
  X <- X[, miss <= 0.5 & apply(X, 2, function(v) isTRUE(stats::sd(v, na.rm = TRUE) > 0)), drop = FALSE];
  sheet.kept <<- colnames(X);
  if(ncol(X) < 2){
    AddErrMsg("Choose at least 2 numeric variables that vary between samples and are missing in at most half of them.");
    return(0);
  }
  qs::qsave(t(is.na(X)), paste0(fileName, ".na.qs"));   # the gaps, for MOFA (util_dimreduction.R)
  X <- scale(X)[, , drop = FALSE];   # NA-aware; [ drops the centre/scale attributes
  if(anyNA(X)) X <- suppressWarnings(impute::impute.knn(X, k = min(10, nrow(X) - 1))$data);   # rows: samples, neighbours among them
  out <- data.frame(`#NAME` = colnames(X), t(X), check.names = FALSE);
  utils::write.csv(out, fileName, row.names = FALSE, quote = TRUE);
  return(ncol(X));
}

# ---- Phenome layers: a file of clinical labs, body measures, wearable summaries or lifestyle answers, kept the way such
# data usually are: samples in rows, one variable per column (variables in rows works too). The first column names the
# samples, or the people when a column of the metadata holds those names (answered once per person: each of their
# samples gets the answers). Each column is read as the metadata's (.meta.num.parse: "<0.5", units, decimal commas),
# yes/no as 0/1, up to 8 categories as one 0/1 column each; text, dates and IDs are left out, saying why. Skewed
# positive numbers get log2, then as the clinical layer (.sheet.write). Writes outName and returns the number of
# variables, 0 with msg.vec saying why; phenome.report (one row per column of the file) goes to the upload data check.
.pheno.na <- c("", "na", "n/a", "nan", "null", "none", "-", ".", "?", "missing", "unknown", "not done", "nd");
.pheno.no <- "^(no|n|false|f|0|never|absent|negative|neg|non[-_ ]?.*|not[-_ ].*|without.*)$";

ReadPhenomeFile <- function(fileName, outName){
  msg.vec <<- character(0);
  d <- tryCatch(data.table::fread(fileName, header = TRUE, data.table = FALSE, check.names = FALSE, colClasses = "character"),
                error = function(e) NULL);
  if(is.null(d) || ncol(d) < 2 || nrow(d) < 2){ AddErrMsg(paste(fileName, "could not be read as a table.")); return(0) }
  meta <- .meta.all();   # every sample with metadata, also those only some layers have
  smpl <- rownames(meta);
  ids <- .clean.smpl.nms(trimws(d[[1]]));
  keys <- .pheno.keys(meta);
  if(.pheno.hits(.clean.smpl.nms(colnames(d)[-1]), keys) > .pheno.hits(ids, keys)){   # variables in rows
    vars <- trimws(d[[1]]); d <- data.frame(id = .clean.smpl.nms(colnames(d)[-1]), t(d[, -1, drop = FALSE]), check.names = FALSE);
    colnames(d)[-1] <- vars; ids <- d$id;
  }
  key <- NULL;   # samples in rows, or the people of a metadata column
  for(k in keys) if(mean(ids %in% k) >= 0.5){ key <- k; break }   # most rows are recognised
  if(is.null(key)){
    AddErrMsg(paste0(fileName, ": its first column does not hold the sample names of the metadata (such as ", paste(head(smpl, 2), collapse = ", "),
                     "), nor the people of a metadata column. ", .name.mismatch.hint(ids, meta)));
    return(0);
  }
  if(anyDuplicated(ids)){ AddErrMsg(paste0(fileName, ": one row per sample or person; repeated: ", paste(head(unique(ids[duplicated(ids)]), 3), collapse = ", "))); return(0) }
  rows <- match(key, ids);   # each sample's row (NA: not in the file)
  if(sum(!is.na(rows)) < 3){ AddErrMsg(paste(fileName, "has fewer than 3 of the samples.")); return(0) }
  rep <- list(); cols <- list();
  for(nm in colnames(d)[-1]){
    x <- trimws(as.character(d[[nm]]))[rows]; x[is.na(x) | tolower(x) %in% .pheno.na] <- "NA"; ok <- x != "NA";
    r <- list(name = nm, kind = "number", missing = sum(!ok), n = length(x), note = "");
    n <- suppressWarnings(as.numeric(x[ok]));
    if(anyNA(n)){
      p <- .meta.num.parse(x, nm, codes = FALSE);
      if(!is.null(p)){ x <- p$x; r$note <- p$note; n <- as.numeric(x[ok]) }
    }
    lv <- unique(x[ok]);
    if(!anyNA(n)){
      v <- rep(NA_real_, length(x)); v[ok] <- n;
      if(length(lv) == 2 && all(lv %in% c("0", "1"))) r$kind <- "yes/no"
      else if(.meta.skewed(v)){ v <- log2(v); r$note <- paste(c(if(nzchar(r$note)) r$note, "log2 (skewed)"), collapse = "; ") }
      cols[[nm]] <- v;
    } else if(grepl("^[0-9]{4}-[0-9]{1,2}-[0-9]{1,2}|^[0-9]{1,2}/[0-9]{1,2}/[0-9]{2,4}$", lv[1])){
      r$kind <- "date"; r$note <- "left out: give the days from a start date as numbers";
    } else if(length(lv) == 2){
      no <- grepl(.pheno.no, tolower(lv));
      yes <- if(sum(no) == 1) lv[!no] else .ctrl.first(sort(lv))[2];
      v <- ifelse(ok, as.numeric(x == yes), NA_real_);
      r$kind <- "yes/no"; r$note <- if(sum(no) == 1) paste0("1 = ", yes) else paste0("1 = ", yes, ", 0 = ", setdiff(lv, yes));
      cols[[if(sum(no) == 1 && grepl("^(yes|y|true|t|1|present|positive|pos)$", tolower(yes))) nm else paste0(nm, ": ", yes)]] <- v;
    } else if(length(lv) <= 8 && length(lv) < sum(ok) / 2){
      for(l in .ctrl.first(sort(lv))) cols[[paste0(nm, ": ", l)]] <- ifelse(ok, as.numeric(x == l), NA_real_);
      r$kind <- "categories"; r$note <- sprintf("%d categories, one 0/1 column each", length(lv));
    } else {
      r$kind <- "text"; r$note <- if(length(lv) > sum(ok) / 2) "left out: a different entry in most rows (IDs or free text)" else "left out: more than 8 categories";
    }
    rep[[length(rep) + 1]] <- r;
  }
  out.smpl <- smpl[!is.na(rows)];
  X <- if(length(cols)) do.call(cbind, cols)[!is.na(rows), , drop = FALSE] else matrix(0, 0, 0);
  if(ncol(X) < 2){ phenome.report <<- rep; AddErrMsg(paste(fileName, "has fewer than 2 columns of numbers, yes/no or categories.")); return(0) }
  rownames(X) <- out.smpl;
  k <- .sheet.write(X, outName);
  for(i in seq_along(rep)){   # a column made no layer variable: missing in most samples, or the same in all
    r <- rep[[i]]; mine <- names(cols)[names(cols) == r$name | startsWith(names(cols), paste0(r$name, ": "))];
    if(length(mine) && !any(mine %in% sheet.kept))
      rep[[i]]$note <- paste(c(if(nzchar(r$note)) r$note, if(any(mine %in% sheet.dropped)) "left out: missing in more than half of the samples"
                               else "left out: the same in every sample"), collapse = "; ");
  }
  phenome.report <<- rep;
  phenome.samples <<- c(length(out.smpl), length(smpl));
  phenome.by <<- if(identical(key, smpl)) "samples" else "people";
  return(k);
}

# Who a row of a phenome file can be: a sample, or a person of a metadata column whose values repeat.
.pheno.keys <- function(meta) c(list(rownames(meta)), Filter(anyDuplicated, lapply(meta, function(v) .clean.smpl.nms(as.character(v)))));
.pheno.hits <- function(x, keys) max(vapply(keys, function(k) mean(x %in% k), 0));

# Upload page drop zone, once the metadata is in: 1 when a file's first column or header names its samples or people
# (a second sample sheet: a phenome file), else 0. table = 1 for a file of numbers only (GuessUploadFile "table"): a
# header of the sample names is then an omics table, so it counts by its first column or a header of people only.
IsSampleSheet <- function(fileName, table = 0){
  meta <- .get.rdt.set()$dataSet$meta.info;
  d <- tryCatch(data.table::fread(fileName, header = TRUE, data.table = FALSE, check.names = FALSE, nrows = 2000, colClasses = "character"), error = function(e) NULL);
  if(is.null(meta) || is.null(d) || ncol(d) < 2) return(0);
  keys <- .pheno.keys(meta);
  hk <- if(table) keys[-1] else keys;
  as.integer(max(.pheno.hits(.clean.smpl.nms(trimws(d[[1]])), keys), if(length(hk)) .pheno.hits(.clean.smpl.nms(colnames(d)[-1]), hk) else 0) >= 0.5);
}

# A phenome layer just read (ReadOmicsDataFile after ReadPhenomeFile): its label ("Clinical labs") and the report of its
# columns, which the upload data check shows (GetUploadCheckJson).
RegisterPhenomeLayer <- function(nm, label){
  d <- readDataset(nm); d$readableType <- label; d$pheno.report <- list(samples = phenome.samples, by = phenome.by, nvar = nrow(d$data.proc), cols = phenome.report);
  RegisterData(d); return(1);
}

SetPhenomeLabel <- function(nm, label){
  d <- readDataset(nm); d$readableType <- label; RegisterData(d); return(1);
}

# ---- Harmonization: the metadata columns of interest stay metadata; the others become one phenome layer and leave the
# metadata. The columns moved out are kept (meta.moved), so each Submit starts again from every column.
.meta.fields <- c("meta.info", "meta.types", "meta.status", "disc.inx", "cont.inx");

# The metadata with the columns moved out by the last split back in, in their first order.
.meta.full <- function(ds){
  mv <- ds$meta.moved; if(is.null(mv)) return(ds);
  add <- setdiff(colnames(mv$meta.info), colnames(ds$meta.info));   # not back already (the editor's Reset brings all back)
  j <- match(add, colnames(mv$meta.info));
  back <- function(m, x) cbind(m, x[match(rownames(m), rownames(x)), j, drop = FALSE]);
  ds$meta.info <- back(ds$meta.info, mv$meta.info);
  if(!is.null(ds$meta.extra) && !is.null(mv$extra)) ds$meta.extra <- back(ds$meta.extra, mv$extra);
  for(k in setdiff(.meta.fields, "meta.info")) if(!is.null(ds[[k]]) && !is.null(mv[[k]])) ds[[k]] <- c(ds[[k]], mv[[k]][j]);
  o <- order(match(colnames(ds$meta.info), mv$order));
  ds$meta.info <- ds$meta.info[, o, drop = FALSE];
  if(!is.null(ds$meta.extra) && ncol(ds$meta.extra) == length(o)) ds$meta.extra <- ds$meta.extra[, colnames(ds$meta.info), drop = FALSE];
  for(k in setdiff(.meta.fields, "meta.info")) if(length(ds[[k]]) == length(o)) ds[[k]] <- ds[[k]][o];
  ds$meta.moved <- NULL;
  ds;
}

# Every metadata column (moved ones too), one row each as the upload page lists them (.meta.sheet), whether the last split
# moved it into the layer, and the columns closely related to it (related: name, value; strongest first): an association
# (the heatmap's, .meta.assoc, adjusted for the number of groups) of at least META_RELATED, the |r| above which collinear
# predictors distort a model's estimates (Dormann et al. 2013, Ecography 36:27). ID columns left out, as in the heatmap.
META_RELATED <- 0.7;
GetMetaColumnSheet <- function(){
  rdt <- .get.rdt.set(); ds <- rdt$dataSet; moved <- colnames(ds$meta.moved$meta.info);
  full <- .meta.full(ds); r2 <- rdt; r2$dataSet <- full; full$meta.info <- .meta.all(r2);   # layers sharing only some samples: all of them
  rows <- .meta.sheet(full);
  orig <- stats::setNames(vapply(rows, function(r) r$orig, ""), vapply(rows, function(r) r$name, ""));
  cols <- setdiff(colnames(full$meta.info), .id.columns(rdt));
  A <- if(length(cols) > 1) .meta.assoc(full$meta.info[, cols, drop = FALSE], stats::setNames(full$meta.types, colnames(full$meta.info))[cols], adjust = TRUE);
  for(i in seq_along(rows)){
    nm <- rows[[i]]$name; rows[[i]]$moved <- nm %in% moved;
    a <- if(!is.null(A) && nm %in% cols) A[nm, setdiff(cols, nm)] else numeric(0);
    a <- a[!is.na(a) & abs(a) >= META_RELATED]; a <- a[order(-abs(a))];
    rows[[i]]$related <- lapply(names(a), function(x) list(name = unname(orig[x]), r = round(unname(a[x]), 2)));
  }
  jsonlite::toJSON(rows, auto_unbox = TRUE, null = "null");
}

# keep: the columns of interest (the primary factor always). The others are read as a phenome file (numbers, yes/no,
# up to 8 categories; text and IDs are left out and stay metadata) into fileName, and the ones that became layer
# variables leave the metadata. Returns the layer's number of variables (0: no layer, every column stays).
SplitMetaOfInterest <- function(keep, fileName){
  rdtSet <- .get.rdt.set(); rdtSet$dataSet <- ds <- .meta.full(rdtSet$dataSet);
  .set.rdt.set(rdtSet);   # ReadPhenomeFile matches the samples on the full metadata
  meta <- ds$meta.info; all <- colnames(meta);
  keep <- union(all[1], intersect(keep, all)); rest <- setdiff(all, keep);
  meta.split <<- list(moved = character(0), n = 0L);
  n <- 0L;
  if(length(rest)){
    tmp <- paste0(fileName, ".in.csv"); ma <- .meta.all(rdtSet);   # every sample's values, also those only some layers have
    utils::write.csv(data.frame(Sample = rownames(ma), lapply(ma[, rest, drop = FALSE], as.character), check.names = FALSE), tmp, row.names = FALSE);
    n <- ReadPhenomeFile(tmp, fileName);
  }
  if(n >= 2){
    moved <- vapply(phenome.report, function(r) r$name, "")[!vapply(phenome.report, function(r) grepl("left out", r$note), TRUE)];
    idx <- !(all %in% moved);
    ds$meta.moved <- c(lapply(setNames(nm = .meta.fields), function(k) if(is.null(ds[[k]])) NULL
                              else if(k == "meta.info") meta[, !idx, drop = FALSE] else ds[[k]][!idx]),
                       list(extra = if(!is.null(ds$meta.extra)) ds$meta.extra[, !idx, drop = FALSE], order = all));
    ds$meta.info <- meta[, idx, drop = FALSE];
    if(!is.null(ds$meta.extra)) ds$meta.extra <- ds$meta.extra[, idx, drop = FALSE];
    for(k in setdiff(.meta.fields, "meta.info")) if(length(ds[[k]]) == length(idx)) ds[[k]] <- ds[[k]][idx];
    meta.split <<- list(moved = moved, n = n);
  }
  rdtSet$dataSet <- ds; .set.rdt.set(rdtSet);
  for(nm in names(mdata.all)){ d <- readDataset(nm); if(!is.null(d$meta)) { d$meta <- ds$meta.info[intersect(rownames(d$meta), rownames(ds$meta.info)), , drop = FALSE]; RegisterData(d) } }
  return(as.integer(n));
}

# A layer read after the samples were matched (SanityCheckMeta, which must not run twice): its samples and metadata as
# that step gives every layer, the samples not every layer has kept aside for the per-layer analyses (.layer.data).
.meta.layer.ready <- function(nm){
  ds <- .get.rdt.set()$dataSet; d <- readDataset(nm);
  s <- intersect(rownames(ds$meta.info), colnames(d$data.proc));
  d$meta <- ds$meta.info[s, , drop = FALSE]; d$extra.samples <- intersect(rownames(ds$meta.extra), colnames(d$data.proc));
  d$data.proc <- d$data.proc.origin <- d$data.proc[, s, drop = FALSE];
  RegisterData(d); return(1);
}
