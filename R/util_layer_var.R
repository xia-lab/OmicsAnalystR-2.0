# The Integration Explorer's Variance view (Per layer analysis): each feature's variance split among the metadata columns, as
# variancePartition's violins, a strip per column on every layer's plane. Fixed-effect R^2 of every subset of the columns,
# each adjusted for its degrees of freedom (so a column of many levels, each individual of a paired design, gets no share by
# chance alone), shared among the columns by averaging over every order they could enter in (Shapley values, relaimpo's LMG):
# columns that overlap (ICU and ventilation) split what they share, whatever their order. All features at once by
# projection, 2^p models for p columns (at most 8); seconds. Sourced on demand (RDataUtils.generateLayerVar).

# Each row of Y's (features x samples) share of variance per column of M (a data frame of factors or numbers, a row per
# sample): a features x columns matrix, negative shares set to 0; NA for a feature with a missing value
.lv.shapley <- function(Y, M){
  n <- ncol(Y); p <- ncol(M); Yc <- Y - rowMeans(Y); tss <- rowSums(Yc^2);
  subs <- lapply(0:(2^p - 1), function(b) which(bitwAnd(b, 2^(0:(p - 1))) > 0));
  r2a <- vapply(subs, function(s){   # adjusted R^2 of the columns in s, for every feature
    if(!length(s)) return(rep(0, nrow(Y)));
    q <- qr(stats::model.matrix(stats::as.formula(paste("~", paste0("`", colnames(M)[s], "`", collapse = " + "))), M));
    df <- q$rank - 1; if(n - 1 - df < 1) return(rep(NA_real_, nrow(Y)));
    Q <- qr.Q(q)[, seq_len(q$rank), drop = FALSE];
    1 - rowSums((Yc - (Yc %*% Q) %*% t(Q))^2) / tss * (n - 1) / (n - 1 - df);
  }, numeric(nrow(Y)));
  sz <- lengths(subs); key <- vapply(subs, function(s) sum(2^(s - 1)), 0);
  out <- vapply(seq_len(p), function(j){
    w <- which(!vapply(subs, function(s) j %in% s, TRUE));   # subsets without j, and with it added
    with <- match(key[w] + 2^(j - 1), key);
    wt <- factorial(sz[w]) * factorial(p - sz[w] - 1) / factorial(p);
    as.vector((r2a[, with, drop = FALSE] - r2a[, w, drop = FALSE]) %*% wt);
  }, numeric(nrow(Y)));
  out <- matrix(pmax(0, out), nrow(Y), dimnames = list(rownames(Y), colnames(M)));
  out[!is.finite(tss) | tss <= 0, ] <- NA;
  out;
}

.lv.col <- function(v, type){
  v <- as.character(v); v[v %in% c("", "NA")] <- NA;
  if(identical(unname(type), "cont")) suppressWarnings(as.numeric(v)) else factor(v);
}

#' Writes the Variance view's data for every layer tested in the per layer analysis: the metadata columns (the comparison
#' first, the individual's column too when samples repeat; at most 8), the samples with a value in all of them, and per layer
#' each feature's share per column (in the columns' order) and every column's median.
#' @return 1 when written, 0 without a per layer analysis or columns (msg.vec says why)
GenerateLayerVar <- function(filenm){
  msg.vec <<- character(0);
  rdt <- .get.rdt.set(); meta <- .meta.all(rdt); types <- rdt$dataSet$meta.types;
  dss <- Filter(function(d) !is.null(d$analysis.var) && !is.null(d$comp.res),
                lapply(stats::setNames(nm = names(mdata.all)[mdata.all == 1]), readDataset));
  if(!length(dss)){ msg.vec <<- "Run the per layer analysis first."; return(0) }
  cmp <- as.character(dss[[1]]$analysis.var);
  person <- tryCatch(attr(.person.of(rownames(meta), rdt), "column"), error = function(e) NULL);
  cols <- unique(c(cmp, setdiff(colnames(meta), setdiff(.id.columns(rdt), person))));
  M <- as.data.frame(lapply(stats::setNames(nm = cols), function(cn) .lv.col(meta[[cn]], types[cn])), check.names = FALSE, row.names = rownames(meta));
  M <- M[, vapply(M, function(v) length(unique(v[!is.na(v)])) > 1, TRUE), drop = FALSE];
  M <- M[, seq_len(min(8, ncol(M))), drop = FALSE];
  M <- M[stats::complete.cases(M), , drop = FALSE];
  if(!ncol(M) || nrow(M) < ncol(M) + 3){ msg.vec <<- "Too few samples with a value in every metadata column."; return(0) }
  layers <- lapply(names(dss), function(nm){
    X <- as.matrix(.layer.data(dss[[nm]], rdt, scaled = FALSE)); s <- intersect(colnames(X), rownames(M));
    if(length(s) < ncol(M) + 3) return(list(fileName = nm, n = length(s)));
    Mi <- M[s, , drop = FALSE]; Mi[] <- lapply(Mi, function(v) if(is.factor(v)) droplevels(v) else v);
    X <- X[stats::complete.cases(X[, s, drop = FALSE]), s, drop = FALSE];
    V <- .lv.shapley(X, Mi[, vapply(Mi, function(v) length(unique(v)) > 1, TRUE), drop = FALSE]);
    V <- V[stats::complete.cases(V), , drop = FALSE];
    full <- matrix(0, nrow(V), ncol(M), dimnames = list(rownames(V), colnames(M))); full[, colnames(V)] <- V;
    list(fileName = nm, n = length(s), ids = I(rownames(full)), shares = lapply(seq_len(nrow(full)), function(i) I(round(unname(full[i, ]), 4))),
         median = I(round(unname(apply(full, 2, stats::median)), 4)), total = I(round(stats::median(rowSums(full)), 4)));
  });
  out <- list(compare = cmp, columns = I(colnames(M)), person = if(is.null(person)) NULL else person, n = nrow(M), layers = layers);
  jsonlite::write_json(out, filenm, auto_unbox = TRUE, digits = NA, na = "null");
  1;
}
