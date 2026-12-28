##################################################
## R script for OmicsAnalyst
## Description: cross-layer predictability (Correlation Network page). How much of each feature of one layer the
##   features of another layer predict in samples the model has not seen, beyond chosen metadata: ridge regression of
##   every target on all predictor features (one SVD per fold fits all targets; each target's penalty by inner five-fold
##   cross-validation keeping each individual's samples together, or by generalized cross-validation when no individual
##   repeats), five folds that keep each individual's samples together. The metadata effects are removed in
##   each fold with coefficients from its training samples only. Baseline: the predictor samples shuffled within groups
##   of the removed categorical metadata; a target counts as predicted when its R2 beats every target in every shuffle.
##   An association, not production: a feature can predict another because both follow a third factor.
###################################################

# fromName / toName: dataset names; adjust: metadata columns to remove (comma-separated; the individual's column is
# used for the folds, not removed); writes crosslayer_predict.csv and returns JSON for the page.
PredictLayerFromLayer <- function(fromName, toName, adjust = "", nShuffle = 10L, maxTargets = 500L){
  rdt <- .get.rdt.set(); ds <- rdt$dataSet;
  dsX <- readDataset(fromName); dsY <- readDataset(toName);
  X <- as.matrix(dsX$data.proc); Y <- as.matrix(dsY$data.proc);
  smp <- intersect(colnames(X), colnames(Y));
  ids <- .id.columns(rdt);
  req <- intersect(trimws(strsplit(as.character(adjust), ",", fixed = TRUE)[[1]]), colnames(ds$meta.info));
  cols <- sort(setdiff(req, ids));   # sorted: the shuffles (and so the baseline) do not depend on the order chosen
  cov <- ds$meta.info[smp, cols, drop = FALSE];
  for(cn in cols){
    v <- as.character(cov[[cn]]); v[v %in% c("", "NA")] <- NA;
    cov[[cn]] <- if(identical(unname(ds$meta.types[cn]), "cont")) suppressWarnings(as.numeric(v)) else factor(v);
  }
  ok <- if(ncol(cov)) stats::complete.cases(cov) else rep(TRUE, length(smp)); smp <- smp[ok]; cov <- droplevels(cov[ok, , drop = FALSE]);
  if(length(smp) < 20) return(.xl.json(list(error = "At least 20 samples with every chosen metadata value are needed.")));
  person <- .person.of(smp, rdt);
  groups <- if(is.null(person)) smp else as.character(person);
  if(length(unique(groups)) < 10) return(.xl.json(list(error = "At least 10 individuals are needed for the cross-validation.")));
  disc <- names(Filter(is.factor, cov));
  strata <- if(length(disc)) interaction(cov[disc], drop = TRUE) else factor(rep("all", length(smp)));
  C <- if(ncol(cov)) stats::model.matrix(~ ., data = cov) else matrix(1, length(smp), 1);
  overall <- .xl.overall(X[, smp, drop = FALSE], Y[, smp, drop = FALSE], C, person, strata);   # all features of both layers
  if(nrow(Y) > maxTargets) Y <- Y[.xl.top(dsY, rownames(Y), maxTargets), , drop = FALSE];
  res <- .xl.predict(X[, smp, drop = FALSE], Y[, smp, drop = FALSE], cov, groups, strata, nShuffle);
  lab <- .xl.labels(dsY, rownames(Y));
  tab <- data.frame(id = rownames(Y), label = lab, r2 = round(res$r2, 4), shuffled_max = round(apply(res$null, 1, max), 4));
  tab <- tab[order(-tab$r2), ];
  utils::write.csv(tab, "crosslayer_predict.csv", row.names = FALSE);
  thr <- max(res$null);
  .xl.json(list(from = .xl.layer.label(dsX), to = .xl.layer.label(dsY), adjusted = I(cols), notRemoved = I(intersect(req, ids)),
                groupedBy = attr(person, "column"), nSamples = length(smp), nGroups = length(unique(groups)),
                nTargets = nrow(Y), nPredictors = nrow(X), nShuffle = nShuffle, threshold = round(thr, 4),
                above = sum(tab$r2 > thr), above005 = sum(tab$r2 > 0.05),
                shuffledAbove005 = max(colSums(res$null > 0.05)), overall = overall, targets = utils::head(tab, 200)));
}

# How much the two layers share overall, after the removed metadata (Mangnier et al. 2025, Commun Biol 8:1100: Mantel for
# a global test, RDA for shared variance): Mantel r between the samples' Euclidean distances in the two layers (Aitchison
# distances for CLR-transformed microbiome data), and the share of each layer's variance that the other layer's first k
# principal components explain (RDA, adjusted R2; k = 10, at most a tenth of the samples). X, Y: features x samples;
# C: intercept + metadata to remove; strata: each sample's group of the removed categorical metadata (time point, diet).
# p from perm shuffles of one layer: whole individuals (an individual's samples resemble each other in both layers, so
# free shuffles would count that as shared) among the individuals with the same groups, each sample taking the sample of
# the same group (a shuffle within an individual would break the time points, and a spread that changes with time in
# both layers would then pass as association); without repeated individuals, samples within groups.
.xl.overall <- function(X, Y, C, person, strata, perm = 999L, seed = 1L){
  q <- qr(C); n <- ncol(X); df <- n - q$rank; k <- min(10L, floor(n / 10));
  if(df - k < 5) return(NULL);
  Xr <- qr.resid(q, t(X)); Yr <- qr.resid(q, t(Y));
  Gx <- tcrossprod(Xr); Gy <- tcrossprod(Yr);
  dist <- function(G){ d <- diag(G); sqrt(pmax(outer(d, d, "+") - 2 * G, 0)) };
  Dy <- dist(Gy); lt <- which(lower.tri(Dy)); dx <- dist(Gx)[lt];
  pcs <- function(M){ s <- svd(M, nu = k, nv = 0); list(U = s$u, share = sum(s$d[seq_len(k)]^2) / sum(s$d^2)) };
  Px <- pcs(Xr); Py <- pcs(Yr);
  stat <- function(i) c(mantel = stats::cor(dx, Dy[i, i][lt]),
                        yx = sum(Px$U * (Gy[i, i] %*% Px$U)) / sum(diag(Gy)),    # Y explained by X's components
                        xy = sum(Py$U[i, ] * (Gx %*% Py$U[i, ])) / sum(diag(Gx)));
  unit <- if(is.null(person)) as.character(seq_len(n)) else as.character(person);
  pos <- lapply(split(seq_len(n), unit), function(p) p[order(as.character(strata[p]))]);
  grp <- Filter(function(u) length(u) > 1, split(names(pos), vapply(pos, function(p) paste(strata[p], collapse = "|"), "")));
  if(!length(grp)) return(NULL);   # no two individuals with the same groups: nothing to shuffle
  set.seed(seed);
  null <- vapply(seq_len(perm), function(b){
    i <- seq_len(n);
    for(u in grp){ to <- u[sample.int(length(u))]; for(j in seq_along(u)) i[pos[[u[j]]]] <- pos[[to[j]]] };
    stat(i);
  }, numeric(3));
  obs <- stat(seq_len(n));
  p <- (rowSums(null >= obs - 1e-12) + 1) / (perm + 1);
  adj <- function(r) 1 - (1 - r) * df / (df - k);
  list(mantel = round(obs[["mantel"]], 4), mantelP = p[["mantel"]], k = k,
       toByFrom = round(adj(obs[["yx"]]), 4), toByFromP = p[["yx"]], fromShare = round(Px$share, 3),
       fromByTo = round(adj(obs[["xy"]]), 4), fromByToP = p[["xy"]], toShare = round(Py$share, 3),
       shuffle = if(is.null(person)) "samples" else "individuals", shuffled = sum(lengths(grp)), units = length(pos), perm = perm);
}

# X: predictors x samples, Y: targets x samples, cov: data frame of the metadata to remove (samples in rows, may have no
# columns), groups: each sample's individual (folds keep them together), strata: groups of samples the baseline shuffles
# within. Returns the cross-validated R2 of every target and the R2 of every target in every shuffle (targets x shuffles).
.xl.predict <- function(X, Y, cov, groups, strata, nShuffle = 10L, K = 5L, seed = 1L){
  set.seed(seed);
  u <- unique(groups); fold <- setNames(sample(rep(seq_len(K), length.out = length(u))), u)[groups];
  C <- if(ncol(cov)) stats::model.matrix(~ ., data = cov) else matrix(1, nrow(cov), 1);
  r2 <- .xl.cv(X, Y, C, fold, groups);
  null <- vapply(seq_len(nShuffle), function(b){
    set.seed(seed + b); o <- seq_len(ncol(X));
    for(s in split(seq_along(strata), strata)) if(length(s) > 1) o[s] <- s[sample.int(length(s))];
    Xs <- X[, o, drop = FALSE]; colnames(Xs) <- colnames(X);
    .xl.cv(Xs, Y, C, fold, groups);
  }, numeric(nrow(Y)));
  list(r2 = r2, null = matrix(null, nrow = nrow(Y)));
}

# out-of-fold R2 of each target: covariates removed with the training coefficients, ridge on the training samples
.xl.cv <- function(X, Y, C, fold, grp = NULL){
  n <- ncol(X); truth <- pred <- matrix(NA_real_, nrow(Y), n);
  for(k in unique(fold)){
    tr <- fold != k; te <- !tr;
    res.tr <- function(M){ B <- qr.coef(qr(C[tr, , drop = FALSE]), t(M[, tr, drop = FALSE])); B[is.na(B)] <- 0;
      list(tr = t(M[, tr, drop = FALSE]) - C[tr, , drop = FALSE] %*% B, te = t(M[, te, drop = FALSE]) - C[te, , drop = FALSE] %*% B) };
    x <- res.tr(X); y <- res.tr(Y);
    p <- .xl.ridge(x$tr, y$tr, x$te, ncol(C), grp[tr]);
    pred[, te] <- t(p); truth[, te] <- t(y$te);
  }
  stats::setNames(1 - rowSums((truth - pred)^2) / rowSums((truth - rowMeans(truth))^2), rownames(Y));
}

# ridge of every column of Ytr on Xtr (samples in rows), each column's penalty from a grid: by inner five-fold
# cross-validation keeping each individual's samples together when grp repeats (GCV treats them as independent and
# picks penalties that recognise the individual), else by generalized cross-validation with n - q residual df (q:
# columns already removed, intercept + metadata)
.xl.ridge <- function(Xtr, Ytr, Xte, q = 1L, grp = NULL){
  fit <- function(Xa, Ya){ mx <- colMeans(Xa); my <- colMeans(Ya); Xa <- sweep(Xa, 2, mx); sv <- svd(Xa);
    keep <- sv$d > max(sv$d) * 1e-8;
    list(mx = mx, my = my, d = sv$d[keep], V = sv$v[, keep, drop = FALSE], UtY = crossprod(sv$u[, keep, drop = FALSE], sweep(Ya, 2, my))) };
  pred <- function(f, Xb, s) sweep(sweep(Xb, 2, f$mx) %*% f$V %*% (s * f$UtY), 2, f$my, "+");   # s: d / (d^2 + lambda), or a matrix of them by column
  f <- fit(Xtr, Ytr); d <- f$d;
  lam <- max(d)^2 * 10^seq(-4, 1, length.out = 30);
  if(!is.null(grp) && anyDuplicated(grp)){
    u <- unique(grp); k <- setNames(rep_len(1:5, length(u)), u)[grp];
    err <- matrix(0, ncol(Ytr), length(lam));
    for(i in unique(k)){ fi <- fit(Xtr[k != i, , drop = FALSE], Ytr[k != i, , drop = FALSE]);
      for(l in seq_along(lam)) err[, l] <- err[, l] + colSums((Ytr[k == i, , drop = FALSE] - pred(fi, Xtr[k == i, , drop = FALSE], fi$d / (fi$d^2 + lam[l])))^2) }
  }else{
    n <- nrow(Xtr) - q;
    err <- vapply(lam, function(l){ g <- d^2 / (d^2 + l); colSums((sweep(Ytr, 2, f$my) - sweep(Xtr, 2, f$mx) %*% f$V %*% (g / d * f$UtY))^2) / (n * (1 - sum(g) / n)^2) }, numeric(ncol(Ytr)));
    err <- matrix(err, ncol = length(lam));
  }
  best <- lam[apply(err, 1, which.min)];
  pred(f, Xte, outer(d, best, function(a, b) a / (a^2 + b)));
}

# the targets kept when a layer has more than maxTargets: the most variable before scaling (scaled ones all have variance 1)
.xl.top <- function(ds, ids, k){
  raw <- tryCatch(qs::qread(ds$data.norm.path), error = function(e) NULL);
  if(is.null(raw)) return(ids[seq_len(k)]);
  v <- apply(raw[intersect(ids, rownames(raw)), , drop = FALSE], 1, stats::var, na.rm = TRUE);
  names(sort(v, decreasing = TRUE))[seq_len(min(k, length(v)))];
}

# readable names: the genus of a taxon, the uploaded name of a mapped feature
.xl.labels <- function(ds, ids){
  if(grepl("^mic", as.character(ds$type))) return(sub("^.*;", "", ids));
  up <- if(!is.null(ds$rawToEntrez)) names(ds$rawToEntrez)[match(ids, ds$rawToEntrez)] else rep(NA_character_, length(ids));
  en <- if(!is.null(ds$enrich_ids)) names(ds$enrich_ids)[match(ids, ds$enrich_ids)] else rep(NA_character_, length(ids));
  ifelse(!is.na(up), up, ifelse(!is.na(en), en, ids));
}

.xl.layer.label <- function(ds) if(!is.null(ds$readableType)) ds$readableType else as.character(ds$type);

.xl.json <- function(x) as.character(jsonlite::toJSON(x, auto_unbox = TRUE, null = "null", na = "null", digits = I(4)));
