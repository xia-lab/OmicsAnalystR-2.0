##################################################
## Differential network (DifferentialNet page): the test of each cross-layer link's difference between groups or along a
## numeric metadata column, shuffles that keep an individual's samples together, what changed on each link, features whose
## links changed most and the gene sets they fall in. Used by .do.omics.diffcorr and GenerateDiffNet (correlation_utils.R).
###################################################

# Correlations between the features of two layers (A: samples x p1, B: samples x p2), as the page's methods compute them
# (.do.omics.diffcorr): Spearman and the shrinkage estimator on ranks, partial correlation conditioned on all the features
.dn.cor <- function(A, B, method, stat){
  rk <- function(X) apply(X, 2, rank);
  if(method == "bicor") return(WGCNA::bicor(A, B));
  if(method == "shrinkage"){ X <- cbind(rk(A), rk(B)); return(as.matrix(corpcor::cor.shrink(X, verbose = FALSE))[seq_len(ncol(A)), ncol(A) + seq_len(ncol(B)), drop = FALSE]) }
  if(method == "partial"){ X <- cbind(A, B); return(suppressWarnings(ppcor::pcor(X, method = stat))$estimate[seq_len(ncol(A)), ncol(A) + seq_len(ncol(B)), drop = FALSE]) }
  if(stat == "spearman"){ A <- rk(A); B <- rk(B) }
  suppressWarnings(stats::cor(A, B));
}

# Homogeneity of the groups' correlations: Fisher z weighted by n - 3 (Spearman and the rank-based shrinkage: 1.06 / (n - 3),
# Fieller et al. 1957), chi-square with k - 1 df under the null (two groups: the usual z test of r1 vs r2)
.dn.vf <- function(method, stat) if(identical(stat, "pearson") && !identical(method, "shrinkage")) 1 else 1.06;
.dn.q <- function(R, n, vf){
  w <- (n - 3) / vf;
  Z <- lapply(R, function(r) atanh(pmax(pmin(r, 0.999999), -0.999999)));
  zbar <- Reduce(`+`, Map(`*`, Z, w)) / sum(w);
  Reduce(`+`, Map(function(z, wi) wi * (z - zbar)^2, Z, w));
}

# Does the two features' co-movement rise or fall along a numeric column m (liquid association, Li 2002, PNAS 99:16875)?
# Each feature's own linear trend with m is removed and the rest standardized; the product of two features is then their
# co-movement in each sample, and its slope on m is tested (t, n - 3 df). One matrix product per term, for all pairs at once.
.dn.lastat <- function(A, B, m){
  mc <- m - mean(m); mc <- mc / sqrt(sum(mc^2));
  res <- function(X){ X <- sweep(X, 2, colMeans(X)); X <- X - outer(mc, colSums(X * mc)); s <- sqrt(colSums(X^2) / (nrow(X) - 1)); X <- sweep(X, 2, ifelse(s > 0, s, 1), "/"); X };
  A <- res(A); B <- res(B); n <- length(m);
  s1 <- crossprod(A, B); sm <- crossprod(A * mc, B); s2 <- crossprod(A^2, B^2);
  rss <- pmax(s2 - s1^2 / n - sm^2, 1e-12);
  t <- sm / sqrt(rss / (n - 3));
  t[!is.finite(t)] <- NA;
  t;
}

# The statistic of every pair (p1 x p2): Fisher's Q over the groups of lab, or the squared co-movement t along a numeric lab.
# dfl: df each group lost to "Remove effects of"
.dn.stat <- function(A, B, lab, cont, method, stat, dfl = NULL){
  if(cont) return(.dn.lastat(A, B, lab)^2);
  gs <- split(seq_len(nrow(A)), lab, drop = TRUE);
  R <- lapply(gs, function(i) .dn.cor(A[i, , drop = FALSE], B[i, , drop = FALSE], method, stat));
  n <- lengths(gs) - (if(is.null(dfl)) 0 else dfl[names(gs)]);
  .dn.q(R, n, .dn.vf(method, stat));
}

# One shuffle of lab that keeps an individual's samples together. No individual repeated: samples are shuffled. lab the same
# for all of an individual's samples (diet, sex; a number that varies at most 5% within individuals, as age over a 6-month
# study): whole individuals swap labels. lab varying within individuals (visits): each individual's labels are shuffled
# among its own samples.
.dn.shuffler <- function(lab, person){
  n <- length(lab);
  if(is.null(person)) return(list(type = "samples", draw = function() lab[sample.int(n)]));
  u <- split(seq_len(n), as.character(person));
  fixed <- if(is.numeric(lab)) sum(unlist(lapply(u, function(i) (lab[i] - mean(lab[i]))^2))) <= 0.05 * sum((lab - mean(lab))^2)
           else all(vapply(u, function(i) length(unique(as.character(lab[i]))) == 1, TRUE));
  if(fixed){
    first <- vapply(u, `[`, 1L, 1L); at <- match(as.character(person), names(u));
    return(list(type = "individuals", draw = function() lab[first[sample.int(length(first))]][at]));
  }
  multi <- Filter(function(i) length(i) > 1, u);
  list(type = "within", draw = function(){ o <- seq_len(n); for(i in multi) o[i] <- i[sample.int(length(i))]; lab[o] });
}

# The test of every pair and the features' change scores. A, B: samples x features of the two layers (after "Remove effects
# of"); lab: each sample's group (factor) or value (numeric, cont = TRUE); person: each sample's individual or NULL.
# Link p: Fisher's chi-square (groups) or the t test (numeric), unless individuals repeat within a group (or, numeric, the
# column is fixed per individual): then from nperm shuffles of whole individuals, each pair against the null of all pairs
# pooled (DGCA's approach, McKenzie et al. 2016) - where an individual's samples resemble each other, the analytic p counts
# them as independent and is too small. lambda: the shuffled statistics' mean over its value for independent samples (k - 1,
# or 1 for the trend t^2), at least 1: how much an individual's repeated samples inflate the variance of a correlation, for
# the groups' own p values (.do.omics.diffcorr). Feature score: the sum of its pairs' statistics, against the same shuffles (p from
# a gamma fitted to the shuffled sums where no shuffle reaches it). Before shuffling, each feature is standardized within each
# group, so that groups differing in mean or spread do not pass for groups differing in correlation.
.dn.test <- function(A, B, lab, person, cont, method, stat, dfl = NULL, nperm = NULL, seed = 1L){
  if(is.null(nperm)) nperm <- if(method %in% c("partial", "shrinkage")) 50L else 200L;   # shortcut: fewer shuffles for the slow estimators
  if(!cont){
    lab <- droplevels(as.factor(lab));
    st <- function(X){ for(i in split(seq_len(nrow(X)), lab)){ Y <- X[i, , drop = FALSE]; s <- apply(Y, 2, stats::sd); X[i, ] <- sweep(sweep(Y, 2, colMeans(Y)), 2, ifelse(s > 0, s, 1), "/") }; X };
    A <- st(A); B <- st(B);
  }
  q0 <- .dn.stat(A, B, lab, cont, method, stat, dfl);
  sh <- .dn.shuffler(lab, person);
  rep.within <- !is.null(person) && (if(cont) sh$type == "individuals" else anyDuplicated(paste(person, lab, sep = "\r")) > 0);
  n <- nrow(A); k <- if(cont) 1 else nlevels(lab);
  if(cont){ p0 <- 2 * stats::pt(-sqrt(q0), n - 3 - (if(is.null(dfl)) 0 else max(dfl))); test <- "la" }
  else { p0 <- stats::pchisq(q0, df = k - 1, lower.tail = FALSE); test <- "fisher" }
  ok <- which(is.finite(q0)); qs0 <- q0[ok];
  ge <- numeric(length(ok)); nNull <- 0; sNull <- 0;
  S0 <- c(rowSums(q0, na.rm = TRUE), colSums(q0, na.rm = TRUE));
  Sb <- matrix(NA_real_, length(S0), nperm);
  set.seed(seed);
  for(b in seq_len(nperm)){
    for(try in 1:20){ lb <- sh$draw(); if(cont || all(table(lb) >= 5)) break };   # every group keeps 5 samples or more
    qb <- .dn.stat(A, B, lb, cont, method, stat, dfl);
    Sb[, b] <- c(rowSums(qb, na.rm = TRUE), colSums(qb, na.rm = TRUE));
    if(rep.within){ v <- sort(qb[is.finite(qb)]); ge <- ge + length(v) - findInterval(qs0, v, left.open = TRUE); nNull <- nNull + length(v); sNull <- sNull + sum(v) }
  }
  if(rep.within){ p0[ok] <- (ge + 1) / (nNull + 1); test <- paste0(test, "-shuffle") }
  mu <- rowMeans(Sb); v <- pmax(apply(Sb, 1, stats::var), 1e-12);
  hits <- rowSums(Sb >= S0);
  gam <- stats::pgamma(S0, shape = mu^2 / v, rate = mu / v, lower.tail = FALSE); gam[!is.finite(gam)] <- 1;
  pf <- ifelse(hits > 0, (hits + 1) / (nperm + 1), pmin(1 / (nperm + 1), gam));
  z <- (S0 - mu) / sqrt(v);
  lambda <- if(rep.within && nNull > 0) max(1, sNull / nNull / max(k - 1, 1)) else 1;
  list(q = q0, p = p0, test = test, shuffle = sh$type, nperm = nperm, lambda = lambda,
       feat = data.frame(id = c(colnames(A), colnames(B)), layer = rep(1:2, c(ncol(A), ncol(B))), score = S0, z = z, p = pf,
                         fdr = stats::p.adjust(pf, "BH"), stringsAsFactors = FALSE),
       Zb = (Sb - mu) / sqrt(v));
}

# What changed on each link, from its r and significance in each group (R, S: links x groups): significant links of both signs
# "Reversed"; significant in every group, same sign: "Stronger in" the group of largest |r|; significant in some groups only:
# "Only in" them; in none (the groups differ, no group alone reaches significance): "Not significant in any group"
.dn.class <- function(R, S, groups){
  R <- matrix(R, ncol = length(groups)); S <- matrix(S, ncol = length(groups)) & !is.na(R);
  vapply(seq_len(nrow(R)), function(i){
    r <- R[i, ]; s <- S[i, ];
    if(any(s & r > 0) && any(s & r < 0)) return("Reversed");
    if(!any(s)) return("Not significant in any group");
    if(all(s)) return(paste("Stronger in", groups[which.max(abs(r))]));
    paste("Only in", paste(groups[s], collapse = ", "));
  }, "");
}

# A taxon by its last rank, with the one above when that says nothing ("Lachnospiraceae uncultured"); other names as they are
.dn.short <- function(x) vapply(strsplit(as.character(x), ";", fixed = TRUE), function(v){
  v <- v[nzchar(v)]; k <- length(v);
  if(!k) return("");
  if(k > 1 && grepl("^(uncultured|unclassified|unknown|unidentified|incertae|not_assigned)", v[k], ignore.case = TRUE)) paste(v[k - 1], v[k]) else v[k];
}, "");

# Features that are mostly zero or missing, or barely vary, in a group: zero = share of the group's samples at 0 or missing in
# the uploaded values; sdr = the feature's SD in the group over its largest group SD (analysed values). A link that is absent
# in such a group may only reflect that.
.dn.sparse <- function(zero, sdr) (!is.na(zero) & zero >= 0.5) | (!is.na(sdr) & sdr < 1/3);

# Gene sets of the features whose links changed most: a set's mean change score (z) minus the rest's, against random sets of
# the same size (normal approximation, members correlated 0.01 as camera's preset) AND against the shuffled labels (the same
# shuffles as the scores): the larger p, as the factor, cluster and lasso tests (util_factor_atlas.R .fa.perm.sets).
# z: named by set key; Zb: z under each shuffle (features x shuffles). One-sided: more changed than the rest.
.dn.sets <- function(z, Zb, sets, minSize = 15, maxSize = 500, nShow = 5, lab = NULL){
  ok <- is.finite(z); z <- z[ok]; Zb <- Zb[ok, , drop = FALSE]; Zb[!is.finite(Zb)] <- 0;
  feats <- names(z); p <- length(z); B <- ncol(Zb);
  idx <- lapply(sets, function(x) which(feats %in% (if(is.numeric(x) && !is.null(names(x))) names(x) else x)));
  m <- lengths(idx); keep <- m >= minSize & m <= maxSize & m <= p - 2;
  empty <- data.frame(term = character(), size = integer(), d = numeric(), p = numeric(), le = character(), stringsAsFactors = FALSE);
  if(!any(keep) || p < 10) return(list(nFeat = p, res = empty));
  idx <- idx[keep]; m <- m[keep];
  M <- Matrix::sparseMatrix(i = rep(seq_along(idx), m), j = unlist(idx), x = 1, dims = c(length(idx), p));
  stat <- function(Zm){ s1 <- as.matrix(M %*% Zm); s1 / m - sweep(-s1, 2, colSums(Zm), "+") / (p - m) };
  obs <- as.vector(stat(matrix(z, ncol = 1))); S <- stat(Zb);
  hits <- rowSums(S >= obs); mu <- rowMeans(S); sdv <- sqrt(pmax(rowMeans(S^2) - mu^2, 1e-12));
  permP <- ifelse(hits > 0, (hits + 1) / (B + 1), pmin(1 / (B + 1), stats::pnorm((obs - mu) / sdv, lower.tail = FALSE)));
  se <- stats::sd(z) * sqrt((1 + 0.01 * (m - 1)) / m + 1 / (p - m));
  if(is.null(lab)) lab <- stats::setNames(feats, feats);
  top <- lapply(idx, function(ii){ ii <- ii[z[ii] > 0]; ii[order(-z[ii])] });
  list(nFeat = p, res = data.frame(term = names(idx), size = m, d = obs, p = pmax(permP, stats::pnorm(obs / se, lower.tail = FALSE)),
                                   le = vapply(top, function(ii) paste(utils::head(lab[feats[ii]], nShow), collapse = ", "), ""),
                                   ids = vapply(top, function(ii) paste(utils::head(feats[ii], 25), collapse = "\t"), ""),
                                   stringsAsFactors = FALSE, row.names = NULL));
}

# The page's "Gene sets" picker: sets of the features whose links changed most, one library per layer (lib: "|"-joined in layer
# order; a layer left out gets its default, KEGG for genes). Reads the scores and shuffles of the last run (diffnet.perm.qs).
DiffNetGeneSets <- function(filenm, lib = ""){
  if(!file.exists("diffnet.perm.qs")) return(0);
  if(!exists(".fa.perm.sets", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_factor_atlas.R");
  pm <- qs::qread("diffnet.perm.qs");
  org <- if(exists("data.org") && !is.null(data.org)) data.org else NA;
  f <- pm$feat;
  layers <- lapply(1:2, function(j){ i <- which(f$layer == j); list(name = pm$layerNames[j], ids = f$key[i], labels = f$label[i], rows = i) });
  avail <- .fa.libs.avail(layers, org)$perLayer;
  want <- strsplit(lib, "|", fixed = TRUE)[[1]];
  lib <- vapply(1:2, function(i) if(i <= length(want) && want[i] %in% avail[[i]]$libs) want[i] else avail[[i]]$default, "");
  sets <- list();
  for(j in 1:2){
    ly <- layers[[j]]; lb <- lib[j];
    if(!nzchar(lb)) next;
    cellLib <- lb %in% c("Cell types", "TF regulons");
    sl <- .fa.set.libs(ly$ids, org);
    ss <- if(identical(lb, "Cell types")) .fa.cell.sets(org) else if(identical(lb, "TF regulons")) .fa.tf.sets(org) else sl$libs[[lb]];
    if(is.null(ss)) next;
    ok <- !is.na(sl$key) & !duplicated(sl$key);
    rows <- ly$rows[ok];
    r <- tryCatch(.dn.sets(stats::setNames(f$z[rows], sl$key[ok]), pm$Zb[rows, , drop = FALSE], ss, minSize = if(cellLib) 10 else sl$minSize,
                           maxSize = if(cellLib) Inf else 500, lab = stats::setNames(ly$labels[ok], sl$key[ok])),
                  error = function(e){ print(paste("[diffnet gene sets]", conditionMessage(e))); NULL });
    if(is.null(r) || !nrow(r$res)) next;
    d <- r$res; d$fdr <- stats::p.adjust(d$p, "BH");
    d <- d[d$fdr < 0.05 & d$d > 0, , drop = FALSE];
    d <- d[order(-d$d), , drop = FALSE];
    keep <- .fa.distinct(strsplit(d$ids, "\t", fixed = TRUE), 10);   # near-duplicate GO names fold into the first
    sets <- c(sets, lapply(keep, function(i) list(layer = ly$name, term = d$term[i], size = d$size[i], d = round(d$d[i], 2),
                                                 fdr = signif(d$fdr[i], 2), le = d$le[i])));
  }
  jsonlite::write_json(list(libs = lapply(avail, function(a) I(a$libs)), lib = I(lib), names = I(pm$layerNames), sets = sets,
                            nperm = pm$nperm), filenm, auto_unbox = TRUE, digits = NA, na = "null", null = "null");
  1;
}
