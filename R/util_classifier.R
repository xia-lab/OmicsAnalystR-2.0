##################################################
## R script for OmicsAnalyst
## Description: the Integration Explorer's elastic net classifier (overview3d.js drawClf): one class of a metadata column
##   against the rest, predicted from each layer alone and from the omics layers together, cross-validated
###################################################

# Writes filenm, the classifier on the session's layers: col, cls: the column and the class predicted (the rest: every other
# sample with a value). Each layer alone, and the omics layers together ("all", clinical layers left out: they get their own
# curve) when there are two or more. Elastic net as OmicsAssist's classifier (util_classification.R .oa_fusion_clf: glmnet,
# alpha 0.5, lambda.min of an inner CV, here on the deviance: the error rate is too coarse to pick lambda on a few dozen
# samples). Each layer enters with its 2000 most variable features (IQR, label-free, as that file's rule). 1 when written
# (a reason in the file when the column cannot be cross-validated), 0 otherwise. diablo: DIABLO on the omics layers together too
# (.clf.run), on the same folds.
GenerateClassifier <- function(filenm, col, cls, folds = 5L, times = 3L, rseed = 28051968L, diablo = FALSE){
  rdt <- .get.rdt.set(); meta <- rdt$dataSet$meta.info;
  if(!(col %in% colnames(meta))) return(0);
  v <- as.character(meta[[col]]); v[v %in% c("", "NA")] <- NA;
  if(!(cls %in% v)) return(0);
  sel.nms <- names(mdata.all)[mdata.all == 1]; dsl <- lapply(sel.nms, readDataset);
  Xs <- lapply(dsl, function(ds){ X <- as.matrix(.layer.data(ds, rdt)); X[, colnames(X) %in% rownames(meta)[!is.na(v)], drop = FALSE] });
  types <- vapply(dsl, function(ds) as.character(ds$type), "");
  y <- stats::setNames(v == cls, rownames(meta));
  lv <- unique(stats::na.omit(v));
  base <- list(col = col, cls = cls, rest = if(length(lv) == 2) setdiff(lv, cls) else "the rest");
  r <- .clf.run(Xs, y, .clf.person(rdt, rownames(meta)), !.is.clin(types), folds, times, rseed, diablo);
  if(!is.null(r$reason)) return(.clf.write(c(base, r), filenm));
  for(l in seq_along(Xs)){
    lay <- r$layers[[l]];
    lay$name <- if(!is.null(dsl[[l]]$readableType)) dsl[[l]]$readableType else types[l];
    lay$fileName <- sel.nms[l]; lay$type <- types[l];
    if(is.null(lay$reason)) for(i in seq_along(lay$sizes)) lay$sizes[[i]]$feats$labels <- I(.ce.lab(Xs[[l]][lay$sizes[[i]]$feats$ids, , drop = FALSE], dsl[[l]]));
    r$layers[[l]] <- lay;
  }
  for(nm in intersect(c("all", "diablo"), names(r))) for(i in seq_along(r[[nm]]$sizes)){ f <- r[[nm]]$sizes[[i]]$feats;
    r[[nm]]$sizes[[i]]$feats$labels <- I(unlist(lapply(seq_along(f$ids), function(j) .ce.lab(Xs[[f$li[j]]][f$ids[j], , drop = FALSE], dsl[[f$li[j]]])))); }
  .clf.write(c(base, r), filenm);
}

.clf.write <- function(x, filenm){ jsonlite::write_json(x, filenm, auto_unbox = TRUE, digits = NA, na = "null"); 1 }

# each sample's individual when individuals have several samples (.person.of: its samples then share a fold), else itself
.clf.person <- function(rdt, smp){ p <- tryCatch(.person.of(smp, rdt), error = function(e) NULL); stats::setNames(if(is.null(p)) smp else as.character(p), smp) }

# The cross-validation (no session objects: tools/test_classifier.R). Xs: features x samples per layer; y: TRUE for the class
# (named by sample, NA: no value); grp: each sample's individual; omics: the layers entering the model together. Folds drawn
# once per repeat over every sample, by class and by individual, so a sample is held out in the same fold by every model; a
# layer uses its own samples, the model together those every omics layer has. Per model: the held-out probability of each
# sample averaged over the repeats, its ROC curve (fpr, tpr), AUC and 95% CI (DeLong), the confusion counts and balanced
# error at 0.5, and each feature kept by some fit: its coefficient averaged over every fit (0 where dropped) and the share of
# fits keeping it. As MetaboAnalyst's multivariate ROC explorer (PerformCV.explore), each model at several numbers of features
# (sizes: its top 5, 10, 15, 25, 50 and 100 by univariate AUC on each training fold, so the held-out samples never rank them,
# then every feature); best: the size with the largest AUC (0-based; the smaller on a tie). Picking the best on the same
# held-out samples flatters it a little, as there. diablo: DIABLO on the omics layers together too (.clf.diablo, the same folds and
# samples as "all"), its sizes the features kept per layer and component (no ranking: its own sparsity picks them), then all.
.clf.run <- function(Xs, y, grp, omics, folds = 5L, times = 3L, rseed = 28051968L, diablo = FALSE){
  Xs <- lapply(Xs, .clf.prep);
  smp <- intersect(names(y)[!is.na(y)], unique(unlist(lapply(Xs, colnames))));
  yy <- y[smp]; g <- grp[smp];
  units <- tapply(yy, g, function(z) mean(z) >= 0.5);   # an individual's class: its majority
  m <- min(sum(units), sum(!units));
  if(length(smp) < 16 || min(sum(yy), sum(!yy)) < 5 || m < 3)
    return(list(reason = sprintf("Too few samples to cross-validate: %d in the class and %d in the rest (at least 5 each, 16 in all, and 3 individuals each).", sum(yy), sum(!yy))));
  k <- max(2L, min(as.integer(folds), m));
  sets <- stats::setNames(lapply(Xs, function(X) X[, colnames(X) %in% smp, drop = FALSE]), character(length(Xs)));
  if(sum(omics) >= 2){
    sh <- Reduce(intersect, lapply(sets[omics], colnames));
    sets$all <- do.call(rbind, lapply(which(omics), function(l) `rownames<-`(sets[[l]][, sh, drop = FALSE], paste0(l, "\t", rownames(sets[[l]])))));
    if(isTRUE(diablo)) sets$diablo <- sets$all;
  }
  blk <- sub("\t.*", "", rownames(sets$all));   # each feature's layer, for DIABLO's blocks
  ks <- lapply(seq_along(sets), function(s){ n <- if(names(sets)[s] == "diablo") max(table(blk)) else nrow(sets[[s]]); c(.CLF_K[.CLF_K < n], nrow(sets[[s]])) });
  acc <- lapply(seq_along(sets), function(s) lapply(ks[[s]], function(q) list(ps = numeric(ncol(sets[[s]])), pn = numeric(ncol(sets[[s]])), bs = numeric(nrow(sets[[s]])), bn = numeric(nrow(sets[[s]])), nf = 0)));
  set.seed(rseed);
  for(t in seq_len(times)){
    fo <- .clf.folds(yy, g, k);
    for(f in seq_len(k)) for(s in seq_along(sets)){
      X <- sets[[s]]; te <- fo[colnames(X)] == f; ytr <- yy[colnames(X)][!te]; dia <- names(sets)[s] == "diablo";
      if(!any(te) || min(sum(ytr), sum(!ytr)) < 2) next;
      ord <- if(dia) seq_len(nrow(X)) else order(.clf.rank(X[, !te, drop = FALSE], ytr), decreasing = TRUE);
      for(i in seq_along(ks[[s]])){
        idx <- if(dia) ord else ord[seq_len(ks[[s]][i])];
        r <- tryCatch(if(dia) .clf.diablo(X[, !te, drop = FALSE], blk, ytr, X[, te, drop = FALSE], ks[[s]][i])
                      else .clf.fit(t(X[idx, !te, drop = FALSE]), ytr, t(X[idx, te, drop = FALSE])), error = function(e) NULL);
        if(is.null(r)) next;
        a <- acc[[s]][[i]]; a$ps[te] <- a$ps[te] + r$p; a$pn[te] <- a$pn[te] + 1;
        a$bs[idx] <- a$bs[idx] + r$b; a$bn[idx] <- a$bn[idx] + (r$b != 0); a$nf <- a$nf + 1; acc[[s]][[i]] <- a;
      }
    }
  }
  res <- lapply(seq_along(sets), function(s) {
    z <- lapply(seq_along(ks[[s]]), function(i) { u <- .clf.summary(acc[[s]][[i]], yy[colnames(sets[[s]])], match(colnames(sets[[s]]), smp), sets[[s]]); if(!is.null(u)) u$k <- ks[[s]][i]; u });
    z <- Filter(Negate(is.null), z);
    if(!length(z)) return(list(reason = if(names(sets)[s] == "diablo") "DIABLO could not be fitted on every fold." else "The elastic net could not be fitted on every fold of this layer."));
    list(nFeat = nrow(sets[[s]]), best = which.max(vapply(z, `[[`, 0, "auc")) - 1L, sizes = z) });
  if(all(vapply(res, function(z) !is.null(z$reason), TRUE))) return(list(reason = "The elastic net could not be fitted on any layer."));
  names(res) <- names(sets);
  out <- list(folds = k, times = times, samples = I(smp), y = I(as.integer(yy)), person = !identical(unname(g), smp),
              layers = unname(res[seq_along(Xs)]));
  for(nm in intersect(c("all", "diablo"), names(sets))) if(is.null(res[[nm]]$reason)){
    a <- res[[nm]];
    for(i in seq_along(a$sizes)){ sp <- strsplit(a$sizes[[i]]$feats$ids, "\t", fixed = TRUE);
      a$sizes[[i]]$feats$li <- I(as.integer(vapply(sp, `[`, "", 1))); a$sizes[[i]]$feats$ids <- I(vapply(sp, `[`, "", 2)); }
    out[[nm]] <- a;
  }
  if(isTRUE(diablo) && is.null(out$diablo)) out$diabloReason <- if(is.null(sets$diablo)) "DIABLO needs two omics layers or more." else res$diablo$reason;
  out;
}

# the numbers of features each model is also fitted on (MetaboAnalyst's GetFeatureNumbers for more than 100 features), below its own
.CLF_K <- c(5, 10, 15, 25, 50, 100);

# each feature's univariate AUC distance from 0.5 on a training fold (X: features x samples, y: TRUE for the class), the rank to
# pick its top features by (MetaboAnalyst's default ranking, caTools::colAUC)
.clf.rank <- function(X, y){ n1 <- sum(y); R <- matrix(t(apply(X, 1, rank)), nrow(X)); abs((rowSums(R[, y, drop = FALSE]) - n1 * (n1 + 1) / 2) / (n1 * sum(!y)) - 0.5) }

# the 2000 most variable features (IQR: label-free), a gap filled with the feature's mean
.clf.prep <- function(X, keep = 2000L){
  X <- as.matrix(X); X <- X[rowSums(is.finite(X)) >= 3, , drop = FALSE];
  if(nrow(X) > keep){ q <- apply(X, 1, stats::IQR, na.rm = TRUE); q[!is.finite(q)] <- -Inf; X <- X[order(q, decreasing = TRUE)[seq_len(keep)], , drop = FALSE]; }
  mu <- rowMeans(X, na.rm = TRUE); i <- which(!is.finite(X), arr.ind = TRUE); X[i] <- mu[i[, 1]];
  X;
}

# a fold per sample (1..k): an individual's samples together, each class's individuals spread evenly over the folds
.clf.folds <- function(y, g, k){
  u <- unique(g); uy <- tapply(y, g, function(z) mean(z) >= 0.5)[u]; f <- integer(length(u));
  for(c in c(TRUE, FALSE)){ i <- which(uy == c); f[i] <- sample(rep_len(seq_len(k), length(i))); }
  stats::setNames(f[match(g, u)], names(y));
}

# one elastic net (samples x features): the test samples' probability of the class and the coefficients at lambda.min
.clf.fit <- function(Xtr, ytr, Xte){
  yf <- factor(ytr, levels = c(FALSE, TRUE));
  cv <- glmnet::cv.glmnet(Xtr, yf, family = "binomial", alpha = 0.5, nfolds = max(3L, min(5L, sum(ytr), sum(!ytr))));
  list(p = as.numeric(stats::predict(cv, Xte, s = "lambda.min", type = "response")), b = as.numeric(stats::coef(cv, s = "lambda.min"))[-1]);
}

# one DIABLO (mixOmics block sparse PLS-DA, 2 components, the layers linked at 0.1 as its authors advise for prediction) on the
# training samples (X: features x samples, blk: each feature's layer): kx features kept per layer and component (all of a layer:
# block PLS-DA). The test samples' predicted membership of the class (its prediction weighted across the layers; above 0.5 is its
# max.dist call) and each feature's loadings summed over the components, each component turned so that positive is higher in the
# class (0: not kept)
.clf.diablo <- function(Xtr, blk, ytr, Xte, kx){
  ok <- apply(Xtr, 1, stats::sd) > 0;   # constant on these samples: it cannot be scaled
  B <- split(which(ok), blk[ok]);
  bl <- function(Z) stats::setNames(lapply(B, function(i) `colnames<-`(t(Z[i, , drop = FALSE]), i)), paste0("L", names(B)));
  Btr <- bl(Xtr); Bte <- bl(Xte);
  d <- matrix(0.1, length(B), length(B), dimnames = list(names(Btr), names(Btr))); diag(d) <- 0;
  m <- suppressMessages(mixOmics::block.splsda(Btr, factor(ytr, levels = c(FALSE, TRUE)), ncomp = 2, design = d,
         keepX = stats::setNames(lapply(B, function(i) rep(min(kx, length(i)), 2)), names(Btr))));
  pr <- suppressMessages(stats::predict(m, Bte));
  b <- numeric(nrow(Xtr));
  for(nb in names(Btr)){ L <- m$loadings[[nb]]; V <- m$variates[[nb]];
    b[as.integer(rownames(L))] <- as.numeric(L %*% sign(colMeans(V[ytr, , drop = FALSE]) - colMeans(V[!ytr, , drop = FALSE]))); }
  list(p = as.numeric(pr$WeightedPredict[, "TRUE", 2]), b = b);
}

# a model's results from its sums (a: acc), its samples' classes y (their indices at: into the samples sent) and its data X (features x
# those samples). band: the curve's 95% CI, sensitivity at every 0.05 of specificity (pROC ci.se, 200 stratified bootstraps), as
# MetaboAnalyst's ROC shades it; up: per kept feature, whether its median is higher in the class (MetaboAnalyst's High/Low strip)
.clf.summary <- function(a, y, at, X){
  ids <- rownames(X);
  if(!a$nf || any(a$pn == 0)) return(NULL);
  p <- a$ps / a$pn;
  roc <- pROC::roc(response = y, predictor = p, levels = c(FALSE, TRUE), direction = "<", quiet = TRUE);
  ci <- as.numeric(pROC::ci.auc(roc));
  o <- order(1 - roc$specificities, roc$sensitivities);
  tp <- sum(y & p >= 0.5); fn <- sum(y & p < 0.5); fp <- sum(!y & p >= 0.5); tn <- sum(!y & p < 0.5);
  kept <- which(a$bn > 0); kept <- kept[order(-a$bn[kept], -abs(a$bs[kept]))];
  sp <- seq(0, 1, 0.05);
  b <- tryCatch({ set.seed(1); pROC::ci.se(roc, specificities = sp, boot.n = 200) }, error = function(e) NULL);
  up <- vapply(kept, function(i) stats::median(X[i, y]) > stats::median(X[i, !y]), TRUE);
  list(n = length(y), nFeat = length(ids), auc = round(ci[2], 4), lo = round(ci[1], 4), hi = round(ci[3], 4),
       ber = round(0.5 * (fn / (tp + fn) + fp / (fp + tn)), 4), conf = list(tp = tp, fn = fn, fp = fp, tn = tn),
       fpr = I(round(1 - roc$specificities[o], 4)), tpr = I(round(roc$sensitivities[o], 4)),
       smp = I(at), prob = I(round(pmin(pmax(p, 0), 1), 4)),   # DIABLO's predicted membership can pass 0 or 1 a little
       band = if(!is.null(b)) list(fpr = I(rev(1 - sp)), lo = I(round(rev(b[, 1]), 4)), hi = I(round(rev(b[, 3]), 4))),
       feats = list(ids = I(ids[kept]), coef = I(signif(a$bs[kept] / a$nf, 4)), freq = I(round(a$bn[kept] / a$nf, 3)), up = I(up)));
}
