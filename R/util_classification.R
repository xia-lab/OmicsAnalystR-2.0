##################################################
## R scripts for OmicsAnalyst
## Description: Multi-omics classification & biomarker analysis
##
## Engine: cross-validated learner panel (elastic net, random forest, linear SVM,
## PLS-DA, sPLS-DA) run on every omics layer alone and on all layers concatenated,
## plus DIABLO on the layers as separate blocks -- all inside ONE repeated k-fold CV,
## so a single pass yields the learner comparison, the fusion-vs-single-layer test
## (Nadeau-Bengio corrected), held-out ROC curves and feature selection stability.
## On top of it: univariate ROC per feature and cross-validated custom panels.
##
## The section marked PORTED is copied verbatim from OmicsAssist
## (aitools_oa_fusion.R, omicsverse_autoclean.R, omicsverse_classify.R @ 964cccf2a),
## (plus the in-fold DIABLO seeding fix, applied to both repos 2026-10-08, and late fusion,
## .oa_late_fuse, both repos 2026-10-27), except that mixOmics calls are namespace-qualified here
## and the CV also collects class votes for confusion matrices. Keep those function names and bodies in
## sync with OmicsAssist so fixes can be carried across.
##
## Sourced on demand (RDataUtils), not part of the compiled LoadScripts set.
###################################################

########################## PORTED (keep in sync) ##########################

.oa_ber <- function(true, pred) {
  true <- factor(true); cls <- levels(true)
  mean(vapply(cls, function(c){ i <- true==c; if (!any(i)) NA_real_ else 1 - mean(pred[i]==c) }, numeric(1)), na.rm = TRUE)
}

# Learner set for the fusion comparison — the SAME learners as the Biomarker Analysis module
# (Random Forest / SVM / PLS-DA) plus glmnet (elastic-net). Names = display labels.
# Known learner tokens are exactly names(.oa_clf_names): glmnet, rf, svm, plsda.
# DIABLO is a classifier here, not a level the others are measured against: it is selectable and
# deselectable exactly like the rest. It differs only in consuming the layers natively rather than
# a concatenated matrix, which is why it is fitted separately below instead of through .oa_fusion_clf.
.oa_clf_names <- c(glmnet = "glmnet (elastic-net)", rf = "Random Forest", svm = "SVM",
                   plsda = "PLS-DA", splsda = "sPLS-DA",
                   diablo = "DIABLO")

# Package each learner needs. Used to drop a learner whose package is absent instead of
# letting library() abort the whole benchmark.
.oa_clf_pkg <- c(glmnet = "glmnet", rf = "ranger", svm = "e1071", plsda = "mixOmics",
                 splsda = "mixOmics", diablo = "mixOmics")

# Multi-class classifier dispatch for the fusion CV: fit `method` on Xtr/ytr (rows = samples,
# cols = features) and return predicted CLASS labels for Xte. Multi-class capable so it works
# on the primary phenotype whether it has 2 or >2 groups.
.oa_fusion_clf <- function(method, Xtr, ytr, Xte) {
  Xtr <- as.matrix(Xtr); Xte <- as.matrix(Xte); ytr <- droplevels(factor(ytr)); fn <- colnames(Xtr)
  na_p <- rep(NA_real_, nrow(Xte))
  nullret <- list(pred = rep(NA_character_, nrow(Xte)), imp = setNames(numeric(0), character(0)), prob = na_p, pos = NA_character_)
  if (nlevels(ytr) < 2L) return(nullret)
  binary <- nlevels(ytr) == 2L; pos <- if (binary) levels(ytr)[2] else NA_character_
  # Returns list(pred = predicted CLASS labels for Xte, imp = named per-feature importance,
  # prob = held-out P(positive class) for a BINARY outcome (else NA), pos = positive class) —
  # the same fitted model provides all three, so the ROC / probability plots and the per-fold
  # feature stability cost no extra fit.
  tryCatch({
    if (method == "glmnet") {
      fam <- if (nlevels(ytr) > 2L) "multinomial" else "binomial"
      cv <- glmnet::cv.glmnet(Xtr, ytr, family = fam, alpha = 0.5, nfolds = 5, type.measure = "class")
      pred <- as.character(predict(cv, Xte, s = "lambda.min", type = "class"))
      co <- coef(cv, s = "lambda.min")
      v <- if (is.list(co)) Reduce(`+`, lapply(co, function(z) abs(as.numeric(as.matrix(z))[-1])))
           else abs(as.numeric(as.matrix(co))[-1])
      prob <- if (binary) as.numeric(predict(cv, Xte, s = "lambda.min", type = "response")) else na_p
      list(pred = pred, imp = setNames(v, fn), prob = prob, pos = pos)
    } else if (method == "rf") {
      # ranger (multi-threaded) rather than randomForest: same 500 trees and Gini (impurity) importance,
      # about 10x faster here, which made random forest half of a default run. One probability forest
      # gives both the class (highest probability) and P(positive class).
      m <- ranger::ranger(x = Xtr, y = ytr, num.trees = 500, probability = TRUE, importance = "impurity",
                          num.threads = max(1L, min(4L, parallel::detectCores(), na.rm = TRUE)), seed = 1L)
      P <- predict(m, data = Xte)$predictions
      prob <- if (binary) tryCatch(as.numeric(P[, pos]), error = function(e) na_p) else na_p
      list(pred = colnames(P)[max.col(P, ties.method = "first")], imp = m$variable.importance, prob = prob, pos = pos)
    } else if (method == "svm") {
      m <- e1071::svm(Xtr, ytr, kernel = "linear", type = "C-classification", probability = binary)
      w <- tryCatch({ ww <- t(m$coefs) %*% m$SV; setNames(as.numeric(colSums(ww^2)), colnames(m$SV)) },
                    error = function(e) setNames(numeric(0), character(0)))
      pr <- predict(m, Xte, probability = binary)
      prob <- if (binary) tryCatch(as.numeric(attr(pr, "probabilities")[, pos]), error = function(e) na_p) else na_p
      list(pred = as.character(pr), imp = w, prob = prob, pos = pos)
    } else if (method == "plsda") {
      nc <- max(1L, min(3L, nlevels(ytr) - 1L, ncol(Xtr) - 1L))
      m <- mixOmics::plsda(Xtr, ytr, ncomp = nc)
      v <- tryCatch(setNames(rowMeans(abs(m$loadings$X[, 1:nc, drop = FALSE])), rownames(m$loadings$X)),
                    error = function(e) setNames(numeric(0), character(0)))
      pp <- predict(m, Xte)
      prob <- if (binary) tryCatch({ sc <- pp$predict[, , nc]; ex <- exp(sc - apply(sc, 1, max)); (ex / rowSums(ex))[, pos] }, error = function(e) na_p) else na_p
      list(pred = as.character(pp$class$max.dist[, nc]), imp = v, prob = prob, pos = pos)
    } else if (method == "splsda") {
      # Sparse PLS-DA: the same predict/loadings contract as plsda, plus L1 selection. keepX is
      # the sparsity, capped at the fold's width so a narrow block cannot ask for more features
      # than it has. Only the SELECTED features carry a loading, so the importance vector is
      # naturally sparse — that is the method working, not a missing-importance bug.
      nc <- max(1L, min(3L, nlevels(ytr) - 1L, ncol(Xtr) - 1L))
      kx <- max(1L, min(10L, ncol(Xtr)))
      m <- mixOmics::splsda(Xtr, ytr, ncomp = nc, keepX = rep(kx, nc))
      v <- tryCatch(setNames(rowMeans(abs(m$loadings$X[, 1:nc, drop = FALSE])), rownames(m$loadings$X)),
                    error = function(e) setNames(numeric(0), character(0)))
      pp <- predict(m, Xte)
      prob <- if (binary) tryCatch({ sc <- pp$predict[, , nc]; ex <- exp(sc - apply(sc, 1, max)); (ex / rowSums(ex))[, pos] }, error = function(e) na_p) else na_p
      list(pred = as.character(pp$class$max.dist[, nc]), imp = v, prob = prob, pos = pos)
    } else nullret
  }, error = function(e) nullret)
}

# Late fusion (late integration, Picard et al. 2021): one learner fitted on each layer separately,
# its held-out predictions combined. Binary outcome: the mean of the layers' P(positive class) (soft
# vote), class at 0.5. Multi-class: majority vote of the layers' predicted classes (a tie goes to the
# class listed first). A layer whose model failed is left out of the combination. No extra fits: it
# reuses the single-layer models of the same fold.
.oa_late_fuse <- function(outs, lv, pos) {
  n <- max(vapply(outs, function(o) length(o$pred), integer(1)))
  P <- do.call(cbind, lapply(outs, function(o) if (length(o$prob) == n) as.numeric(o$prob) else rep(NA_real_, n)))
  if (!is.na(pos) && any(is.finite(P))) {
    prob <- suppressWarnings(rowMeans(P, na.rm = TRUE)); prob[!is.finite(prob)] <- NA_real_
    pred <- ifelse(is.na(prob), NA_character_, ifelse(prob >= 0.5, pos, setdiff(lv, pos)[1]))
    return(list(pred = pred, prob = prob))
  }
  C <- do.call(cbind, lapply(outs, function(o) if (length(o$pred) == n) as.character(o$pred) else rep(NA_character_, n)))
  pred <- apply(C, 1, function(r) { r <- r[!is.na(r)]
    if (!length(r)) NA_character_ else { t <- table(factor(r, levels = lv)); names(t)[which.max(t)] } })
  list(pred = unname(pred), prob = rep(NA_real_, n))
}

# Top-k features (by importance) selected this fold — used to accumulate stability frequency.
.oa_topfeat <- function(imp, k = 20L) {
  imp <- imp[is.finite(imp) & imp > 0]
  if (!length(imp)) return(character(0))
  names(sort(imp, decreasing = TRUE))[seq_len(min(k, length(imp)))]
}


# groups: each sample's individual, or NULL. Given, the folds hold out whole individuals (not stratified by y).
.oa_fusion_cv <- function(blocks, y, folds, times, keepX, learners = c("glmnet"),
                          rseed = 28051968L, groups = NULL) {
  y <- droplevels(factor(y))
  nb <- length(blocks); bn_names <- names(blocks)
  if (is.null(bn_names)) bn_names <- paste0("block", seq_len(nb))
  ## FEATURE TRIMMING — the owner's rule for classification (21 Sep 2026): each block enters the
  ## learners with its top 2,000 features by interquartile range (single-omics ov_classify: 5,000),
  ## the ranking PerformFeatureFilter uses. Label-free, before the folds, and NEVER the DE result.
  ## Blocks here are samples x features.
  trim_note <- NULL
  .tot <- vapply(blocks, function(b) ncol(as.matrix(b)), integer(1))
  if (any(.tot > 2000L)) {
    blocks <- lapply(blocks, function(b) {
      b <- as.matrix(b); if (ncol(b) <= 2000L) return(b)
      v <- apply(b, 2, stats::IQR, na.rm = TRUE); v[is.na(v)] <- -Inf
      b[, order(v, decreasing = TRUE)[seq_len(2000L)], drop = FALSE]
    })
    trim_note <- paste(sprintf("%s: 2,000 of %s", bn_names[.tot > 2000L], format(.tot[.tot > 2000L], big.mark = ",", trim = TRUE)), collapse = "; ")
  }
  # clamp folds so no class has fewer members than the fold count (avoids empty CV folds)
  folds <- max(2L, min(folds, min(table(y))))
  design <- matrix(0.1, nb, nb, dimnames = list(bn_names, bn_names)); diag(design) <- 0
  infold <- function(tr, te){ mu <- colMeans(tr); list(tr = sweep(tr,2,mu,"-"), te = sweep(te,2,mu,"-")) }
  ## Same seed, same reason, same default as ov_classify and the three biomarker clones:
  ## unseeded folds made every re-run of this CV report different BER numbers.
  set.seed(rseed)
  ## Feature IDs shared ACROSS layers (same analyte measured on >1 platform) are merged
  ## ONLY in the fused concatenation, per the upload duplicate policy (ov.dup.merge).
  ## Per-layer baselines and DIABLO keep each block's own feature space untouched.
  ## "reject" cannot apply across tables (both platforms legitimately carry the ID),
  ## so it degrades to keeping both copies under disambiguated names.
  fused0 <- do.call(cbind, unname(lapply(blocks, as.matrix)))
  fused_note <- NULL
  if (anyDuplicated(colnames(fused0))) {
    ncross <- sum(duplicated(colnames(fused0)))
    mg <- if (exists("ov_merge_duplicate_features")) ov_merge_duplicate_features(t(fused0), label = "fused matrix (cross-layer)") else NULL
    if (is.null(mg) || is.null(mg$data)) {
      colnames(fused0) <- make.unique(colnames(fused0), sep = "__")
      fused_note <- paste0(ncross, " feature ID(s) shared across layers kept as separate features in the fused matrix (duplicate policy: no merge)")
      message("[oa/fusion] ", fused_note)
    } else {
      fused0 <- t(mg$data)
      fused_note <- paste0(mg$n, " feature ID(s) shared across layers merged (", mg$opt, ") in the fused matrix only; per-layer models and DIABLO keep each platform's own copy")
      message("[oa/fusion] ", fused_note)
    }
  }
  if (!is.null(groups)) folds <- min(folds, length(unique(groups)))
  fset <- if (is.null(groups)) caret::createMultiFolds(y, k = folds, times = times) else
    unlist(lapply(seq_len(times), function(t) {
      u <- unique(as.character(groups)); fo <- stats::setNames(sample(rep(seq_len(folds), length.out = length(u))), u)[as.character(groups)]
      lapply(seq_len(folds), function(k) which(fo != k))
    }), recursive = FALSE)
  ber_by <- list(); sel <- character(0); feat_by <- list()
  # pooled held-out predicted probabilities per model (binary outcome only) — averaged across
  # every fold in which a sample was held out; drives the CV ROC + predicted-probability plots.
  binary <- nlevels(y) == 2L; pos <- if (binary) levels(y)[2] else NA_character_
  prob_sum <- list(); prob_cnt <- list()
  # held-out predicted CLASS votes per model (samples x classes, summed over repeats) -> confusion
  # matrices for any number of classes, consistent with the per-fold BER
  votes <- list()
  addv <- function(key, idx, pred) {
    if (is.null(votes[[key]])) votes[[key]] <<- matrix(0L, length(y), nlevels(y), dimnames = list(NULL, levels(y)))
    j <- match(as.character(pred), levels(y)); ok <- !is.na(j); if (!any(ok)) return(invisible())
    ij <- cbind(idx[ok], j[ok]); votes[[key]][ij] <<- votes[[key]][ij] + 1L
  }
  poolp <- function(key, idx, p) {
    if (!binary) return(invisible())
    if (is.null(prob_sum[[key]])) { prob_sum[[key]] <<- rep(0, length(y)); prob_cnt[[key]] <<- rep(0L, length(y)) }
    ok <- is.finite(p); if (!any(ok)) return(invisible())
    prob_sum[[key]][idx[ok]] <<- prob_sum[[key]][idx[ok]] + p[ok]
    prob_cnt[[key]][idx[ok]] <<- prob_cnt[[key]][idx[ok]] + 1L
  }
  for (f in seq_along(fset)) {
    tr <- fset[[f]]; te <- setdiff(seq_along(y), tr); ytr <- droplevels(y[tr]); yte <- y[te]
    # per-block fold-internal centering (fit on train, apply to test) -> named list of {tr,te}
    fb <- lapply(blocks, function(b) infold(b[tr,,drop=FALSE], b[te,,drop=FALSE])); names(fb) <- bn_names
    # fused matrix comes from the pre-merged concatenation (cross-layer dups already resolved),
    # centered per fold exactly like any single block
    fu <- infold(fused0[tr,,drop=FALSE], fused0[te,,drop=FALSE])
    cat_tr <- fu$tr; cat_te <- fu$te
    row <- numeric(0)
    # DIABLO (mixOmics block sparse PLS-DA) on ALL N blocks natively; also
    # collect stable features across every block.
    Xtr <- lapply(fb, `[[`, "tr"); Xte <- lapply(fb, `[[`, "te")
    if ("diablo" %in% learners) {
      mdia <- tryCatch({
        tkx <- setNames(lapply(bn_names, function(z) keepX), bn_names)
        tn <- mixOmics::tune.block.splsda(Xtr, ytr, ncomp=2, test.keepX=tkx, design=design,
              validation="Mfold", folds=5, nrepeat=1, dist="max.dist", BPPARAM=BiocParallel::SerialParam(RNGseed=rseed+f), seed=rseed+f, progressBar=FALSE)
        fit <- mixOmics::block.splsda(Xtr, ytr, ncomp=2, keepX=tn$choice.keepX, design=design, scale=TRUE)
        pr <- predict(fit, Xte)
        sfeat <- unique(unlist(lapply(bn_names, function(b) rownames(fit$loadings[[b]])[rowSums(fit$loadings[[b]]!=0)>0])))
        dprob <- if (binary) tryCatch(as.numeric(pr$WeightedPredict[, , 2][, pos]), error = function(e) rep(NA_real_, length(yte))) else rep(NA_real_, length(yte))
        list(pred=as.character(pr$WeightedVote$max.dist[,2]), sel=sfeat, prob=dprob)
      }, error = function(e) list(pred=rep(NA_character_,length(yte)), sel=character(0), prob=rep(NA_real_,length(yte))))
      dk <- "DIABLO | DIABLO"
      row[dk] <- .oa_ber(yte, mdia$pred); sel <- c(sel, mdia$sel)
      feat_by[[dk]] <- c(feat_by[[dk]], mdia$sel); poolp(dk, te, mdia$prob); addv(dk, te, mdia$pred)
    }
    # single-block baseline per layer + FUSION (naive concatenation of ALL N layers), each
    # evaluated with the SELECTED learner set (glmnet default + opt-in rf/svm/plsda). The same
    # fitted model also yields its top features -> accumulated for the stability plots.
    eval_sets <- c(setNames(lapply(bn_names, function(nm) list(tr = fb[[nm]]$tr, te = fb[[nm]]$te)),
                            paste0(bn_names, " single block")),
                   list("fusion" = list(tr = cat_tr, te = cat_te)))
    for (m in setdiff(learners, "diablo")) {
      lab <- .oa_clf_names[[m]]
      outs <- list()
      for (bn in names(eval_sets)) {
        b <- eval_sets[[bn]]
        rr <- tryCatch(.oa_fusion_clf(m, b$tr, ytr, b$te),
                       error = function(e) list(pred = rep(NA_character_, length(yte)), imp = setNames(numeric(0), character(0))))
        key <- paste0(lab, " | ", bn)
        row[key] <- .oa_ber(yte, rr$pred)
        feat_by[[key]] <- c(feat_by[[key]], .oa_topfeat(rr$imp)); poolp(key, te, rr$prob); addv(key, te, rr$pred)
        if (bn != "fusion") outs[[bn]] <- rr
      }
      # LATE FUSION: the same learner's single-layer predictions of this fold, combined
      if (length(outs) >= 2L) {
        lf <- .oa_late_fuse(outs, levels(y), pos)
        key <- paste0(lab, " | late fusion")
        row[key] <- .oa_ber(yte, lf$pred)
        feat_by[[key]] <- c(feat_by[[key]], unique(unlist(lapply(outs, function(o) .oa_topfeat(o$imp)))))
        poolp(key, te, lf$prob); addv(key, te, lf$pred)
      }
    }
    ber_by[[f]] <- row
  }
  allcols <- Reduce(union, lapply(ber_by, names))
  M <- do.call(rbind, lapply(ber_by, function(v) v[allcols])); colnames(M) <- allcols
  .rmin <- function(v){ v <- v[is.finite(v)]; if (length(v)) min(v) else NA_real_ }
  is_single <- grepl("single block", colnames(M))
  ## "fusion" = the naive all-layer concatenation; "DIABLO" = the multi-block model; "late fusion"
  ## = per-layer predictions combined. All three are fusion for the single-vs-fusion comparison below.
  is_fusion <- grepl("\\| (fusion|DIABLO|late fusion)$", colnames(M))
  bestSingle <- apply(M[, is_single, drop=FALSE], 1, .rmin)
  bestFusion <- apply(M[, is_fusion, drop=FALSE], 1, .rmin)
  dB <- bestFusion - bestSingle
  J <- nrow(M); ntr <- length(fset[[1]]); nte <- length(y) - ntr
  nbv <- (1/J + nte/ntr) * var(dB, na.rm=TRUE); nbt <- mean(dB, na.rm=TRUE)/sqrt(nbv); nbp <- 2*pt(-abs(nbt), df=J-1)
  prob_by <- NULL
  if (binary && length(prob_sum)) {
    prob_by <- lapply(names(prob_sum), function(k) ifelse(prob_cnt[[k]] > 0, prob_sum[[k]] / prob_cnt[[k]], NA_real_))
    names(prob_by) <- names(prob_sum)
  }
  list(M=M, nbp=nbp, dB=mean(dB,na.rm=TRUE), stab=sort(table(sel)/J, decreasing=TRUE), feat_by=feat_by, J=J,
       prob_by=prob_by, votes=votes, pos=pos, fused_note=fused_note, trim_note=trim_note, folds=folds)
}

ov_cv_adequacy <- function(y, min_class_floor = 5L, n_floor = 16L, k = 5L) {
  y  <- factor(as.character(y[!is.na(y) & nzchar(as.character(y))]))
  tb <- table(y); ncl <- length(tb); n <- length(y)
  mc <- if (ncl) min(tb) else 0L
  supervised   <- (ncl >= 2L && n >= n_floor && mc >= min_class_floor)
  underpowered <- supervised && (n < 40L || mc < 10L)
  decision <- if (!supervised) "unsupervised_only"
              else if (underpowered) "supervised_flagged" else "supervised_ok"
  reason <- if (ncl < 2L) "no >=2-class outcome -> unsupervised fusion only"
    else if (n < n_floor) sprintf("n=%d < %d -> too few for CV; unsupervised only", n, n_floor)
    else if (mc < min_class_floor) sprintf("smallest class=%d < %d -> can't stratify; unsupervised only", mc, min_class_floor)
    else if (underpowered) sprintf("n=%d, smallest class=%d -> supervised but UNDERPOWERED (hypothesis-generating)", n, mc)
    else sprintf("n=%d, smallest class=%d -> adequate for %d-fold CV", n, mc, min(k, mc))
  list(decision = decision, n = n, classes = ncl, min_class = mc, folds = min(k, mc), reason = reason)
}

.ov_univariate_rank <- function(Xs, y) {
  y <- droplevels(factor(y))
  if (nlevels(y) != 2L || !ncol(Xs)) return(NULL)
  pos <- y == levels(y)[2]
  fn  <- colnames(Xs)
  if (is.null(fn)) fn <- paste0("V", seq_len(ncol(Xs)))
  auc <- vapply(seq_len(ncol(Xs)), function(j) .ov_auc(y, Xs[, j]), numeric(1))
  pv  <- vapply(seq_len(ncol(Xs)), function(j) {
           v <- Xs[, j]
           tryCatch(stats::t.test(v[pos], v[!pos])$p.value, error = function(e) NA_real_)
         }, numeric(1))
  ## Difference of means on the values AS GIVEN. The matrix reaching ov_classify is already
  ## normalized by the tool's own pipeline (log-transformed for metabo/proteo), so taking a
  ## ratio here would log twice; the column is named for what it is rather than assuming.
  d   <- vapply(seq_len(ncol(Xs)), function(j)
           mean(Xs[pos, j], na.rm = TRUE) - mean(Xs[!pos, j], na.rm = TRUE), numeric(1))
  keep <- is.finite(auc)
  if (!any(keep)) return(NULL)
  out <- data.frame(Feature = fn[keep], AUC = auc[keep], Pvalue = pv[keep],
                    MeanDiff = d[keep], stringsAsFactors = FALSE)
  out$FDR <- stats::p.adjust(out$Pvalue, method = "BH")
  out[order(out$AUC, decreasing = TRUE), , drop = FALSE]
}

.ov_auc <- function(y, prob) {
  y <- factor(y); if (nlevels(y) != 2L) return(NA_real_)
  pos <- y == levels(y)[2]
  if (!any(pos) || all(pos)) return(NA_real_)
  ## rank() puts NAs LAST by default rather than propagating them, so an all-NA probability
  ## vector (a learner that never fitted) yields a clean, entirely fictitious AUC of 1.
  ## Refuse instead: no probabilities means no ROC.
  if (!all(is.finite(prob))) return(NA_real_)
  r <- rank(prob)
  (sum(r[pos]) - sum(pos) * (sum(pos) + 1) / 2) / (sum(pos) * sum(!pos))
}

########################## OmicsAnalyst glue ##########################

.oa.clf.state.file <- "oa_clf_state.qs"
.oa.clf.max.feat <- 2000L   # per layer; IQR-ranked, label-free (the .oa_fusion_cv rule)
.oa.clf.seed <- 28051968L

# Harmonized layers (mdata.all) + the chosen contrast.
#   target == ""            -> all groups (multi-class)
#   reference == "all"      -> target vs. all other samples ("Others")
#   otherwise               -> target vs. reference, other samples dropped
# For a binary contrast the target is the SECOND level, i.e. the positive class whose
# probability the learners report.
# Returns blocks as a named list of samples x features matrices whose columns are
# unique keys "<layer>::<feature id>", plus fmap (key -> id / label / omics).
.oa_clf_data <- function(outcome, target = "", reference = "all") {
  sel.nms <- names(mdata.all)[mdata.all == 1]
  if (!length(sel.nms)) stop("No omics layers are selected.")
  rdtSet <- .get.rdt.set()
  meta <- rdtSet$dataSet$meta.info
  if (is.null(meta) || !(outcome %in% colnames(meta)))
    stop(sprintf("Metadata column '%s' was not found.", outcome))
  mtype <- rdtSet$dataSet$meta.types[outcome]
  if (!is.null(mtype) && !is.na(mtype) && mtype == "cont")
    stop(sprintf("'%s' is continuous; classification needs a categorical outcome.", outcome))

  blocks <- list(); fmap <- list(); trim <- character(0)
  layer.nms <- make.unique(vapply(sel.nms, function(nm) {
    tp <- tryCatch(readDataset(nm)$type, error = function(e) NULL)
    if (is.null(tp) || !nzchar(tp)) nm else tp
  }, character(1)))
  for (i in seq_along(sel.nms)) {
    ds <- readDataset(sel.nms[i])
    X <- as.matrix(ds$data.proc)                       # features x samples
    if (is.null(X) || !nrow(X)) next
    layer <- layer.nms[i]
    ids <- rownames(X)
    lab <- ids
    if (!is.null(ds$enrich_ids) && !is.null(names(ds$enrich_ids))) {
      l2 <- names(ds$enrich_ids)[match(ids, unname(ds$enrich_ids))]
      ok <- !is.na(l2) & nzchar(l2)
      lab[ok] <- l2[ok]
    }
    Xs <- t(X)                                         # samples x features
    v <- apply(Xs, 2, stats::var, na.rm = TRUE)
    keep <- is.finite(v) & v > 0
    Xs <- Xs[, keep, drop = FALSE]; ids <- ids[keep]; lab <- lab[keep]
    if (ncol(Xs) > .oa.clf.max.feat) {
      q <- apply(Xs, 2, stats::IQR, na.rm = TRUE); q[is.na(q)] <- -Inf
      o <- order(q, decreasing = TRUE)[seq_len(.oa.clf.max.feat)]
      trim <- c(trim, sprintf("%s: %s of %s", layer, format(.oa.clf.max.feat, big.mark = ","),
                              format(ncol(Xs), big.mark = ",")))
      Xs <- Xs[, o, drop = FALSE]; ids <- ids[o]; lab <- lab[o]
    }
    # remaining missing values -> feature mean (label-free)
    if (anyNA(Xs)) {
      mu <- colMeans(Xs, na.rm = TRUE)
      for (j in which(colSums(is.na(Xs)) > 0)) Xs[is.na(Xs[, j]), j] <- mu[j]
    }
    keys <- paste0(layer, "::", ids)
    colnames(Xs) <- keys
    blocks[[layer]] <- Xs
    fmap[[layer]] <- data.frame(key = keys, id = ids, label = lab, omics = layer,
                                stringsAsFactors = FALSE)
  }
  if (!length(blocks)) stop("The selected layers contain no usable features.")
  fmap <- do.call(rbind, unname(fmap)); rownames(fmap) <- fmap$key

  common <- Reduce(intersect, c(lapply(blocks, rownames), list(rownames(meta))))
  y <- as.character(meta[common, outcome])
  ok <- !is.na(y) & nzchar(y) & y != "NA"
  common <- common[ok]; y <- y[ok]

  if (!nzchar(target)) {
    yf <- factor(y)
    tag <- if (nlevels(yf) > 2L) "All groups (multi-class)" else paste(rev(levels(yf)), collapse = " vs ")
  } else {
    if (!(target %in% y)) stop(sprintf("Group '%s' has no samples.", target))
    if (reference == "all") {
      y <- ifelse(y == target, target, "Others")
      yf <- factor(y, levels = c("Others", target))
      tag <- paste0(target, " vs others")
    } else {
      if (!(reference %in% y)) stop(sprintf("Group '%s' has no samples.", reference))
      if (reference == target) stop("Target and reference groups must differ.")
      keep <- y %in% c(target, reference)
      common <- common[keep]; y <- y[keep]
      yf <- factor(y, levels = c(reference, target))
      tag <- paste(target, "vs", reference)
    }
  }
  names(yf) <- common
  blocks <- lapply(blocks, function(b) b[common, , drop = FALSE])
  list(blocks = blocks, y = yf, fmap = fmap, samples = common, tag = tag, dsnm = setNames(sel.nms, layer.nms),
       outcome = outcome, trim_note = if (length(trim)) paste(trim, collapse = "; ") else NULL)
}

.oa_clf_learners <- function(learners, nblocks) {
  lrn <- trimws(strsplit(learners, ",", fixed = TRUE)[[1]])
  lrn <- intersect(lrn, names(.oa_clf_names))
  lrn <- lrn[vapply(lrn, function(k) requireNamespace(.oa_clf_pkg[[k]], quietly = TRUE), logical(1))]
  if (nblocks < 2L) lrn <- setdiff(lrn, "diablo")      # DIABLO needs >= 2 blocks
  if (!length(lrn)) lrn <- "glmnet"
  lrn
}

# ROC curve points (fpr/tpr, at most ~maxPts) + DeLong AUC CI for a binary outcome.
.oa_clf_roc <- function(y, p, maxPts = 150L) {
  ok <- is.finite(p) & !is.na(y)
  y <- droplevels(y[ok]); p <- p[ok]
  if (nlevels(y) != 2L || length(unique(p)) < 2L) return(NULL)
  r <- tryCatch(pROC::roc(response = y, predictor = p, levels = levels(y), direction = "<", quiet = TRUE),
                error = function(e) NULL)
  if (is.null(r)) return(NULL)
  fpr <- 1 - r$specificities; tpr <- r$sensitivities
  o <- order(fpr, tpr); fpr <- fpr[o]; tpr <- tpr[o]
  if (length(fpr) > maxPts) {
    i <- unique(round(seq(1, length(fpr), length.out = maxPts))); fpr <- fpr[i]; tpr <- tpr[i]
  }
  ci <- tryCatch(as.numeric(pROC::ci.auc(r, method = "delong")), error = function(e) rep(NA_real_, 3))
  list(fpr = round(fpr, 4), tpr = round(tpr, 4), auc = round(as.numeric(r$auc), 4),
       auc_lo = round(ci[1], 4), auc_hi = round(ci[3], 4), roc = r)
}

.oa_clf_feat_rows <- function(tab, fmap, top = 30L) {
  if (!length(tab)) return(list())
  tab <- head(tab, top)
  k <- names(tab)
  lapply(seq_along(k), function(i) list(key = k[i], label = fmap[k[i], "label"],
                                       omics = fmap[k[i], "omics"], freq = round(as.numeric(tab[[i]]), 3)))
}

# One-way F-test p-values (columns of X) for a multi-class outcome.
.oa_clf_ftest <- function(X, y) {
  y <- droplevels(factor(y)); g <- nlevels(y); n <- length(y)
  gm <- rowsum(X, y) / as.vector(table(y))
  mu <- colMeans(X)
  ssb <- colSums(sweep(gm, 2, mu, "-")^2 * as.vector(table(y)))
  ssw <- colSums((X - gm[as.integer(y), , drop = FALSE])^2)
  f <- (ssb / (g - 1)) / (ssw / (n - g))
  stats::pf(f, g - 1, n - g, lower.tail = FALSE)
}

# Confusion matrix from held-out class votes (samples x classes, summed over CV repeats):
# each sample's majority prediction, so it agrees with the per-fold BER for any number of classes.
.oa_clf_confusion <- function(y, V) {
  if (is.null(V)) return(NULL)
  ok <- rowSums(V) > 0
  if (!any(ok)) return(NULL)
  pred <- levels(y)[apply(V[ok, , drop = FALSE], 1, which.max)]
  tb <- table(factor(as.character(y)[ok], levels = levels(y)), factor(pred, levels = levels(y)))
  list(levels = levels(y), matrix = unname(lapply(seq_len(nrow(tb)), function(i) as.integer(tb[i, ]))),
       recall = unname(round(ifelse(rowSums(tb) > 0, diag(tb) / pmax(rowSums(tb), 1), NA_real_), 3)))
}

# The app's own limma result (Sig. Features step) for one layer, when it tests exactly this contrast
# (same metadata column, same two groups); otherwise NULL.
.oa_clf_limma <- function(ds, outcome, target, reference) {
  res <- ds$comp.res
  if (is.null(res) || !identical(as.character(ds$analysis.var), outcome) ||
      !all(c("P.Value", "adj.P.Val") %in% colnames(res))) return(NULL)
  cn <- tryCatch(colnames(ds$fit.obj$contrasts), error = function(e) NULL)
  if (length(cn) != 1L) return(NULL)
  g <- strsplit(cn, "-", fixed = TRUE)[[1]]
  if (length(g) != 2L || !setequal(make.names(g), make.names(c(target, reference)))) return(NULL)
  res <- as.data.frame(res)
  res$P.Value <- as.numeric(res$P.Value); res$adj.P.Val <- as.numeric(res$adj.P.Val)
  res
}

# Batch columns removed on the Harmonization page are removed only for the integration methods;
# classification runs on data.proc, where they remain. When one is associated with the outcome, the
# learners can predict it instead of biology, so cross-validated performance may be optimistic.
# Returns a note (character) or NULL.
.oa_clf_batch_note <- function(y, samples) {
  rdt <- .get.rdt.set()
  cols <- rdt$dataSet$tech.removed$cols
  meta <- rdt$dataSet$meta.info
  if (!length(cols) || is.null(meta)) return(NULL)
  hits <- character(0)
  for (cn in intersect(cols, colnames(meta))) {
    v <- meta[match(samples, rownames(meta)), cn]
    ok <- !is.na(v) & nzchar(as.character(v))
    if (sum(ok) < 6) next
    cont <- identical(unname(rdt$dataSet$meta.types[cn]), "cont")
    p <- tryCatch(if (cont) {
        stats::kruskal.test(suppressWarnings(as.numeric(as.character(v[ok]))), droplevels(y[ok]))$p.value
      } else {
        tb <- table(droplevels(factor(as.character(v[ok]))), droplevels(y[ok]))
        if (min(dim(tb)) < 2) NA_real_ else stats::fisher.test(tb, simulate.p.value = TRUE, B = 2000)$p.value
      }, error = function(e) NA_real_)
    if (is.finite(p) && p < 0.05)
      hits <- c(hits, sprintf("%s (%s)", cn, if (p < 0.001) "p < 0.001" else paste("p =", format(signif(p, 2)))))
  }
  if (!length(hits)) return(NULL)
  sprintf("%s %s with the outcome. %s removed for the integration methods but not here, so the models can learn %s instead of biology and the cross-validated performance may be optimistic.",
          paste(hits, collapse = ", "), if (length(hits) == 1) "is associated" else "are associated",
          if (length(hits) == 1) "It was" else "They were", if (length(hits) == 1) "it" else "them")
}

.oa_clf_write_json <- function(obj, jsonName) {
  jsonlite::write_json(obj, jsonName, auto_unbox = TRUE, digits = NA, na = "null", null = "null")
}

#' Cross-validated multi-omics classification + biomarker ranking.
#' @param outcome   metadata column (categorical)
#' @param target    group of interest ("" = all groups, multi-class)
#' @param reference reference group, or "all" for target vs. all others
#' @param learners  comma-separated subset of glmnet,rf,svm,plsda,splsda,diablo
#' @param depth     "fast" (3x5-fold CV, DIABLO keepX 5/10) or "thorough" (5x5, keepX 5/10/20)
#' @param jsonName  output JSON for the results page
#' @param nperm     >0: refit the best model on this many label permutations (same folds) for a null BER
#' @return 1 on success, 0 on failure (reason in msg.vec)
PerformMultiOmicsClassification <- function(outcome, target = "", reference = "all",
                                            learners = "glmnet,rf,svm,plsda,diablo",
                                            depth = "fast", jsonName = "oa_clf_result.json", nperm = 0) {
  msg.vec <<- character(0)
  d <- tryCatch(.oa_clf_data(outcome, target, reference),
                error = function(e) { AddMsg(conditionMessage(e)); NULL })
  if (is.null(d)) return(0L)

  folds <- 5L
  times <- if (identical(depth, "thorough")) 5L else 3L
  keepX <- if (identical(depth, "thorough")) c(5, 10, 20) else c(5, 10)
  ad <- ov_cv_adequacy(d$y, k = folds)
  if (ad$decision == "unsupervised_only") {
    AddMsg(paste0("Classification was not run: ", ad$reason, "."))
    return(0L)
  }
  lrn <- .oa_clf_learners(learners, length(d$blocks))
  y <- d$y; binary <- nlevels(y) == 2L

  cv <- tryCatch(suppressWarnings(suppressMessages(
          .oa_fusion_cv(d$blocks, y, folds, times, keepX, lrn, rseed = .oa.clf.seed))),
        error = function(e) { AddMsg(paste("Cross-validation failed:", conditionMessage(e))); NULL })
  if (is.null(cv)) return(0L)
  M <- cv$M
  keep.cols <- colSums(is.finite(M)) > 0
  if (!any(keep.cols)) { AddMsg("No learner could be fitted on these data."); return(0L) }
  M <- M[, keep.cols, drop = FALSE]

  # ---- performance table: one row per learner x data set ----
  model <- sub(" \\| .*$", "", colnames(M))
  set <- sub("^.* \\| ", "", colnames(M))
  level <- ifelse(set == "fusion", "fusion", ifelse(set == "DIABLO", "diablo", ifelse(set == "late fusion", "late", "single")))
  layer <- ifelse(level == "single", sub(" single block$", "", set), "All layers")
  auc <- rep(NA_real_, ncol(M))
  if (binary && !is.null(cv$prob_by))
    auc <- vapply(colnames(M), function(k) {
      p <- cv$prob_by[[k]]; if (is.null(p)) NA_real_ else .ov_auc(y, p) }, numeric(1))
  perf <- data.frame(key = colnames(M), model = model, level = level, layer = layer,
                     ber = round(colMeans(M, na.rm = TRUE), 4),
                     sd = round(apply(M, 2, stats::sd, na.rm = TRUE), 4),
                     auc = round(auc, 4), stringsAsFactors = FALSE)
  perf <- perf[order(perf$ber), , drop = FALSE]
  best <- perf$key[1]
  # best of several models picked on the folds that also estimate its error: optimistic (Varma & Simon 2006)
  selection.note <- if (nrow(perf) > 1)
    sprintf("The best model was picked among %d on the same cross-validation folds that estimate its error, so its balanced error rate is somewhat optimistic. All estimates are internal to this dataset; an independent cohort is needed to confirm them.", nrow(perf)) else
    "All estimates are internal to this dataset; an independent cohort is needed to confirm them."
  permutation <- if (nperm > 0) tryCatch(.oa_clf_permutation(d, y, folds, times, keepX, perf, as.integer(nperm)),
                                         error = function(e) { AddMsg(paste("Permutation baseline failed:", conditionMessage(e))); NULL }) else NULL

  # ---- fusion vs. best single layer ----
  # Paired fold-wise test of the two models the page reports (best fusion vs. best single layer,
  # each chosen by mean BER), so the difference shown equals bestFusionBer - bestSingleBer.
  # (cv$dB / cv$nbp from the ported engine compare per-fold minima over unequal numbers of
  # candidates -- learners x layers vs. learners + DIABLO -- and can disagree in sign with the
  # reported means.) Nadeau-Bengio correction with n_test/n_train = 1/(k-1).
  sgl <- perf[perf$level == "single", , drop = FALSE]
  fus <- perf[perf$level != "single", , drop = FALSE]
  fusion.test <- list(
    available = nrow(sgl) > 0 && nrow(fus) > 0 && length(d$blocks) >= 2L,
    bestSingle = if (nrow(sgl)) sgl$key[1] else NA, bestSingleBer = if (nrow(sgl)) sgl$ber[1] else NA,
    bestFusion = if (nrow(fus)) fus$key[1] else NA, bestFusionBer = if (nrow(fus)) fus$ber[1] else NA,
    deltaBer = NA, p = NA)
  if (isTRUE(fusion.test$available)) {
    k.used <- max(2L, min(folds, min(table(y))))
    dd <- M[, fusion.test$bestFusion] - M[, fusion.test$bestSingle]
    dd <- dd[is.finite(dd)]
    if (length(dd)) fusion.test$deltaBer <- round(mean(dd), 4)
    if (length(dd) >= 2L && stats::var(dd) > 0) {
      tt <- mean(dd) / sqrt((1 / length(dd) + 1 / (k.used - 1)) * stats::var(dd))
      fusion.test$p <- signif(2 * stats::pt(-abs(tt), df = length(dd) - 1), 4)
    }
  }
  fusion.test$verdict <- if (!isTRUE(fusion.test$available)) "na"
    else if (isTRUE(fusion.test$p < 0.05) && isTRUE(fusion.test$deltaBer < 0)) "fusion_better"
    else if (isTRUE(fusion.test$p < 0.05) && isTRUE(fusion.test$deltaBer > 0)) "single_better" else "no_difference"

  # ---- held-out ROC per model (binary) + per-sample probabilities ----
  rocs <- list(); probs <- NULL
  confusion <- .oa_clf_confusion(y, cv$votes[[best]])
  if (binary && !is.null(cv$prob_by)) {
    for (k in perf$key) {
      p <- cv$prob_by[[k]]; if (is.null(p)) next
      rr <- .oa_clf_roc(y, p)
      if (!is.null(rr)) rocs[[k]] <- rr[c("fpr", "tpr", "auc", "auc_lo", "auc_hi")]
    }
    pb <- cv$prob_by[[best]]
    if (!is.null(pb)) {
      pred <- ifelse(pb >= 0.5, levels(y)[2], levels(y)[1])
      probs <- data.frame(sample = d$samples, truth = as.character(y), prob = round(pb, 4),
                          correct = pred == as.character(y), stringsAsFactors = FALSE)
      probs <- probs[is.finite(probs$prob), , drop = FALSE]
    }
  }

  # ---- selection stability: each learner's best model ----
  J <- cv$J; stab <- list(); panels <- list()
  for (lab in unique(perf$model)) {
    k <- perf$key[perf$model == lab][1]                # perf is BER-sorted
    fb <- cv$feat_by[[k]]
    if (!length(fb)) next
    tab <- sort(table(fb) / J, decreasing = TRUE)
    stab[[lab]] <- list(model = k, features = .oa_clf_feat_rows(tab, d$fmap, 30L))
    if (any(tab >= 0.5)) panels[[lab]] <- tab[tab >= 0.5]
  }
  consensus <- list()
  if (length(panels)) {
    fa <- unique(unlist(lapply(panels, names)))
    cnt <- vapply(fa, function(f) sum(vapply(panels, function(p) f %in% names(p), logical(1))), integer(1))
    by <- vapply(fa, function(f) paste(names(panels)[vapply(panels, function(p) f %in% names(p), logical(1))],
                                       collapse = ", "), character(1))
    mf <- vapply(fa, function(f) mean(vapply(panels, function(p) if (f %in% names(p)) as.numeric(p[[f]]) else NA_real_,
                                             numeric(1)), na.rm = TRUE), numeric(1))
    o <- order(-cnt, -mf)
    # a consensus needs agreement: with two or more learners, drop features only one of them keeps
    if (length(panels) >= 2L) o <- o[cnt[o] >= 2L]
    consensus <- lapply(o, function(i) list(key = fa[i], label = d$fmap[fa[i], "label"], omics = d$fmap[fa[i], "omics"],
                                            methods = cnt[[i]], selectedBy = by[[i]], meanFreq = round(mf[[i]], 3)))
  }

  # ---- univariate ranking on the same (uncentered) matrix ----
  X <- do.call(cbind, unname(d$blocks))
  if (binary) {
    univ <- .ov_univariate_rank(X, y)
    names(univ)[names(univ) == "Feature"] <- "key"
    # AUC < 0.5 = lower in the target; rank by |AUC - 0.5| so strongly down-regulated features
    # are not pushed past the display cut-off below
    univ <- univ[order(-abs(univ$AUC - 0.5), univ$Pvalue), , drop = FALSE]
  } else {
    pv <- .oa_clf_ftest(X, y)
    univ <- data.frame(key = colnames(X), AUC = NA_real_, Pvalue = pv, MeanDiff = NA_real_,
                       FDR = stats::p.adjust(pv, "BH"), stringsAsFactors = FALSE)
    univ <- univ[order(univ$Pvalue), , drop = FALSE]
  }
  univ$label <- d$fmap[univ$key, "label"]; univ$omics <- d$fmap[univ$key, "omics"]
  # p / FDR: the app's limma result where it tests this exact two-group contrast (FDR over all of
  # that layer's features), otherwise the t-test (binary) / F-test (multi-class) above
  univ$src <- if (binary) "t-test" else "F-test"
  limma.layers <- character(0)
  if (binary && nzchar(target) && reference != "all") {
    for (layer in names(d$dsnm)) {
      de <- tryCatch(.oa_clf_limma(readDataset(d$dsnm[[layer]]), outcome, target, reference), error = function(e) NULL)
      if (is.null(de)) next
      idx <- which(univ$omics == layer)
      m <- match(d$fmap[univ$key[idx], "id"], rownames(de))
      ok <- !is.na(m)
      if (!any(ok)) next
      univ$Pvalue[idx[ok]] <- de$P.Value[m[ok]]; univ$FDR[idx[ok]] <- de$adj.P.Val[m[ok]]; univ$src[idx[ok]] <- "limma"
      limma.layers <- c(limma.layers, layer)
    }
  }

  # ---- files ----
  utils::write.csv(perf[, c("model", "layer", "level", "ber", "sd", "auc")], "oa_clf_performance.csv", row.names = FALSE)
  utils::write.csv(univ[, c("label", "omics", "AUC", "Pvalue", "FDR", "src", "MeanDiff", "key")],
                   "oa_clf_univariate.csv", row.names = FALSE)
  if (length(consensus))
    utils::write.csv(do.call(rbind, lapply(consensus, as.data.frame)), "oa_clf_consensus.csv", row.names = FALSE)
  if (binary && !is.null(cv$prob_by)) {
    pm <- do.call(cbind, lapply(perf$key, function(k) cv$prob_by[[k]]))
    colnames(pm) <- perf$key
    utils::write.csv(data.frame(sample = d$samples, truth = as.character(y), round(pm, 4), check.names = FALSE),
                     "oa_clf_probabilities.csv", row.names = FALSE)
  }
  qs::qsave(list(X = X, y = y, fmap = d$fmap, samples = d$samples, folds = folds, times = times,
                 tag = d$tag, outcome = outcome), .oa.clf.state.file)

  # BER and the confusion matrix use a 0.5 probability cut-off; with unbalanced groups the
  # learners can sit at the majority class (BER ~0.5) while still ranking samples well.
  tb <- table(y)
  imb.note <- if (min(tb) / max(tb) < 1/3)
    sprintf("Groups are unbalanced (%s). Balanced error rate uses a 0.5 probability cut-off, so AUC is the more informative measure here (click the AUC column to rank by it).",
            paste(names(tb), tb, sep = ": ", collapse = ", ")) else NULL
  batch.note <- tryCatch(.oa_clf_batch_note(y, d$samples), error = function(e) NULL)

  ut <- head(univ, 1000L)
  res <- list(
    settings = list(outcome = outcome, contrast = d$tag, levels = levels(y), positive = if (binary) levels(y)[2] else NA,
                    binary = binary, folds = min(folds, min(table(y))), times = times, depth = depth,
                    learners = unname(.oa_clf_names[lrn]), layers = names(d$blocks),
                    nFeatures = as.list(vapply(d$blocks, ncol, integer(1))), trimNote = d$trim_note),
    samples = list(n = length(y), classSizes = as.list(table(y)), adequacy = ad$decision, adequacyNote = ad$reason,
                   imbalanceNote = imb.note, batchNote = batch.note, selectionNote = selection.note),
    permutation = permutation,
    performance = lapply(seq_len(nrow(perf)), function(i) as.list(perf[i, ])),
    berFolds = lapply(perf$key, function(k) list(key = k, values = round(M[, k], 4))),
    best = best, fusionTest = fusion.test,
    roc = rocs, probabilities = probs, confusion = confusion,
    stability = stab, consensus = consensus,
    univariate = list(total = nrow(univ), shown = nrow(ut), limmaLayers = as.list(limma.layers),
                      test = if (binary) "Welch t-test" else "one-way F-test",
                      rows = lapply(seq_len(nrow(ut)), function(i) list(
                        key = ut$key[i], label = ut$label[i], omics = ut$omics[i],
                        auc = round(ut$AUC[i], 4), p = signif(ut$Pvalue[i], 3), fdr = signif(ut$FDR[i], 3), src = ut$src[i],
                        diff = round(ut$MeanDiff[i], 4))))
  )
  .oa_clf_write_json(res, jsonName)
  if (ad$decision == "supervised_flagged")
    AddMsg(paste0("Results are exploratory: ", ad$reason, "."))
  return(1L)
}

#' Univariate ROC for one feature (from the last classification run).
GetClassifierFeatureROC <- function(key, jsonName = "oa_clf_feature.json") {
  if (!file.exists(.oa.clf.state.file)) { AddMsg("Run the classification first."); return(0L) }
  st <- qs::qread(.oa.clf.state.file)
  if (!(key %in% colnames(st$X))) { AddMsg(sprintf("Feature '%s' not found.", key)); return(0L) }
  x <- st$X[, key]; y <- st$y
  out <- list(key = key, label = st$fmap[key, "label"], omics = st$fmap[key, "omics"], levels = levels(y),
              groups = lapply(levels(y), function(l) list(level = l, values = round(unname(x[y == l]), 4),
                                                          samples = st$samples[y == l])))
  if (nlevels(y) == 2L) {
    rr <- .oa_clf_roc(y, x)
    if (!is.null(rr)) {
      # direction "<" assumes higher values in the target; flip for a down-regulated feature
      flip <- rr$auc < 0.5
      if (flip) rr <- .oa_clf_roc(y, -x)
      out$direction <- if (flip) "lower in target" else "higher in target"
      bc <- tryCatch(pROC::coords(rr$roc, "best", best.method = "youden",
                                  ret = c("threshold", "specificity", "sensitivity"), transpose = FALSE)[1, ],
                     error = function(e) NULL)
      out$roc <- rr[c("fpr", "tpr", "auc", "auc_lo", "auc_hi")]
      # threshold back on the feature's own scale (the ROC was built on -x when flipped)
      if (!is.null(bc)) out$cutoff <- list(threshold = round(if (flip) -bc$threshold else bc$threshold, 4),
                                           specificity = round(bc$specificity, 3), sensitivity = round(bc$sensitivity, 3))
    }
  }
  .oa_clf_write_json(out, jsonName)
  return(1L)
}

#' Cross-validated performance of a user-chosen feature panel (binary contrasts).
#' The panel's features were picked from rankings computed on ALL samples, so its own CV estimate
#' is optimistic (selection bias). Alongside it, a selection-aware estimate re-picks a panel of the
#' same size inside every training fold (top |Welch t| over all features) and scores it on the
#' held-out fold: the expected performance of "a k-feature panel chosen from these data".
#' @param keys    feature keys joined by ";;"
#' @param learner glmnet, rf, svm, plsda or lr (logistic regression)
EvaluateBiomarkerPanel <- function(keys, learner = "lr", jsonName = "oa_clf_panel.json") {
  if (!file.exists(.oa.clf.state.file)) { AddMsg("Run the classification first."); return(0L) }
  st <- qs::qread(.oa.clf.state.file)
  y <- st$y
  if (nlevels(y) != 2L) { AddMsg("Panel evaluation needs a two-group contrast."); return(0L) }
  keys <- intersect(unique(strsplit(keys, ";;", fixed = TRUE)[[1]]), colnames(st$X))
  if (!length(keys)) { AddMsg("Select at least one feature for the panel."); return(0L) }
  k <- length(keys)
  if (learner == "glmnet" && k < 2L) learner <- "lr"   # glmnet needs >= 2 predictors
  folds <- max(2L, min(st$folds, min(table(y))))
  set.seed(.oa.clf.seed)
  fset <- caret::createMultiFolds(y, k = folds, times = st$times)
  lr.fit <- function(Xtr, ytr, Xte) {
    dtr <- data.frame(.y = ytr, Xtr, check.names = FALSE); colnames(dtr) <- c(".y", paste0("V", seq_len(ncol(Xtr))))
    dte <- as.data.frame(Xte); colnames(dte) <- paste0("V", seq_len(ncol(Xte)))
    m <- suppressWarnings(stats::glm(.y ~ ., data = dtr, family = stats::binomial()))
    p <- as.numeric(stats::predict(m, dte, type = "response"))
    list(pred = ifelse(p >= 0.5, levels(ytr)[2], levels(ytr)[1]), prob = p)
  }
  # |Welch t| per column on the training fold
  abs.t <- function(Xf, yf) {
    a <- yf == levels(yf)[2]; b <- !a
    m1 <- colMeans(Xf[a, , drop = FALSE]); m0 <- colMeans(Xf[b, , drop = FALSE])
    v1 <- apply(Xf[a, , drop = FALSE], 2, stats::var); v0 <- apply(Xf[b, , drop = FALSE], 2, stats::var)
    t <- abs(m1 - m0) / sqrt(v1 / sum(a) + v0 / sum(b)); t[!is.finite(t)] <- 0; t
  }
  # cv(pick): pick(train idx) -> feature keys used in that fold
  cv <- function(pick) {
    psum <- numeric(length(y)); pcnt <- integer(length(y)); ber <- numeric(0)
    for (f in fset) {
      te <- setdiff(seq_along(y), f); ytr <- droplevels(y[f])
      fk <- pick(f)
      X <- st$X[, fk, drop = FALSE]
      mu <- colMeans(X[f, , drop = FALSE])
      Xtr <- sweep(X[f, , drop = FALSE], 2, mu, "-"); Xte <- sweep(X[te, , drop = FALSE], 2, mu, "-")
      r <- if (learner == "lr") tryCatch(lr.fit(Xtr, ytr, Xte), error = function(e) NULL)
           else .oa_fusion_clf(learner, Xtr, ytr, Xte)
      if (is.null(r) || all(is.na(r$pred))) next
      ber <- c(ber, .oa_ber(y[te], r$pred))
      ok <- is.finite(r$prob)
      psum[te[ok]] <- psum[te[ok]] + r$prob[ok]; pcnt[te[ok]] <- pcnt[te[ok]] + 1L
    }
    list(ber = ber, p = ifelse(pcnt > 0, psum / pcnt, NA_real_), ok = length(ber) > 0 && any(pcnt > 0))
  }
  main <- cv(function(f) keys)
  if (!main$ok) { AddMsg("The panel model could not be fitted."); return(0L) }
  p <- main$p
  rr <- .oa_clf_roc(y, p)
  pred <- ifelse(p >= 0.5, levels(y)[2], levels(y)[1])
  okp <- is.finite(p)
  tb <- table(factor(as.character(y)[okp], levels = levels(y)), factor(pred[okp], levels = levels(y)))
  out <- list(learner = learner, features = lapply(keys, function(k) list(key = k, label = st$fmap[k, "label"],
                                                                          omics = st$fmap[k, "omics"])),
              levels = levels(y), positive = levels(y)[2], folds = folds, times = st$times,
              ber = round(mean(main$ber), 4), berSd = round(stats::sd(main$ber), 4),
              roc = if (is.null(rr)) NULL else rr[c("fpr", "tpr", "auc", "auc_lo", "auc_hi")],
              confusion = list(levels = levels(y), matrix = unname(lapply(seq_len(nrow(tb)), function(i) as.integer(tb[i, ]))),
                               recall = unname(round(ifelse(rowSums(tb) > 0, diag(tb) / pmax(rowSums(tb), 1), NA_real_), 3))),
              probabilities = lapply(which(okp), function(i) list(sample = st$samples[i], truth = as.character(y[i]),
                                                                prob = round(p[i], 4), correct = pred[i] == as.character(y[i]))))
  # selection-aware estimate: a k-feature panel re-picked inside each training fold
  nest <- cv(function(f) { t <- abs.t(st$X[f, , drop = FALSE], droplevels(y[f])); names(sort(t, decreasing = TRUE))[seq_len(min(k, length(t)))] })
  if (nest$ok) {
    rn <- .oa_clf_roc(y, nest$p)
    out$nested <- list(k = k, nFeatures = ncol(st$X), ber = round(mean(nest$ber), 4), berSd = round(stats::sd(nest$ber), 4),
                       roc = if (is.null(rn)) NULL else rn[c("fpr", "tpr", "auc", "auc_lo", "auc_hi")])
  }
  if (k >= length(y) / 10) out$note <- "Many features relative to samples: the model may overfit."
  .oa_clf_write_json(out, jsonName)
  return(1L)
}


# Null distribution of the best model's cross-validated BER: the same learner, data and folds, with the outcome
# labels shuffled (class sizes kept). Supervised fits separate the groups by design, so this shows how much of
# the observed error rate chance alone would reach. Returns list(n, observed, null, mean, p) with p = (1 + #null <= obs) / (n + 1).
.oa_clf_permutation <- function(d, y, folds, times, keepX, perf, nperm) {
  best <- perf$key[1]
  lab <- perf$model[1]
  id <- names(.oa_clf_names)[match(lab, .oa_clf_names)]
  if (is.na(id)) id <- if (identical(perf$level[1], "diablo")) "diablo" else stop("unknown learner ", lab)
  lrn <- .oa_clf_learners(id, length(d$blocks))
  null <- vapply(seq_len(nperm), function(b) {
    set.seed(.oa.clf.seed + b)
    yp <- factor(sample(as.character(y)), levels = levels(y))
    cv <- suppressWarnings(suppressMessages(.oa_fusion_cv(d$blocks, yp, folds, times, keepX, lrn, rseed = .oa.clf.seed)))
    if (best %in% colnames(cv$M)) mean(cv$M[, best], na.rm = TRUE) else NA_real_
  }, numeric(1))
  null <- null[is.finite(null)]
  obs <- perf$ber[1]
  list(n = length(null), model = best, observed = obs, null = round(null, 4), mean = round(mean(null), 4),
       min = round(min(null), 4), max = round(max(null), 4),
       p = signif((1 + sum(null <= obs)) / (length(null) + 1), 3))
}
