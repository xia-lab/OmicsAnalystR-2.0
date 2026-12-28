# Self-check for the Integration Explorer's elastic net classifier (R/util_classifier.R .clf.run): a layer carrying the class
# predicts it, a noise layer does not, the layers together keep the signal's features, each model at several numbers of features
# (its top ones ranked on each training fold) with the best picked, an individual's samples share a fold, and too few samples
# give a reason. Run from OmicsAnalystR/: Rscript tools/test_classifier.R
source("R/util_classifier.R")
set.seed(1)
n <- 60; smp <- paste0("s", seq_len(n)); y <- setNames(rep(c(TRUE, FALSE), each = n / 2), smp)
sig <- matrix(rnorm(200 * n), 200, dimnames = list(paste0("g", 1:200), smp)); sig[1:5, y] <- sig[1:5, y] + 1.5
noise <- matrix(rnorm(100 * n), 100, dimnames = list(paste0("m", 1:100), smp))
r <- .clf.run(list(sig, noise), y, setNames(smp, smp), c(TRUE, TRUE), folds = 5, times = 2)
stopifnot(is.null(r$reason), length(r$layers) == 2, !is.null(r$all))
best <- function(m) m$sizes[[m$best + 1]]; every <- function(m) m$sizes[[length(m$sizes)]]
L1 <- r$layers[[1]]
stopifnot(identical(vapply(L1$sizes, `[[`, 0, "k"), c(5, 10, 15, 25, 50, 100, 200)), every(L1)$k == L1$nFeat)   # the top 5 ... 100, then all 200
stopifnot(identical(vapply(r$layers[[2]]$sizes, `[[`, 0, "k"), c(5, 10, 15, 25, 50, 100)))   # 100 features: no top 100, all of them last
cat("AUC by size (signal):", vapply(L1$sizes, `[[`, 0, "auc"), " best k", best(L1)$k, "\n")
cat("AUC signal", best(L1)$auc, "noise", best(r$layers[[2]])$auc, "together", best(r$all)$auc, "\n")
stopifnot(best(L1)$auc > 0.85, best(L1)$k <= 25, every(r$layers[[2]])$auc < 0.75, best(r$all)$auc > 0.85)
stopifnot(L1$sizes[[1]]$auc > every(L1)$auc - 0.05)   # the 5 carrying the signal alone do as well as all 200
b <- best(L1)
stopifnot(all(b$prob >= 0 & b$prob <= 1), length(b$prob) == n, all(diff(b$fpr) >= 0), b$lo <= b$auc, b$hi >= b$auc)
cf <- b$conf; stopifnot(cf$tp + cf$fn == n / 2, cf$fp + cf$tn == n / 2)
f5 <- L1$sizes[[1]]$feats; stopifnot(length(f5$ids) <= 20, sum(head(f5$ids, 5) %in% paste0("g", 1:5)) >= 4, all(head(f5$coef, 4) > 0))   # top 5: the signal, kept by most fits
stopifnot(sum(f5$freq[f5$ids %in% paste0("g", 1:5)]) > 3.5)
fa <- best(r$all)$feats; stopifnot(all(fa$li[fa$ids %in% paste0("g", 1:5)] == 1))
bd <- b$band; stopifnot(length(bd$fpr) == 21, all(diff(bd$fpr) >= 0), all(bd$lo <= bd$hi + 1e-9))   # the curve's CI band
stopifnot(all(f5$up[f5$ids %in% paste0("g", 1:5)]))   # higher in the class: its High
# a layer missing samples: its own; the model together on the shared ones
r2 <- .clf.run(list(sig, noise[, 1:50]), y, setNames(smp, smp), c(TRUE, TRUE), folds = 5, times = 1)
stopifnot(best(r2$layers[[1]])$n == 60, best(r2$layers[[2]])$n == 50, best(r2$all)$n == 50)
# the training-fold ranking: the signal first
stopifnot(all(order(.clf.rank(sig, y), decreasing = TRUE)[1:5] %in% 1:5))
# an individual's samples in one fold
p <- setNames(rep(paste0("p", 1:20), each = 3), smp); yp <- setNames(rep(c(TRUE, FALSE), each = 30), smp)
f <- .clf.folds(yp, p, 5); stopifnot(all(tapply(f, p, function(z) length(unique(z))) == 1), all(table(f) >= 9))
# DIABLO on the layers together, the same folds: its sizes per layer and component (the largest layer has 200), the signal found
rd <- .clf.run(list(sig, noise), y, setNames(smp, smp), c(TRUE, TRUE), folds = 5, times = 2, diablo = TRUE)
d <- rd$diablo; stopifnot(!is.null(d), identical(vapply(d$sizes, `[[`, 0, "k"), c(5, 10, 15, 25, 50, 100, 300)), identical(rd$all$sizes[[1]]$auc, r$all$sizes[[1]]$auc))
cat("AUC by size (DIABLO):", vapply(d$sizes, `[[`, 0, "auc"), "\n")
d5 <- d$sizes[[1]]; stopifnot(d5$auc > 0.85, all(d5$prob >= 0 & d5$prob <= 1), sum(head(d5$feats$ids, 5) %in% paste0("g", 1:5)) >= 4)
stopifnot(all(d5$feats$li[d5$feats$ids %in% paste0("g", 1:5)] == 1), all(d5$feats$coef[d5$feats$ids %in% paste0("g", 1:5)] > 0))   # higher in the class: positive
stopifnot(!is.null(.clf.run(list(sig, noise), y, setNames(smp, smp), c(TRUE, FALSE), times = 1, diablo = TRUE)$diabloReason))   # one omics layer: no DIABLO
# too few
stopifnot(!is.null(.clf.run(list(sig[, 1:12]), y[1:12], setNames(smp[1:12], smp[1:12]), TRUE)$reason))
cat("all passed\n")
