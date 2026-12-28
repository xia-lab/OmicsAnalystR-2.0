## Self-check of the factor summary's score breakdown (.fa.contrib, util_factor_atlas.R): for PCA (a projection) the
## pushes add up to the score exactly; each sample's largest pushes are its largest; a layer that lacks some samples gives
## them no push. Rscript tools/test_factor_contrib.R (from OmicsAnalystR/)
source("R/util_factor_atlas.R")
set.seed(1); n <- 40; s <- rnorm(n)
X <- matrix(rnorm(70 * n), 70, dimnames = list(paste0("f", 1:70), paste0("s", 1:n))); X[1:8, ] <- X[1:8, ] + outer(rep(1.5, 8), s)
pc <- prcomp(t(X)); W <- pc$rotation[, 1:3]; S <- pc$x[, 1:3]
ly <- function(r, smp = colnames(X)) list(name = paste("L", min(r)), X = X[r, smp], labels = rownames(X)[r], L = W[r, ])
e <- .fa.contrib(list(ly(1:30), ly(31:70)), S, 1)
stopifnot(abs(e$r - 1) < 1e-6, max(abs(e$rebuilt - S[, 1])) < 1e-3, length(e$rows) == 12, length(e$top) == n,
          all(e$feats$label[e$rows[[1]]$f + 1] %in% paste0("f", 1:8)),   # the planted features push most
          abs(sum(e$share) - 1) < 1e-3, length(e$share) == 2)
i <- 5; tp <- e$top[[i]]; pu <- vapply(e$rows, function(r) r$push[i], 0)
stopifnot(abs(tp$push[1]) >= max(abs(pu)) - 1e-9, all(diff(abs(tp$push)) <= 1e-9))   # largest first, none larger among the rows
# layer 2 measured on 30 of the 40 samples: the others get no push from it, and the call still works
e2 <- .fa.contrib(list(ly(1:30), ly(31:70, colnames(X)[1:30])), S, 1)
L2 <- vapply(e2$rows, function(r) e2$feats$layer[r$f + 1], 0) == 1
stopifnot(all(vapply(e2$rows[L2], function(r) all(r$push[31:40] == 0), TRUE)), e2$r > 0.9)
# a group: its gap in mean score is the sum of the features' gaps (for PCA equal to the score's own gap), led by the planted
# features; with several samples per individual, each individual counts once
grpv <- ifelse(s > 0.3, "high", "low"); G <- list(list(name = "Grp", levels = c("high", "low"), values = grpv))
eg <- .fa.contrib(list(ly(1:30), ly(31:70)), S, 1, groups = G)
ch <- eg$contrasts[[which(vapply(eg$contrasts, `[[`, "", "level") == "high")]]
z1 <- S[, 1]; stopifnot(abs(ch$gap - (mean(z1[grpv == "high"]) - mean(z1[grpv == "low"]))) < 1e-3, abs(ch$own - ch$gap) < 1e-3,
          eg$defaultCol == "Grp", all(eg$feats$label[ch$f[1:3] + 1] %in% paste0("f", 1:8)), length(eg$contrasts) == 2)
per <- paste0("p", rep(1:20, each = 2)); per[1:3] <- "p1"            # p1: 3 samples
ep <- .fa.contrib(list(ly(1:30), ly(31:70)), S, 1, groups = G, person = per)
cp <- ep$contrasts[[which(vapply(ep$contrasts, `[[`, "", "level") == "high")]]
pm <- function(idx) mean(tapply(z1[idx], per[idx], mean))
stopifnot(abs(cp$gap - (pm(which(grpv == "high")) - pm(which(grpv == "low")))) < 1e-3, cp$indIn == length(unique(per[grpv == "high"])))
cat("group gap", ch$gap, "(own", ch$own, ") led by", eg$feats$label[ch$f[1] + 1], "| per individual", cp$gap, "\n")
cat("PCA r", e$r, "| top feature", e$feats$label[e$rows[[1]]$f + 1], "| partial layer r", e2$r, "\nok\n")
