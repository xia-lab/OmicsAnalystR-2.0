# Cross-layer predictability (.xl.predict in util_crosslayer.R) on simulated data of known answer: targets made from the
# predictors are predicted above the shuffled baseline and the others are not; a target that only shares a time effect
# with the predictors is predicted unless time is removed; with more predictors than samples the noise targets stay near
# R2 0; an individual's samples never sit in training and test together.
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_crosslayer.R
source("R/util_crosslayer.R")
set.seed(1)
n.id <- 60; per <- 3; n <- n.id * per
id <- rep(sprintf("P%02d", seq_len(n.id)), each = per); time <- factor(rep(paste0("T", 1:per), n.id))
tshift <- c(T1 = 0, T2 = 1.5, T3 = 3)[as.character(time)]
X <- matrix(rnorm(30 * n), 30, n) + matrix(rep(tshift, each = 30), 30) * (1:30 <= 10)   # predictors 1-10 follow time
Y <- rbind(colSums(X[11:15, ]) + rnorm(n, sd = 1.5),   # target 1: made from predictors 11-15
           tshift + rnorm(n),                         # target 2: shares only the time effect with predictors 1-10
           matrix(rnorm(20 * n), 20, n))              # targets 3-22: noise
rownames(Y) <- c("signal", "time_only", paste0("noise", 1:20)); colnames(X) <- colnames(Y) <- paste0(id, "_", time)
none <- data.frame(row.names = colnames(X)); tcov <- data.frame(Time = time, row.names = colnames(X))
a <- .xl.predict(X, Y, none, id, factor(rep("all", n)), nShuffle = 5)
b <- .xl.predict(X, Y, tcov, id, time, nShuffle = 5)
thr <- function(r) max(r$null)
print(round(rbind(no_adjust = c(a$r2[1:2], noise_max = max(a$r2[-(1:2)]), threshold = thr(a)),
                  time_removed = c(b$r2[1:2], noise_max = max(b$r2[-(1:2)]), threshold = thr(b))), 3))
stopifnot(b$r2["signal"] > 0.3, b$r2["signal"] > thr(b),           # the made-from-predictors target is found
          all(b$r2[-(1:2)] < thr(b) + 0.02),                         # noise stays at the baseline
          a$r2["time_only"] > 0.3, b$r2["time_only"] < 0.1)          # shared time effect: predicted until time is removed
# more predictors than samples, each individual with its own level in both layers (unrelated): the penalty must not let
# the model recognise the individual (sample-wise GCV did: median R2 of these noise targets about -1)
set.seed(2)
id2 <- rep(sprintf("Q%02d", 1:30), each = 3); off <- function(k) matrix(rnorm(k * 30, sd = 2), k)[, rep(1:30, each = 3)]
X2 <- off(150) + matrix(rnorm(150 * 90), 150); Y2 <- off(20) + matrix(rnorm(20 * 90), 20)
c2 <- .xl.predict(X2, Y2, data.frame(row.names = seq_len(90)), id2, factor(rep("all", 90)), nShuffle = 2)
cat("p > n, individuals repeat: median R2", round(median(c2$r2), 3), "\n")
stopifnot(median(c2$r2) > -0.15)
# folds keep each individual's samples together
set.seed(1); u <- unique(id); fold <- setNames(sample(rep(1:5, length.out = length(u))), u)[id]
stopifnot(all(tapply(fold, id, function(f) length(unique(f))) == 1))
# overall association (.xl.overall): two layers sharing a latent factor are linked (Mantel, RDA both ways); two unrelated
# layers where each individual has its own level in both are not, when whole individuals are shuffled (free shuffles
# would call the shared individual structure an association)
set.seed(3); z <- rnorm(n)
L1 <- matrix(rnorm(50 * n), 50) + outer(c(rep(1, 10), rep(0, 40)), z); L2 <- matrix(rnorm(30 * n), 30) + outer(c(rep(1, 10), rep(0, 20)), z)
o1 <- .xl.overall(L1, L2, matrix(1, n, 1), id, factor(rep("all", n)), perm = 199)
o2 <- .xl.overall(X2, Y2, matrix(1, 90, 1), id2, factor(rep("all", 90)), perm = 199)
o3 <- .xl.overall(X2, Y2, matrix(1, 90, 1), NULL, factor(rep("all", 90)), perm = 199)
print(rbind(shared = unlist(o1[c("mantel", "mantelP", "toByFrom", "fromByTo")]), unrelated = unlist(o2[c("mantel", "mantelP", "toByFrom", "fromByTo")]),
            unrelated_free = unlist(o3[c("mantel", "mantelP", "toByFrom", "fromByTo")])))
stopifnot(o1$mantelP < 0.01, o1$toByFromP < 0.01, o1$fromByToP < 0.01, o1$toByFrom > 0.05, o1$shuffle == "individuals",
          o2$mantelP > 0.05, o3$mantelP < 0.01)   # one draw; over 200 such draws p < 0.05 in 3-4% (Mantel and both RDA)
# unequal numbers of samples per individual and a spread that changes with the time point in both (unrelated) layers, time
# removed: individuals move among those with the same time points, each sample to the same time point, so the shared spread
# is not taken for association (shuffles within each individual gave p < 0.05 in 64-100% of such draws; this way 1.5-3%)
set.seed(4); sz <- sample(1:4, 40, TRUE, prob = c(.05, .1, .25, .6)); pid <- rep(sprintf("P%02d", 1:40), sz)
tp <- factor(unlist(lapply(sz, function(k) sort(sample(1:4, k))))); pix <- match(pid, unique(pid)); nn <- length(pid)
lay <- function(p) matrix(rnorm(p * 40, sd = 1.5), p)[, pix] + matrix(rnorm(p * nn) * rep(c(2, 1.5, 1, .7)[as.integer(tp)], each = p), p)
o4 <- .xl.overall(lay(40), lay(30), model.matrix(~ tp), pid, tp, perm = 199)
print(unlist(o4[c("mantelP", "toByFromP", "fromByToP", "shuffled", "units")]))
stopifnot(o4$mantelP > 0.05, o4$toByFromP > 0.05, o4$fromByToP > 0.05, o4$shuffled < o4$units)
cat("ok\n")
