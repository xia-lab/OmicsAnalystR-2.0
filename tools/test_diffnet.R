# Self-check of the differential network's tests (util_diffnet.R) on simulated data of known answer:
# - individuals with stable traits (each sampled 4 times, groups between individuals) and no difference between the groups:
#   Fisher's test counting samples as independent calls many pairs, the shuffles of whole individuals about 5%;
# - visits of the same individuals whose means and spread change with time, the same correlation at every visit: few
#   features score as changed (shuffles within individuals, features standardized within each visit);
# - pairs whose correlation exists in one group only are found, their features score highest, and their class says so;
# - pairs whose co-movement grows along a numeric column are found, the others are not;
# - a gene set of the changed features stands out, a random one does not.
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_diffnet.R
source("R/util_diffnet.R")
set.seed(1)
# each feature has its own stable level per individual (no feature is related to another), sampled per times with noise
sim <- function(n.id, per, p1, p2, noise = 0.4){
  U <- matrix(rnorm(n.id * (p1 + p2)), n.id); id <- rep(sprintf("P%02d", seq_len(n.id)), each = per);
  X <- U[rep(seq_len(n.id), each = per), ] + matrix(rnorm(n.id * per * (p1 + p2), sd = noise), n.id * per);
  list(A = X[, seq_len(p1)], B = X[, p1 + seq_len(p2)], id = id);
}
nm <- function(M, p) { colnames(M) <- paste0(p, seq_len(ncol(M))); M }

# 1. stable traits, groups between individuals, no difference
s <- sim(40, 4, 20, 15); A <- nm(s$A, "a"); B <- nm(s$B, "b");
diet <- factor(rep(rep(c("D1", "D2"), each = 20), each = 4));
t1 <- .dn.test(A, B, diet, s$id, FALSE, "univariate", "pearson", nperm = 100);
fisher <- mean(stats::pchisq(t1$q, 1, lower.tail = FALSE) < 0.05, na.rm = TRUE); shuffled <- mean(t1$p < 0.05, na.rm = TRUE);
cat(sprintf("stable traits, no difference: Fisher p < 0.05 in %.0f%% of pairs, shuffles of whole individuals %.0f%% (lambda %.1f)\n", 100 * fisher, 100 * shuffled, t1$lambda));
stopifnot(t1$test == "fisher-shuffle", t1$shuffle == "individuals", fisher > 0.2, shuffled < 0.12, t1$lambda > 2);
sh <- .dn.shuffler(diet, s$id)$draw(); stopifnot(all(tapply(as.character(sh), s$id, function(x) length(unique(x))) == 1));   # individuals stay whole

# 2. visits: the same individuals at 3 time points, means and spread change with time, correlation the same
n.id <- 50; tp <- factor(rep(c("T1", "T2", "T3"), n.id)); id <- rep(sprintf("Q%02d", seq_len(n.id)), each = 3);
Z <- matrix(rnorm(150 * 30), 150); Z[, 1:30] <- Z[, 1:30] + rnorm(150) * 0.8;   # one shared factor: true correlations
sc <- c(T1 = 0.5, T2 = 1, T3 = 2)[as.character(tp)]; mu <- c(T1 = 0, T2 = 1, T3 = 3)[as.character(tp)];
Z <- Z * sc + mu;
t2 <- .dn.test(nm(Z[, 1:15], "a"), nm(Z[, 16:30], "b"), tp, id, FALSE, "univariate", "spearman", nperm = 100);
cat(sprintf("visits, same correlation: %.0f%% of pairs and %.0f%% of features at p < 0.05 (%s, %s)\n",
            100 * mean(t2$p < 0.05, na.rm = TRUE), 100 * mean(t2$feat$p < 0.05), t2$test, t2$shuffle));
stopifnot(t2$test == "fisher", t2$shuffle == "within", mean(t2$feat$p < 0.05) <= 0.15, mean(t2$p < 0.05, na.rm = TRUE) < 0.1);
w <- .dn.shuffler(tp, id)$draw(); stopifnot(all(tapply(as.character(w), id, function(x) setequal(x, c("T1", "T2", "T3")))));

# 3. a correlation in group G2 only: a1-a5 with b1-b5
n <- 120; g <- factor(rep(c("G1", "G2"), each = n / 2)); A3 <- nm(matrix(rnorm(n * 20), n), "a"); B3 <- nm(matrix(rnorm(n * 15), n), "b");
h <- rnorm(n); in2 <- g == "G2";
A3[in2, 1:5] <- A3[in2, 1:5] + 1.5 * h[in2]; B3[in2, 1:5] <- B3[in2, 1:5] + 1.5 * h[in2];
t3 <- .dn.test(A3, B3, g, NULL, FALSE, "univariate", "pearson", nperm = 100);
fdr <- matrix(stats::p.adjust(t3$p, "BH"), nrow(t3$q));
stopifnot(t3$shuffle == "samples", mean(fdr[1:5, 1:5] < 0.05) > 0.8, mean(fdr[-(1:5), -(1:5)] < 0.05) < 0.02,
          all(head(t3$feat$id[order(-t3$feat$z)], 10) %in% c(paste0("a", 1:5), paste0("b", 1:5))), all(t3$feat$fdr[t3$feat$id %in% c("a1", "b1")] < 0.05));
r1 <- stats::cor(A3[!in2, 1], B3[!in2, 1]); r2 <- stats::cor(A3[in2, 1], B3[in2, 1]);
stopifnot(identical(.dn.class(c(r1, r2), c(FALSE, TRUE), c("G1", "G2")), "Only in G2"),
          identical(.dn.class(c(0.6, -0.5), c(TRUE, TRUE), c("G1", "G2")), "Reversed"),
          identical(.dn.class(c(0.3, 0.8), c(TRUE, TRUE), c("G1", "G2")), "Stronger in G2"),
          identical(.dn.class(c(0.3, -0.3), c(FALSE, FALSE), c("G1", "G2")), "Not significant in any group"),
          identical(.dn.class(rbind(c(0.5, 0.6, 0), c(0.1, 0.1, -0.7)), rbind(c(TRUE, TRUE, FALSE), c(FALSE, FALSE, TRUE)), c("A", "B", "C")), c("Only in A, B", "Only in C")));

# 4. co-movement growing along a numeric column: b1-b3 follow a1-a3 more as m rises
m <- runif(n, -1, 1); A4 <- nm(matrix(rnorm(n * 10), n), "a"); B4 <- nm(matrix(rnorm(n * 8), n), "b");
for(j in 1:3) B4[, j] <- B4[, j] + 1.5 * m * A4[, j];
t4 <- .dn.test(A4, B4, m, NULL, TRUE, "univariate", "pearson", nperm = 50);
p4 <- matrix(t4$p, nrow(t4$q)); diag3 <- p4[cbind(1:3, 1:3)]; p4[cbind(1:3, 1:3)] <- NA;
cat(sprintf("along a numeric column: changing pairs p %s; others p < 0.05 in %.0f%%\n", paste(signif(diag3, 2), collapse = ", "), 100 * mean(p4 < 0.05, na.rm = TRUE)));
stopifnot(t4$test == "la", all(diag3 < 1e-4), mean(p4 < 0.05, na.rm = TRUE) < 0.1);
# the same column fixed per individual, individuals repeated: shuffled whole
mi <- rep(runif(30), each = 4); t5 <- .dn.test(A4, B4, mi, rep(sprintf("R%02d", 1:30), each = 4), TRUE, "univariate", "pearson", nperm = 20);
stopifnot(t5$test == "la-shuffle", t5$shuffle == "individuals");
mi[c(4, 8)] <- mi[c(4, 8)] + 0.01;   # a birthday between visits: still fixed per individual
stopifnot(.dn.shuffler(mi, rep(sprintf("R%02d", 1:30), each = 4))$type == "individuals",
          .dn.shuffler(rep(1:4, 30) + 0, rep(sprintf("R%02d", 1:30), each = 4))$type == "within");   # a visit number

# 5. gene sets of the changed features: a set of the 5 changed layer-1 features (+ 10 others) against random ones
z <- stats::setNames(t3$feat$z[t3$feat$layer == 1], t3$feat$id[t3$feat$layer == 1]); Zb <- t3$Zb[t3$feat$layer == 1, , drop = FALSE];
sets <- list(changed = c(paste0("a", 1:5), paste0("a", 6:8)), random = paste0("a", 9:16));
r5 <- .dn.sets(z, Zb, sets, minSize = 5)$res;
print(r5[, c("term", "size", "d", "p")]);
stopifnot(r5$p[r5$term == "changed"] < 0.01, r5$p[r5$term == "random"] > 0.05);
stopifnot(identical(.dn.short(c("Firmicutes;Lachnospiraceae;uncultured", "Bacilli;Gemella", "Glucose", "Enterococcaceae;Not_Assigned")), c("Lachnospiraceae uncultured", "Gemella", "Glucose", "Enterococcaceae Not_Assigned")))
cat("test_diffnet: OK\n")
