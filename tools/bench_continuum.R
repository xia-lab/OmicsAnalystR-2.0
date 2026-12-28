## Benchmark of the clustering page's "groups or a continuum" test (.ce.continuum in util_cluster_eval.R) against
## SigClust (Liu et al. 2008; K = 2 only) and M3C (John et al. 2020; Monte Carlo p for the K tested), on simulated
## continua and groups (two layers) and on the TCGA BRCA example (PAM50 subtypes; one subtype alone as a real null).
## Each method is asked: are there K groups? K-means gives the partition our test scores, as on the page.
## Rscript tools/bench_continuum.R [reps = 40] [M3C reps = 20] [out dir = .]   (from OmicsAnalystR/; ~1 h at defaults)
args <- commandArgs(TRUE); reps <- as.integer(if(length(args) > 0) args[1] else 40); mreps <- as.integer(if(length(args) > 1) args[2] else 20);
out <- if(length(args) > 2) args[3] else ".";
source("R/util_cluster_eval.R"); source("R/clustering_utils.R");   # .ce.balanced, .ce.continuum; .equal.layers
suppressPackageStartupMessages({ library(sigclust); library(M3C) });

# layers as the page joins them for K-means: features standardised, each layer to the same total variance
joined <- function(L) do.call(rbind, .equal.layers(lapply(L, function(x) t(scale(t(x))))));
ours <- function(L, K){
  X <- joined(L); set.seed(1); cl <- kmeans(t(X), K, nstart = 25)$cluster;
  .ce.continuum(.ce.balanced(L), cl)$p;
}
# SigClust with soft-thresholded eigenvalues (its default; the noise level from the MAD of all values, which assumes most
# features carry no signal) and with the sample eigenvalues (conservative, as our test)
sig <- function(L, icovest = 1) { set.seed(1); sigclust::sigclust(t(joined(L)), nsim = 200, icovest = icovest)@pval };
m3c <- function(L, K){
  utils::capture.output(r <- suppressWarnings(suppressMessages(M3C::M3C(as.data.frame(joined(L)), maxK = max(3, K), iters = 25, repsref = 50,
                         repsreal = 50, clusteralg = "km", silent = TRUE, removeplots = TRUE, seed = 1))));   # its progress bar
  r$scores$NORM_P[r$scores$K == K];   # p from a normal fitted to the 25 reference scores (the Monte Carlo p floors at 1/26)
}

# two layers (300 and 100 features, 100 samples) driven by a latent sample matrix (samples x 2)
sim.layers <- function(lat, s = 0.5, p = c(300, 100)) lapply(p, function(pp) s * matrix(rnorm(pp * 2), pp) %*% t(lat) + matrix(rnorm(pp * nrow(lat)), pp));
groups <- function(n, sizes, d){   # groups d SDs apart on the first latent axis, a continuous second axis
  g <- rep(seq_along(sizes), round(n * sizes)); cbind((g - 1) * d + rnorm(length(g)), rnorm(length(g)));
}
n <- 100;
SCEN <- list(
  "null: one Gaussian"       = list(K = 2, truth = "none",   lat = function() cbind(2 * rnorm(n), rnorm(n))),
  "null: one Gaussian, K=3"  = list(K = 3, truth = "none",   lat = function() cbind(2 * rnorm(n), rnorm(n))),
  "gradient: uniform"        = list(K = 2, truth = "none",   lat = function() cbind(runif(n, -3.5, 3.5), rnorm(n))),
  "gradient: curved"         = list(K = 2, truth = "none",   lat = function() { t <- rnorm(n); cbind(2 * t, t^2 - 1) }),
  "groups 2, 3 SD"           = list(K = 2, truth = "groups", lat = function() groups(n, c(.5, .5), 3)),
  "groups 2, 4 SD"           = list(K = 2, truth = "groups", lat = function() groups(n, c(.5, .5), 4)),
  "groups 2, 85/15, 4 SD"    = list(K = 2, truth = "groups", lat = function() groups(n, c(.85, .15), 4)),
  "groups 2, 85/15, 6 SD"    = list(K = 2, truth = "groups", lat = function() groups(n, c(.85, .15), 6)),
  "groups 3, 3 SD"           = list(K = 3, truth = "groups", lat = function() groups(n, c(1, 1, 1) / 3, 3)));

rows <- list();
for(nm in names(SCEN)){
  sc <- SCEN[[nm]]; t0 <- Sys.time();
  for(r in seq_len(reps)){
    set.seed(1000 + r); L <- sim.layers(sc$lat());
    rows[[length(rows) + 1]] <- data.frame(scenario = nm, truth = sc$truth, K = sc$K, rep = r, ours = ours(L, sc$K),
      sigclust = if(sc$K == 2) sig(L) else NA, sigclust.sample = if(sc$K == 2) sig(L, 2) else NA, m3c = if(r <= mreps) m3c(L, sc$K) else NA);
  }
  cat(sprintf("%-26s %5.0f s\n", nm, as.numeric(difftime(Sys.time(), t0, units = "secs"))));
}

# TCGA BRCA example: mRNA, miRNA, protein on 150 tumours (45 Basal, 30 Her2, 75 LumA)
td <- "../../data/test/";
rd <- function(f){ x <- read.csv(paste0(td, f), check.names = FALSE, row.names = 1); as.matrix(x) };
B <- lapply(c("brca_mrna.csv", "brca_mirna.csv", "brca_protein.csv"), rd);
sub <- read.csv(paste0(td, "brca_metadata.csv"), check.names = FALSE); sub <- setNames(sub[[2]], sub[[1]]);
B <- lapply(B, function(x) x[, names(sub)]);
REAL <- list("BRCA all, K=3" = list(keep = names(sub), K = 3, truth = "groups"),
             "BRCA Basal+LumA, K=2" = list(keep = names(sub)[sub %in% c("Basal", "LumA")], K = 2, truth = "groups"),
             "BRCA LumA only, K=2" = list(keep = names(sub)[sub == "LumA"], K = 2, truth = "none?"),
             "BRCA Basal only, K=2" = list(keep = names(sub)[sub == "Basal"], K = 2, truth = "none?"));
for(nm in names(REAL)){
  re <- REAL[[nm]]; L <- lapply(B, function(x) x[, re$keep]); L <- lapply(L, function(x) x[apply(x, 1, sd) > 0, ]);
  rows[[length(rows) + 1]] <- data.frame(scenario = nm, truth = re$truth, K = re$K, rep = 1, ours = ours(L, re$K),
    sigclust = if(re$K == 2) sig(L) else NA, sigclust.sample = if(re$K == 2) sig(L, 2) else NA, m3c = m3c(L, re$K));
}
# the PAM50 labels themselves, scored by our test (the page scores any partition)
Z <- .ce.balanced(B); pam <- .ce.continuum(Z, as.integer(factor(sub)))$p;

res <- do.call(rbind, rows);
write.csv(res, file.path(out, "bench_continuum.csv"), row.names = FALSE);
call <- function(v) if(all(is.na(v))) NA else round(mean(v < 0.05, na.rm = TRUE), 2);
tab <- do.call(rbind, lapply(split(res, factor(res$scenario, unique(res$scenario))), function(d)
  data.frame(scenario = d$scenario[1], truth = d$truth[1], n = nrow(d), ours = call(d$ours), sigclust = call(d$sigclust),
             sigclust.sample = call(d$sigclust.sample), m3c = call(d$m3c))));
cat("\nShare of datasets called groups (p < 0.05); for the BRCA rows (one dataset) 1 = groups, 0 = not\n");
print(tab, row.names = FALSE);
cat(sprintf("\nBRCA PAM50 labels scored by our test: p = %.3g\n", pam));
write.csv(tab, file.path(out, "bench_continuum_summary.csv"), row.names = FALSE);
