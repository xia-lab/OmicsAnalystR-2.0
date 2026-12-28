##################################################
## R script for OmicsAnalyst
## Description: are the clusters real, and what are they? (Secure/correlation: ClusteringSummary, ClusterDetails;
##   one script, cluster_eval.js)
##   1. groups or a continuum: the reported clusters against the best K-means split of a single Gaussian with the
##      data's own spread (SigClust-style), in a space where every layer weighs the same;
##   2. per sample: how likely it belongs to its cluster (leave-one-out discriminant analysis in that space; for SNF and
##      Spectrum, where its ties go in the sample network they clustered), and that network drawn for SNF and Spectrum;
##   2b. each metadata column against the clusters;
##   3. each cluster through its top features per layer and the factors that separate it (when an integration
##      result exists; labels from the factor atlas and genetic anchors already computed on its page).
##   Also the Harmonization page's sample mix-up check (LayerAgreement: do the layers agree on each sample).
###################################################

# Returns 1 when written, 0 without a clustering result. sets: test gene sets (the details page only; the slowest part).
ClusterEvaluate <- function(filenm, B.null = 200, sets = TRUE){
  inp <- .ce.input();
  if(is.null(inp)) return(0);
  if(!is.null(inp$reason)) return(.ce.write(filenm, inp));
  rdt <- inp$rdt; cl <- inp$cl; dsl <- inp$dsl; data.list <- inp$data.list; samples <- inp$samples;
  K <- max(cl); n <- length(cl);

  # 1. groups or a continuum
  Z <- .ce.balanced(data.list);
  ct <- .ce.continuum(Z, cl, B = B.null);
  # 2. uncertain labels: in the sample network SNF and Spectrum clustered (their clusters need not be linear),
  #    otherwise by leave-one-out discriminant analysis in the balanced space
  W <- .ce.network(rdt, samples);
  P <- if(is.null(W)) .ce.post(Z, cl) else .ce.share(W, cl);
  own <- P[cbind(seq_len(n), cl)];
  Q <- P; Q[cbind(seq_len(n), cl)] <- -1; alt <- max.col(Q, ties.method = "first"); pAlt <- Q[cbind(seq_len(n), alt)];
  unc <- if(is.null(W)) own < 0.5 else pAlt > own;
  sil <- .ce.sil(cl, W, data.list);
  net <-if(is.null(W)) NULL else .ce.netview(W, .ce.nb(W), cl, data.list, dsl, rdt$clustType);
  # 2b. the metadata
  meta <- rdt$dataSet$meta.info;
  if(!is.null(meta)){
    meta <- as.data.frame(meta);
    if(all(samples %in% rownames(meta))) meta <- meta[samples, , drop = FALSE] else if(nrow(meta) != n) meta <- NULL;
  }
  if(!exists(".study.design.facts", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_study_design.R");   # .id.columns finds the person column with it

  # 3. the clusters: top features per layer (one cluster against the rest), separating factors
  fac <- .ce.factors(rdt, samples, cl, K);
  none <- list(libs = list(), lib = I(character()), names = I(character()), clusters = vector("list", K));
  gs <- if(!sets) none else tryCatch(.ce.sets(data.list, dsl, cl), error = function(e) c(none, error = conditionMessage(e)));   # optional: the rest stands without it
  clusters <- lapply(seq_len(K), function(k){
    i <- cl == k;
    list(id = k, n = sum(i), misfit = sum(unc[i], na.rm = TRUE), sil = round(mean(sil[i]), 2), ties =if(is.null(net$share)) NULL else net$share[[k]], sets = gs$clusters[[k]],
         features = lapply(seq_along(dsl), function(j) .ce.top(data.list[[j]], i, dsl[[j]])),
         factors = if(is.null(fac)) list() else fac$byCluster[[k]]);
  });
  .ce.write(filenm, list(
    method = rdt$clustType, k = K, n = n, kBy = rdt$clustK$by, subset = rdt$clustSubset,
    continuum = ct,
    misfit = sum(unc, na.rm = TRUE), flagBy = if(is.null(W)) "discriminant" else "network",
    samples = I(samples), cluster = I(cl), prob = I(round(own, 3)), alt = I(alt), pAlt = I(round(pAlt, 3)), uncertain = I(unc),
    sil = I(round(sil, 3)), silMean = round(mean(sil), 2),
    net = if(is.null(net)) NULL else net[c("k", "x", "y", "from", "to", "layer", "layers")],
    char = tryCatch(.ce.char(meta[, setdiff(colnames(meta), .id.columns(rdt)), drop = FALSE], rdt$dataSet$meta.types, cl, .person.of(samples, rdt)),
                    error = function(e) list(error = conditionMessage(e))),
    embed = list(x = I(round(Z[, 1], 4)), y = I(round(Z[, 2], 4))),
    geneSets = gs$libs, geneSet = gs$lib, geneSetLayers = gs$names, geneSetError = gs$error,
    factorMethod = if(is.null(fac)) NULL else fac$method,
    factorTests = if(is.null(fac)) NULL else fac$tests,
    clusters = clusters));
}

# The session's clusters and the layers they were made from; reason when they cannot be matched to the samples
.ce.input <- function(){
  rdt <- .get.rdt.set();
  cl <- rdt$clustVec;
  if(is.null(cl) || length(unique(na.omit(cl))) < 2) return(NULL);
  sel.nms <- names(mdata.all)[mdata.all == 1];
  dsl <- lapply(sel.nms, readDataset);
  data.list <- lapply(dsl, function(ds) as.matrix(.int.data(ds)));
  samples <- colnames(data.list[[1]]);
  if(length(cl) != length(samples)) return(list(reason = "The clusters could not be matched to the samples."));
  k <- !is.na(cl);   # the samples clustered (all, or one group's: SetClusterSubset)
  list(rdt = rdt, cl = as.integer(factor(cl[k])), dsl = dsl, data.list = lapply(data.list, function(x) x[, k, drop = FALSE]), samples = samples[k]);
}

# The clusters as a metadata column ("Clusters_SNF", levels C1, C2 ...; NA for samples not clustered), so the app's other
# tools can describe them: differential analysis, regulators, gene sets, factor and module tests. The same steps as
# AddPersonColumnFromNames (util_study_design.R), plus each layer's own copy of the metadata, which the differential
# analysis reads (saved directly: RegisterData would also re-select a layer the user left out). Returns the column name.
AddClusterColumn <- function(){
  inp <- .ce.input();
  if(is.null(inp) || !is.null(inp$reason)) return("");
  rdtSet <- inp$rdt; meta <- rdtSet$dataSet$meta.info;
  base <- paste0("Clusters_", gsub("[^A-Za-z0-9]", "", rdtSet$clustType)); nm <- base; i <- 1;
  while(nm %in% colnames(meta)){ i <- i + 1; nm <- paste0(base, "_", i); }
  lv <- paste0("C", sort(unique(inp$cl)));
  meta[[nm]] <- factor(paste0("C", inp$cl)[match(rownames(meta), inp$samples)], levels = lv);
  rdtSet$dataSet$meta.info <- meta;
  rdtSet$dataSet$meta.types <- c(rdtSet$dataSet$meta.types, stats::setNames("disc", nm));
  st <- rdtSet$dataSet$meta.status;
  rdtSet$dataSet$meta.status <- if(is.null(names(st))) c(st, "OK") else c(st, stats::setNames("OK", nm));
  rdtSet$dataSet$disc.inx <- c(rdtSet$dataSet$disc.inx, stats::setNames(TRUE, nm));
  rdtSet$dataSet$cont.inx <- c(rdtSet$dataSet$cont.inx, stats::setNames(FALSE, nm));
  .set.rdt.set(rdtSet);
  for(f in names(mdata.all)){
    ds <- readDataset(f);
    if(is.null(ds$meta)) next;
    ds$meta[[nm]] <- meta[[nm]][match(rownames(ds$meta), rownames(meta))];
    qs::qsave(ds, file = ds$name);
  }
  msg.vec <<- paste0("Added the column ", nm, " (", length(lv), " clusters).");
  nm;
}

# Another gene set library for the cluster cards (the page's picker): cluster_sets_<n>.json
ClusterGeneSets <- function(filenm, lib = ""){
  inp <- .ce.input();
  if(is.null(inp) || !is.null(inp$reason)) return(0);
  gs <- .ce.sets(inp$data.list, inp$dsl, inp$cl, lib);
  .ce.write(filenm, list(geneSets = gs$libs, geneSet = gs$lib, geneSetLayers = gs$names, clusters = gs$clusters));
}

# Gene sets of one cluster against the rest, one library at a time: the factor summary's libraries and test
# (util_factor_atlas.R) on each feature's correlation with the cluster's 0/1 label. A set must stand out against random
# sets of the same size AND against shuffled labels: random sets alone assume independent genes, and on random labels
# they called 67-79 GO BP sets per run (COVID, islet, GBM); 200 shuffles bring that to the expected rate and cost little.
# The clusters were made from these data, so the sets describe them. BH over the sets, layers and ends of a cluster.
# One library per layer, among those its features match (lib: "|"-joined in layer order, as the factor summary takes
# them; a layer left out or given one that does not apply gets its default, KEGG for genes).
.ce.sets <- function(data.list, dsl, cl, lib = "", n = 10){
  if(!exists(".fa.perm.sets", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_factor_atlas.R");
  org <- if(exists("data.org") && !is.null(data.org)) data.org else NA;
  layers <- lapply(seq_along(data.list), function(j){
    X <- data.list[[j]]; ds <- dsl[[j]];
    list(name = if(!is.null(ds$readableType)) ds$readableType else ds$type, ids = rownames(X), labels = .ce.lab(X, ds), X = X);
  });
  avail <- .fa.libs.avail(layers, org)$perLayer;
  want <- strsplit(lib, "|", fixed = TRUE)[[1]];
  lib <- vapply(seq_along(layers), function(i) if(i <= length(want) && want[i] %in% avail[[i]]$libs) want[i] else avail[[i]]$default, "");
  out <- list(libs = lapply(avail, function(a) I(a$libs)), lib = I(lib), names = I(vapply(layers, `[[`, "", "name")), clusters = vector("list", max(cl)));
  if(!any(nzchar(lib))) return(out);
  S <- vapply(seq_len(max(cl)), function(k) as.numeric(cl == k), numeric(length(cl)));
  rownames(S) <- colnames(data.list[[1]]);
  out$clusters <- lapply(seq_len(max(cl)), function(k){
    en <- .fa.enrich.factor(layers, k, org, S, lib, B = 200);
    sapply(c("pos", "neg"), function(sd){
      h <- do.call(rbind, lapply(seq_along(en), function(i){
        t <- Filter(function(x) isTRUE(x$pass), en[[i]][[sd]]);
        if(length(t)) data.frame(term = vapply(t, `[[`, "", "term"), p = vapply(t, `[[`, 0, "p"), d = vapply(t, `[[`, 0, "d"),
                                 size = vapply(t, `[[`, 0, "size"), nLe = vapply(t, `[[`, 0, "nLe"),
                                 fdr = vapply(t, `[[`, 0, "fdr"), le = vapply(t, `[[`, "", "le"), layer = layers[[i]]$name,
                                 ids = vapply(t, function(x) paste(x$ids, collapse = "\t"), ""), stringsAsFactors = FALSE) else NULL;
      }));
      if(is.null(h)) return(list());
      h <- h[order(-abs(h$d)), , drop = FALSE]; h <- h[!duplicated(h$term), , drop = FALSE];   # by effect, as the factor lists
      keep <- .fa.distinct(strsplit(h$ids, "\t", fixed = TRUE), n);   # near-duplicate GO names fold into the first
      lapply(keep, function(j) list(term = h$term[j], d = round(h$d[j], 2), p = signif(h$p[j], 2), fdr = signif(h$fdr[j], 2),
                                    size = h$size[j], nLe = h$nLe[j], layer = h$layer[j], le = h$le[j],
                                    ids = I(strsplit(h$ids[j], "\t", fixed = TRUE)[[1]])));   # its leading features: the explorer's heatmap rows on a click
    }, simplify = FALSE);
  });
  out;
}

.ce.write <- function(filenm, x){
  jsonlite::write_json(x, filenm, auto_unbox = TRUE, digits = NA, na = "null", null = "null");
  return(1);
}

# Samples in a space where every layer weighs the same: each layer's features scaled, its first 10 principal
# components divided by its first singular value (as in multiple factor analysis), then the leading 10 components
# of all layers together
.ce.pcs <- function(x, d = 10){
  x <- t(x); x <- x[, apply(x, 2, function(v) stats::sd(v, na.rm = TRUE)) > 0, drop = FALSE];
  x <- scale(x); x[is.na(x)] <- 0;
  k <- min(d, nrow(x) - 1, ncol(x));
  # only the k leading components: 7x faster than a full SVD at 1,000 samples x 5,000 features (2.6 vs 17.9 s)
  s <- if(k < min(dim(x)) / 3 && requireNamespace("RSpectra", quietly = TRUE)) RSpectra::svds(x, k, nu = k, nv = 0) else svd(x, nu = k, nv = 0);
  s$u %*% diag(s$d[seq_len(ncol(s$u))], ncol(s$u)) / s$d[1];
}
.ce.balanced <- function(data.list, d = 10){
  P <- lapply(data.list, .ce.pcs, d = d);
  B <- scale(do.call(cbind, P), scale = FALSE);
  s <- svd(B, nu = min(d, ncol(B), nrow(B) - 1), nv = 0);
  Z <- s$u %*% diag(s$d[seq_len(ncol(s$u))], ncol(s$u));
  Z;
}

# Cluster index = within-cluster / total sum of squares (smaller: tighter groups). Null: a single Gaussian with the
# variances of the data's components (their sample eigenvalues; real groups inflate the leading ones, so the null
# is conservative), split by K-means at the reported K as well as it can be (Liu et al. 2008, SigClust).
.ce.ci <- function(Z, g) sum(vapply(split(seq_len(nrow(Z)), g), function(i) sum(scale(Z[i, , drop = FALSE], scale = FALSE)^2), 0)) / sum(scale(Z, scale = FALSE)^2);
.ce.continuum <- function(Z, cl, B = 200){
  n <- nrow(Z); ev <- apply(Z, 2, stats::var); K <- max(cl);
  set.seed(2);
  nk <- vapply(seq_len(B), function(b){
    X <- sweep(matrix(stats::rnorm(n * length(ev)), n), 2, sqrt(ev), "*");
    .ce.ci(X, stats::kmeans(X, K, nstart = 10, iter.max = 50)$cluster);
  }, 0);
  rep <- .ce.ci(Z, cl);
  p <- (sum(nk <= rep) + 1) / (B + 1);
  list(d = ncol(Z), B = B, ci = round(rep, 4), nullMean = round(mean(nk), 4), nullLo = round(unname(stats::quantile(nk, 0.05)), 4),
       p = signif(p, 3), groups = p < 0.05);
}

# Leave-one-out discriminant probabilities (Lachenbruch & Mickey 1968): each sample's chance of each cluster from a
# linear discriminant fitted to all the other samples (closed form in MASS, no reruns); NA when it cannot be fitted.
# Flags uncertain labels only: a cut gradient also gives confident labels away from the cuts.
.ce.post <- function(Z, cl){
  P <- tryCatch(suppressWarnings(MASS::lda(Z, factor(cl, levels = seq_len(max(cl))), CV = TRUE)$posterior), error = function(e) NULL);
  if(is.null(P)) return(matrix(NA_real_, nrow(Z), max(cl)));
  P[!is.finite(P)] <- NA;
  P;
}

# The sample network SNF, NEMO or Spectrum clustered (fused network, similarity matrix), rows in sample order; NULL for
# other methods (clustDistMat may be left over from an earlier SNF run)
.ce.network <- function(rdt, samples){
  W <- rdt$clustDistMat;
  if(is.null(W) || !(rdt$clustType %in% c("SNF", "NEMO", "Spectrum"))) return(NULL);
  W <- as.matrix(W);
  if(!is.null(rownames(W)) && all(samples %in% rownames(W))) W <- W[samples, samples, drop = FALSE]
  else if(nrow(W) != length(samples)) return(NULL);
  diag(W) <- 0;
  W;
}

# share of each sample's similarity going to each cluster, itself excluded (one step of a random walk on the network,
# Meila & Shi 2001); a label is uncertain when another cluster gets more
.ce.share <- function(W, cl) sapply(seq_len(max(cl)), function(k) rowSums(W[, cl == k, drop = FALSE])) / rowSums(W);

# Silhouette width (Rousseeuw 1987) in the space the method clustered: K-means, the joined layers it was given
# (as its K choice); SNF and Spectrum, their network, with mean similarities in place of distances (as CancerSubtypes,
# Xu et al. 2017). Shown beside the flag, not a second flag: in simulations of three overlapping groups a negative width
# found 2-5% of misplaced samples, the discriminant flag 18-24% (K-means puts each sample by its nearest centre).
.ce.sil <- function(cl, W, data.list){
  if(is.null(W)) return(cluster::silhouette(cl, stats::dist(t(do.call(rbind, .equal.layers(data.list)))))[, "sil_width"]);
  M <- sweep(sapply(seq_len(max(cl)), function(k) rowSums(W[, cl == k, drop = FALSE])), 2, tabulate(cl), "/");
  i <- cbind(seq_along(cl), cl); M[i] <- M[i] * tabulate(cl)[cl] / pmax(1, tabulate(cl)[cl] - 1);   # itself not counted (diagonal is 0)
  a <- M[i]; M[i] <- -Inf; b <- apply(M, 1, max);
  s <- (a - b) / pmax(a, b); s[tabulate(cl)[cl] == 1 | !is.finite(s)] <- 0;   # a sample alone in its cluster: 0, as cluster::silhouette
  s;
}

# each sample's k strongest ties in the method's own network
.ce.nb <- function(W, k = 5){
  S <- W; diag(S) <- -Inf; n <- nrow(S);
  matrix(t(apply(S, 1, function(s) order(-s)[seq_len(min(k, n - 1))])), n);
}

# Sample positions for the network view: UMAP on the method's own similarity (each sample's 15 most similar samples,
# distance 1 - the similarity's percentile), seeded. On the COVID and TCGA examples it kept more of each sample's 5 most
# similar samples among its 5 nearest on screen than the force layout it replaced (0.62 vs 0.40, 0.50 vs 0.27) and
# shortened the lines by a third. The clusters are not used, so it cannot make them look more separate than they are.
.ce.umap <- function(W, k = 15){
  n <- nrow(W); k <- min(k, n - 2);
  S <- W; diag(S) <- -Inf;
  idx <- cbind(seq_len(n), t(apply(S, 1, function(s) order(-s)[seq_len(k)])));
  R <- matrix(rank(W) / length(W), n);
  d <- cbind(0, t(vapply(seq_len(n), function(i) 1 - R[i, idx[i, -1]], numeric(k))));
  xy <- withr::with_seed(4, uwot::umap(X = NULL, nn_method = list(idx = idx, dist = d), n_neighbors = k + 1, min_dist = 0.3, n_epochs = 500,
                                       init = "spectral", seed = 4, n_threads = 1));   # the session's random numbers left as they were
  stats::prcomp(xy)$x[, 1:2]   # rotated so the long side is horizontal (UMAP's axes mean nothing), not rescaled
}

# Network view: each sample joined to its nearest neighbours (nb), placed by .ce.umap. For SNF and NEMO each
# edge is coloured by the layer in which the two samples are relatively most similar (percentile of their affinity in
# that layer's network, built as in ComputeSNF), and share = per cluster, the layers of the edges inside it.
.ce.netview <- function(W, nb, cl, data.list, dsl, method){
  n <- nrow(W); k <- ncol(nb);
  E <- unique(t(apply(cbind(rep(seq_len(n), ncol(nb)), as.vector(nb)), 1, sort)));
  xy <- .ce.umap(W);
  lay <- rep(NA_integer_, nrow(E)); layers <- NULL; share <- NULL;
  if(method %in% c("SNF", "NEMO") && length(data.list) > 1){
    up <- upper.tri(W);
    pr <- matrix(vapply(data.list, function(x){
      A <- .snf.affinity(t(x), .snf.k(n));
      R <- matrix(0, n, n); R[up] <- rank(A[up]) / sum(up); R[E];
    }, numeric(nrow(E))), nrow(E));
    lay <- max.col(pr, ties.method = "first");
    layers <- vapply(dsl, function(ds) if(!is.null(ds$readableType)) ds$readableType else ds$type, "");
    share <- lapply(seq_len(max(cl)), function(j){
      w <- cl[E[, 1]] == j & cl[E[, 2]] == j;
      I(if(any(w)) round(tabulate(lay[w], length(layers)) / sum(w), 3) else rep(NA, length(layers)));
    });
  }
  list(k = k, x = I(round(xy[, 1], 3)), y = I(round(xy[, 2], 3)), from = I(E[, 1]), to = I(E[, 2]), layer = I(lay),
       layers = if(is.null(layers)) NULL else I(layers), share = share);
}

# Each metadata column against the clusters (made without the metadata, so the tests are fair). Categories: chi-square
# (Fisher, simulated, when a cell expects < 5), effect Cramer's V; numbers (a "cont" column, or one whose values are all
# numbers with 6 or more distinct values: an age typed as a category is not 30 groups): Kruskal-Wallis, effect epsilon-
# squared. Columns with a value for most samples (identifiers) are skipped. When individuals have several samples those p
# values are too small (the samples are not independent): p from B shuffles of the column that keep each individual's
# samples together (.dn.shuffler: whole individuals swap values, or values move within individuals), same statistic.
# BH across columns. profile: per cluster, the columns at FDR < 0.05 that set it apart (a level 15 points above its share
# overall, or a median half an IQR away), at most 3. key: the summary's table, the FDR < 0.05 columns by effect (at most
# 4): per cluster the share of the level that differs most (or the median), z = its distance from all samples (in 50
# points, or in IQRs) cut at 1, each sample's value, and the levels with their counts (12 or fewer).
# person: how often two samples of one individual share a cluster. flows: per category column (12 levels or fewer), the
# clusters x levels counts, for the page's flow diagram; ari: the agreement of the clusters with a category column.
.ce.char <- function(meta, types, cl, person = NULL, B = 999, file = "cluster_characterization.csv"){
  if(is.null(meta) || !ncol(meta)) return(NULL);
  if(!is.null(person) && !exists(".dn.shuffler", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_diffnet.R");
  K <- max(cl); rows <- list(); prof <- list(); key <- list(); flows <- list();
  for(v in colnames(meta)){
    s <- as.character(meta[[v]]); s[s %in% c("", "NA")] <- NA;
    num <- suppressWarnings(as.numeric(s));
    cont <- identical(unname(types[v]), "cont") || (!any(is.na(num) & !is.na(s)) && length(unique(num[!is.na(num)])) >= 6);
    x <- if(cont) num else s; ok <- !is.na(x); g <- cl[ok]; x <- x[ok]; n <- length(x);
    gi <- match(g, sort(unique(g))); k <- max(c(0, gi));
    if(n < 5 || k < 2 || length(unique(x)) < 2 || (!cont && length(unique(x)) > n / 2)) next;
    if(cont){   # statistic without the tie correction, which shuffles leave unchanged
      st <- function(x){ r <- rank(x); 12 / (n * (n + 1)) * sum(rowsum(r, gi)[, 1]^2 / tabulate(gi)) - 3 * (n + 1) };
      kt <- stats::kruskal.test(x, gi); p <- kt$p.value; eff <- max(0, (unname(kt$statistic) - k + 1) / (n - k));
      md <- tapply(x, g, stats::median); top <- names(md)[which.max(md)];
      detail <- sprintf("highest in cluster %s (median %s; all %s)", top, signif(max(md), 3), signif(stats::median(x), 3));
      iqr <- stats::IQR(x);
      prof[[v]] <- lapply(seq_len(K), function(q){ m <- stats::median(x[g == q]);
        if(sum(g == q) && abs(m - stats::median(x)) >= 0.5 * iqr && iqr > 0) sprintf("%s: median %s (all %s)", v, signif(m, 3), signif(stats::median(x), 3)) else NULL });
      by <- vapply(seq_len(K), function(q) if(any(g == q)) stats::median(x[g == q]) else NA_real_, 0);
      key[[v]] <- list(name = v, type = "cont", label = paste(v, "(median)"), all = signif(stats::median(x), 3), by = I(signif(by, 3)),
                       z = I(round(pmax(-1, pmin(1, (by - stats::median(x)) / max(iqr, 1e-9))), 2)), values = I(num));
    } else {
      lv <- sort(unique(x));
      st <- function(x){ O <- matrix(tabulate(gi + k * (match(x, lv) - 1), k * length(lv)), k); E <- outer(rowSums(O), colSums(O)) / n; sum(O^2 / E) - n };
      tab <- table(g, x); ct <- suppressWarnings(stats::chisq.test(tab)); p <- ct$p.value;
      if(any(ct$expected < 5)) p <- tryCatch(stats::fisher.test(tab, simulate.p.value = TRUE, B = 2000)$p.value, error = function(e) p);
      eff <- sqrt(unname(ct$statistic) / (n * (min(dim(tab)) - 1)));
      if(length(lv) <= 12) flows[[v]] <- list(clusters = I(as.integer(rownames(tab))), levels = I(colnames(tab)), n = unname(unclass(tab)));
      sh <- prop.table(tab, 1); all <- prop.table(table(x));
      rs <- (tab - ct$expected) / sqrt(ct$expected); ij <- which(rs == max(rs), arr.ind = TRUE)[1, ];
      detail <- sprintf("cluster %s: %s %s (all %s)", rownames(sh)[ij[1]], .ce.pc(sh[ij[1], ij[2]]), colnames(tab)[ij[2]], .ce.pc(all[[ij[2]]]));
      prof[[v]] <- lapply(as.character(seq_len(K)), function(q){ if(!q %in% rownames(sh)) return(NULL);
        d <- sh[q, ] - all; j <- which.max(d);
        if(d[[j]] >= 0.15) sprintf("%s: %s %s (all %s)", v, .ce.pc(sh[q, j]), names(all)[j], .ce.pc(all[[j]])) else NULL });
      lev <- colnames(sh)[which.max(apply(abs(sweep(sh, 2, all)), 2, max))];   # the level that differs most between clusters
      by <- vapply(seq_len(K), function(q) if(any(g == q)) mean(x[g == q] == lev) else NA_real_, 0);
      key[[v]] <- list(name = v, type = "disc", level = lev, label = paste0(v, ": ", lev), all = round(all[[lev]], 3), by = I(round(by, 3)),
                       z = I(round(pmax(-1, pmin(1, (by - all[[lev]]) / 0.5)), 2)), values = I(s),
                       levels = if(length(lv) <= 12) lapply(lv, function(l) list(name = l, n = sum(x == l))) else NULL);
    }
    test <- if(cont) "Kruskal-Wallis" else if(any(ct$expected < 5)) "Fisher" else "Chi-square";
    shuf <- if(is.null(person)) NULL else .dn.shuffler(x, person[ok]);
    if(!is.null(shuf) && shuf$type != "samples"){
      set.seed(1); obs <- st(x);
      p <- (1 + sum(replicate(B, st(shuf$draw())) >= obs - 1e-9)) / (B + 1);
      test <- paste0(test, if(shuf$type == "individuals") ", individuals shuffled" else ", shuffled within individuals");
    }
    rows[[v]] <- data.frame(name = v, type = if(cont) "cont" else "disc", test = test, p = p, effect = round(eff, 3),
                            effName = if(cont) "epsilon2" else "V", ari = if(cont) NA_real_ else round(.ce.ari(tab), 3), detail = detail, stringsAsFactors = FALSE);
  }
  if(!length(rows)) return(NULL);
  tb <- do.call(rbind, rows); tb$fdr <- stats::p.adjust(tb$p, "BH"); tb <- tb[order(tb$p), , drop = FALSE];
  sig <- tb$name[tb$fdr < 0.05];
  profile <- lapply(seq_len(K), function(q) I(as.character(head(unlist(lapply(sig, function(v) prof[[v]][[q]])), 3))));
  if(!is.null(file)) tryCatch(utils::write.csv(tb, file, row.names = FALSE), error = function(e) NULL);
  pers <- NULL;
  if(!is.null(person)){   # pairs of one individual's samples in the same cluster, against two samples drawn at random
    up <- upper.tri(diag(length(cl))); same <- outer(person, person, "==")[up];
    nk <- tabulate(cl); m <- length(cl);
    pers <- list(column = attr(person, "column"), n = sum(table(person) > 1),
                 obs = round(mean(outer(cl, cl, "==")[up][same]), 3), chance = round(sum(nk * (nk - 1)) / (m * (m - 1)), 3));
  }
  tb$p <- signif(tb$p, 3); tb$fdr <- signif(tb$fdr, 3);
  sk <- tb$name[tb$fdr < 0.05]; sk <- head(sk[order(-tb$effect[tb$fdr < 0.05])], 4);
  list(rows = tb, profile = profile, person = pers, key = unname(key[sk]), flows = flows);
}
.ce.pc <- function(x) paste0(round(100 * x), "%");
# adjusted Rand index of a clusters x levels table (Hubert & Arabie 1985): 1 = the same partition, 0 = chance agreement;
# unlike Cramer's V it drops when the clusters split one group or merge two
.ce.ari <- function(tab){
  c2 <- function(x) sum(x * (x - 1) / 2); a <- c2(rowSums(tab)); b <- c2(colSums(tab)); e <- a * b / c2(sum(tab)); m <- (a + b) / 2;
  if(m == e) 0 else (c2(tab) - e) / (m - e);
}

# Do the layers agree on each sample? Each sample's distances to all others (first 10 principal components of each
# layer on its own), correlated between two layers (Spearman). A correctly labelled sample agrees about as much as its
# 10 nearest samples do (samples between groups agree less than those at the ends); a sample far below them (r lower by
# more than 0.3 and a modified z of the difference < -3.5, Iglewicz & Hoaglin 1993) may be mislabelled in one layer (a
# sample swap). In simulations correctly labelled samples dropped by at most 0.28-0.41, swapped ones by 0.23-1.5. partner = the sample whose profile in the other layer matches it best, for a swap the other
# sample; with three or more layers, a layer that disagrees with all others while they agree is named. Only shown
# when the layers broadly agree (median r >= 0.3).
.ce.layers <- function(data.list, names, P = lapply(data.list, .ce.pcs)){
  L <- length(data.list); n <- ncol(data.list[[1]]);
  if(L < 2 || n < 20) return(NULL);
  D <- lapply(P, function(x){ D <- as.matrix(stats::dist(x)); diag(D) <- apply(D, 1, stats::median); D });
  ctr <- function(A) (A - rowMeans(A)) / sqrt(rowSums((A - rowMeans(A))^2));
  R <- lapply(D, function(d) ctr(t(apply(d, 1, rank))));   # ranked rows, centred and scaled: a row product sum is their correlation
  pr <- utils::combn(L, 2, simplify = FALSE);
  r <- matrix(vapply(pr, function(p) rowSums(R[[p[1]]] * R[[p[2]]]), numeric(n)), n);
  k <- min(10, n %/% 4);
  bad <- matrix(vapply(seq_along(pr), function(q){
    d <- D[[pr[[q]][1]]]; diag(d) <- Inf;
    res <- r[, q] - apply(d, 1, function(v) stats::median(r[order(v)[seq_len(k)], q]));
    z <- 0.6745 * (res - stats::median(res)) / stats::mad(res, constant = 1);
    !is.na(z) & z < -3.5 & res < -0.3;
  }, logical(n)), n);
  suspect <- rep(NA_character_, n); partner <- rep(NA_integer_, n);
  for(s in which(rowSums(bad) > 0)){
    if(L >= 3){
      lone <- which(vapply(seq_len(L), function(l){ inl <- vapply(pr, function(p) l %in% p, TRUE); all(bad[s, inl]) && !any(bad[s, !inl]) }, TRUE));
      if(length(lone) == 1) suspect[s] <- names[lone];
    }
    p <- pr[[which(bad[s, ])[1]]];
    m <- (R[[p[2]]] %*% R[[p[1]]][s, ] + R[[p[1]]] %*% R[[p[2]]][s, ])[, 1] / 2; m[s] <- -Inf;
    partner[s] <- which.max(m);
  }
  med <- apply(r, 2, stats::median);
  list(informative = stats::median(med) >= 0.3,
       pairs = lapply(seq_along(pr), function(q) list(a = names[pr[[q]][1]], b = names[pr[[q]][2]], r = round(med[[q]], 3), flagged = sum(bad[, q]))),
       r = I(round(rowMeans(r), 3)), flag = I(rowSums(bad) > 0), suspect = I(suspect), partner = I(partner));
}

# The Harmonization page's sample mix-up check: .ce.layers on the selected layers' shared samples. 0 when it cannot run.
LayerAgreement <- function(filenm){
  dsl <- lapply(names(mdata.all)[mdata.all == 1], readDataset);
  X <- lapply(dsl, function(ds) as.matrix(.int.data(ds)));
  s <- Reduce(intersect, lapply(X, colnames));
  la <- .ce.layers(lapply(X, function(x) x[, s, drop = FALSE]), vapply(dsl, function(ds) if(!is.null(ds$readableType)) ds$readableType else ds$type, ""));
  if(is.null(la)) return(0);
  .ce.write(filenm, c(la, list(samples = I(s))));
}

# top features of one cluster against the rest in one layer (Welch t), names as the layer shows them
.ce.top <- function(X, i, ds, n = 5){
  if(sum(i) < 2 || sum(!i) < 2) return(NULL);
  t <- .ce.t(X, i); lab <- .ce.lab(X, ds);
  pick <- function(o) lapply(o[seq_len(min(n, length(o)))], function(j) list(label = lab[j], t = round(t[[j]], 2)));
  list(layer = if(!is.null(ds$readableType)) ds$readableType else ds$type,
       up = pick(order(-t)[t[order(-t)] > 0]), down = pick(order(t)[t[order(t)] < 0]));
}

.ce.t <- function(X, i){
  m1 <- rowMeans(X[, i, drop = FALSE]); m0 <- rowMeans(X[, !i, drop = FALSE]);
  v1 <- apply(X[, i, drop = FALSE], 1, stats::var); v0 <- apply(X[, !i, drop = FALSE], 1, stats::var);
  t <- (m1 - m0) / sqrt(v1 / sum(i) + v0 / sum(!i));
  t[!is.finite(t)] <- 0;
  t
}
.ce.lab <- function(X, ds){
  lab <- rownames(X);
  if(!is.null(ds$enrich_ids)){ s <- names(ds$enrich_ids)[match(lab, ds$enrich_ids)]; lab <- ifelse(is.na(s) | s == "", lab, s); }
  lab
}

# Column tracks of the clusters' figures: the cluster, then the metadata columns most associated with it (largest V or
# epsilon-squared, at most 4, categories of 12 levels or fewer); the clusters in cluster_eval.js's colours
.ce.tracks <- function(inp){
  cl <- inp$cl; K <- max(cl); cnm <- paste("Cluster", seq_len(K));
  ann <- data.frame(Cluster = factor(cnm[cl], cnm), row.names = inp$samples);
  meta <- inp$rdt$dataSet$meta.info;
  if(!is.null(meta) && all(inp$samples %in% rownames(meta))){
    if(!exists(".study.design.facts", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_study_design.R");
    meta <- as.data.frame(meta)[inp$samples, setdiff(colnames(meta), .id.columns(inp$rdt)), drop = FALSE];
    tb <- tryCatch(.ce.char(meta, inp$rdt$dataSet$meta.types, cl, file = NULL)$rows, error = function(e) NULL);
    if(!is.null(tb)){
      tb <- tb[order(-tb$effect), , drop = FALSE];
      tb <- head(tb[tb$type == "cont" | vapply(tb$name, function(v) length(unique(na.omit(meta[[v]]))) <= 12, TRUE), , drop = FALSE], 4);
      for(i in seq_len(nrow(tb))){
        s <- as.character(meta[[tb$name[i]]]); s[s %in% c("", "NA")] <- NA;
        ann[[tb$name[i]]] <- if(tb$type[i] == "cont") suppressWarnings(as.numeric(s)) else factor(s);
      }
    }
  }
  pal <- rep_len(c("#2b6cb0", "#c05621", "#2f855a", "#6b46c1", "#b83280", "#2c7a7b", "#975a16", "#4a5568", "#9b2c2c", "#285e61"), K);   # cluster_eval.js PAL
  list(ann = ann, colors = list(Cluster = setNames(pal, cnm)));
}

# The clusters' figure: per layer the features most raised in one cluster against the rest (Welch t, as the summary's
# top features; about 20 per layer), z-scores over the clustered samples clipped at 2.5; samples by cluster, within one by
# similarity; tracks for the metadata columns most associated with the clusters (largest V or epsilon-squared, at most 4,
# categories of 12 levels or fewer). Descriptive: the features were picked on these clusters. imgName + "dpi<dpi>.<format>".
PlotClusterHeatmap <- function(imgName, format = "png", dpi = 72){
  inp <- .ce.input();
  if(is.null(inp) || !is.null(inp$reason)) return(0);
  cl <- inp$cl; K <- max(cl); m <- max(3, ceiling(20 / K));
  cnm <- paste("Cluster", seq_len(K));
  blocks <- list();
  for(j in seq_along(inp$dsl)){
    X <- inp$data.list[[j]]; X <- X[apply(X, 1, stats::sd) > 0, , drop = FALSE];
    lab <- .ce.lab(X, inp$dsl[[j]]); lay <- if(!is.null(inp$dsl[[j]]$readableType)) inp$dsl[[j]]$readableType else inp$dsl[[j]]$type;
    taken <- integer();
    for(k in seq_len(K)){
      t <- .ce.t(X, cl == k); o <- head(setdiff(order(-t)[t[order(-t)] > 0], taken), m); taken <- c(taken, o);
      if(length(o)) blocks[[length(blocks) + 1]] <- list(z = t(scale(t(X[o, , drop = FALSE]))), lab = lab[o], layer = lay, k = k);
    }
  }
  if(!length(blocks)) return(0);
  Z <- do.call(rbind, lapply(blocks, `[[`, "z")); Z <- pmin(pmax(Z, -2.5), 2.5);
  rownames(Z) <- seq_len(nrow(Z));
  layer <- unlist(lapply(blocks, function(b) rep(b$layer, nrow(b$z))));
  ann.row <- data.frame(Layer = factor(layer, unique(layer)), check.names = FALSE, row.names = rownames(Z));
  ann.row[["Up in"]] <- factor(cnm[unlist(lapply(blocks, function(b) rep(b$k, nrow(b$z))))], cnm);
  ord <- unlist(lapply(seq_len(K), function(k){ i <- which(cl == k); if(length(i) > 2) i[stats::hclust(stats::dist(t(Z[, i])))$order] else i }));
  tr <- .ce.tracks(inp); ann.col <- tr$ann;
  colors <- c(tr$colors, list(`Up in` = tr$colors$Cluster,
                 Layer = setNames(rep_len(c("#ecc94b", "#b794f4", "#f687b3", "#81e6d9", "#a0aec0"), nlevels(ann.row$Layer)), levels(ann.row$Layer))));
  h <- 1.8 + nrow(Z) * 0.16 + ncol(ann.col) * 0.2;
  # shortcut: the 72-dpi screen image has twice the pixels, shown at half size (sharp text); a real dpi option would replace it
  Cairo::Cairo(file = paste0(imgName, "dpi", dpi, ".", format), unit = "in", dpi = if(dpi == 72) 144 else dpi, width = 11, height = h, type = format, bg = "white");
  pheatmap::pheatmap(Z[, ord, drop = FALSE], color = colorRampPalette(rev(RColorBrewer::brewer.pal(11, "RdBu")))(100), breaks = seq(-2.5, 2.5, length.out = 101),
                     cluster_rows = FALSE, cluster_cols = FALSE, border_color = NA, annotation_col = ann.col, annotation_row = ann.row,
                     annotation_colors = colors, gaps_col = head(cumsum(tabulate(cl, K)), -1), gaps_row = head(cumsum(rle(layer)$lengths), -1),
                     labels_row = unlist(lapply(blocks, `[[`, "lab")), show_colnames = ncol(Z) <= 50, fontsize = 10, fontsize_row = 8.5, annotation_names_row = FALSE);
  dev.off();
  1
}

# A sample network prepared for its heatmap as SNFtool's displayClustersWithHeatmap: diagonal set to the median, rows
# scaled to sum 1, made symmetric
.ce.sim.prep <- function(W){ diag(W) <- stats::median(W); W <- W / rowSums(W); (W + t(W)) / 2 }

# its samples' order (prepared W): by cluster (cl: 1..K), within one by similarity (average linkage)
.ce.sim.order <- function(W, cl) unlist(lapply(seq_len(max(cl)), function(k){ i <- which(cl == k);
  if(length(i) > 2) i[stats::hclust(stats::as.dist(max(W) - W[i, i]), "average")$order] else i }));

# The similarity SNF or Spectrum clustered, samples by cluster and within one by similarity, the tracks above: real groups
# show as blocks on the diagonal, a gradient as a smear. Prepared as SNFtool's displayClustersWithHeatmap (.ce.sim.prep);
# coloured by rank, as the values are very skewed. 0 without a sample network (K-means, PINS). The Integration Explorer
# draws the same per layer (util_samplenet.R .sn.heat).
PlotClusterSimilarity <- function(imgName, format = "png", dpi = 72){
  inp <- .ce.input();
  if(is.null(inp) || !is.null(inp$reason)) return(0);
  W <- .ce.network(inp$rdt, inp$samples);
  if(is.null(W)) return(0);
  cl <- inp$cl; K <- max(cl); n <- length(cl);
  W <- .ce.sim.prep(W); ord <- .ce.sim.order(W, cl);
  R <- matrix(rank(W, ties.method = "min") / length(W), n, dimnames = list(inp$samples, inp$samples));   # ties lowest: NEMO's pairs outside each other's neighbours (0) white
  tr <- .ce.tracks(inp); gaps <- head(cumsum(tabulate(cl, K)), -1);
  # shortcut: the 72-dpi screen image has twice the pixels, shown at half size (sharp text); a real dpi option would replace it
  Cairo::Cairo(file = paste0(imgName, "dpi", dpi, ".", format), unit = "in", dpi = if(dpi == 72) 144 else dpi, width = 8.5, height = 7 + 0.2 * ncol(tr$ann), type = format, bg = "white");
  pheatmap::pheatmap(R[ord, ord], color = colorRampPalette(c("#ffffff", "#c6dbef", "#4292c6", "#08306b"))(100), breaks = seq(0, 1, length.out = 101),
                     cluster_rows = FALSE, cluster_cols = FALSE, border_color = NA, annotation_col = tr$ann, annotation_colors = tr$colors,
                     gaps_row = gaps, gaps_col = gaps, show_rownames = FALSE, show_colnames = FALSE, fontsize = 10,
                     legend_breaks = c(0, 0.5, 1), legend_labels = c("least similar", "median", "most similar"));
  dev.off();
  1
}

# Factors of the stored integration result that separate the clusters: per factor the share of its variance between
# clusters (R²), per cluster the factors furthest from the rest (standardised difference), with the factor atlas
# label and genetic anchor when their pages have been computed for this result. Effect sizes only: the clusters were
# made from these data, so a test between them would come out significant whatever they are.
.ce.factors <- function(rdt, samples, cl, K){
  opt <- rdt$reductionOpt;
  res <- if(is.null(opt)) NULL else rdt[[opt]];
  if(is.null(res) || is.null(res$pos.xyz) || is.null(res$loading.pos.xyz)) return(NULL);
  S <- as.matrix(res$pos.xyz);
  hit <- intersect(samples, rownames(S));
  if(length(hit) < 10) return(NULL);
  S <- S[hit, seq_len(min(10, ncol(S))), drop = FALSE]; g <- cl[match(hit, samples)];
  fit <- signif(sum(abs(as.matrix(res$loading.pos.xyz[, grep("^Loading", colnames(res$loading.pos.xyz))]))), 10);   # = .fit.key, util_factor_atlas.R
  lab <- .ce.latest("factor_atlas_", opt, fit); gen <- .ce.latest("factor_genetics_", opt, fit);
  info <- lapply(seq_len(ncol(S)), function(k){
    a <- if(!is.null(lab) && length(lab$factors) >= k) lab$factors[[k]]$label else NULL;
    list(pos = if(is.null(a$pos$text)) "" else a$pos$text, neg = if(is.null(a$neg$text)) "" else a$neg$text, meta = a$meta,
         anchored = if(!is.null(gen) && length(gen$factors) >= k) isTRUE(gen$factors[[k]]$anchored) else NULL);
  });
  eta <- apply(S, 2, function(s) summary(stats::lm(s ~ factor(g)))$r.squared);
  byCluster <- lapply(seq_len(K), function(k){
    i <- g == k;
    if(sum(i) < 2) return(list());
    d <- apply(S, 2, function(s) (mean(s[i]) - mean(s[!i])) / stats::sd(s));
    o <- order(-abs(d));
    o <- o[abs(d[o]) >= 0.5];
    lapply(head(o, 3), function(f) c(list(factor = f, d = round(d[[f]], 2)), info[[f]]));
  });
  list(method = toupper(opt),
       tests = lapply(seq_len(ncol(S)), function(k) list(factor = k, r2 = round(eta[[k]], 3))),
       byCluster = byCluster);
}

# the newest JSON of a factor page for this integration result (the pages write factor_atlas_<n>.json etc.; fit tells
# a rerun with the same method apart)
.ce.latest <- function(prefix, opt, fit){
  if(!exists(".fa.latest", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_factor_atlas.R");
  .fa.latest(prefix, opt, fit);
}
