##################################################
## R script for OmicsAnalyst
## Description: the Integration Explorer's sample networks for SNF and NEMO (overview3d.js drawSamples): each layer's
##   nearest-neighbour network over the samples under the fused one, each fused link marked by the layers that support it,
##   and the clusters with the clustering page's facts (ClusterEvaluate)
###################################################

# Writes filenm: the clustering page's clusters, uncertain labels, sample places (its network view's UMAP), K choice,
# continuum test and metadata tests (ClusterEvaluate, util_cluster_eval.R); nets: each layer's network (its affinity as
# the clustering page's edge colours, .snf.affinity; has: its samples) and fused: the method's own (.sn.knn).
# sup: per fused link, a bit per layer that supports it (.sn.sup). heat: each network as the clustering page's similarity
# heatmap (.sn.heat, over its samples has); order: the samples as that heatmap orders them, by the fused network. NEMO with partial sample overlap: every sample of any
# layer, as NEMO clusters them (ComputeNEMO, .nemo.input); the clustering page's facts cover the samples in every layer
# (shared), the others' clusters, places and uncertain labels come from NEMO's network the same way.
# margin: each sample's share of its fused similarity going to its own cluster minus the share to the next one (as the
# uncertain label: below 0 is uncertain; large: a core sample); support: a bit per layer whose own network gives it the
# largest share in its own cluster (.sn.support); exemplar: each cluster's sample most similar to the rest of it.
# The session's clusters when they are this method's (the clustering page's K), else made here as that page makes them
# (its default K). k: each sample's links per network sent (the page's slider goes up to it). 1 when written, 0 otherwise.
GenerateSampleNets <- function(filenm, k = 10, clusters = -1){
  if(!file.exists("rdt.set.qs")) return(0);
  rdt <- .get.rdt.set(); opt <- rdt$reductionOpt;
  if(!isTRUE(opt %in% c("snf", "nemo"))) return(0);
  # clustered again when another method ran, or another K is asked for (clusters: the explorer's Clusters menu; -1 the method's rule)
  user <- identical(rdt$clustK$by, "user");
  same <- identical(rdt$clustType, toupper(opt)) && (if(clusters > 0) user && isTRUE(as.integer(rdt$clustK$k) == clusters) else !user);
  if(!same && !identical(if(opt == "snf") ComputeSNF("1", as.character(clusters)) else ComputeNEMO(as.character(clusters)), 1)) return(0);
  ev <- paste0(sub("\\.json$", "", filenm), "_eval.json");
  if(!identical(ClusterEvaluate(ev, sets = FALSE), 1)) return(0);
  E <- jsonlite::read_json(ev, simplifyVector = TRUE);
  inp <- .ce.input();
  if(!is.null(E$reason) || is.null(inp$samples)) return(0);
  shared <- inp$samples; Wr <- as.matrix(inp$rdt$clustDistMat);
  if(is.null(rownames(Wr)) || !all(shared %in% rownames(Wr))){ Wr <- .ce.network(inp$rdt, shared); if(is.null(Wr)) return(0); dimnames(Wr) <- list(shared, shared); }
  smp <- rownames(Wr); n <- length(smp); ish <- match(shared, smp); W <- Wr; diag(W) <- 0;
  cl <- integer(n); cl[ish] <- inp$cl; unc <- logical(n); unc[ish] <- E$uncertain;
  xy <- matrix(0, n, 2); xy[ish, ] <- cbind(E$net$x, E$net$y);
  if(n > length(shared)){
    # shortcut: a NEMO cluster with no shared sample gets 0 (grey); NEMO's labels re-made here (spectral clustering is deterministic)
    g <- SNFtool::spectralClustering(Wr, E$k);
    lab <- tapply(inp$cl, g[ish], function(v) as.integer(names(which.max(table(v)))));
    x <- setdiff(seq_len(n), ish); cl[x] <- lab[as.character(g[x])]; cl[is.na(cl)] <- 0L;
    P <- .ce.share(W, cl); x <- x[cl[x] > 0];
    own <- P[cbind(x, cl[x])]; P[cbind(x, cl[x])] <- -1; unc[x] <- apply(P[x, , drop = FALSE], 1, max) > own;
    xy <- .ce.umap(W);
  }
  mats <- if(opt == "nemo") lapply(.nemo.input(inp$data.list, names(mdata.all)[mdata.all == 1], inp$rdt, inp$rdt$clustSubset), as.matrix) else inp$data.list;
  nets <- lapply(mats, function(X){
    has <- match(colnames(X), smp); X <- X[, !is.na(has), drop = FALSE]; has <- has[!is.na(has)];
    A <- .snf.affinity(t(X), .snf.k(ncol(X)));
    e <- .sn.knn(A, k);
    list(from = I(has[e$from]), to = I(has[e$to]), rank = e$rank, rank2 = e$rank2, has = I(has), A = A, heat = .sn.heat(A));
  });
  f <- .sn.knn(W, k);
  f$heat <- .sn.heat(W);
  f$sup <- .sn.sup(lapply(nets, `[[`, "A"), lapply(nets, `[[`, "has"), cbind(f$from, f$to), n);
  P <- matrix(.ce.share(W, pmax(cl, 0L)), n); own <- ifelse(cl > 0, P[cbind(seq_len(n), pmax(cl, 1L))], 0); Q <- P; Q[cbind(seq_len(n), pmax(cl, 1L))] <- -Inf;
  margin <- ifelse(cl > 0, own - apply(Q, 1, max), NA);
  ex <- vapply(seq_len(max(cl)), function(c){ ii <- which(cl == c); if(!length(ii)) return(NA_integer_); ii[which.max(rowSums(W[ii, ii, drop = FALSE]))] }, 1L);
  # each cluster against the rest in every layer, for the Volcano view (on the layer's own samples with a cluster)
  de <- lapply(inp$dsl, function(ds){
    X <- as.matrix(.layer.data(ds, scaled = FALSE)); h <- match(colnames(X), smp); X <- X[, !is.na(h), drop = FALSE];
    d <- tryCatch(.sn.de(X, cl[h[!is.na(h)]], max(cl)), error = function(e) NULL);
    if(!is.null(d)) d$labels <- I(.ce.lab(X[d$ids, , drop = FALSE], ds));
    d;
  });
  kdiag <- tryCatch(.sn.kdiag(Wr, ish, opt, rdt$dataSet$meta.info[shared, , drop = FALSE], rdt$dataSet$meta.types),
                    error = function(e){ print(paste("[sample nets] K diagnostics:", conditionMessage(e))); NULL });
  out <- list(method = toupper(opt), k = E$k, kBy = E$kBy, subset = E$subset, continuum = E$continuum, shared = length(shared), de = de, kdiag = kdiag,
              layers = I(vapply(inp$dsl, function(ds) if(!is.null(ds$readableType)) ds$readableType else ds$type, "")),
              types = I(vapply(inp$dsl, function(ds) ds$type, "")),
              samples = I(smp), cluster = I(cl), uncertain = I(unc), x = I(round(xy[, 1], 3)), y = I(round(xy[, 2], 3)),
              margin = I(round(margin, 3)), support = I(.sn.support(lapply(nets, `[[`, "A"), lapply(nets, `[[`, "has"), cl)), exemplar = I(ex),
              char = E$char[c("rows", "profile")], fused = f, nets = lapply(nets, function(z) z[c("from", "to", "rank", "rank2", "has", "heat")]),
              order = I(.ce.sim.order(.ce.sim.prep(W), replace(cl, cl == 0, max(cl) + 1L))));   # NEMO's samples with no cluster last
  jsonlite::write_json(out, filenm, auto_unbox = TRUE, digits = NA, na = "null");
  1;
}

# Each cluster against the rest in one layer (the explorer's Volcano view, NEMO's "differential analysis after clustering"): limma
# on X (features x samples, unscaled, so log2 fold changes) over the samples with a cluster (g > 0, K clusters). ids: the
# features tested (3 values at least); r: per cluster its log2FC and p in ids' order and pCut, the largest p passing at FDR < 0.05
# (none passing: no pCut); NULL for a cluster with fewer than 2 samples on either side.
# Choosing K (the explorer's clusters panel): for K = 2 to 8 (at most n / 5) on the fused network that was clustered (NEMO: every sample), the
# method's own rule (SNF: the eigengap; NEMO: the gap times K), the mean silhouette on the similarity itself (as CancerSubtypes'
# silhouette_SimilarityMatrix: a sample's mean similarity to its own cluster against its best other one; 1 - similarity puts every
# pair of a fused network at nearly the same distance), the smallest cluster and the adjusted Rand index with each group column (meta: the
# samples in every layer, ish of the network's, as the page's other tests);
# auto: the K the rule picks over 2 to 10.
.sn.kdiag <- function(W, ish, opt, meta, types){
  ks <- 2:max(2, min(8, floor(nrow(W) / 5)));
  e <- estimateClusters(W, 2:10); gap <- setNames(e$gaps, 2:10);
  rule <- if(opt == "nemo") gap * (2:10) else gap;
  labs <- lapply(ks, function(K) SNFtool::spectralClustering(W, K));
  grp <- names(types)[types == "disc" & names(types) %in% colnames(meta)];
  ari <- stats::setNames(lapply(grp, function(cn){ v <- as.character(meta[[cn]]); ok <- !is.na(v) & nzchar(v);
    vapply(labs, function(g) round(.ce.ari(table(g[ish][ok], v[ok])), 3), 0) }), grp);
  list(k = I(ks), rule = I(round(rule[as.character(ks)], 4)), sil = I(vapply(labs, function(g) round(.sn.simsil(g, W), 3), 0)),
       small = I(vapply(labs, function(g) min(table(g)), 0L)), ari = ari, auto = as.integer(names(rule)[which.max(rule)]));
}

# mean silhouette on a similarity matrix (CancerSubtypes' silhouette_SimilarityMatrix): a = mean similarity to the own cluster
# (itself left out), b = the largest mean similarity to another cluster, s = (a - b) / max(a, b); a cluster of one: s = 0
.sn.simsil <- function(g, W){
  diag(W) <- 0; ks <- sort(unique(g)); j <- match(g, ks);
  M <- vapply(ks, function(k){ m <- sum(g == k); rowSums(W[, g == k, drop = FALSE]) / pmax(1, m - (g == k)) }, numeric(length(g)));
  M <- matrix(M, length(g)); a <- M[cbind(seq_along(g), j)]; M[cbind(seq_along(g), j)] <- -Inf; b <- apply(M, 1, max);
  s <- ifelse(tabulate(j)[j] > 1 & pmax(a, b) > 0, (a - b) / pmax(a, b), 0);
  mean(s)
}

.sn.de <- function(X, g, K){
  k <- g > 0; X <- X[, k, drop = FALSE]; g <- g[k];
  X <- X[rowSums(is.finite(X)) >= 3, , drop = FALSE];
  r <- lapply(seq_len(K), function(c){
    a <- g == c;
    if(sum(a) < 2 || sum(!a) < 2 || nrow(X) < 2) return(NULL);
    tt <- limma::topTable(limma::eBayes(limma::lmFit(X, stats::model.matrix(~ a))), coef = 2, number = Inf, sort.by = "none");
    w <- which(tt$adj.P.Val < 0.05);
    list(fc = I(signif(tt$logFC, 3)), p = I(signif(tt$P.Value, 3)), pCut = if(length(w)) signif(max(tt$P.Value[w]), 4));
  });
  list(ids = I(rownames(X)), r = r);
}

# A network's heatmap (M: its similarities): prepared as the clustering page's (.ce.sim.prep, PlotClusterSimilarity), each pair's
# rank among all pairs as a percentile, 0-99 (the colour scale's steps), by rows.
# shortcut: n^2 numbers per network in the JSON (about 0.5 MB per network at 400 samples); send the top pairs only if studies grow
.sn.heat <- function(M){ M <- .ce.sim.prep(M); I(as.integer(pmin(99, floor(100 * (rank(M, ties.method = "min") - 1) / length(M))))) }   # ties lowest, as there

# A network's links: each sample's k most similar (M: similarities, its diagonal ignored), one link per pair (from < to,
# 1-based) with the better rank of its two ends (1: a sample's most similar; the page draws the ranks up to its slider's)
# and rank2 the other end's (0: not among its k): a link is mutual at k when rank2 is 1 to k
.sn.knn <- function(M, k){
  n <- nrow(M); diag(M) <- -Inf;
  nb <- matrix(t(apply(M, 1, function(s) order(-s)[seq_len(min(k, n - 1))])), n);
  e <- cbind(rep(seq_len(n), ncol(nb)), as.vector(nb), rep(seq_len(ncol(nb)), each = n));
  e[, 1:2] <- cbind(pmin(e[, 1], e[, 2]), pmax(e[, 1], e[, 2]));
  e <- e[order(e[, 3]), , drop = FALSE]; key <- paste(e[, 1], e[, 2]);
  r2 <- tapply(e[, 3], key, function(v) if(length(v) > 1) max(v) else 0L);   # both ends list it: the worse of the two ranks
  e <- e[!duplicated(key), , drop = FALSE];
  list(from = I(e[, 1]), to = I(e[, 2]), rank = I(e[, 3]), rank2 = I(as.integer(r2[paste(e[, 1], e[, 2])])));
}

# Which layers hold each sample in its cluster: a bit per layer whose own similarities (As, over its samples has) give the
# sample's own cluster (cl, of the n) the largest share (.ce.share); 0 for a sample with no cluster or not in the layer
.sn.support <- function(As, has, cl){
  out <- integer(length(cl));
  for(l in seq_along(As)){
    h <- has[[l]]; c <- cl[h]; if(max(c) < 1) next;
    a <- As[[l]]; diag(a) <- 0; P <- matrix(.ce.share(a, pmax(c, 0L)), length(h));
    ok <- c > 0 & P[cbind(seq_along(h), pmax(c, 1L))] >= apply(P, 1, max);
    out[h[ok]] <- out[h[ok]] + 2^(l - 1);
  }
  as.integer(out);
}

# The layers supporting each link (at: pairs of the n samples), a bit per layer: those whose weight for the pair is within
# 10% of the largest (SNF's rule, Wang et al. 2014 supplement). A layer's weight: the share of each sample's similarity
# going to the other (its affinity's rows scaled to sum 1, as SNF normalizes them, averaged over the two ends); 0 when the
# layer lacks either sample (has: its samples among the n). On percentiles of the affinity instead, nearly every fused link
# (most similar pairs) came out supported by two layers or more (COVID example).
.sn.sup <- function(As, has, at, n){
  w <- vapply(seq_along(As), function(l){
    a <- As[[l]]; diag(a) <- 0; P <- a / rowSums(a); P <- (P + t(P)) / 2;
    pos <- integer(n); pos[has[[l]]] <- seq_along(has[[l]]);
    ok <- pos[at[, 1]] > 0 & pos[at[, 2]] > 0; v <- numeric(nrow(at));
    v[ok] <- P[cbind(pos[at[ok, 1]], pos[at[ok, 2]])]; v;
  }, numeric(nrow(at)));
  w <- matrix(w, nrow(at));
  I(as.integer((w >= apply(w, 1, max) / 1.1 & w > 0) %*% 2^(seq_along(As) - 1)));
}
