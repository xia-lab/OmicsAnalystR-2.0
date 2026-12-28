##################################################
## R script for OmicsAnalyst
## Description: factor summary for the dimension-reduction summary pages (DRSummary*.xhtml).
##   One row per factor: how much of each omics layer it explains, which metadata it tracks,
##   the pathways enriched at each end of its feature weights, and warnings (technical,
##   few-sample, supervised). Reads only what every method stores in reductionSet[[opt]]
##   (pos.xyz scores, loading.pos.xyz loadings), so it is the same for MOFA, MCIA, DIABLO,
##   consensus PCA, fast NMF and semi-NMF.
###################################################

# Returns 1 when written, 0 when the session has no dimension-reduction result, -2 when the stored
# result is from another method than `method` (the page's; e.g. its own run failed).
# covs: metadata columns to adjust the factor-metadata tests for, comma-separated (the Overview's
# "Adjust for" list by default; the page can change it).
# fingerprint of an integration result, so pages reading this file (cluster cards) can tell a rerun with the same method
# The newest <prefix><n>.json of this method and fit (factor summary, reproducibility, genetic anchors): a rerun of the
# same method gives other factors, so an older file of it is not used
.fa.latest <- function(prefix, opt, fit){
  f <- list.files(".", paste0("^", prefix, "[0-9]+\\.json$"));
  if(!length(f)) return(NULL);
  f <- f[order(file.info(f)$mtime, decreasing = TRUE)];
  for(x in f){
    j <- tryCatch(jsonlite::fromJSON(x, simplifyVector = FALSE), error = function(e) NULL);
    if(!is.null(j) && is.null(j$reason) && identical(tolower(j$method), tolower(opt)) && isTRUE(all.equal(j$fit, fit))) return(j);
  }
  NULL;
}
.fit.key <- function(res) signif(sum(abs(as.matrix(res$loading.pos.xyz[, grep("^Loading", colnames(res$loading.pos.xyz))]))), 10);

# Agreement of the latest completed results held in this session. Use only the scores shown
# by the factor summary (up to ten per method). SNF/NEMO embeddings and partitions are
# different results: the former have RV values, only the latter have an adjusted Rand index.
.fa.scores <- function(res){
  if(!is.list(res) || is.null(res$pos.xyz)) return(NULL);
  x <- as.matrix(res$pos.xyz);
  if(!is.numeric(x) || !ncol(x) || !nrow(x)) return(NULL);
  x <- x[, seq_len(min(10L, ncol(x))), drop = FALSE];
  x[rowSums(!is.finite(x)) == 0L, , drop = FALSE];
}

# Before separate assignments were saved, the session's two clustering downloads
# retained the labels. Accept only the expected ID column for the current cohort.
.fa.partition <- function(rdt, method){
  cl <- rdt$clusterAssignments[[method]];
  if(is.null(cl)){
    file <- paste0(method, "_clustering_results.csv");
    meta <- rdt$dataSet$meta.info;
    if(!file.exists(file) || is.null(rownames(meta))) return(NULL);
    cl <- tryCatch({
      header <- names(utils::read.csv(file, nrows = 0, check.names = FALSE));
      if(!identical(header[1:2], c("", "Cluster"))) return(NULL);
      tab <- utils::read.csv(file, colClasses = c("character", "integer", rep("NULL", length(header) - 2L)));
      if(!all(rownames(meta) %in% tab[[1]])) return(NULL);
      stats::setNames(tab[[2]], tab[[1]]);
    }, error = function(e) NULL);
  }
  if(!is.numeric(cl) || !length(cl)) return(NULL);
  cl[is.finite(cl) & cl > 0];
}

.fa.agree.pair <- function(x, y, clusters = FALSE){
  value <- NA_real_; n <- NA_integer_;
  result <- function(reason = NULL) list(n = n, value = round(value, 6), reason = reason);
  a <- if(clusters) names(x) else rownames(x);
  b <- if(clusters) names(y) else rownames(y);
  invalid <- function(ids) is.null(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids) > 0L;
  if(invalid(a) || invalid(b)) return(result("Missing or duplicate sample IDs"));
  ids <- intersect(a, b);
  n <- length(ids);
  if(n < 3L) return(result("Fewer than three shared samples"));
  if(clusters){
    u <- x[ids]; v <- y[ids];
    k <- c(length(unique(u)), length(unique(v)));
    if(any(k < 2L | k == n)) return(result("No informative partition on the shared samples"));
    if(!exists(".ce.ari", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_cluster_eval.R");
    value <- .ce.ari(table(u, v));
    return(c(result(), list(k = k)));
  } else {
    # Classical centred RV via small factor cross-products, without n-by-n matrices.
    # A single scale per block avoids overflow and preserves relative axis variance.
    centre <- function(z){
      z <- z[ids, , drop = FALSE];
      m <- max(abs(z));
      if(m > 0) z <- z / m;
      sweep(z, 2L, colMeans(z), "-");
    }
    u <- centre(x); v <- centre(y);
    denom <- sqrt(sum(crossprod(u)^2)) * sqrt(sum(crossprod(v)^2));
    if(denom == 0) return(result("No score variation on the shared samples"));
    value <- min(1, sum(crossprod(u, v)^2) / denom);
  }
  result();
}

.fa.agreement <- function(rdt){
  methods <- c("mcia", "mofa", "diablo", "consensus_pca", "fast_nmf", "semi_nmf",
               "snf", "nemo", "wgcna", "corrnet", "knet");
  scores <- Filter(Negate(is.null), stats::setNames(lapply(methods, function(m) .fa.scores(rdt[[m]])), methods));
  pairs <- list();
  if(length(scores) > 1L){
    pairs <- utils::combn(names(scores), 2L, function(p){
      c(list(a = p[1], b = p[2]), .fa.agree.pair(scores[[p[1]]], scores[[p[2]]]));
    }, simplify = FALSE);
  }
  snf <- .fa.partition(rdt, "snf"); nemo <- .fa.partition(rdt, "nemo");
  ari <- if(!is.null(snf) && !is.null(nemo)) .fa.agree.pair(snf, nemo, TRUE);
  if(!length(pairs) && is.null(ari)) return(NULL);
  list(methods = unname(lapply(names(scores), function(m)
         list(id = m, k = ncol(scores[[m]]), n = nrow(scores[[m]])))),
       rv = pairs, ari = ari);
}

GenerateFactorAtlas <- function(filenm, method = "", covs = "", lib = "", factors = "", test = ""){
  if(!file.exists("rdt.set.qs")) return(0);
  rdt <- .get.rdt.set();
  opt <- rdt$reductionOpt;
  # the set test: a factor method's sample shuffles; WGCNA's modules ORA of their members (as WGCNA studies) or GSEA on
  # membership (the explorer's Test menu); the correlation network's communities ORA of their members
  test <- if(identical(opt, "wgcna") && identical(test, "gsea")) "gsea" else if(isTRUE(opt %in% c("wgcna", "corrnet", "knet"))) "ora" else "perm";
  res <- if(is.null(opt)) NULL else rdt[[opt]];
  if(is.null(res) || is.null(res$pos.xyz) || is.null(res$loading.pos.xyz)) return(0);
  if(nzchar(method) && !identical(method, opt)) return(-2);

  # the gene set tests take a few seconds per factor: reuse them, per library, while the result is unchanged (the
  # rest is quick, so a change of covariates only redoes the metadata tests)
  cacheKey <- paste(opt, as.numeric(file.info("rdt.set.qs")$mtime), "perm7");   # perm7: random sets with correlation 0.01 (perm6: one library at a time)
  cache <- if(file.exists("factor_atlas_cache.rds")) tryCatch(readRDS("factor_atlas_cache.rds"), error = function(e) NULL) else NULL;
  if(!is.null(cache) && !identical(cache$key, cacheKey)) cache <- NULL;

  scores <- as.matrix(res$pos.xyz);
  scores <- scores[stats::complete.cases(scores), , drop = FALSE];
  K <- min(ncol(scores), 10);
  scores <- scores[, seq_len(K), drop = FALSE];
  samples <- rownames(scores);
  fnames <- paste(if(opt %in% c("wgcna", "corrnet", "knet")) "Module" else "Factor", seq_len(K));   # as GenerateLayeredJson names them

  load <- res$loading.pos.xyz;
  lcols <- grep("^Loading", colnames(load), value = TRUE)[seq_len(K)];
  org <- if(exists("data.org") && !is.null(data.org)) data.org else NA;
  layers <- .fa.layers(load, lcols, samples);
  if(length(layers) == 0) return(0);
  mf <- res$modules$features;   # WGCNA, the correlation network: each feature's module (0: none), for ORA
  if(test == "ora" && !is.null(mf)) layers <- lapply(layers, function(ly){ m <- mf[mf$type == ly$type, , drop = FALSE]; ly$mod <- m$module[match(ly$ids, as.character(m$ids))]; ly });

  # 1. share of each layer's variance explained by each factor (GetLayerFactorR2, helper_functions.R: the
  #    same measure for every method, also used by the loadings table and the variance figure);
  #    next to it the method's own figure, which measures something else for most methods
  R2 <- GetLayerFactorR2();
  r2 <- vapply(layers, function(ly) R2[seq_len(K), ly$fileName], numeric(K));
  r2 <- matrix(r2, nrow = K, dimnames = list(fnames, vapply(layers, `[[`, "", "name")));
  own <- .fa.own.varexp(res$var.exp, layers, K);
  # what a factor fitted to each layer's own noise explains (.layer.noise.floor; NULL for fits before it)
  fl <- if(is.null(rdt$layer.floor)) NULL else unname(rdt$layer.floor[vapply(layers, function(ly) as.character(ly$type), "")]);

  # 2. metadata: categorical = one-way ANOVA R2 + F test, continuous = r2 + t test, each adjusted for the chosen
  #    covariates other than itself (partial F test); BH over all tests. With several samples per individual the p is
  #    from a mixed model with the individual as random intercept (.fa.lmm.p); R2 stays the effect size.
  person <- .person.of(samples, rdt);
  meta <- .meta.all(rdt);   # every sample's: NEMO's and MOFA's scores can cover those in only some layers
  # not the column of individual IDs, nor a column that is a feature of the clinical/phenotype layer (it would explain itself)
  inl <- unlist(lapply(Filter(function(ly) .is.clin(ly$type), layers), function(ly) rownames(readDataset(ly$fileName)$data.proc)));
  meta <- meta[match(samples, rownames(meta)), setdiff(colnames(meta), c(.id.columns(rdt), inl)), drop = FALSE];
  types <- rdt$dataSet$meta.types[colnames(meta)];
  types[is.na(types)] <- "disc";
  covs <- intersect(trimws(strsplit(covs, ",", fixed = TRUE)[[1]]), colnames(meta));
  assoc <- .fa.by.sex(.fa.meta.assoc(scores, meta, types, covs, person), scores, meta, types, person);

  # 3. per-sample QC covariates per layer (missing / zero share, total signal or overall level); BH over all tests
  qcAssoc <- .fa.qc.assoc(scores, layers);

  # 4. gene sets of one library per layer, picked on the page ("|"-separated in layer order; default: KEGG for genes,
  #    else the layer's first), for the factors asked for (the page asks for the one it shows: 5-10 s each on 10,000+
  #    genes; all at once took 50 s): sample-permutation test on every feature's correlation with the score, per layer
  #    and end; BH over the layers and ends of a factor, so the label below is not picked from uncorrected tests. Each
  #    layer's test is cached by library and factor, so another library for one layer retests only that layer.
  avail <- .fa.libs.avail(layers, org)$perLayer;
  lib <- .fa.lib.split(lib, length(layers));
  lib <- vapply(seq_along(layers), function(i) if(lib[i] %in% avail[[i]]$libs) lib[i] else avail[[i]]$default, "");
  runs <- if(is.null(cache$runs)) list() else cache$runs;
  done <- if(is.null(cache$enrich)) list() else cache$enrich;   # the formatted results, for the layered heatmap
  # Follow-up requests for a factor's pathways do not need to compare the models again.
  agreement <- if(!nzchar(factors)) .fa.agreement(rdt);
  want <- suppressWarnings(as.integer(strsplit(factors, ",", fixed = TRUE)[[1]]));
  enrich <- lapply(seq_len(K), function(k){
    if(!any(nzchar(lib))) return(NULL);
    key <- paste(vapply(layers, `[[`, "", "fileName"), lib, k, test, sep = "\t");
    have <- unname(runs[key]);
    if(!(k %in% want) && any(vapply(have, is.null, TRUE) & nzchar(lib))) return(NULL);   # not asked for, not all tested before
    e <- .fa.enrich.factor(layers, k, org, scores, lib, done = have, test = test);
    runs[key] <<- attr(e, "runs");
    e;
  });
  if(any(nzchar(lib))) done[[paste(c(lib, test), collapse = "|")]] <- enrich;

  supervised <- if(identical(opt, "diablo") && !is.null(rdt$diabloMeta)) rdt$diabloMeta else NULL;

  factors <- lapply(seq_len(K), function(k){
    s <- scores[, k];
    perLayer <- lapply(seq_along(layers), function(i){
      ly <- layers[[i]];
      w <- ly$L[, k];
      pos <- order(-w)[seq_len(min(5, sum(w > 0, na.rm = TRUE)))];
      neg <- order(w)[seq_len(min(5, sum(w < 0, na.rm = TRUE)))];
      list(name = ly$name, r2 = round(r2[k, i], 4), own = if(is.null(own)) NULL else own[k, i],
           top = list(pos = .fa.feats(ly, pos, k), neg = .fa.feats(ly, neg, k)),
           enrich = enrich[[k]][[i]]);
    });
    a <- assoc[assoc$factor == k, , drop = FALSE];
    # metadata columns keep the file's order (as in the grid); the card's link is picked in .fa.label and the page
    q <- qcAssoc[qcAssoc$factor == k, , drop = FALSE];
    q <- q[order(-q$r2), , drop = FALSE];

    # technical warnings are decided in the page (factor_atlas.js), which knows the batch columns the
    # user picked; R sends the evidence. The few-sample and supervised warnings do not depend on that.
    flags <- list();
    few <- .fa.few(s);
    if(few$flag)
      flags[[length(flags) + 1]] <- list(type = "few", text = sprintf("%d%% of this factor's spread comes from 3 samples", round(100 * few$share)));
    if(!is.null(supervised))
      flags[[length(flags) + 1]] <- list(type = "supervised", text = sprintf("built to separate %s, so its link to %s is by design", supervised, supervised));
    # a group protected during batch removal looks more different on the corrected data than it is (Nygaard et al. 2016)
    kept <- rdt$dataSet$tech.removed$keep;
    if(!is.null(kept) && nzchar(kept) && any(a$meta == kept & a$fdr < 0.05))
      flags[[length(flags) + 1]] <- list(type = "protected", text = sprintf("%s was kept during batch removal, so its link to %s is somewhat overstated; the per-layer tests, which adjust for the batch instead, are the formal test", kept, kept));

    # the layers' tests of each set combined (the explorer's Layers: All layers): each end's p by Stouffer; GSEA (WGCNA): by its NES
    comb <- if(is.null(enrich[[k]])) NULL else .sets.combined(attr(enrich[[k]], "runs"), layers, sided = !identical(test, "gsea"), top = 30);
    list(name = fnames[k], layers = perLayer, tested = !is.null(enrich[[k]]), combined = comb,
         spread = .fa.spread(r2[k, ], fl),
         meta = lapply(seq_len(nrow(a)), function(j)
           list(name = a$meta[j], r2 = round(a$r2[j], 4), p = signif(a$p[j], 3), fdr = signif(a$fdr[j], 3), detail = a$detail[j],
                r2Raw = round(a$r2Raw[j], 4), adj = I(strsplit(a$adj[j], ",", fixed = TRUE)[[1]]), n = a$n[j],
                sex = .fa.sex.cell(a, j, attr(assoc, "sex")))),
         qc = lapply(seq_len(nrow(q)), function(j)
           list(layer = q$layer[j], what = q$what[j], r2 = round(q$r2[j], 4), fdr = signif(q$fdr[j], 3))),
         top3 = round(few$share, 3),
         flags = flags,
         label = .fa.label(perLayer, a, lib));
  });

  out <- list(method = toupper(opt), fit = .fit.key(res), nSamples = length(samples), samples = samples,
              layers = I(vapply(layers, `[[`, "", "name")),
              layerFloor = if(is.null(fl)) NULL else I(round(fl, 4)),   # per layer, as layers
              geneSets = lapply(avail, function(a) I(a$libs)), geneSet = I(lib), setKinds = I(vapply(avail, `[[`, "", "kind")),   # per layer
              metaNames = I(colnames(meta)),   # I(): stay arrays in the JSON with one element
              batchDefault = I(.fa.batch.cols(meta, types)),
              adjustedFor = I(covs), metaBlock = attr(person, "column"),   # samples of one individual tested as related
              techRemoved = if(is.null(rdt$dataSet$tech.removed)) NULL else
                list(cols = I(rdt$dataSet$tech.removed$cols), keep = rdt$dataSet$tech.removed$keep),   # harmonization page
              supervised = supervised,
              agreement = agreement,
              stability = .fa.latest("factor_stability_", opt, .fit.key(res)),   # the last reproducibility check of this result
              metaMatrix = lapply(colnames(meta), function(cn){
                v <- assoc[assoc$meta == cn, , drop = FALSE];
                v <- v[order(v$factor), , drop = FALSE];
                list(name = cn, type = unname(types[[cn]]), r2 = round(v$r2, 4), fdr = signif(v$fdr, 3), sgn = v$sgn,
                     sex = lapply(seq_len(nrow(v)), function(j) .fa.sex.cell(v, j, attr(assoc, "sex"))));
              }),
              factorScores = lapply(seq_len(K), function(k) round(unname(scores[, k]), 4)),
              # circos = .fa.circos(layers, scores),   # the circos plot (factor_circos.js), hidden since 2026-11-27: put back with it
              # per sample, in the order of samples: for the score strip (metadata) and the quality scatter of a flagged factor
              metaValues = lapply(colnames(meta), function(cn){ v <- meta[[cn]]; if(identical(unname(types[[cn]]), "cont")) I(suppressWarnings(as.numeric(as.character(v)))) else I(as.character(v)); }),
              sampleQC = unlist(lapply(layers, function(ly) lapply(names(ly$qc), function(w)
                list(layer = ly$name, what = w, values = I(signif(unname(ly$qc[[w]][samples]), 4))))), recursive = FALSE),
              factors = factors, test = test);
  jsonlite::write_json(out, filenm, auto_unbox = TRUE, digits = NA, na = "null", null = "null");
  saveRDS(list(key = cacheKey, enrich = done, runs = runs, files = vapply(layers, `[[`, "", "fileName")), "factor_atlas_cache.rds");   # files: GenerateLayeredJson adds the pathways' features
  return(1);
}

# The factor page's circos plot (factor_circos.js), as mixOmics' circosPlot draws one for DIABLO. Per factor, of each
# layer's `pool` features with the largest |loading|, the nTop that follow the score most (|r|, as the heatmap ranks
# them; 48 in all at most), the factor's high end first; links = Pearson r between features of different layers at BH
# FDR < 0.05 over those pairs (samples taken as independent), the strongest maxEdges. The features were picked for
# following the score, so a link's sign mostly follows their two ends; vals (each feature in SD units, in the order of
# the samples) give the page the group means of its ring and a link's scatter, the evidence behind it.
.fa.circos <- function(layers, scores, pool = 100, maxEdges = 300){
  samples <- rownames(scores);
  nTop <- max(6L, min(12L, 48L %/% length(layers)));
  pv <- function(r, df) 2 * stats::pt(-abs(r) * sqrt(df / pmax(1e-12, 1 - r^2)), df);
  list(factors = lapply(seq_len(ncol(scores)), function(k){
    s <- scores[, k];
    feats <- list(); rows <- list();
    for(i in seq_along(layers)){
      ly <- layers[[i]];
      cand <- order(-abs(ly$L[, k]))[seq_len(min(pool, nrow(ly$L)))];
      r <- suppressWarnings(stats::cor(t(ly$X[cand, , drop = FALSE]), s[colnames(ly$X)], use = "pairwise.complete.obs"))[, 1];
      sel <- order(-abs(r), na.last = TRUE)[seq_len(min(nTop, length(cand)))];
      for(j in sel[order(-r[sel])]){
        m <- rep(NA_real_, length(samples)); m[match(colnames(ly$X), samples)] <- ly$X[cand[j], ];
        sdv <- stats::sd(m, na.rm = TRUE);
        z <- if(is.na(sdv) || sdv == 0) m * 0 else (m - mean(m, na.rm = TRUE)) / sdv;
        feats[[length(feats) + 1]] <- list(layer = i - 1L, id = ly$ids[cand[j]], label = ly$labels[cand[j]], r = round(r[j], 3), vals = I(round(z, 2)));
        rows[[length(rows) + 1]] <- m;
      }
    }
    if(length(rows) < 2) return(list(feats = feats, pairs = 0L, links = list()));
    M <- do.call(cbind, rows);
    N <- crossprod(!is.na(M));
    R <- suppressWarnings(stats::cor(M, use = "pairwise.complete.obs"));
    lay <- vapply(feats, `[[`, 0L, "layer");
    ij <- which(upper.tri(R) & outer(lay, lay, "!="), arr.ind = TRUE);
    r1 <- R[ij]; q <- stats::p.adjust(pv(r1, N[ij] - 2), "BH");
    w <- which(!is.na(q) & q < 0.05);
    w <- w[order(-abs(r1[w]))][seq_len(min(maxEdges, length(w)))];
    # a link: feature, feature (0-based), r, FDR
    list(feats = feats, pairs = nrow(ij), links = lapply(w, function(e) c(ij[e, 1] - 1, ij[e, 2] - 1, round(r1[e], 3), signif(q[e], 2))));
  }));
}

# Score breakdown of one factor (the factor summary's "Score breakdown" section, factor_contrib.js): each sample's score,
# less the average, as a sum of pushes, one per feature. Returns 1 when written, 0 without a result, -2 when the stored
# result is another method's. Sample groups for the page: the categorical metadata columns of 2-8 levels.
FactorContrib <- function(filenm, method = "", k = 1){
  if(!file.exists("rdt.set.qs")) return(0);
  rdt <- .get.rdt.set();
  opt <- rdt$reductionOpt;
  res <- if(is.null(opt)) NULL else rdt[[opt]];
  if(is.null(res) || is.null(res$pos.xyz) || is.null(res$loading.pos.xyz)) return(0);
  if(nzchar(method) && !identical(method, opt)) return(-2);
  scores <- as.matrix(res$pos.xyz);
  scores <- scores[stats::complete.cases(scores), , drop = FALSE];
  K <- min(ncol(scores), 10); k <- suppressWarnings(as.integer(k));
  if(is.na(k) || k < 1 || k > K) return(0);
  scores <- scores[, seq_len(K), drop = FALSE];
  load <- res$loading.pos.xyz;
  layers <- .fa.layers(load, grep("^Loading", colnames(load), value = TRUE)[seq_len(K)], rownames(scores));
  if(length(layers) == 0) return(0);

  meta <- .meta.all(rdt);
  meta <- meta[match(rownames(scores), rownames(meta)), , drop = FALSE];
  types <- rdt$dataSet$meta.types; idc <- intersect(.id.columns(rdt), colnames(meta));
  grp <- Filter(function(cn) !identical(unname(types[cn]), "cont") && length(unique(stats::na.omit(as.character(meta[[cn]])))) %in% 2:8,
                setdiff(colnames(meta), idc));
  groups <- lapply(grp, function(cn){ v <- meta[[cn]];
    list(name = cn, levels = I(if(is.factor(v)) levels(droplevels(v)) else sort(unique(stats::na.omit(as.character(v))))), values = I(as.character(v))) });
  out <- c(list(method = toupper(opt), factor = paste("Factor", k), samples = I(rownames(scores)),
                layers = I(vapply(layers, `[[`, "", "name")),
                personName = if(length(idc)) idc[1] else NULL, person = if(length(idc)) I(as.character(meta[[idc[1]]])) else NULL,
                groups = groups),
           .fa.contrib(layers, scores, k, groups = groups, person = .person.of(rownames(scores), rdt)));
  jsonlite::write_json(out, filenm, auto_unbox = TRUE, digits = NA, na = "null", null = "null");
  return(1);
}

# The pushes: P = (W'W)^-1 W', the least-squares projection on the loadings W of all factors and layers (it accounts for
# features loading on several factors); push of feature j on sample i = b * P[k, j] * (x_ij - mean_j), b scaling their
# sum to the method's score. For a projection method (PCA: W orthonormal) the sum is the score; methods that estimate
# scores in their own model (MOFA, NMF) are approximated, and r (rebuilt vs the method's score) says how well. A layer
# that lacks a sample gives it no push (its features at their average). Values are sent in SD units.
#   rows: the nRows features with the largest mean |push| (every sample's push and value); top: each sample's nTop largest.
#   contrasts: for each group column (list of name, levels, values) and level, that level against the other samples: the gap
#   in mean score is exactly the sum of the features' gaps in mean push (each individual counted once when person is given:
#   its samples averaged first); the nTop largest gaps, with the gap in the feature's value (SD units), and the method's own
#   score gap. defaultCol: the column that explains most of the score (R2).
.fa.contrib <- function(layers, scores, k, nRows = 12, nTop = 10, groups = list(), person = NULL){
  samples <- rownames(scores);
  W <- do.call(rbind, lapply(layers, `[[`, "L")); W[!is.finite(W)] <- 0;
  X <- do.call(rbind, lapply(layers, function(ly){
    x <- ly$X - rowMeans(ly$X, na.rm = TRUE); x[!is.finite(x)] <- 0;
    m <- matrix(0, nrow(x), length(samples)); m[, match(colnames(x), samples)] <- x; m;
  }));
  sdv <- apply(X, 1, stats::sd); sdv[!(sdv > 0)] <- 1;
  P <- tryCatch(solve(crossprod(W), t(W)), error = function(e) MASS::ginv(W));
  z <- scores[, k] - mean(scores[, k]);
  zh <- drop(P[k, , drop = FALSE] %*% X);
  b <- if(sum(zh^2) > 0) sum(z * zh) / sum(zh^2) else 0;
  C <- (b * P[k, ]) * X;
  lay <- rep(seq_along(layers), vapply(layers, function(ly) nrow(ly$L), 0)) - 1;
  lab <- unlist(lapply(layers, `[[`, "labels"));
  meanAbs <- rowMeans(abs(C));
  rows <- head(order(-meanAbs), nRows);
  tops <- apply(C, 2, function(v) head(order(-abs(v)), nTop));
  Z <- X / sdv;
  wmean <- function(M, idx){   # mean over the samples idx, each individual once
    M <- M[, idx, drop = FALSE];
    if(is.null(person)) return(rowMeans(M));
    rowMeans(do.call(cbind, lapply(split(seq_along(idx), person[idx]), function(s) rowMeans(M[, s, drop = FALSE]))));
  }
  sc <- matrix(scores[, k], 1);
  con <- list(); r2 <- c();
  for(gr in groups){
    v <- as.character(gr$values); ok <- !is.na(v) & nzchar(v);
    if(sum(ok) > 3) r2[gr$name] <- summary(stats::lm(scores[ok, k] ~ factor(v[ok])))$r.squared;
    for(lv in as.character(gr$levels)){
      a <- which(ok & v == lv); b <- which(ok & v != lv);
      if(length(a) < 3 || length(b) < 3) next;
      dC <- wmean(C, a) - wmean(C, b); j <- head(order(-abs(dC)), nTop);
      con[[length(con) + 1]] <- list(col = gr$name, level = lv, nIn = length(a), nOut = length(b),
        indIn = if(is.null(person)) NULL else length(unique(person[a])), indOut = if(is.null(person)) NULL else length(unique(person[b])),
        gap = round(sum(dC), 4), own = round(wmean(sc, a) - wmean(sc, b), 4), j = j, d = I(signif(dC[j], 3)),
        dz = I(round((wmean(Z, a) - wmean(Z, b))[j], 2)));
    }
  }
  feats <- sort(unique(c(rows, as.vector(tops), unlist(lapply(con, `[[`, "j")))));
  f <- function(j) match(j, feats) - 1;   # index into feats (0-based, for the page)
  list(r = if(stats::sd(zh) > 0) round(stats::cor(z, zh), 4) else NA, mean = round(mean(scores[, k]), 4),
       score = I(round(unname(scores[, k]), 4)), rebuilt = I(round(mean(scores[, k]) + colSums(C), 4)),
       share = I(round(vapply(seq_along(layers) - 1, function(l) sum(meanAbs[lay == l]), 0) / sum(meanAbs), 4)),
       nFeat = nrow(C),
       feats = list(label = I(lab[feats]), layer = I(lay[feats])),
       rows = lapply(rows, function(j) list(f = f(j), meanAbs = signif(meanAbs[j], 3), push = I(signif(C[j, ], 3)), value = I(round(X[j, ] / sdv[j], 2)))),
       contrasts = lapply(con, function(x){ x$f <- I(f(x$j)); x$j <- NULL; x }),
       defaultCol = if(length(r2)) names(which.max(r2)) else NULL,
       top = lapply(seq_along(samples), function(i){ j <- tops[, i];
         list(f = I(f(j)), push = I(signif(C[j, i], 3)), value = I(round(X[j, i] / sdv[j], 2))) }));
}

# The selected layers of a factor result: each layer's data (.int.data) on the samples it has among `samples`, the
# loadings of the factor columns lcols, labels (taxa: the genus) and per-sample QC. Layers with fewer than 5 of the
# samples or no loadings are left out.
.fa.layers <- function(load, lcols, samples){
  layers <- list();
  for(nm in names(mdata.all)[mdata.all == 1]){
    ds <- readDataset(nm);
    X <- as.matrix(.int.data(ds));
    rownames(X) <- gsub("[[:cntrl:]]|[^[:ascii:]]", "_", rownames(X), perl = TRUE);
    hit <- intersect(samples, colnames(X));
    if(length(hit) < 5) next;
    sub <- load[load$type == ds$type, , drop = FALSE];
    if(!is.null(sub$filenm)) sub <- sub[sub$filenm == nm | is.na(sub$filenm), , drop = FALSE];
    sub <- sub[as.character(sub$ids) %in% rownames(X), , drop = FALSE];
    if(nrow(sub) == 0) next;
    lab <- ifelse(is.na(sub$label) | sub$label == "", as.character(sub$ids), as.character(sub$label));
    if(grepl("^mic", ds$type)) lab <- sub("^.*;", "", lab);   # taxa: the genus, not the whole lineage
    layers[[length(layers) + 1]] <- list(
      fileName = nm, type = ds$type,
      name = if(!is.null(ds$readableType)) ds$readableType else ds$type,
      X = X[as.character(sub$ids), hit, drop = FALSE],
      ids = as.character(sub$ids),
      labels = lab,
      L = as.matrix(sub[, lcols, drop = FALSE]),
      qc = .fa.sample.qc(ds, nm, hit));
  }
  layers;
}

# The method's own per-factor, per-layer figure (reductionSet[[opt]]$var.exp, a fraction), factors x layers.
.fa.own.varexp <- function(ve, layers, K){
  if(is.null(ve)) return(NULL);
  ve <- tryCatch(as.matrix(as.data.frame(ve)), error = function(e) NULL);
  if(is.null(ve) || nrow(ve) < K) return(NULL);
  out <- vapply(seq_along(layers), function(i){
    ty <- layers[[i]]$type;
    j <- if(ty %in% colnames(ve)) ty else if(ncol(ve) == length(layers)) i else NA;
    if(is.na(j)) rep(NA_real_, K) else suppressWarnings(as.numeric(ve[seq_len(K), j]));
  }, numeric(K));
  matrix(round(out, 4), nrow = K);
}

# Batch columns proposed by default: the ones the study-design check (util_study_design.R) calls batch,
# so the Analysis Overview and this table agree. The user can change them on the page.
.fa.batch.cols <- function(meta, types){
  if(ncol(meta) == 0) return(character());
  cols <- tryCatch({
    f <- .study.design.facts(meta, types);
    vapply(Filter(function(c) identical(c$role, "batch"), f$columns), `[[`, "", "name");
  }, error = function(e) NULL);
  if(is.null(cols))
    cols <- colnames(meta)[grepl("batch|^run$|plate|lane|chip|center|centre|^site$|array|slide|extraction", colnames(meta), ignore.case = TRUE)];
  cols;
}

# Few samples carry the factor: the 3 most extreme samples hold more of its spread than in 99.9% of
# normally distributed scores of the same size (threshold simulated, cached per n). Not judged below 30
# samples: in refits of TCGA data with 3 injected outlier samples it flagged no more often than without.
# With 40+ samples it fired on 0/36 pure-noise and 0/24 unmodified fits, and on 42-67% of strong-outlier fits.
if(!exists(".fa.few.cache")) .fa.few.cache <- new.env();   # kept: the app sources this file again before each call
.fa.few <- function(s){
  s <- s[is.finite(s)];
  n <- length(s);
  ss <- sort((s - mean(s))^2, decreasing = TRUE);
  share <- if(sum(ss) > 0) sum(ss[seq_len(min(3, n))]) / sum(ss) else 0;
  if(n < 30) return(list(share = share, flag = FALSE));
  key <- as.character(n);
  if(is.null(.fa.few.cache[[key]])){
    old <- if(exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL;
    set.seed(1);
    null <- replicate(4000, { z <- stats::rnorm(n); z <- (z - mean(z))^2; sum(sort(z, decreasing = TRUE)[1:3]) / sum(z) });
    if(!is.null(old)) assign(".Random.seed", old, envir = globalenv());
    .fa.few.cache[[key]] <- stats::quantile(null, 0.999, names = FALSE);
  }
  list(share = share, flag = share > .fa.few.cache[[key]]);
}

.fa.meta.assoc <- function(scores, meta, types, covs = character(), person = NULL){
  # each column is tested adjusted for the chosen covariates other than itself (partial F test of the
  # column added to score ~ covariates; R2 = share of the variation the covariates leave that it explains)
  colOf <- function(cn){
    if(types[[cn]] == "cont") return(suppressWarnings(as.numeric(as.character(meta[[cn]]))));
    v <- as.character(meta[[cn]]); v[v %in% c("", "NA")] <- NA;   # a missing value is not a group
    factor(v);
  }
  rows <- list();
  for(cn in colnames(meta)){
    x <- colOf(cn);
    C <- setdiff(covs, cn);
    cdf <- as.data.frame(lapply(stats::setNames(C, C), colOf), check.names = FALSE);
    for(k in seq_len(ncol(scores))){
      s <- scores[, k];
      ok <- !is.na(x) & !is.na(s) & (if(length(C)) stats::complete.cases(cdf) else TRUE);
      if(sum(ok) < 5) next;
      raw <- .fa.assoc1(s[!is.na(x) & !is.na(s)], x[!is.na(x) & !is.na(s)]);   # unadjusted, on every sample with a value
      if(is.null(raw)) next;
      # its direction, unadjusted: r's sign for a number column; for two groups, + when the second (the app's order,
      # control first) scores higher; none for more groups (WGCNA's module-trait heatmap shows signed r)
      xs <- x[!is.na(x) & !is.na(s)]; ss <- s[!is.na(x) & !is.na(s)];
      lv <- if(is.factor(xs)) intersect(levels(as.factor(meta[[cn]])), levels(droplevels(xs))) else NULL;
      sgn <- if(is.numeric(xs)) sign(stats::cor(ss, xs)) else if(length(lv) == 2) sign(mean(ss[xs == lv[2]]) - mean(ss[xs == lv[1]])) else NA_real_;
      row <- if(length(C)) .fa.assoc.adj(s[ok], x[ok], droplevels(cdf[ok, , drop = FALSE])) else raw;
      if(is.null(row)) next;
      if(!is.null(person) && anyDuplicated(person[ok])){
        pm <- .fa.lmm.p(s[ok], x[ok], droplevels(cdf[ok, , drop = FALSE]), person[ok]);
        if(!is.null(pm)) row$p <- pm;
      }
      rows[[length(rows) + 1]] <- data.frame(meta = cn, factor = k, r2 = row$r2, p = row$p, detail = row$detail,
                                             r2Raw = raw$r2, adj = paste(C, collapse = ","), n = sum(ok), sgn = sgn, stringsAsFactors = FALSE);
    }
  }
  if(length(rows) == 0) return(data.frame(meta = character(), factor = integer(), r2 = numeric(), p = numeric(), fdr = numeric(),
                                          detail = character(), r2Raw = numeric(), adj = character(), n = integer(), sgn = numeric()));
  a <- do.call(rbind, rows);
  a$fdr <- stats::p.adjust(a$p, "BH");
  a;
}

# Does a link hold in both sexes (data that represent everyone, Yurkovich et al. 2024 Nat Rev Genet; models by sex,
# Watanabe et al. 2023 Nat Med): for each factor x column at FDR < 0.05, its R2 within each level of a Sex or Gender
# column with two levels of 10 or more samples, and the p of the column x sex interaction (partial F test of it added to
# score ~ sex + column; a likelihood-ratio test with the individual as random intercept when samples repeat, .fa.lmm.p).
# Adds sexR2a, sexR2b and sexP to a (NA elsewhere) and the column and levels as attr "sex".
# shortcut: the chosen covariates are not in these models (the FDR column's test has them); add them when asked
.fa.by.sex <- function(a, scores, meta, types, person = NULL){
  a$sexR2a <- a$sexR2b <- a$sexP <- NA_real_;
  sc <- grep("^(sex|gender)$", colnames(meta), ignore.case = TRUE, value = TRUE)[1];
  if(is.na(sc) || !nrow(a)) return(a);
  g <- as.character(meta[[sc]]); g[g %in% c("", "NA")] <- NA;
  lv <- sort(unique(stats::na.omit(g)));
  if(length(lv) != 2 || min(table(g)) < 10) return(a);
  for(j in which(a$fdr < 0.05 & a$meta != sc)){
    cn <- a$meta[j]; s <- scores[, a$factor[j]];
    x <- if(types[[cn]] == "cont") suppressWarnings(as.numeric(as.character(meta[[cn]]))) else { v <- as.character(meta[[cn]]); v[v %in% c("", "NA")] <- NA; factor(v) };
    ok <- !is.na(x) & !is.na(g) & !is.na(s);
    r2 <- vapply(lv, function(l){ i <- ok & g == l; r <- .fa.assoc1(s[i], if(is.factor(x)) droplevels(x[i]) else x[i]); if(is.null(r)) NA_real_ else r$r2 }, 0);
    gx <- factor(g[ok]); xx <- if(is.factor(x)) droplevels(x[ok]) else x[ok];
    ia <- if(is.factor(xx)) interaction(xx, gx, drop = TRUE) else xx * (gx == lv[2]);   # with sex and the column in the base model: their interaction
    cdf <- data.frame(sex = gx, col = xx);
    p <- .fa.assoc.adj(s[ok], ia, cdf)$p;
    if(!is.null(person) && anyDuplicated(person[ok])){ pm <- .fa.lmm.p(s[ok], ia, cdf, person[ok]); if(!is.null(pm)) p <- pm }
    a$sexR2a[j] <- r2[1]; a$sexR2b[j] <- r2[2]; a$sexP[j] <- p;
  }
  attr(a, "sex") <- list(name = sc, lv = lv);
  a;
}

# one factor x column's by-sex result for the JSON: the levels, R2 in each, the interaction p; NULL when not checked.
# sx: attr(.fa.by.sex(...), "sex"), which a subset of its rows loses
.fa.sex.cell <- function(a, j, sx){
  if(is.null(sx) || is.null(a$sexP) || is.na(a$sexP[j])) return(NULL);
  list(name = sx$name, lv = I(sx$lv), r2 = I(round(c(a$sexR2a[j], a$sexR2b[j]), 3)), p = signif(a$sexP[j], 3));
}

# categorical = one-way ANOVA R2 + F test, continuous = r2 + t test
.fa.assoc1 <- function(s, x){
  if(is.numeric(x)){
    if(length(s) < 5 || stats::sd(x) == 0) return(NULL);
    ct <- stats::cor.test(s, x);
    return(list(r2 = unname(ct$estimate)^2, p = ct$p.value, detail = sprintf("r %.2f", ct$estimate)));
  }
  g <- droplevels(x);
  if(nlevels(g) < 2 || nlevels(g) >= length(s)) return(NULL);
  tab <- summary(stats::aov(s ~ g))[[1]];
  mu <- tapply(s, g, mean);
  list(r2 = tab[1, "Sum Sq"] / sum(tab[, "Sum Sq"]), p = tab[1, "Pr(>F)"],
       detail = sprintf("high in %s, low in %s", names(which.max(mu)), names(which.min(mu))));
}

# the same, adjusted for the covariates in cdf: partial F test of x added to s ~ covariates
.fa.assoc.adj <- function(s, x, cdf){
  if(is.numeric(x)){ if(stats::sd(x) == 0) return(NULL) } else { x <- droplevels(x); if(nlevels(x) < 2) return(NULL) }
  cdf <- cdf[, vapply(cdf, function(v) if(is.numeric(v)) stats::sd(v) > 0 else nlevels(v) > 1, TRUE), drop = FALSE];   # constant here
  X0 <- if(ncol(cdf)) stats::model.matrix(~ ., data = cdf) else matrix(1, length(s), 1);
  X1 <- cbind(X0, stats::model.matrix(~ x)[, -1, drop = FALSE]);
  r0 <- qr(X0)$rank; r1 <- qr(X1)$rank;
  df2 <- length(s) - r1;
  e0 <- stats::lm.fit(X0, s)$residuals;
  if(r1 == r0 || df2 < 2)   # nothing left once the covariates are in (the same groups, or too few samples)
    return(list(r2 = 0, p = 1, detail = "cannot be separated from the covariates"));
  e1 <- stats::lm.fit(X1, s)$residuals;
  rss0 <- sum(e0^2); rss1 <- sum(e1^2);
  Fs <- ((rss0 - rss1) / (r1 - r0)) / (rss1 / df2);
  r2 <- if(rss0 > 0) (rss0 - rss1) / rss0 else 0;
  detail <- if(is.numeric(x)){
    b <- stats::lm.fit(X1, s)$coefficients; b <- b[length(b)];
    sprintf("partial r %.2f", sign(b) * sqrt(r2));
  } else {
    mu <- tapply(e0, x, mean);   # group means of the score once the covariates are taken out
    sprintf("high in %s, low in %s", names(which.max(mu)), names(which.min(mu)));
  }
  list(r2 = r2, p = stats::pf(Fs, r1 - r0, df2, lower.tail = FALSE), detail = detail);
}

# p of x added to s ~ covariates when individuals contribute several samples: likelihood-ratio test of two mixed models
# (ML, random intercept per individual; nlme), so the samples of one individual are not counted as independent. NULL when
# the models cannot be fitted (x confounded with the covariates, no convergence): the caller keeps the fixed-effects p.
.fa.lmm.p <- function(s, x, cdf, person){
  cdf <- cdf[, vapply(cdf, function(v) if(is.numeric(v)) stats::sd(v) > 0 else nlevels(droplevels(v)) > 1, TRUE), drop = FALSE];
  d <- data.frame(s = s, x = x, pid = factor(person));
  cn <- paste0("c", seq_len(ncol(cdf)));
  if(ncol(cdf)) d <- cbind(d, stats::setNames(cdf, cn));
  rhs0 <- if(ncol(cdf)) paste(cn, collapse = " + ") else "1";
  tryCatch({
    m0 <- nlme::lme(stats::as.formula(paste("s ~", rhs0)), random = ~ 1 | pid, data = d, method = "ML");
    m1 <- nlme::lme(stats::as.formula(paste("s ~", rhs0, "+ x")), random = ~ 1 | pid, data = d, method = "ML");
    df <- length(nlme::fixef(m1)) - length(nlme::fixef(m0));
    if(df < 1) NULL else stats::pchisq(2 * (as.numeric(stats::logLik(m1)) - as.numeric(stats::logLik(m0))), df, lower.tail = FALSE);
  }, error = function(e) NULL);
}

# Per-sample quality covariates from the layer's uploaded data (before normalization): share of
# missing values; for counts/intensities (no negative values) share of zeros and total signal;
# for data already on a log or centred scale, the sample's median level.
.fa.sample.qc <- function(ds, nm, smpl){
  raw <- tryCatch(readDataQs("data.raw.qs", nm), error = function(e) NULL);
  if(is.null(raw) || !all(smpl %in% colnames(raw))) return(NULL);
  raw <- suppressWarnings(apply(as.matrix(raw[, smpl, drop = FALSE]), 2, as.numeric));
  out <- list();
  add <- function(nm, x) if(all(is.finite(x)) && stats::sd(x) > 0) out[[nm]] <<- stats::setNames(x, smpl);
  add("missing values", colMeans(is.na(raw)));
  if(all(raw >= 0, na.rm = TRUE)){
    add("zero values", colMeans(raw == 0, na.rm = TRUE));
    add("total signal", log2(colSums(raw, na.rm = TRUE) + 1));
  } else {
    add("overall level", apply(raw, 2, stats::median, na.rm = TRUE));
  }
  out;
}

.fa.qc.assoc <- function(scores, layers){
  rows <- list();
  for(ly in layers){
    for(what in names(ly$qc)){
      x <- ly$qc[[what]];
      for(k in seq_len(ncol(scores))){
        ct <- tryCatch(suppressWarnings(stats::cor.test(scores[names(x), k], x)), error = function(e) NULL);
        if(is.null(ct) || is.na(ct$estimate)) next;
        rows[[length(rows) + 1]] <- data.frame(factor = k, layer = ly$name, what = what, r2 = unname(ct$estimate)^2,
                                               p = ct$p.value, stringsAsFactors = FALSE);
      }
    }
  }
  if(length(rows) == 0) return(data.frame(factor = integer(), layer = character(), what = character(), r2 = numeric(), p = numeric(), fdr = numeric()));
  q <- do.call(rbind, rows);
  q$fdr <- stats::p.adjust(q$p, "BH");
  q;
}

.fa.feats <- function(ly, idx, k){
  lapply(idx, function(i) list(id = ly$ids[i], label = ly$labels[i], loading = signif(ly$L[i, k], 3)));
}

# "shared" when the second-strongest layer explains at least half as much as the strongest. A layer under its noise
# floor (floor: per layer, NA = none) does not count; under it in every layer, the factor is "weak" with noise = TRUE.
.fa.spread <- function(v, floor = NULL){
  if(length(v) < 2 || max(v) <= 0) return(list(kind = "single", layers = names(v)[which.max(v)]));
  top <- names(v)[which.max(v)];
  if(length(floor)) v[!is.na(floor) & v < floor] <- 0;
  if(max(v) <= 0) return(list(kind = "weak", layers = top, noise = TRUE));
  if(max(v) < 0.05) return(list(kind = "weak", layers = names(v)[which.max(v)]));   # "shared" would oversell a near-empty factor
  o <- order(-v);
  act <- names(v)[v >= 0.5 * max(v)];
  list(kind = if(length(act) >= 2) "shared" else "specific", layers = if(length(act) >= 2) act else names(v)[o[1]]);
}

# Pathway test for factor k in every layer: PCGSE's sample-permutation test (Frost et al. 2015). Feature
# statistic = Fisher z of the feature's correlation with the factor score; set statistic = the set's mean z
# minus the rest's; null = the same with the score shuffled across samples (B times), which keeps the
# correlation between features, so co-regulated genes are not counted as independent evidence (a gene-
# permutation test such as fgsea is, and on random scores it reported pathways in every run; MOFA2's
# correlation-adjusted t-test reproduced exactly but found none on real factors: its correlation includes
# the factor's own signal). A set must also stand out against random sets of the same size (Efron & Tibshirani 2007's
# permutation and randomization nulls; p is the larger of the two): on a broad factor nearly every set beats shuffled
# scores (COVID MOFA factor 1: 621 of 670 GO BP sets). The random-set spread allows camera's preset correlation of 0.01
# between a set's members (Wu & Smyth 2012; limma's default): an estimated correlation, E&T's restandardization and GSEA
# with shuffled samples all called no GO BP set on the COVID F1 and GBM F1 composition axes, whose marker genes co-vary
# along them; with 0.01, 18 and 178 sets and the known cell types at both ends. One-sided p per end: high end = set
# above the rest, low end = below. Sets of
# 15-500 measured features (5-500 for metabolite and miRNA sets); one library at a time (picked on the page), BH over
# its sets, layers and ends of the factor. With only non-negative weights (NMF) only the high end is reported. Libraries from the
# feature ids: see .fa.set.libs.
# Library "Cell types" (gene layers of >= 300 genes): the Human Protein Atlas single cell type groups (Karlsson et al.
# 2021; make_cell_type_sets.R), each the genes enriched in it (cell type or group enriched, >= 4-fold over the others:
# "enhanced" genes, shared with immune cells, made "Enterocytes" a blood factor), with proliferation genes in a group of
# their own (else dividing tumour cells read as megakaryocytes); kept at FDR < 0.05 and an effect of at least 0.1 (huge
# layers make tiny shifts significant). A short panel is not tested: its genes are its own selection (BRCA's 183 read as
# "bone marrow"). In bulk data, marker genes moving together mostly mean the cell type's share changes (Farahbod 2020).
.fa.enrich.factor <- function(layers, k, org, scores, lib, maxSize = 500, nShow = 5, B = 1000, nRows = 15, minGenes = 300, done = list(), test = "perm"){
  force(scores);   # before set.seed below
  lib <- rep_len(lib, length(layers));   # one for all layers (clusters, lasso) or one per layer (factor summary; "" = none)
  runs <- lapply(seq_along(layers), function(i){
    if(i <= length(done) && !is.null(done[[i]])) return(done[[i]]);   # this layer's test from before (factor summary's cache)
    ly <- layers[[i]]; lib <- lib[i];
    if(!nzchar(lib)) return(NULL);
    cellLib <- lib %in% c("Cell types", "TF regulons");   # gene-only libraries of marker or target genes
    sl <- .fa.set.libs(ly$ids, org);
    if(cellLib && !identical(sl$kind, "gene") || !cellLib && is.null(sl$libs[[lib]])) return(list(na = TRUE));   # not for this kind of feature
    ok <- !is.na(sl$key) & !duplicated(sl$key);
    if(cellLib && sum(ok) < minGenes) return(list(nFeat = sum(ok), short = TRUE));
    X <- ly$X[ok, , drop = FALSE]; rownames(X) <- sl$key[ok];
    posOnly <- !is.null(ly$L) && all(ly$L[ok, k] >= 0, na.rm = TRUE);
    sets <- if(identical(lib, "Cell types")) .fa.cell.sets(org) else if(identical(lib, "TF regulons")) .fa.tf.sets(org) else sl$libs[[lib]];
    names(sets) <- paste0(lib, "\t", names(sets));
    set.seed(k);
    mn <- if(cellLib) 10 else sl$minSize; mx <- if(cellLib) Inf else maxSize;
    lab <- stats::setNames(ly$labels[ok], sl$key[ok]); orig <- stats::setNames(ly$ids[ok], sl$key[ok]);   # set keys back to the layer's own feature ids
    r <- tryCatch(switch(test,
      ora = .fa.ora.sets(stats::setNames(if(!is.null(ly$mod)) as.numeric(ly$mod[ok] %in% k) else ly$list[ok], sl$key[ok]), sets, mn, mx, nShow, lab, orig),
      gsea = .fa.gsea.sets(stats::setNames(if(!is.null(ly$rank)) ly$rank[ok] else atanh(0.999999 * suppressWarnings(stats::cor(t(X), scores[colnames(X), k]))[, 1]), sl$key[ok]),
                           sets, mn, mx, nShow, lab, orig),   # a factor or module: each feature's r with its score (WGCNA: its membership)
      .fa.perm.sets(X, scores[colnames(X), k], sets, minSize = mn, maxSize = mx, B = B, nShow = nShow, lab = lab, orig = orig)),
                  error = function(e){ print(paste("[factor atlas gene sets]", conditionMessage(e))); NULL });
    if(!is.null(r) && !is.null(r$res) && posOnly && test == "perm") r$res <- r$res[r$res$side == "pos", , drop = FALSE];
    list(nFeat = if(is.null(r)) nrow(X) else r$nFeat, posOnly = posOnly, res = if(is.null(r) || is.null(r$res) || nrow(r$res) == 0) NULL else r$res);   # ORA: a layer with no list member tests nothing
  });
  # BH over all tests of this factor
  fdr <- stats::p.adjust(unlist(lapply(runs, function(x) x$res$p)), "BH");
  at <- 0;
  out <- lapply(seq_along(runs), function(i){
    x <- runs[[i]]; lib <- lib[i]; cellLib <- lib %in% c("Cell types", "TF regulons");
    if(is.null(x)) return(NULL);
    if(isTRUE(x$na) || isTRUE(x$short)) return(c(x, list(lib = lib)));
    out <- list(lib = lib, libs = I(lib), nFeat = x$nFeat, posOnly = x$posOnly, B = B, pos = list(), neg = list(), nSig = list(pos = 0, neg = 0));
    if(is.null(x$res)) return(out);
    d <- x$res;
    d$fdr <- fdr[at + seq_len(nrow(d))]; at <<- at + nrow(d);
    d$pass <- d$fdr < 0.05 & (!cellLib | abs(d$d) >= 0.1);
    for(sd in c("pos", "neg")){
      e <- d[d$side == sd & (if(sd == "pos" || test == "ora") d$d > 0 else d$d < 0), , drop = FALSE];   # sets leaning this way (ORA: each end has its own list, d its fold enrichment)
      # the sets that pass first, by effect (by p, broad sets with small shifts led: "Neuronal cells" before "Pancreatic
      # islet cells" on islet factor 2; Reimand et al. 2019), then the rest by p
      e <- e[order(!e$pass, ifelse(e$pass, -abs(e$d), e$p)), , drop = FALSE];
      out$nSig[[sd]] <- sum(e$pass);
      out[[sd]] <- lapply(seq_len(min(nRows, nrow(e))), function(j)   # the page shows 5, the rest on request
        list(term = e$term[j], lib = e$lib[j], size = e$size[j], d = round(e$d[j], 3),
             p = signif(e$p[j], 3), fdr = signif(e$fdr[j], 3), pass = e$pass[j], le = e$le[j], nLe = e$nLe[j],
             ids = I(if(nzchar(e$leIds[j])) strsplit(e$leIds[j], "\t", fixed = TRUE)[[1]] else character())));   # the heatmap shows these
      if(lib %in% names(.fa.class.files)){   # the map's regions: the passing sets by shared class of the library
        ok <- which(vapply(out[[sd]], function(x) isTRUE(x$pass), TRUE));
        g <- .fa.set.groups(vapply(out[[sd]][ok], `[[`, "", "term"), lib);
        for(j in which(lengths(g) > 0)) out[[sd]][[ok[j]]]$cat <- I(g[[j]]);   # outermost first
      }
    }
    out;
  });
  attr(out, "runs") <- runs;   # the raw tests, per layer, for the factor summary's cache
  out;
}
# The libraries each layer can be tested with (perLayer), in the page's order, and its default: KEGG, else GO BP, else
# the first; libs and default: the same over all layers, for the pages with one library for all (clusters, lasso).
# The layers' tests of a set combined (the explorer's Layers: All layers; the multiGSEA page's own combination, gsea_utils.R
# .mgsea.z / .mgsea.combine): each layer's test of a set (the same name, in any case) as a z, summed by Stouffer and divided by
# its sd when the layers' z are correlated; BH over the sets. GSEA: z signed by its NES, two-sided p. sided (ORA, the sample
# shuffles: a p per end): each end's one-sided p combined on its own. Per set: its combined z (d), p, FDR and end, and each
# layer's p, NES or effect and leading features (ids: up to 25 per layer). runs: .fa.enrich.factor's raw tests; top: the sets
# kept, at least those passing
.sets.combined <- function(runs, layers, sided = FALSE, top = Inf){
  rows <- do.call(rbind, lapply(seq_along(runs), function(i){ d <- runs[[i]]$res; if(is.null(d) || !nrow(d)) return(NULL); cbind(d, li = i, stringsAsFactors = FALSE) }));
  if(is.null(rows) || !nrow(rows)) return(list());
  if(!exists(".mgsea.combine", mode = "function")) source("../../rscripts/OmicsAnalystR/R/gsea_utils.R");
  rows$key <- paste(tolower(trimws(rows$term)), if(sided) rows$side else "", sep = "\t"); keys <- unique(rows$key);
  pmat <- nmat <- matrix(NA_real_, length(keys), length(runs));
  pmat[cbind(match(rows$key, keys), rows$li)] <- rows$p; nmat[cbind(match(rows$key, keys), rows$li)] <- rows$d;
  use <- colSums(!is.na(pmat)) > 0;
  Z <- .mgsea.combine(.mgsea.z(pmat[, use, drop = FALSE], if(sided) NULL else nmat[, use, drop = FALSE]));
  P <- if(sided) stats::pnorm(-Z) else 2 * stats::pnorm(-abs(Z)); Q <- stats::p.adjust(P, "BH");
  g <- split(rows, factor(rows$key, levels = keys));
  ord <- order(P); ord <- ord[seq_len(min(length(ord), max(sum(Q < 0.05), top)))];
  lapply(ord, function(j){ x <- g[[j]];
    list(term = x$term[1], lib = x$lib[1], d = round(Z[j], 3), p = signif(P[j], 3), fdr = signif(Q[j], 3), pass = Q[j] < 0.05,
         dir = if(sided) x$side[1] else if(Z[j] > 0) "pos" else "neg", size = sum(x$size), nLe = sum(x$nLe),
         layers = lapply(seq_len(nrow(x)), function(r) list(fileName = layers[[x$li[r]]]$fileName, p = signif(x$p[r], 3), nes = x$d[r], size = x$size[r], nLe = x$nLe[r],
                                                            ids = I(if(nzchar(x$leIds[r])) strsplit(x$leIds[r], "\t", fixed = TRUE)[[1]] else character())))) });
}
# a library per layer from the explorer ("|"-separated in layer order, "" its default, trailing ones kept), or one for every layer
.fa.lib.split <- function(lib, n){ s <- strsplit(paste0(lib, "|."), "|", fixed = TRUE)[[1]]; rep_len(s[-length(s)], n) }
.fa.libs.avail <- function(layers, org, minGenes = 300){
  ord <- unique(c("Cell types", "TF regulons", "KEGG", "Reactome", "WikiPathways", "GO BP", "GO CC", "GO MF", "Microbial GEM", names(.fa.lipid.libs(NULL)), names(.fa.msea.lib()),
           "miRNA function", "miRNA disease", "miRNA family", names(.fa.taxon.lib()$genus)));   # Microbial GEM: a metabolite or a taxon library
  pick <- function(libs, def = NULL) list(libs = libs, default = if(isTRUE(def %in% libs)) def else c(intersect(c("KEGG", "GO BP"), libs), libs, "")[1]);
  sls <- lapply(layers, function(ly) .fa.set.libs(ly$ids, org));
  microbes <- any(vapply(sls, function(sl) identical(sl$kind, "taxon"), TRUE));
  per <- lapply(sls, function(sl){
    geneOk <- identical(sl$kind, "gene") && sum(!is.na(sl$key)) >= minGenes;
    have <- c(if(geneOk && !is.null(.fa.cell.sets(org))) "Cell types", if(geneOk && !is.null(.fa.tf.sets(org))) "TF regulons", names(sl$libs));
    # the microbial GEM's metabolite sets (microbial pathways) only when the study has microbes too
    if(identical(sl$kind, "met") && !microbes) have <- setdiff(have, "Microbial GEM");
    c(pick(ord[ord %in% have], sl$default), list(kind = if(is.null(sl$kind)) "" else sl$kind));   # kind: gene, met, mir, taxon (the explorer's menu per kind)
  });
  top <- ord[ord %in% unlist(lapply(per, `[[`, "libs"))];   # one library for all: KEGG or GO BP when a layer has them, else a layer's own default (taxa: not Microbial GEM)
  c(pick(top, if(!any(c("KEGG", "GO BP") %in% top)) Filter(nzchar, vapply(per, `[[`, "", "default"))[1]), list(perLayer = per));
}
# Positions of the first n sets that say something new: a set whose leading features are mostly (>= 70% of the smaller
# list, 3 or more) those of one kept before repeats it (GO: "immune system process", "immune response", "defense
# response"). ids: list of leading feature ids per set, best first. The factor page's lists fold them in the same way (JS).
.fa.distinct <- function(ids, n){
  keep <- integer();
  for(j in seq_along(ids)){
    if(length(keep) == n) break;
    if(!any(vapply(keep, function(i){ k <- min(length(ids[[j]]), length(ids[[i]])); k >= 3 && length(intersect(ids[[j]], ids[[i]])) >= 0.7 * k }, TRUE)))
      keep <- c(keep, j);
  }
  keep;
}

# TF regulons: CollecTRI (Mueller-Dott et al. 2023), tf2gene's <org>_collectri (kg_<org>.sqlite), as signed sets (target Entrez id ->
# +1 activated, -1 repressed) for the weighted set statistic; the regulator activity page reads the same table
.fa.tf.sets <- function(org){
  if(is.na(org)) return(NULL);
  ck <- paste("tf", org);
  if(is.null(.fa.lib.cache[[ck]])){
    d <- tryCatch({   # tf2gene's <org>_collectri, in the knowledge graph (util_kg.R)
      r <- if("collectri" %in% .kgdb.sources(org)$source) .kgdb.edges(org, "collectri");
      if(!is.null(r)) data.frame(tfname = r$sname, entrez = r$did, mor = r$sign, stringsAsFactors = FALSE);
    }, error = function(e) NULL);
    if(is.null(d) || !nrow(d)) return(NULL);
    d <- d[!is.na(d$entrez) & !duplicated(d[, c("tfname", "entrez")]), ];
    .fa.lib.cache[[ck]] <- lapply(split(d, d$tfname), function(x) stats::setNames(sign(as.numeric(x$mor)), as.character(x$entrez)));
  }
  .fa.lib.cache[[ck]];
}
.fa.cell.sets <- function(org){
  f <- if(is.na(org)) "" else .oa.lib.file(paste0(org, "/cell_type_groups.rds"));
  if(!nzchar(f) || !file.exists(f)) return(NULL);
  if(is.null(.fa.lib.cache[[f]])) .fa.lib.cache[[f]] <- readRDS(f)$sets;
  .fa.lib.cache[[f]];
}
# Sample-permutation set test on correlations with a score s. X: features x samples (missing values count
# as the feature's mean), sets: named list of feature ids. Returns per set and end: d = mean correlation of
# the set minus the rest's, one-sided p = the larger of the permutation p ((hits + 1) / (B + 1); a normal tail
# when no permutation reaches the set) and the
# random-set p (normal approximation on the Fisher z of the observed correlations, camera's preset correlation 0.01), and the set's top
# features at that end. Permutations run in chunks, so memory stays at features x chunk.
.fa.perm.sets <- function(X, s, sets, minSize = 15, maxSize = 500, B = 1000, nShow = 5, lab = NULL, chunk = 250, orig = NULL, nIds = 25){
  X <- as.matrix(X); storage.mode(X) <- "double";
  ok <- is.finite(s); X <- X[, ok, drop = FALSE]; s <- s[ok];
  n <- ncol(X);
  X <- X - rowMeans(X, na.rm = TRUE); X[is.na(X)] <- 0;
  nr <- sqrt(rowSums(X^2));
  X <- X[nr > 0, , drop = FALSE]; Xs <- X / nr[nr > 0];         # unit rows: Xs %*% unit score = correlation
  feats <- rownames(Xs); p <- length(feats);
  # a signed set (regulon) is a named vector of weights, +1 for an activated target and -1 for a repressed one: its
  # statistic is the weighted mean, so a TF scores high where its activated targets rise and its repressed ones fall
  signed <- is.numeric(sets[[1]]) && !is.null(names(sets[[1]]));
  idx <- lapply(sets, function(x) which(feats %in% (if(signed) names(x) else x)));
  m <- lengths(idx);
  keep <- m >= minSize & m <= maxSize & m <= p - 2;
  idx <- idx[keep];
  w <- if(signed) Map(function(x, ii) unname(x[feats[ii]]), sets[keep], idx) else lapply(idx, function(ii) rep(1, length(ii)));
  empty <- data.frame(lib = character(), term = character(), size = integer(), side = character(), d = numeric(),
                      p = numeric(), le = character(), nLe = integer(), leIds = character(), stringsAsFactors = FALSE);
  if(length(idx) == 0 || n < 4) return(list(nFeat = p, res = empty));
  m <- lengths(idx);
  M <- Matrix::sparseMatrix(i = rep(seq_along(idx), m), j = unlist(idx), x = unlist(w), dims = c(length(idx), p));
  Ma <- abs(M); a <- vapply(w, sum, 0) / m;   # unsigned: Ma = M and a = 1, the plain set mean minus the rest's
  sc <- s - mean(s); sc <- sc / sqrt(sum(sc^2));
  fz <- function(R) atanh(R * 0.999999);   # |R| <= 1 for unit rows, so this keeps z finite (cheaper than clipping)
  stat <- function(Zm){ s1 <- as.matrix(M %*% Zm); s1 / m - a * sweep(-as.matrix(Ma %*% Zm), 2, colSums(Zm), "+") / (p - m) };
  r0 <- as.vector(Xs %*% sc); obs <- as.vector(stat(matrix(fz(r0), ncol = 1)));
  hiHits <- loHits <- S1 <- S2 <- numeric(length(idx)); done <- 0;
  while(done < B){
    b <- min(chunk, B - done);
    P <- vapply(seq_len(b), function(i) sc[sample.int(n)], numeric(n));
    S <- stat(fz(Xs %*% P));
    hiHits <- hiHits + rowSums(S >= obs); loHits <- loHits + rowSums(S <= obs);
    S1 <- S1 + rowSums(S); S2 <- S2 + rowSums(S^2);
    done <- done + b;
  }
  # a set no permutation reached gets its permutation p from a normal fitted to its B permuted statistics (capped at
  # 1 / (B + 1)), so p is not floored there: with the random-set null few sets share that floor, and BH would lift
  # them above 0.05 however strong they are. shortcut: normal tail instead of 9 x B more permutations (10x the time
  # on broad factors); revisit if a library's permuted statistics are far from normal
  mu <- S1 / B; sdv <- sqrt(pmax(S2 / B - mu^2, 1e-12));
  permHi <- ifelse(hiHits > 0, (hiHits + 1) / (B + 1), pmin(1 / (B + 1), stats::pnorm((obs - mu) / sdv, lower.tail = FALSE)));
  permLo <- ifelse(loHits > 0, (loHits + 1) / (B + 1), pmin(1 / (B + 1), stats::pnorm((obs - mu) / sdv)));
  se <- stats::sd(fz(r0)) * sqrt((1 + 0.01 * (m - 1)) / m + 1 / (p - m));   # spread over random sets of size m, members correlated 0.01
  hiP <- pmax(permHi, stats::pnorm(obs / se, lower.tail = FALSE));
  loP <- pmax(permLo, stats::pnorm(obs / se));
  d <- as.vector(M %*% r0) / m - a * (sum(r0) - as.vector(Ma %*% r0)) / (p - m);
  if(is.null(lab)) lab <- stats::setNames(feats, feats);
  if(is.null(orig)) orig <- stats::setNames(feats, feats);
  out <- lapply(c("pos", "neg"), function(sd){
    sg <- if(sd == "pos") 1 else -1;
    top <- Map(function(ii, wi){ v <- sg * wi * r0[ii]; ii[v > 0][order(-v[v > 0])] }, idx, w);   # the features that carry this end
    data.frame(lib = sub("\t.*", "", names(idx)), term = sub("^[^\t]*\t", "", names(idx)), size = m, side = sd,
               d = d, p = if(sd == "pos") hiP else loP,
               le = vapply(top, function(ii) paste(head(lab[feats[ii]], nShow), collapse = ", "), ""),
               nLe = lengths(top), leIds = vapply(top, function(ii) paste(head(orig[feats[ii]], nIds), collapse = "\t"), ""),
               stringsAsFactors = FALSE, row.names = NULL);
  });
  list(nFeat = p, res = do.call(rbind, out));
}

# Over-representation (ORA, hypergeometric) of a feature list in each set, against the layer's features in the library: v,
# by library key, +1 in the list's high end (up, a module's member), -1 in its low end (down), 0 neither; an end with no
# feature is not tested. d: the fold over the expected share; the leading features: the list's members in the set.
.fa.ora.sets <- function(v, sets, minSize = 15, maxSize = 500, nShow = 5, lab = NULL, orig = NULL, nIds = 25){
  v <- v[!is.na(v) & !duplicated(names(v))]; feats <- names(v); p <- length(feats);
  memb <- function(x) if(is.numeric(x) && !is.null(names(x))) names(x) else x;   # a signed set (regulon): its targets
  idx <- lapply(sets, function(x) which(feats %in% memb(x))); m <- lengths(idx);
  keep <- m >= minSize & m <= maxSize; idx <- idx[keep]; m <- m[keep];
  if(is.null(lab)) lab <- stats::setNames(feats, feats);
  if(is.null(orig)) orig <- stats::setNames(feats, feats);
  out <- lapply(c("pos", "neg"), function(sd){
    inL <- if(sd == "pos") v > 0 else v < 0; n <- sum(inL);
    if(!length(idx) || n == 0) return(NULL);
    hit <- lapply(idx, function(ii) ii[inL[ii]]); k <- lengths(hit);
    data.frame(lib = sub("\t.*", "", names(idx)), term = sub("^[^\t]*\t", "", names(idx)), size = m, side = sd,
               d = round((k / n) / (m / p), 3), p = stats::phyper(k - 1, m, p - m, n, lower.tail = FALSE),
               le = vapply(hit, function(ii) paste(head(lab[feats[ii]], nShow), collapse = ", "), ""),
               nLe = k, leIds = vapply(hit, function(ii) paste(head(orig[feats[ii]], nIds), collapse = "\t"), ""),
               stringsAsFactors = FALSE, row.names = NULL);
  });
  list(nFeat = p, res = do.call(rbind, out));
}

# Preranked GSEA (fgsea, as the multiGSEA page: a fixed seed, its p for the end its NES points to): r, by library key, the
# ranking (high = the high end). One row per set, at its own end; d: the NES; the leading features: fgsea's leading edge.
.fa.gsea.sets <- function(r, sets, minSize = 15, maxSize = 500, nShow = 5, lab = NULL, orig = NULL, nIds = 25){
  r <- r[is.finite(r) & !duplicated(names(r))]; feats <- names(r);
  memb <- function(x) if(is.numeric(x) && !is.null(names(x))) names(x) else x;
  ss <- lapply(sets, function(x) intersect(memb(x), feats)); ss <- ss[lengths(ss) >= minSize & lengths(ss) <= maxSize];
  if(is.null(lab)) lab <- stats::setNames(feats, feats);
  if(is.null(orig)) orig <- stats::setNames(feats, feats);
  if(!length(ss) || length(feats) < 10) return(list(nFeat = length(feats), res = NULL));
  fg <- withr::with_seed(1, suppressWarnings(fgsea::fgsea(pathways = ss, stats = r, minSize = minSize, maxSize = maxSize)));
  fg <- fg[is.finite(fg$NES) & is.finite(fg$pval), ];
  if(!nrow(fg)) return(list(nFeat = length(feats), res = NULL));
  le <- lapply(fg$leadingEdge, as.character);
  list(nFeat = length(feats), res = data.frame(lib = sub("\t.*", "", fg$pathway), term = sub("^[^\t]*\t", "", fg$pathway), size = fg$size,
       side = ifelse(fg$NES > 0, "pos", "neg"), d = round(fg$NES, 3), p = fg$pval,
       le = vapply(le, function(x) paste(head(lab[x], nShow), collapse = ", "), ""), nLe = lengths(le),
       leIds = vapply(le, function(x) paste(head(orig[x], nIds), collapse = "\t"), ""), stringsAsFactors = FALSE, row.names = NULL));
}

if(!exists(".fa.lib.cache")) .fa.lib.cache <- new.env();   # kept: the app sources this file again before each call
# Pathway libraries for a layer, and each feature's id in them (NA when it has none). Genes (Entrez) -> KEGG,
# Reactome, WikiPathways, GO BP, CC and MF. Metabolites (KEGG compound id, else HMDB id: .fa.met.keys) -> KEGG, Reactome and WikiPathways
# metabolite sets, MetaboAnalyst's metabolite set libraries (.fa.msea.lib), and, for a layer of 10 or more lipids read
# from their names, lipid classes, chain lengths and double bonds (.fa.lipid.libs; a lipid without a compound id is
# keyed by its own id; lipid classes are the default when most features are lipids). miRNAs (miRBase accession or name, mapped to the precursor
# names the libraries use) -> miRNA function, disease and family sets (TAM-style, human only). Taxa (genus, species
# or strain names, or lineages ending in one) -> MicrobiomeAnalyst's taxon sets (.fa.taxon.libs; any organism).
# Metabolite, miRNA and taxon sets are small, so they are tested from 5 measured features (genes from 15).
# kind ("met", "mir"): a list known to be of that kind (the stacked knowledge map's), keyed so whatever its size.
.fa.set.libs <- function(ids, org, kind = NULL){
  ids <- as.character(ids);
  none <- list(libs = list(), key = rep(NA_character_, length(ids)), minSize = 15);
  if(length(ids) == 0) return(none);
  if(!is.na(org) && mean(grepl("^[0-9]+$", ids)) > 0.5){
    kind <- "gene"; key <- ifelse(grepl("^[0-9]+$", ids), ids, NA_character_);
  } else {
    mk <- .fa.met.keys(ids); lip <- .fa.lipid.info(ids, mk);
    # a lipid without a compound id, or on one it shares with others (species on their class: every PC on C00157), is its own key
    keys <- list(met = ifelse(!is.na(lip$name) & (is.na(mk) | mk %in% mk[duplicated(mk)]), ids, mk), taxon = .fa.taxon.keys(ids));
    if(!is.na(org)) keys <- append(keys, list(mir = .fa.mir.keys(ids, org)), after = 1);   # a tie goes to the first
    n <- vapply(keys, function(k) sum(!is.na(k)), 0);
    if(is.null(kind)){
      if(max(n) < 10 || max(n) < 0.1 * length(ids)) return(none);
      kind <- names(keys)[which.max(n)];
    } else if(!isTRUE(n[kind] > 0)) return(none);
    key <- keys[[kind]];
    if(kind == "taxon") return(.fa.taxon.libs(key));
  }
  want <- switch(kind, gene = c(KEGG = "kegg", Reactome = "reactome", WikiPathways = "wikipathways", "GO BP" = "go_bp", "GO CC" = "go_cc", "GO MF" = "go_mf"),   # WikiPathways: the 3D overview draws its diagrams
                 met = c(KEGG = "keggm", Reactome = "reactomem", WikiPathways = "wikipathwaysm"),
                 mir = c("miRNA function" = "mirfunction", "miRNA disease" = "mirdisease", "miRNA family" = "mirfamily"));
  libs <- list(); def <- NULL;
  for(ln in names(want)){ s <- .fa.read.lib(org, want[[ln]]); if(length(s)) libs[[ln]] <- s }
  if(kind == "met"){
    s <- .fa.read.lib("microbiome", "microgem"); if(length(s)) libs[["Microbial GEM"]] <- s;   # MicrobiomeNet's subsystem maps (tools/build_microgem_maps.R), any organism
    libs <- c(libs, .fa.msea.lib());
    if(sum(!is.na(lip$name)) >= 10){
      libs <- c(libs, .fa.lipid.libs(lip, key));
      if(mean(!is.na(lip$name)) > 0.5) def <- "Lipid classes";
    }
  }
  if(kind == "mir" && length(libs)){   # library names: hsa-mir-92a, hsa-let-7a; drop a copy suffix (-1, -2) the library lacks
    voc <- unique(unlist(libs, use.names = FALSE));
    alt <- sub("-[0-9]+$", "", key);
    key <- ifelse(!is.na(key) & !(key %in% voc) & alt %in% voc, alt, key);
  }
  list(libs = libs, key = key, minSize = if(kind == "gene") 15 else 5, kind = kind, default = def);
}

# The hierarchy each library's sets are grouped by on the Voronoi maps: GO slim terms of the generic and AGR subsets
# (tools/build_go_bp_slim.R), KEGG BRITE br08901 classes and Reactome's top two levels (tools/build_pathway_classes.R)
.fa.class.files <- c("GO BP" = "go_bp_slim.csv", KEGG = "kegg_classes.csv", Reactome = "reactome_classes.csv");
# Sets shown together (one end and layer; a pathway page's map) grouped by that hierarchy: each set goes under the most
# specific class it shares with another set, and such a region inside the most specific other region above it (cell
# cycle > mitotic cell cycle; Metabolism > Lipid metabolism); a region left with one set or region inside is dropped.
# Per set: its regions, outermost first (none: character(0))
.fa.set.groups <- function(terms, lib = "GO BP"){
  ck <- paste("classes", lib);
  if(is.null(.fa.lib.cache[[ck]])) .fa.lib.cache[[ck]] <- tryCatch(utils::read.csv(.oa.lib.file(.fa.class.files[[lib]]), comment.char = "#", stringsAsFactors = FALSE),
                                                                    error = function(e) data.frame(term = character(), category = character(), size = integer()));
  S <- .fa.lib.cache[[ck]]; S <- S[order(S$size, S$category), , drop = FALSE];
  s <- S[S$term %in% terms, , drop = FALSE];
  s <- s[s$category %in% names(which(table(s$category) >= 2)), , drop = FALSE];   # classes above two or more of the sets
  own <- s$category[match(terms, s$term)];
  regs <- unique(stats::na.omit(own));
  a <- S[S$term %in% regs & S$category %in% regs & S$term != S$category, , drop = FALSE];
  up <- stats::setNames(a$category[match(regs, a$term)], regs);   # the most specific region above each
  repeat {
    kids <- table(factor(c(own, up), levels = regs));
    lone <- names(kids)[kids < 2];
    if(!length(lone)) break;
    r <- lone[1];
    own[own %in% r] <- up[r]; up[up %in% r] <- up[r];
    regs <- setdiff(regs, r); up <- up[regs];
  }
  repeat {   # then the most specific class above two or more outermost regions (Metabolism over carbohydrate and lipid metabolism)
    b <- S[S$term %in% regs[is.na(up[regs])] & S$term != S$category & !S$category %in% regs, , drop = FALSE];
    b <- b[b$category %in% names(which(table(b$category) >= 2)), , drop = FALSE];
    if(!nrow(b)) break;
    cg <- b$category[1]; up[b$term[b$category == cg]] <- cg; regs <- c(regs, cg); up[cg] <- NA;
  }
  lapply(own, function(r){ p <- character(); while(!is.na(r)){ p <- c(r, p); r <- up[[r]] }; p });
}

.fa.read.lib <- function(org, nm){
  ck <- paste(org, nm);
  if(is.null(.fa.lib.cache[[ck]])){
    f <- .oa.lib.file(paste0(org, "/", nm, ".rds"));
    if(!file.exists(f)) return(list());
    x <- readRDS(f);
    sets <- if(!is.null(x$sets)) { s <- x$sets; if(!is.null(x$term) && length(x$term) == length(s)) names(s) <- x$term; s } else x;
    sets <- sets[lengths(sets) > 0 & !is.na(names(sets))];
    .fa.lib.cache[[ck]] <- lapply(sets, as.character);
  }
  .fa.lib.cache[[ck]];
}

# Taxon set libraries of MicrobiomeAnalyst (microbiome/taxon_sets.rds, tools/build_taxon_sets.R: BugSigDB, GMrepo, ...
# signatures by host trait, diet, drug, environment, metabolite) at genus, species and strain level, and the mixed-level
# originals; members under current NCBI names; first the microbial GEM's maps, each the genera and species whose models mostly carry it
.fa.taxon.levels <- c("genus", "species", "strain");
.fa.taxon.lib <- function(){
  if(is.null(.fa.lib.cache$taxa)){
    f <- .oa.lib.file("microbiome/taxon_sets.rds");
    L <- if(file.exists(f)) readRDS(f) else list();
    g <- tryCatch(readRDS(.oa.lib.file("microbiome/microgem_taxa.rds")), error = function(e) NULL);   # the microbial GEM's maps by the taxa whose models carry them (tools/build_microgem_maps.R)
    if(length(L) && length(g)){
      s <- union(names(g$genus), names(g$species));
      L$genus <- c(list("Microbial GEM" = g$genus), L$genus); L$species <- c(list("Microbial GEM" = g$species), L$species);
      L$mixed <- c(list("Microbial GEM" = stats::setNames(lapply(s, function(x) union(g$genus[[x]], g$species[[x]])), s)), L$mixed);
    }
    if(length(L)) L$voc <- lapply(L[c(.fa.taxon.levels, "mixed")], function(x) unique(unlist(x, use.names = FALSE)));
    .fa.lib.cache$taxa <- L;
  }
  .fa.lib.cache$taxa;
}
# the 2D scatter's Enrichment menu values (MicrobiomeAnalyst's library keys) -> library names
.fa.taxon.dbs <- c(tsea_host_int = "Host-intrinsic taxon sets", tsea_host_ext = "Host-extrinsic taxon sets", tsea_host_diet = "Host-diet taxon sets",
                   tsea_host_drug = "Host-medication taxon sets", tsea_gene = "Host genetics taxon sets", tsea_env = "Environmental taxon sets",
                   tsea_mic_met = "Microbiome-metabolite taxon sets", tsea_mic_int = "Microbiome-intrinsic taxon sets", tsea_food_matrix = "Food matrix taxon sets",
                   tsea_microgem = "Microbial GEM");
# Rank of a taxon name, read from the name as MicrobiomeAnalyst does (.tsea.taxon.rank): one word a genus, two a species,
# more a strain; a placeholder species (Eubacterium sp. CAG 180, Firmicutes bacterium CAG:110) a species; a SILVA genus
# label (Clostridium sensu stricto 1, Prevotella 9, Lachnospiraceae NK4A136 group, ... UCG-014) a genus; one word ending
# as a family, order, class or phylum "higher". "Candidatus" and square brackets are not words of the name.
.fa.taxon.rank <- function(x){
  y <- trimws(gsub("[\\[\\]]", "", sub("^Candidatus +", "", x, ignore.case = TRUE), perl = TRUE));
  w <- lengths(strsplit(y, " ", fixed = TRUE));
  rk <- ifelse(w <= 1, "genus", ifelse(w == 2, "species", "strain"));
  rk[w >= 3 & grepl("^[^ ]+ (sp\\.?|bacterium|cf\\.?|aff\\.?)( |$)", y)] <- "species";
  rk[w >= 2 & grepl("( group| clade| cluster)$|sensu stricto|incertae sedis| UCG[- ]?[0-9]+$", y, ignore.case = TRUE)] <- "genus";
  rk[w == 2 & grepl("^[^ ]+ ([A-Z]|[0-9])", y)] <- "genus";
  rk[w <= 1 & grepl("(aceae|ales|ineae|ota|etes|bacteria)$", y, ignore.case = TRUE)] <- "higher";
  rk[!nzchar(y)] <- NA_character_;
  rk;
}
# The layer's feature ids that a taxon library can name (NA otherwise), with attributes "taxa" = each feature's name at
# every level (its own at its rank, its species and genus above it, NA below; "mixed" = its own) and "rank" = the layer's
# rank (genus, species or strain when 90% of its named features are, else mixed). A lineage gives its last name (rank
# prefix and "_" removed, a bare epithet joined to its genus, GTDB's suffix dropped: Blautia_A obeum = Blautia obeum),
# taken at its current NCBI name; a SILVA genus label (Clostridium sensu stricto 1, Prevotella 9) is its genus.
.fa.taxon.keys <- function(ids){
  L <- .fa.taxon.lib();
  ids <- as.character(ids);
  if(!length(L)) return(rep(NA_character_, length(ids)));
  x <- vapply(strsplit(ids, ";", fixed = TRUE), function(p){
    p <- sub("^[a-z]__?", "", trimws(p)); p <- p[nzchar(p)]; n <- length(p);
    if(n == 0) "" else if(n > 1 && grepl("^[a-z]", p[n])) paste(p[n - 1], p[n]) else p[n];
  }, "");
  x <- gsub("_[A-Z]{1,2}(?=$|[ _])", "", x, perl = TRUE);
  x <- trimws(gsub("[[:space:]_]+", " ", x));
  x[grepl("^(not assigned|unassigned|unclassified|uncultured|unknown|NA)( |$)", x, ignore.case = TRUE)] <- "";
  can <- function(v){ y <- L$syn[tolower(v)]; v <- ifelse(is.na(y), v, y); v[!nzchar(v)] <- NA_character_; unname(v) };
  own <- can(x); rk <- .fa.taxon.rank(x);
  wd <- strsplit(ifelse(is.na(own), "", own), " ", fixed = TRUE);
  word <- function(k) can(vapply(wd, function(v) if(length(v) >= k) paste(v[seq_len(k)], collapse = " ") else "", ""));
  gen <- ifelse(own %in% L$voc$genus, own, can(sub("( sensu stricto( [0-9]+)?| [0-9]+)$", "", x)));
  nm <- list(genus = ifelse(rk %in% "genus", gen, ifelse(rk %in% c("species", "strain"), word(1), NA)),
             species = ifelse(rk %in% "species", own, ifelse(rk %in% "strain", word(2), NA)),
             strain = ifelse(rk %in% "strain", own, NA), mixed = own);
  hit <- Reduce(`|`, lapply(names(nm), function(l) nm[[l]] %in% L$voc[[l]]));
  r <- rk[!is.na(rk)];
  tb <- table(factor(r, levels = c(.fa.taxon.levels, "higher")));
  rank <- if(!length(r)) "mixed" else if(max(tb) >= 0.9 * length(r)) names(tb)[which.max(tb)] else "mixed";
  structure(ifelse(hit, ids, NA_character_), taxa = nm, rank = rank);
}
# The taxon libraries for a layer (.fa.taxon.keys), each set as the layer's feature ids it names. Level per library, as in
# MicrobiomeAnalyst: the layer's rank, else the next coarser level the library has (a species layer is tested with the
# genus-level microbiome-metabolite sets, each set holding the measured species of its genera); a layer of mixed ranks
# or above genus, the mixed-level libraries. A library with no set of minSize measured taxa is not offered.
.fa.taxon.libs <- function(key, minSize = 5){
  L <- .fa.taxon.lib(); nm <- attr(key, "taxa"); rk <- attr(key, "rank");
  lvs <- if(rk %in% .fa.taxon.levels) rev(.fa.taxon.levels[seq_len(match(rk, .fa.taxon.levels))]) else "mixed";
  libs <- list();
  for(ln in names(L$mixed)){
    lv <- Filter(function(l) !is.null(L[[l]][[ln]]), lvs)[1];
    if(is.null(lv) || is.na(lv)) next;
    at <- nm[[lv]]; at[is.na(key)] <- NA;
    idx <- split(key[!is.na(at)], at[!is.na(at)]);   # feature ids under each name
    sets <- lapply(L[[lv]][[ln]], function(s) unname(unlist(idx[intersect(s, names(idx))], use.names = FALSE)));
    sets <- sets[lengths(sets) > 0];
    if(any(lengths(sets) >= minSize)) libs[[ln]] <- sets;
  }
  # the default: the first taxon set library, not Microbial GEM, whose sets (a subsystem most microbes have) each hold most of
  # a layer's genera (Weight loss: 61 of 99 more than half), so none stands out; it stays offered for its diagrams
  list(libs = libs, key = as.character(key), minSize = minSize, kind = "taxon", rank = rk, default = setdiff(names(libs), "Microbial GEM")[1]);
}

# compound_db as keys (KEGG id, else HMDB id) with HMDB ids, names (lower-case; orig as listed) and (attribute "syn") synonyms
.fa.cmpd <- function(){
  if(is.null(.fa.lib.cache$cmpd)){
    f <- .oa.lib.file("compound_db.rds");
    db <- if(file.exists(f)) readRDS(f) else NULL;
    .fa.lib.cache$cmpd <- if(is.null(db)) data.frame() else {
      h <- .fa.hmdb.norm(db$hmdb_id);
      x <- data.frame(hmdb = h, name = tolower(db$name), orig = db$name, key = NA_character_, stringsAsFactors = FALSE);
      kg <- gsub("[^A-Z0-9]", "", toupper(db$kegg_id)); x$key <- ifelse(grepl("^C[0-9]{5}$", kg), kg, h);   # KEGG compound ids only, as tools/build_msea_sets.R
      sf <- .oa.lib.file("syn_nms.rds");   # synonyms, one list per compound_db row
      sl <- if(file.exists(sf)) readRDS(sf)$syns.list else NULL;
      syn <- if(length(sl) == nrow(x)) stats::setNames(rep(x$key, lengths(sl)), tolower(unlist(sl, use.names = FALSE))) else character();
      x <- x[!is.na(x$key), ];
      attr(x, "syn") <- syn[!is.na(syn) & !duplicated(names(syn))];
      x;
    }
  }
  .fa.lib.cache$cmpd;
}
# Key per metabolite: its KEGG compound id, else its HMDB id (HMDB + 7 digits), as MetaboAnalyst's sets are keyed
# (tools/build_msea_sets.R). A KEGG id is kept; HMDB ids (either length), names and synonyms go through compound_db;
# an HMDB id it lacks is kept as is.
.fa.met.keys <- function(ids){
  key <- ifelse(grepl("^C[0-9]{5}$", ids), ids, NA_character_);
  todo <- is.na(key);
  if(!any(todo)) return(key);
  db <- .fa.cmpd();
  q <- ids[todo];
  if(nrow(db)){
    hit <- match(.fa.hmdb.norm(q), db$hmdb, incomparables = NA);
    hit[is.na(hit)] <- match(tolower(q[is.na(hit)]), db$name);
    k <- db$key[hit];
    syn <- attr(db, "syn");
    if(length(syn)) k[is.na(k)] <- unname(syn[tolower(q[is.na(k)])]);
  } else k <- rep(NA_character_, length(q));
  k[is.na(k)] <- .fa.hmdb.norm(q[is.na(k)]);
  key[todo] <- k;
  key;
}
# MetaboAnalyst's metabolite set libraries (metabolites/msea_sets.rds, tools/build_msea_sets.R), members keyed as
# .fa.met.keys keys the measured metabolites. Only .fa.msea.keep of its 19 are offered (2026-12-03, the pickers had too
# many): RaMP, drug and lipid pathways repeat KEGG/Reactome/SMPDB many times over; the disease, SNP and exposure sets
# are literature associations of ~5 metabolites; super and sub classes are the main classes coarser or finer; the gut
# bacteria + host pathways are KEGG's; predicted, locations and microbial transformations test little (example data)
.fa.msea.keep <- c("SMPDB pathways", "Gut bacteria pathways", "Chemical main classes", "Food groups");
.fa.msea.lib <- function(){
  if(is.null(.fa.lib.cache$msea)){
    f <- .oa.lib.file("metabolites/msea_sets.rds");
    x <- if(file.exists(f)) readRDS(f) else list();
    .fa.lib.cache$msea <- if(is.null(x$libs)) list() else x$libs[intersect(names(x$libs), .fa.msea.keep)];
    .fa.lib.cache$mseaCodes <- x$codes[names(x$codes) %in% .fa.msea.keep];   # library name -> MetaboAnalyst file name
  }
  .fa.lib.cache$msea;
}
# Lipid classes read from a name: shorthand alias -> (class, LIPID MAPS category). Only these are lipids, so a metabolite
# name with numbers ("C3-DC (C4-OH)") is not read as one.
.oa.lipid.classes <- local({
  gp <- c("PC", "PE", "PI", "PS", "PG", "PA", "LPC", "LPE", "LPI", "LPS", "LPG", "LPA", "CL", "BMP")
  gl <- c("TG", "DG", "MG")
  sp <- c("SM", "Cer", "HexCer", "Hex2Cer", "LacCer", "CerP", "SPB", "S1P", "GM3", "GM1", "Gb3", "dhCer")
  st <- c("CE", "ST")
  fa <- c("FA", "CAR", "NAE", "FAHFA")
  cls <- c(stats::setNames(gp, gp), stats::setNames(gl, gl), stats::setNames(sp, sp), stats::setNames(st, st), stats::setNames(fa, fa),
           TAG = "TG", DAG = "DG", MAG = "MG", LysoPC = "LPC", LysoPE = "LPE", LysoPI = "LPI", LysoPS = "LPS", LysoPG = "LPG",
           LysoPA = "LPA", AcCa = "CAR", AC = "CAR", ChE = "CE", SPH = "SPB", Sph = "SPB")
  cat <- c(stats::setNames(rep("Glycerophospholipids", length(gp)), gp), stats::setNames(rep("Glycerolipids", length(gl)), gl),
           stats::setNames(rep("Sphingolipids", length(sp)), sp), stats::setNames(rep("Sterol lipids", length(st)), st),
           stats::setNames(rep("Fatty acyls", length(fa)), fa))
  list(alias = cls, category = cat)
})

# Lipid names -> one row each: name (LIPID MAPS shorthand: "PC O-16:0/18:1", "TG 52:2", "Cer 40:1;O2"; chains joined as
# written, "/" or "_", and by "/" for make.names, whose files list both orders as different lipids), class ("PC", or "PC O-" for an ether lipid), category, carbons, double bonds and
# oxygens over all chains; NA for a name that is not a lipid. Reads the shorthand ("PC 34:1", "PC(16:0/18:1(9Z))",
# "PE(P-18:0/20:4)", "SM d34:1", "Cer(d18:1/24:0)", "LysoPC(16:0/0:0)", "TG 52:2 [M+NH4]+") and the same names after R's
# make.names ("PC.O.16.0.0.18.1.0" = PC O-16:0;0/18:1;0, "Cer.40.1.2" = Cer 40:1;2: carbons, double bonds and oxygens per chain).
.oa.lipid.parse <- function(x){
  x <- as.character(x); n <- length(x)
  out <- data.frame(name = rep(NA_character_, n), class = NA_character_, category = NA_character_, carbons = NA_integer_,
                    dbonds = NA_integer_, ox = NA_integer_, stringsAsFactors = FALSE)
  if(n == 0) return(out)
  al <- .oa.lipid.classes$alias
  for(i in seq_len(n)){
    s <- trimws(x[i]); if(is.na(s) || !nzchar(s)) next
    s <- trimws(sub("\\s*(\\[M[^]]*\\][+-]?|@.*|[_-](pos|neg|posi|nega))$", "", s, ignore.case = TRUE))   # adduct, retention time, mode
    # Biocrates kits (p180, p400): PC aa / ae = diacyl / acyl-alkyl, lysoPC a, SM C<fatty acyl> on d18:1 ((OH): t18:1),
    # C<chain> = acylcarnitine (not the -OH, -DC, -M ones)
    b <- regmatches(s, regexec("^(PC aa|PC ae|lysoPC a|SM|SM \\(OH\\)) C([0-9]+):([0-9]+)$", s))[[1]]
    if(length(b)){
      s <- if(startsWith(b[2], "SM")) sprintf("SM %d:%d;O%d", 18L + as.integer(b[3]), 1L + as.integer(b[4]), if(b[2] == "SM") 2L else 3L) else
        paste0(c("PC aa" = "PC ", "PC ae" = "PC O-", "lysoPC a" = "LPC ")[[b[2]]], b[3], ":", b[4])
    } else if(grepl("^C[0-9]{1,2}(:[0-9]+)?$", s) && s != "C0" && as.integer(sub("^C([0-9]+).*", "\\1", s)) <= 30){   # not a KEGG id (C00583)
      s <- paste0("CAR ", sub("^C", "", s), if(!grepl(":", s)) ":0")
    }
    ch <- NULL; eth <- ""; sep <- "/"
    if(grepl("^[A-Za-z][A-Za-z0-9]*(\\.[OP])?(\\.[0-9]+)+$", s)){   # make.names: class[.O|.P].c.d.o[.c.d.o...]
      t <- strsplit(s, ".", fixed = TRUE)[[1]]; cl <- t[1]; t <- t[-1]
      if(t[1] %in% c("O", "P")){ eth <- paste0(t[1], "-"); t <- t[-1] }
      v <- suppressWarnings(as.integer(t))
      if(length(v) %% 3 == 0 && all(v[c(TRUE, FALSE, FALSE)] >= 2) && all(v[c(FALSE, FALSE, TRUE)] <= 4)){
        ch <- matrix(v, ncol = 3, byrow = TRUE)
      } else if(length(v) %% 2 == 0){
        ch <- cbind(matrix(v, ncol = 2, byrow = TRUE), 0L)
      }
    } else {
      m <- regmatches(s, regexec("^([A-Za-z][A-Za-z0-9]*?)[ (]+(.*?)\\)?$", s))[[1]]
      if(length(m) < 3) next
      cl <- m[2]; body <- gsub("\\([0-9EZRS,]+\\)", "", m[3])   # double bond positions: 18:1(9Z)
      if(grepl("^[OP]-", body)){ eth <- substr(body, 1, 2); body <- substring(body, 3) }
      sph <- regmatches(body, regexec("^([mdt])(?=[0-9])", body, perl = TRUE))[[1]]
      sox <- if(length(sph)) c(m = 1L, d = 2L, t = 3L)[[sph[2]]] else 0L
      if(length(sph)) body <- substring(body, 2)
      if(grepl("_", body) && !grepl("/", body)) sep <- "_"
      parts <- strsplit(body, "[/_]")[[1]]
      cm <- regmatches(parts, regexec("^([0-9]+):([0-9]+)(;O([0-9]*))?$", parts))
      if(!length(parts) || any(lengths(cm) == 0)) next
      ch <- t(vapply(cm, function(z) c(as.integer(z[2]), as.integer(z[3]), if(nzchar(z[4])) (if(nzchar(z[5])) as.integer(z[5]) else 1L) else 0L), integer(3)))
      ch[1, 3] <- ch[1, 3] + sox
    }
    if(is.null(ch) || !(cl %in% names(al))) next
    cl <- al[[cl]]
    ch <- ch[!(ch[, 1] == 0 & ch[, 2] == 0), , drop = FALSE]   # an empty position: LysoPC(16:0/0:0)
    if(!nrow(ch)) next
    one <- function(r) paste0(r[1], ":", r[2], if(r[3] > 0) paste0(";O", if(r[3] > 1) r[3]))
    tot <- colSums(ch)
    out$name[i] <- paste0(cl, " ", eth, paste(apply(ch, 1, one), collapse = sep))
    out$class[i] <- paste0(cl, if(nzchar(eth)) paste0(" ", eth))
    out$category[i] <- .oa.lipid.classes$category[[cl]]
    out$carbons[i] <- tot[1]; out$dbonds[i] <- tot[2]; out$ox[i] <- tot[3]
  }
  out
}

# Each lipid as the KEGG compound of its class (PC 34:1 -> C00157 phosphatidylcholine, "PC O-" -> C05212), the level at
# which KEGG and Recon3 link lipids to enzymes (omicsnet_met.sqlite); acylcarnitines by species, KEGG has no class
# compound for them. NA for other names and classes. Used by the knowledge network's list mapping (OmicsNetR
# PrepareInputList) for lipid species no compound table holds.
.oa.lipid.kegg <- function(x){
  k <- c(PC = "C00157", "PC O-" = "C05212", "PC P-" = "C00958", PE = "C00350", "PE O-" = "C04475", "PE P-" = "C04756",
         PI = "C01194", PS = "C02737", PG = "C00344", PA = "C00416", CL = "C05980", LPC = "C04230", "LPC O-" = "C04317",
         LPE = "C04438", "LPE O-" = "C04476", "LPE P-" = "C04635", LPA = "C00681", LPS = "C05974",
         TG = "C00422", DG = "C00641", "DG O-" = "C03201", MG = "C01885", SM = "C00550", Cer = "C00195", dhCer = "C12126",
         HexCer = "C01190", Hex2Cer = "C01290", LacCer = "C01290", CerP = "C02960", SPB = "C00319", S1P = "C06124",
         GM3 = "C04730", GM1 = "C04911", Gb3 = "C04737", CE = "C02530", FA = "C00162")
  car <- c("CAR 2:0" = "C02571", "CAR 3:0" = "C03017", "CAR 4:0" = "C02862", "CAR 8:0" = "C02838", "CAR 16:0" = "C02990")
  p <- .oa.lipid.parse(x)
  unname(ifelse(p$name %in% names(car), car[p$name], k[p$class]))
}

# Each feature's lipid (.oa.lipid.parse) from its id, or for an id that is a compound (KEGG or HMDB, mapped
# from a name such as "LysoPC(16:0)") from that compound's name in compound_db
.fa.lipid.info <- function(ids, mkey){
  lip <- .oa.lipid.parse(ids);
  todo <- is.na(lip$name) & !is.na(mkey);
  db <- .fa.cmpd();
  if(any(todo) && nrow(db)){
    lip[todo, ] <- .oa.lipid.parse(db$orig[match(mkey[todo], db$key)]);
  }
  lip;
}
# Lipid sets of a layer's own lipids, as lipidr's lipid set enrichment (Mohamed et al. 2020): the class (head group;
# ether lipids apart: PC O-), total carbons and total double bonds over the chains. lip = NULL: only the library names
.fa.lipid.libs <- function(lip, key){
  nm <- c("Lipid classes", "Lipid chain length", "Lipid double bonds");
  if(is.null(lip)) return(stats::setNames(vector("list", 3), nm));
  ok <- !is.na(lip$name) & !is.na(key);
  by <- function(g) lapply(split(key[ok], g[ok]), unique);
  stats::setNames(list(by(lip$class), by(paste(lip$carbons, "carbons")),
                       by(ifelse(lip$dbonds == 0, "Saturated (0 double bonds)", paste(lip$dbonds, ifelse(lip$dbonds == 1, "double bond", "double bonds"))))), nm);
}
# Library of a code the viewers' menus and the list page send: "msea_<MetaboAnalyst file name>" (.fa.msea.lib) or
# lipid_class / lipid_chain / lipid_db (.fa.lipid.libs); NA for any other
.fa.met.code.label <- function(code){
  lip <- c(lipid_class = "Lipid classes", lipid_chain = "Lipid chain length", lipid_db = "Lipid double bonds");
  if(length(code) != 1 || is.na(code)) return(NA_character_);
  if(code %in% names(lip)) return(lip[[code]]);
  if(!startsWith(code, "msea_")) return(NA_character_);
  .fa.msea.lib(); cd <- .fa.lib.cache$mseaCodes;
  nm <- names(cd)[cd == sub("^msea_", "", code)];
  if(length(nm)) nm[1] else NA_character_;
}
# Such a library on the measured metabolites of the session (each metabolite layer as .fa.set.libs keys it), for the
# viewers' over-representation tests (3D scatter, heatmap): sets of keys, and key = feature id -> key. The background is
# then what was measured, not the library (a chemical class library lists 116,000 compounds). With no metabolite layer (a
# pasted list), MetaboAnalyst's whole library, its own default reference; lipid sets need the measured lipids.
.fa.met.measured <- function(code){
  lab <- .fa.met.code.label(code); sets <- list(); key <- character();
  if(is.na(lab)) return(list(sets = sets, key = key));
  org <- if(exists("data.org") && !is.null(data.org)) data.org else NA;
  nms <- if(exists("mdata.all")) names(mdata.all)[unlist(mdata.all) == 1] else character();
  for(nm in nms){
    ds <- tryCatch(readDataset(nm), error = function(e) NULL);
    if(is.null(ds) || is.null(ds$type) || !startsWith(ds$type, "met")) next;
    ids <- unique(as.character(ds$enrich_ids));
    if(!length(ids)) next;
    sl <- .fa.set.libs(ids, org); L <- sl$libs[[lab]];
    if(is.null(L)) next;
    k <- stats::setNames(sl$key, ids); k <- k[!is.na(k)]; key <- c(key, k);
    for(s in names(L)){ m <- intersect(L[[s]], k); if(length(m)) sets[[s]] <- union(sets[[s]], m) }
  }
  if(!length(key) && startsWith(code, "msea_")) sets <- .fa.msea.lib()[[lab]];
  list(sets = sets, key = key[!duplicated(names(key))]);
}
.fa.hmdb.norm <- function(x){
  d <- suppressWarnings(as.integer(sub("^HMDB0*", "", toupper(x))));
  ifelse(grepl("^HMDB[0-9]+$", toupper(x)) & !is.na(d), sprintf("HMDB%07d", d), NA_character_);
}

# miRNA precursor-style name per feature (hsa-miR-21-5p -> hsa-mir-21); miRBase accessions (MIMAT...) through mir2gene (kg_<org>.sqlite)
.fa.mir.keys <- function(ids, org){
  nm <- ifelse(grepl("^[a-z]{3}-(mir|let|lin)-", ids, ignore.case = TRUE), ids, NA_character_);
  acc <- grepl("^MIMAT[0-9]+$", ids);
  if(any(acc)){
    m <- tryCatch({   # mir2gene's accession -> name, in the knowledge graph (util_kg.R)
      r <- if("mir2gene" %in% .kgdb.sources(org)$source) .kgdb.edges(org, "mir2gene", unique(ids[acc]), "src");
      if(!is.null(r)) unique(data.frame(mir_acc = r$sid, mir_id = r$sname, stringsAsFactors = FALSE));
    }, error = function(e) NULL);
    if(!is.null(m) && nrow(m)) nm[acc] <- m$mir_id[match(ids[acc], m$mir_acc)];
  }
  nm <- tolower(nm);
  sub("(-[35]p|\\*)$", "", nm);
}

# Short label for each end of the factor: the passing set with the largest effect at that end (FDR < 0.05 over all of
# the factor's tests) in any layer (cell types and TFs: up to 3 names of its layer), with its library (lib: one, or one
# per layer) and how many others pass there; else the top 2
# features of the layer the factor explains most. Plus the strongest metadata link (smallest p, R2 >= 0.1).
.fa.label <- function(perLayer, a, lib = ""){
  main <- which.max(vapply(perLayer, `[[`, 0, "r2"));
  side <- function(sd){
    hits <- do.call(rbind, lapply(seq_along(perLayer), function(i){
      t <- Filter(function(x) isTRUE(x$pass), perLayer[[i]]$enrich[[sd]]);
      if(length(t)) data.frame(term = vapply(t, `[[`, "", "term"), p = vapply(t, `[[`, 0, "p"), d = vapply(t, `[[`, 0, "d"),
                               fdr = vapply(t, `[[`, 0, "fdr"), le = vapply(t, `[[`, "", "le"), layer = i, stringsAsFactors = FALSE) else NULL;
    }));
    if(all(vapply(perLayer, function(pl) length(pl$top[[sd]]) == 0, TRUE)))
      return(list(text = "", pathway = FALSE, layer = main - 1, none = TRUE));
    if(!is.null(hits)){
      hits <- hits[order(-abs(hits$d)), , drop = FALSE];   # by effect, as the lists
      b <- hits[1, ];
      lb <- rep_len(lib, length(perLayer))[b$layer];   # the library of that layer
      # cell types read as a short list ("T-cells, NK-cells"); a pathway name alone is long enough
      short <- lb %in% c("Cell types", "TF regulons");   # short names read as a list ("T-cells, NK-cells"; "TCF7, LEF1")
      txt <- if(short) paste(head(unique(hits$term[hits$layer == b$layer]), 3), collapse = ", ") else b$term;
      return(list(text = txt, pathway = TRUE, layer = b$layer - 1, lib = lb, fdr = b$fdr, d = b$d, le = b$le,
                  nMore = nrow(hits) - (if(short) min(3, length(unique(hits$term[hits$layer == b$layer]))) else 1)));
    }
    tp <- perLayer[[main]]$top[[sd]];
    list(text = paste(vapply(tp[seq_len(min(2, length(tp)))], `[[`, "", "label"), collapse = ", "), pathway = FALSE, layer = main - 1);
  }
  b <- if(nrow(a)) order(a$p, -a$r2)[1] else 0;   # smallest p (it accounts for n), then larger R2
  m <- if(b && a$r2[b] >= 0.1) a$meta[b] else NULL;
  list(pos = side("pos"), neg = side("neg"), meta = m);
}

##################################################
## Factor stability: refit the same method on random subsets of the samples and ask, for each
## factor, whether a factor with the same feature loadings comes back (|r| of loadings >= 0.7,
## one-to-one greedy matching). Loadings are compared, not scores, because the refits see
## different samples but the same features.
##################################################

# Returns 1 when written, 0 without a result, -2 when the stored result is another method's,
# -3 when this method cannot be refitted in this session: MOFA runs outside Rserve (python),
# so the app runs _factor_stability.R in a separate R process, passing MOFA's own input as data.list.
FactorStability <- function(filenm, method = "", nRefit = 10, frac = 0.8, rThresh = 0.7, data.list = NULL){
  if(!file.exists("rdt.set.qs")) return(0);
  rdt <- .get.rdt.set();
  opt <- rdt$reductionOpt;
  res <- if(is.null(opt)) NULL else rdt[[opt]];
  if(is.null(res) || is.null(res$loading.pos.xyz)) return(0);
  if(nzchar(method) && !identical(method, opt)) return(-2);
  if(opt == "mofa" && .on.public.web) return(-3);

  load <- res$loading.pos.xyz;
  lcols <- grep("^Loading", colnames(load), value = TRUE);
  K <- min(length(lcols), 10);
  full <- as.matrix(load[, lcols[seq_len(K)], drop = FALSE]);
  rownames(full) <- paste0(load$ids, "_", load$type);

  # the same inputs reduce.dimension used: each selected layer's processed data, its most variable features
  # (.dr.top.var, util_dimreduction.R), shared samples
  if(is.null(data.list)){
    sel.nms <- names(mdata.all)[mdata.all == 1];
    data.list <- list(); feat.var <- list(); caps <- list();
    for(nm in sel.nms){
      ds <- readDataset(nm);
      caps[[ds$type]] <- .dr.cap(ds);
      feat.var[[ds$type]] <- .int.feature.var(ds);   # after batch removal when on (as .dr.top.var in util_dimreduction.R)
      X <- as.matrix(.int.data(ds));
      rownames(X) <- gsub("[[:cntrl:]]|[^[:ascii:]]", "_", rownames(X), perl = TRUE);
      data.list[[ds$type]] <- X;
    }
    data.list <- .dr.top.var(data.list, feat.var, caps);
  }
  smpl <- Reduce(intersect, lapply(data.list, colnames));
  smpl <- intersect(rownames(rdt$meta), smpl);
  if(length(smpl) < 10) return(0);
  # layer weights per factor: share of each layer's variance the full-data factor explains
  scores <- as.matrix(res$pos.xyz)[, seq_len(K), drop = FALSE];
  W <- sapply(names(data.list), function(ty){
    hit <- intersect(rownames(scores), colnames(data.list[[ty]]));
    .fa.layer.r2(data.list[[ty]][, hit, drop = FALSE], scores[hit, , drop = FALSE]);
  });
  W <- matrix(W, nrow = K, dimnames = list(NULL, names(data.list)));
  nSub <- max(8, round(frac * length(smpl)));

  set.seed(20261020);
  t0 <- Sys.time();
  match <- matrix(NA_real_, nRefit, K);
  ok <- 0;
  # the refits done so far, for the page's progress bar (factor_atlas.js polls this file while it waits)
  prog <- "factor_stability_progress.json";
  on.exit(unlink(prog), add = TRUE);
  for(b in seq_len(nRefit)){
    writeLines(sprintf('{"done":%d,"n":%d}', b - 1L, nRefit), prog);
    sub <- sample(smpl, nSub);
    L <- tryCatch(.fa.refit(opt, lapply(data.list, function(X) X[, sub, drop = FALSE]), rdt, sub, K, seed = b),
                  error = function(e){ print(paste("[FactorStability refit]", conditionMessage(e))); NULL });
    if(is.null(L)) next;
    ok <- ok + 1;
    match[b, ] <- .fa.match(full, L, W);
  }
  if(ok == 0) return(-1);
  match <- match[stats::complete.cases(match), , drop = FALSE];
  out <- list(method = toupper(opt), fit = .fit.key(res), nRefit = nrow(match), frac = frac, nSub = nSub, rThresh = rThresh,
              seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1),
              factors = lapply(seq_len(K), function(k) list(
                name = paste("Factor", k),
                median = round(stats::median(match[, k]), 3),
                reproduced = sum(match[, k] >= rThresh),
                r = round(match[, k], 3))));
  jsonlite::write_json(out, filenm, auto_unbox = TRUE, digits = NA, na = "null");
  return(1);
}

# Best one-to-one similarity between each full-data factor's loadings and a refit's loadings:
# |r| within each layer (some methods flip signs per layer), averaged over layers with weights W
# (factors x layers: how much of each layer the factor explains).
.fa.match <- function(full, L, W){
  common <- intersect(rownames(full), rownames(L));
  C <- matrix(0, ncol(full), ncol(L));
  for(ty in colnames(W)){
    f <- common[endsWith(common, paste0("_", ty))];
    if(length(f) < 3) next;
    Cl <- abs(suppressWarnings(stats::cor(full[f, , drop = FALSE], L[f, , drop = FALSE])));
    Cl[is.na(Cl)] <- 0;
    C <- C + W[, ty] * Cl;
  }
  C <- C / pmax(rowSums(W), 1e-12);
  best <- rep(0, nrow(C));
  used.r <- rep(FALSE, nrow(C)); used.c <- rep(FALSE, ncol(C));
  for(o in order(-C)){
    i <- (o - 1) %% nrow(C) + 1; j <- (o - 1) %/% nrow(C) + 1;
    if(used.r[i] || used.c[j]) next;
    best[i] <- C[i, j]; used.r[i] <- TRUE; used.c[j] <- TRUE;
  }
  best;
}

# Refit `opt` on data.list (features x samples per layer, columns = sub) with the same settings as
# reduce.dimension (util_dimreduction.R); keep the two in sync. Returns features x factors loadings,
# rownames "<id>_<type>".
.fa.refit <- function(opt, data.list, rdt, sub, K, seed = 1){
  ncomps <- if(is.null(rdt$ncomps)) 5L else rdt$ncomps;
  types <- names(data.list);
  tag <- function(M, type) { M <- as.matrix(M); rownames(M) <- paste0(rownames(M), "_", type); M[, seq_len(min(K, ncol(M))), drop = FALSE]; };
  dl.t <- lapply(data.list, t);
  if(opt == "mcia"){
    mc <- run.mcia(data.list, cia.nf = ncomps);
    Tco <- as.matrix(mc$mcoa$Tco);
    rownames(Tco) <- paste0(unlist(lapply(data.list, rownames)), "_", rep(types, vapply(data.list, nrow, 0L)));
    return(Tco[, seq_len(min(K, ncol(Tco))), drop = FALSE]);
  }
  if(opt == "mofa"){
    if(!exists(".mofa.fit")) source("../../rscripts/OmicsAnalystR/R/util_mofa.R");
    dl <- lapply(types, function(ty){ M <- data.list[[ty]]; rownames(M) <- paste0(rownames(M), "_", ty); M });
    names(dl) <- types;
    tf <- tempfile(fileext = ".hdf5");
    on.exit(unlink(tf), add = TRUE);
    model <- .mofa.fit(dl, ncomps, tf, seed);
    W <- do.call(rbind, .mofa.fun("get_weights")(model));
    return(W[, seq_len(min(K, ncol(W))), drop = FALSE]);
  }
  if(opt == "diablo"){
    library(mixOmics);
    meta <- rdt$meta[sub, , drop = FALSE];
    design <- matrix(rdt$diabloPar, length(dl.t), length(dl.t), dimnames = list(types, types)); diag(design) <- 0;
    if(rdt$dataSet$meta.types[rdt$diabloMeta] == "disc"){
      m <- block.splsda(X = dl.t, Y = meta[, rdt$diabloMeta], ncomp = ncomps, design = design);
    } else {
      Y <- matrix(as.numeric(as.character(meta[, rdt$diabloMeta]))); rownames(Y) <- sub;
      m <- block.spls(X = dl.t, Y = Y, ncomp = ncomps, design = design, mode = "regression");
    }
    return(do.call(rbind, lapply(types, function(ty) tag(m$loadings[[ty]], ty))));
  }
  if(opt == "consensus_pca"){
    if(!exists("PerformConsensusPCA")) source("../../rscripts/OmicsAnalystR/R/util_consensus_pca.R");
    r <- PerformConsensusPCA(omics_list = dl.t, n_components = ncomps, scale = TRUE, center = TRUE);
    return(do.call(rbind, lapply(types, function(ty) tag(r$loadings[[ty]], ty))));
  }
  if(opt == "fast_nmf"){
    if(!exists("PerformFastNMF")) source("../../rscripts/OmicsAnalystR/R/util_fast_nmf.R");
    r <- PerformFastNMF(omics_list = dl.t, k = ncomps, method = "concatenate", scale_to_nonnegative = TRUE, seed = seed);
    return(do.call(rbind, lapply(types, function(ty) tag(r$W[[ty]], ty))));
  }
  if(opt == "semi_nmf"){
    if(!exists("PerformSemiNMF")) source("../../rscripts/OmicsAnalystR/R/util_semi_nmf.R");
    r <- PerformSemiNMF(omics_list = dl.t, k = ncomps, method = "concatenate", normalize = FALSE, seed = seed);
    return(do.call(rbind, lapply(types, function(ty) tag(r$W[[ty]], ty))));
  }
  stop("no refit for method ", opt);
}
