# The Integration Explorer's data for a meta-analysis (horizontal integration: studies that share features, not samples), in
# GenerateLayeredJson's format (util_layered.R) so the explorer opens it as Per layer analysis: one plane per study, its
# features placed by the study's own limma test (Case vs Reference, util_meta_stats.R .meta.prepare), and on top the combined
# result of the method last run on the meta-analysis page (PerformMetaAnalysis), its x the studies' mean log2FC (the same
# axis as the planes below) and its p the combined test's. Sourced on demand (RDataUtils.generateMetaLayeredJson).

.meta3d.labels <- c(stouffer = "Combined p-values (Stouffer)", fisher = "Combined p-values (Fisher)",
                    rem = "Combined effect sizes (random effects)", rem_hk = "Combined effect sizes (random effects, Hartung-Knapp)",
                    fem = "Combined effect sizes (fixed effects)",
                    merge_cov = "Direct merging (study as covariate)", merge_combat = "Direct merging (ComBat-corrected)");

# The combined test's p before BH (PerformMetaAnalysis keeps the statistic and the FDR): each method's own distribution of
# its statistic; direct merging fits its pooled limma again (seconds)
.meta3d.p <- function(r, prep){
  st <- r$tab$stat[match(r$features, r$tab$id)];
  k <- length(r$nms);
  p <- switch(r$method,
    fisher = pmin(1, 2 * stats::pchisq(abs(st), 2 * k, lower.tail = FALSE)),   # 2 x the smaller side's p: the larger of the two sums
    rem_hk = 2 * stats::pt(-abs(st), pmax(rowSums(is.finite(r$g) & is.finite(r$vg)) - 1, 1)),
    merge_cov = , merge_combat = .meta.merge.fit(.meta.pool(prep), sub("^merge_", "", r$method))$p[r$features],
    2 * stats::pnorm(-abs(st)));   # stouffer, rem, fem: z
  stats::setNames(unname(p), r$features);
}

# Each study's test and the combined one, as the planes show them: per study its limma (BH over the shared features), the
# combined its mean log2FC, its method's p and FDR. tab: the result table's rows in feature order; lab: the features' names
.meta3d.tests <- function(r, prep){
  feats <- r$features;
  tab <- r$tab[match(feats, r$tab$id), , drop = FALSE];
  studyRes <- lapply(prep$fits, function(f){
    fit <- f$fit;
    data.frame(logFC = fit$coefficients[feats, 2], P.Value = fit$p.value[feats, 2], adj.P.Val = stats::p.adjust(fit$p.value[feats, 2], "BH"),
               AveExpr = fit$Amean[feats], row.names = feats);
  });
  metaRes <- data.frame(logFC = rowMeans(r$lfc[feats, , drop = FALSE], na.rm = TRUE), P.Value = .meta3d.p(r, prep), adj.P.Val = tab$fdr, row.names = feats);
  list(tab = tab, lab = ifelse(is.na(tab$label) | tab$label == "", feats, as.character(tab$label)), studyRes = studyRes, metaRes = metaRes);
}
.meta3d.type <- function(ms) switch(ms$settings$omics %||% "other", met = "met_t", genes = "rna_b", proteins = "prot", ms$settings$omics %||% "other");

# The explorer's Feature sets for a meta-analysis, in GenerateDeSets' format (util_layered.R), so it reads them as Per layer
# analysis': each study's own test by the factor summary's set tests (.fa.enrich.factor; ORA on its significant features in
# each direction, or GSEA on its ranking, the sign of log2FC times -log10 p), and the combined result's on the top plane.
# All layers: the studies' tests of each set combined (.sets.combined, Stouffer), a set-level meta-analysis beside the
# feature-level one, so the combined plane is not counted again. fdr, fc: ORA's cuts (the explorer's FDR and |log2FC|;
# 0: the meta-analysis' FDR, any). 1 when written, 0 without a current result
GenerateMetaDeSets <- function(filenm, lib = "", test = "ora", fdr = 0, fc = 0){
  test <- if(test %in% c("gsea", "combined")) "gsea" else "ora";
  if(!file.exists(.meta.res.file)) return(0);
  if(!exists(".fa.enrich.factor", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_factor_atlas.R");
  r <- qs::qread(.meta.res.file); ms <- .meta.get(); prep <- .meta.prep.cached(ms);
  if(is.null(prep) || !identical(prep$features, r$features) || !identical(names(prep$fits), r$nms)) return(0);
  tt <- .meta3d.tests(r, prep); feats <- r$features; k <- length(r$nms);
  org <- ms$settings$org %||% "NA";
  if(identical(org, "NA")) org <- NA else data.org <<- org;   # metabolites: matched by name, no organism
  thr <- if(fdr > 0) fdr else r$BHth;
  layer <- function(fileName, name, type, res){
    lfc <- res$logFC; dir <- sign(lfc); dir[is.na(dir)] <- 0;
    pass <- !is.na(res$adj.P.Val) & res$adj.P.Val < thr & (fc <= 0 | abs(lfc) >= fc);
    list(fileName = fileName, type = type, name = name, X = matrix(0, length(feats), 1, dimnames = list(feats, "s")),   # no sample shuffles: X only names the rows
         ids = feats, labels = tt$lab, list = ifelse(pass, dir, 0), rank = dir * -log10(pmax(res$P.Value, 1e-300)), nPass = sum(pass));
  };
  layers <- c(lapply(r$nms, function(nm) layer(nm, nm, .meta3d.type(ms), tt$studyRes[[nm]])), list(layer("meta", "Meta-analysis", "meta", tt$metaRes)));
  avail <- .fa.libs.avail(layers, org)$perLayer;
  lib <- .fa.lib.split(lib, length(layers));
  libs <- vapply(seq_along(layers), function(i) if(lib[i] %in% avail[[i]]$libs) lib[i] else avail[[i]]$default, "");
  e <- .fa.enrich.factor(layers, 1, org, matrix(0, 1, 1, dimnames = list("s", NULL)), libs, test = test);
  comb <- .sets.combined(attr(e, "runs")[seq_len(k)], layers[seq_len(k)], sided = test == "ora");
  out <- lapply(seq_along(layers), function(i) list(fileName = layers[[i]]$fileName, lib = libs[i], libs = I(avail[[i]]$libs), def = avail[[i]]$default, kind = avail[[i]]$kind, nPass = layers[[i]]$nPass,
    pos = if(is.null(e[[i]]$pos)) list() else e[[i]]$pos, neg = if(is.null(e[[i]]$neg)) list() else e[[i]]$neg));
  jsonlite::write_json(list(contrast = "Case vs Reference", test = test, layers = out, combined = comb), filenm, auto_unbox = TRUE, digits = NA, null = "null");
  1;
}

# The combined plane's features by the ids the pathway diagrams use (util_pathway_maps.R .pd.features' format): every feature the
# studies share, a gene by its Entrez id, a metabolite (named) by its KEGG compound, with its combined result (label, mean log2FC,
# FDR), so a diagram is coloured without reading the explorer's data again (8 MB for the 8 tuberculosis studies). NULL without a result
.meta3d.features <- function(){
  if(!file.exists(.meta.res.file)) return(NULL);
  r <- qs::qread(.meta.res.file); id <- as.character(r$features); tab <- r$tab[match(id, r$tab$id), , drop = FALSE];
  key <- id;
  if(identical(.meta.get()$settings$omics, "met")){
    if(!exists(".fa.met.keys", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_factor_atlas.R");
    k <- .fa.met.keys(id); key[!is.na(k)] <- k[!is.na(k)];
  }
  data.frame(f = "meta", id = id, key = toupper(key), label = ifelse(is.na(tab$label) | tab$label == "", id, as.character(tab$label)),
             fc = signif(rowMeans(r$lfc[id, , drop = FALSE], na.rm = TRUE), 4), fdr = sprintf("%.3g", tab$fdr), row.names = NULL, stringsAsFactors = FALSE);
}

# The known links among the combined plane's features (.layered.links: protein interactions, TF targets), each with its r over
# every study's samples within study and group (Ec: centred per study; cell: each sample's study and group), so neither a study's
# scale nor the comparison itself makes one. k: the plane's index, from 0. NULL without an organism, or none known
.meta3d.known <- function(ids, lab, type, org, Ec, cell, k){
  if(is.null(org) || is.na(org) || org == "NA" || length(ids) < 2) return(NULL);
  L <- tryCatch(.layered.links(list(list(type = type, features = Map(function(i, l) list(id = i, label = l), ids, lab))), org, within = TRUE),
                error = function(e){ print(sprintf("Known links skipped: %s", conditionMessage(e))); NULL });
  if(is.null(L) || nrow(L) == 0) return(NULL);
  X <- Ec[unique(c(L$a, L$b)), , drop = FALSE];
  for(g in unique(cell)){ j <- which(cell == g); X[, j] <- X[, j] - rowMeans(X[, j, drop = FALSE], na.rm = TRUE) }
  X[!is.finite(X)] <- NA;
  L$r <- vapply(seq_len(nrow(L)), function(i) suppressWarnings(stats::cor(X[L$a[i], ], X[L$b[i], ], use = "pairwise.complete.obs")), 0);
  L$r <- ifelse(is.finite(L$r), round(L$r, 3), 0);
  L$la <- k; L$lb <- k;
  L;
}

# A test as util_layered.R's .layered.de reads a dataset's (ds$comp.res and its settings): its counts per FDR and |log2FC|,
# the volcano's line, each feature's row
.meta3d.de <- function(res, covars, BHth, method = "limma"){
  .layered.de(list(comp.res = res, analysis.var = "Group", fit.obj = list(contrasts = matrix(1, dimnames = list(NULL, "Case-Reference"))),
                   de.adj = covars, pval = BHth, de.method = method));
}

#' Writes the explorer's JSON for the last meta-analysis run. top: each plane's most significant features sent in full (the
#' union over the studies and the combined result, the same on every plane), the next by the combined p as the point cloud (p,
#' FDR, log2FC; 5000 in all).
#' Each study's plane holds its own samples' values (sampleIdx: their places in samples, from 0; the explorer fills the
#' others in as missing), the combined plane every sample's with each feature centred within its study. Factors: PC1 and PC2
#' of those centred values (a Samples view of the pooled samples). Links: the same feature on neighbouring planes, and the known
#' interactions inside the combined one (.meta3d.known).
#' cw: with consensus WGCNA's modules (util_meta_wgcna.R; run again when the studies changed): each feature's module, each
#' module's 25 hubs sent in full, and its summary (cw).
#' @return 1 when written, 0 without a current result (msg.vec says why)
GenerateMetaLayeredJson <- function(filenm, top = 100, cw = FALSE){
  msg.vec <<- character(0);
  if(!file.exists(.meta.res.file)){ msg.vec <<- "Run the meta-analysis first."; return(0) }
  if(!exists(".layered.de", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_layered.R");
  r <- qs::qread(.meta.res.file); ms <- .meta.get();
  prep <- .meta.prep.cached(ms);
  if(is.null(prep) || !identical(prep$features, r$features) || !identical(names(prep$fits), r$nms)){
    msg.vec <<- "The studies' settings changed after the meta-analysis: run it again."; return(0);
  }
  feats <- r$features; nms <- r$nms; k <- length(nms); BHth <- r$BHth;
  tt <- .meta3d.tests(r, prep); tab <- tt$tab; lab <- tt$lab; studyRes <- tt$studyRes; metaRes <- tt$metaRes; pm <- metaRes$P.Value;
  type <- .meta3d.type(ms);
  topIds <- function(res) rownames(res)[order(res$P.Value)][seq_len(min(top, nrow(res)))];
  keep <- unique(c(topIds(metaRes), unlist(lapply(studyRes, topIds))));
  mw <- NULL;
  if(isTRUE(cw)){
    mw <- .mw.current(ms);
    if(is.null(mw)){ if(RunMetaConsensusWgcna() != 1) return(0); mw <- .mw.current(ms) }
    keep <- c(keep, unlist(lapply(seq_len(mw$K), function(j){ m <- mw$feats[mw$labels == j]; utils::head(m[order(-mw$kme[m, j])], 25) })));
  }
  modOf <- function(ids) if(is.null(mw)) NULL else unname(ifelse(ids %in% mw$feats, mw$labels[ids], 0L));
  keep <- feats[feats %in% keep];   # in the studies' feature order
  rest <- utils::head(setdiff(feats[order(pm)], keep), max(0, 5000 - length(keep)));   # the point cloud: at most 5000 per plane in all, as a layer's

  # the pooled samples, each feature centred within its study, and their first two PCs
  E <- lapply(prep$fits, function(f) f$E[feats, , drop = FALSE]);
  Ec <- do.call(cbind, lapply(E, function(x) x - rowMeans(x, na.rm = TRUE)));
  study <- rep(nms, vapply(E, ncol, 1L));
  samples <- make.unique(paste(study, unlist(lapply(E, colnames)), sep = ":"));
  colnames(Ec) <- samples;
  ok <- apply(Ec, 1, function(x) all(is.finite(x)));
  Xp <- Ec[ok, , drop = FALSE]; Xp <- Xp[order(-apply(Xp, 1, stats::var))[seq_len(min(1000, nrow(Xp)))], , drop = FALSE];
  pc <- stats::prcomp(t(Xp), center = TRUE, scale. = FALSE, rank. = 2);
  scores <- pc$x[, 1:2, drop = FALSE];
  varExp <- round(100 * pc$sdev[1:2]^2 / sum(pc$sdev^2), 1);
  # the PCA view (GenerateLayerPca's format): each study's own PCA (its samples, its features with no gap), signs matched to the
  # pooled PCs over its samples; the combined plane's the pooled PCs
  at <- function(v, j){ x <- rep(NA_real_, length(samples)); x[j] <- round(v, 4); I(x) };
  lpca <- lapply(nms, function(nm){
    j <- which(study == nm); X <- Ec[, j, drop = FALSE];
    X <- X[apply(X, 1, function(x) all(is.finite(x)) && stats::var(x) > 0), , drop = FALSE];
    if(length(j) < 3 || nrow(X) < 2) return(NULL);
    p <- stats::prcomp(t(X), rank. = 2); s <- p$x[, 1:2, drop = FALSE];
    s <- sweep(s, 2, ifelse(colSums(s * scores[j, , drop = FALSE]) < 0, -1, 1), `*`);
    list(fileName = nm, x = at(s[, 1], j), y = at(s[, 2], j), pct = I(round(100 * p$sdev[1:2]^2 / sum(p$sdev^2), 1)));
  });
  pooled <- list(x = at(scores[, 1], seq_along(samples)), y = at(scores[, 2], seq_along(samples)), pct = I(varExp));
  layerPca <- list(consensus = pooled, layers = c(Filter(Negate(is.null), lpca), list(c(list(fileName = "meta"), pooled))));

  # metadata: Reference or Case, the study, and the study's own group name
  grp <- unlist(lapply(prep$fits, function(f) as.character(f$grp)));
  orig <- unlist(lapply(nms, function(nm){
    st <- ms$studies[[nm]]; X <- if(is.null(st$mapped)) st$data else st$mapped;
    as.character(st$meta[[st$factor]][match(colnames(E[[nm]]), colnames(X))]);
  }));
  meta <- list(names = I(c("Group", "Study", "Original group")), types = I(rep("disc", 3)), values = list(grp, study, orig),
               levels = list(I(c("Reference", "Case")), I(nms), I(sort(unique(orig)))));

  rcor <- function(X) { v <- suppressWarnings(stats::cor(t(X), scores[colnames(X), , drop = FALSE], use = "pairwise.complete.obs")); v[!is.finite(v)] <- 0; v };
  col <- function(M) lapply(seq_len(ncol(M)), function(j) I(signif(unname(M[, j]), 3)));
  plane <- function(name, ptype, fileName, res, de, X, idx, extra = NULL){
    L <- rcor(X);   # a feature's loading here: its r with the pooled PCs over the plane's samples
    fs <- lapply(keep, function(id){
      f <- list(id = id, label = lab[match(id, feats)], loading = I(round(unname(L[id, ]), 5)), de = .layered.de.row(de, id));
      if(!is.null(extra)) f$de <- c(f$de, extra(id));
      if(!is.null(mw) && modOf(id) > 0) f$module <- modOf(id);
      f;
    });
    o <- list(name = name, type = ptype, fileName = fileName, nTotal = length(feats), maxLoad = I(signif(pmax(apply(abs(L[keep, , drop = FALSE]), 2, max), 1e-12), 5)),
              features = fs, de = de$info, matrix = lapply(keep, function(id) round(unname(X[id, ]), 4)));
    if(!is.null(idx)) o$sampleIdx <- I(idx);
    if(length(rest)){
      m <- match(rest, rownames(de$res));
      o$cloud <- list(id = I(rest), label = I(lab[match(rest, feats)]), r = col(L[rest, , drop = FALSE]), loading = col(L[rest, , drop = FALSE]),
                      p = I(signif(de$res$P.Value[m], 3)), fdr = I(signif(de$res$adj.P.Val[m], 3)), logFC = I(signif(de$res$logFC[m], 3)));
      if(!is.null(mw)) o$cloud$module <- I(modOf(rest));
    }
    o;
  };
  omics <- lapply(seq_len(k), function(i){
    nm <- nms[i]; f <- prep$fits[[nm]];
    X <- Ec[, study == nm, drop = FALSE] + rowMeans(E[[nm]], na.rm = TRUE);   # the study's own values (analysed scale)
    pl <- plane(nm, type, nm, studyRes[[nm]], .meta3d.de(studyRes[[nm]], f$covars, BHth), X, which(study == nm) - 1L);
    pl$study <- list(nRef = f$n.ref, nCase = f$n.case, scale = f$scale, covariates = I(f$covars), blocked = !is.na(f$block.cor));
    pl;
  });
  label <- unname(.meta3d.labels[r$method]);
  mi <- match(feats, tab$id);
  omics[[k + 1]] <- plane("Meta-analysis", "meta", "meta", metaRes, .meta3d.de(metaRes, character(0), BHth, label), Ec, NULL,
                          function(id){ j <- match(id, feats); list(es = signif(tab$pooledES[j], 4), i2 = round(tab$I2[j], 3), agree = tab$agree[j]) });

  # the same feature on neighbouring planes (bottom up: the studies, then the combined result)
  links <- do.call(rbind, lapply(seq_len(k), function(i) data.frame(la = i - 1L, a = keep, lb = i, b = keep, db = "same ID", stringsAsFactors = FALSE)));
  # and the known interactions inside the combined plane
  kn <- .meta3d.known(keep, lab[match(keep, feats)], type, ms$settings$org, Ec, paste(study, grp), k);
  if(!is.null(kn)){
    links[setdiff(colnames(kn), colnames(links))] <- NA;
    links <- rbind(links, kn[, colnames(links)]);
  }

  sigMeta <- feats[tab$fdr <= BHth];
  sigInd <- unique(unlist(lapply(nms, function(nm) feats[r$sfdr[feats, nm] <= BHth])));
  # agreement between studies, as the per-study page's (MetaPerStudyAnalysis): rank correlation of their moderated t
  Tm <- sapply(prep$fits, function(f) f$fit$t[feats, 2]);
  Rt <- suppressWarnings(stats::cor(Tm, method = "spearman", use = "pairwise.complete.obs")); Rt[!is.finite(Rt)] <- 0;
  # overlap (the UpSet view's question): features significant in exactly n studies, and how many of them pass combined
  nIn <- rowSums(r$sfdr[feats, , drop = FALSE] <= BHth, na.rm = TRUE);
  passed <- tab$fdr <= BHth;
  out <- list(method = "Meta-analysis", kind = "meta", samples = samples, factors = I(c("PC1", "PC2")), varExp = I(varExp),
              factorScores = lapply(1:2, function(j) round(unname(scores[, j]), 5)), meta = meta, omics = omics, layerPca = layerPca,
              topPerFactor = top, top = top, pair = I(c(1L, 2L)), links = links,
              metaAnalysis = list(method = r$method, methodLabel = label, BHth = BHth, nStudies = k, nFeatures = length(feats),
                                  nSig = length(sigMeta), nGained = length(setdiff(sigMeta, sigInd)), nLost = length(setdiff(sigInd, sigMeta)),
                                  highHeterogeneity = sum(tab$fdr <= BHth & tab$I2 > 0.5),
                                  agreement = list(studies = I(nms), r = lapply(seq_len(k), function(i) I(round(unname(Rt[i, ]), 3)))),
                                  overlap = list(n = I(0:k), count = I(vapply(0:k, function(x) sum(nIn == x), 0)), combined = I(vapply(0:k, function(x) sum(nIn == x & passed), 0)))));
  if(!is.null(mw)){ out$method <- "Consensus WGCNA"; out$cw <- .mw.json(mw, stats::setNames(lab, feats)) }
  jsonlite::write_json(out, filenm, auto_unbox = TRUE, digits = NA, na = "null");
  1;
}
