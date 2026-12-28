# Consensus WGCNA for a meta-analysis (Langfelder & Horvath 2007, BMC Syst Biol 1:54, "Eigengene networks for studying the
# relationships between co-expression modules"; the WGCNA tutorial's consensus analysis of female and male mouse liver): the
# modules are found in every study's own network at once (blockwiseConsensusModules: each study's topological overlap,
# calibrated, then their element-wise minimum), so a module is a set of features that co-vary within every study. Pooling the
# studies' samples instead lets their offsets and the groups' differences make the correlations (the WGCNA FAQ; Runghen,
# Eliassi-Rad & Bolnick 2026, bioRxiv). Each module's eigengene in each study's own samples, its correlation with Case vs
# Reference there, and the studies combined (the Fisher z's fixed-effect meta-analysis, each study weighted by n - 3); each
# feature's kME per study and combined the same way. Sourced on demand with util_meta_layered.R (RDataUtils.generateMetaWgcnaJson).

.mw.file <- "meta_cwgcna.qs";
.mw.minN <- 15L;   # samples a study needs for a network of its own (WGCNA FAQ: not under 15; .dr.wgcna's check)

# The engine, on plain data: E, a list by study of features x samples (the same features, each study's analysed scale); grp,
# a list of the samples' groups (Reference, Case). pars: n (features, the most variable within the studies), min (smallest
# module), cor (pearson, bicor). Returns the modules (labels per feature, 1 the largest; 0 none), each study's eigengenes,
# kME and eigengene-group r and p, the combined r, z and p, and the network's facts; or a message
.mw.consensus <- function(E, grp, pars = list()){
  nPer <- pars$n %||% 2000L; minSize <- pars$min %||% 20L; corType <- pars$cor %||% "pearson";
  k <- length(E); nms <- names(E);
  if(k < 2) return("Consensus WGCNA needs at least 2 studies with 15 or more samples each.");
  ok <- Reduce(`&`, lapply(E, function(X) apply(X, 1, function(v) all(is.finite(v)) && stats::var(v) > 0)));
  E <- lapply(E, function(X) X[ok, , drop = FALSE]);
  if(sum(ok) < 30) return("Consensus WGCNA needs at least 30 features measured, and varying, in every study.");
  # the most variable within the studies: each study's variance ranks averaged (the studies' scales differ)
  vr <- rowMeans(sapply(E, function(X) rank(apply(X, 1, stats::var))));
  feats <- rownames(E[[1]])[order(-vr)[seq_len(min(nPer, length(vr)))]];
  multi <- lapply(E, function(X) list(data = scale(t(X[feats, , drop = FALSE]))));
  n <- vapply(multi, function(m) nrow(m$data), 0L);
  cor <- WGCNA::cor; bicor <- WGCNA::bicor;   # found by name from the caller (match.fun), as in .dr.wgcna
  cg <- get("collectGarbage", envir = asNamespace("WGCNA"));   # gc() until memory settles, many times a fit: the modules the same without it
  utils::assignInNamespace("collectGarbage", function() invisible(NULL), "WGCNA");
  on.exit(utils::assignInNamespace("collectGarbage", cg, "WGCNA"), add = TRUE);
  # one soft power for every study (as the tutorial): the lowest whose scale-free fit reaches 0.8 in half the studies, else
  # the WGCNA FAQ's power for the smallest study
  powers <- c(1:10, seq(12, 20, 2));
  fit <- sapply(multi, function(m){
    utils::capture.output(sft <- suppressWarnings(WGCNA::pickSoftThreshold(m$data, powerVector = powers, networkType = "unsigned",
      corFnc = if(corType == "bicor") bicor else cor, corOptions = list(use = "p"), verbose = 0)));
    -sign(sft$fitIndices$slope) * sft$fitIndices$SFT.R.sq;
  });
  fit <- matrix(fit, nrow = length(powers), dimnames = list(powers, nms));
  pw <- powers[which(apply(fit, 1, stats::median, na.rm = TRUE) >= 0.8)[1]];
  scaleFree <- !is.na(pw);
  if(!scaleFree) pw <- if(min(n) < 20) 9 else if(min(n) < 30) 8 else if(min(n) < 40) 7 else 6;
  run <- function(minSize, deep) WGCNA::blockwiseConsensusModules(multi, power = pw, networkType = "unsigned", TOMType = "unsigned", corType = corType,
    maxPOutliers = if(corType == "bicor") 0.05 else 1, minModuleSize = minSize, deepSplit = deep, pamRespectsDendro = FALSE, mergeCutHeight = 0.25,
    numericLabels = TRUE, maxBlockSize = length(feats) + 1, saveIndividualTOMs = FALSE, useDiskCache = FALSE, verbose = 0);
  net <- run(minSize, 2);
  if(length(setdiff(unique(net$colors), 0)) < 2) net <- run(max(10L, minSize %/% 2L), 3);   # one large module: smaller ones allowed
  lab <- stats::setNames(as.integer(net$colors), feats);
  mods <- sort(setdiff(unique(lab), 0L));
  if(length(mods) < 2) return(paste0("Consensus WGCNA found ", length(mods), " module", if(length(mods) == 1) "" else "s", " shared by the studies; at least 2 are needed."));
  mods <- mods[seq_len(min(10, length(mods)))];   # numeric labels: 1 the largest; 10 at most, as the explorer shows
  lab[!lab %in% mods] <- 0L;
  lab <- match(lab, mods, nomatch = 0L); names(lab) <- feats;   # 1..K
  K <- length(mods);
  per <- lapply(seq_len(k), function(s){
    X <- multi[[s]]$data;
    ME <- as.matrix(net$multiMEs[[s]]$data[, paste0("ME", mods), drop = FALSE]);   # scaled; each eigengene points along its members' average
    colnames(ME) <- paste("Module", seq_len(K));
    g <- as.numeric(grp[[s]] == "Case");
    r <- suppressWarnings(stats::cor(ME, g))[, 1];
    kme <- suppressWarnings(stats::cor(X, ME, use = "p"));   # features x modules
    coh <- vapply(seq_len(K), function(j) mean(kme[lab == j, j]^2, na.rm = TRUE), 0);   # WGCNA's propVarExplained (X scaled)
    list(ME = ME, r = r, p = WGCNA::corPvalueStudent(r, n[s]), kme = kme, coh = coh);
  });
  names(per) <- nms;
  w <- sqrt(pmax(n - 3, 1));
  zr <- sapply(per, function(q) atanh(pmin(pmax(q$r, -0.999999), 0.999999)));   # modules x studies
  zr <- matrix(zr, nrow = K);
  Z <- as.vector(zr %*% w^2) / sqrt(sum(w^2));   # the Fisher z's fixed-effect meta-analysis: weights n - 3, its standard error 1 / sqrt(sum(n - 3))
  agree <- rowSums(sweep(sign(zr), 1, sign(Z), `*`) > 0 & sapply(per, function(q) q$p) < 0.05);   # the studies significant in the combined direction
  kz <- Reduce(`+`, Map(function(q, wi) atanh(pmin(pmax(q$kme, -0.999999), 0.999999)) * wi^2, per, w)) / sum(w^2);
  list(studies = nms, n = n, feats = feats, labels = lab, K = K, per = per,
       combined = list(r = tanh(as.vector(zr %*% w^2) / sum(w^2)), z = Z, p = 2 * stats::pnorm(-abs(Z)), agree = agree),
       kme = tanh(kz),   # consensus kME: each study's Fisher z, weighted by n - 3
       power = pw, fit = round(fit[as.character(pw), ], 2), scaleFree = scaleFree, sizes = tabulate(lab, K),
       pars = list(n = nPer, min = minSize, cor = corType));
}

#' Consensus WGCNA on the current per-study analysis: every study with 15 or more compared samples (the others named in
#' skipped), its values as analysed. n, minSize, cor: .mw.consensus's pars. Saved (.mw.file) with what it was run on, so
#' the same run is not repeated. 1, or 0 (msg.vec says why)
RunMetaConsensusWgcna <- function(n = 2000, minSize = 20, cor = "pearson"){
  msg.vec <<- character(0);
  ms <- .meta.get(); prep <- .meta.prep.cached(ms);
  if(is.null(prep)){ msg.vec <<- "Run the per-study analysis first."; return(0) }
  sig <- list(prep = .meta.prep.signature(ms), pars = list(n = as.integer(n), min = as.integer(minSize), cor = if(identical(cor, "bicor")) "bicor" else "pearson"));
  old <- if(file.exists(.mw.file)) tryCatch(qs::qread(.mw.file), error = function(e) NULL);
  if(identical(old$sig, sig)) return(1);
  nIn <- vapply(prep$fits, function(f) ncol(f$E), 0L);
  use <- names(nIn)[nIn >= .mw.minN];
  if(length(use) < 2){
    msg.vec <<- sprintf("Consensus WGCNA builds a network in each study, which needs %d samples or more (WGCNA FAQ); %s.", .mw.minN,
                        if(length(use)) paste(use, "is the only study that has them") else "no study has them");
    return(0);
  }
  res <- .mw.consensus(lapply(prep$fits[use], function(f) f$E[prep$features, , drop = FALSE]), lapply(prep$fits[use], function(f) as.character(f$grp)), sig$pars);
  if(is.character(res)){ msg.vec <<- res; return(0) }
  res$skipped <- setdiff(names(nIn), use);
  qs::qsave(list(sig = sig, res = res), .mw.file);
  1;
}
# the saved run when it is of the current per-study analysis, else NULL
.mw.current <- function(ms){
  x <- if(file.exists(.mw.file)) tryCatch(qs::qread(.mw.file), error = function(e) NULL);
  if(!is.null(x) && identical(x$sig$prep, .meta.prep.signature(ms))) x$res;
}
# The explorer's part (GenerateMetaLayeredJson's cw): the modules' colours, sizes and network facts; each study's eigengene r
# with Case vs Reference and its p, the studies combined (BH over the modules); each module's hubs by consensus kME, with their
# kME in each study
.mw.json <- function(res, lab){
  K <- res$K; feats <- res$feats;
  hubs <- lapply(seq_len(K), function(j){
    m <- feats[res$labels == j]; m <- utils::head(m[order(-res$kme[m, j])], 15);
    list(id = I(m), label = I(lab[m]), kme = I(round(res$kme[m, j], 3)), study = lapply(res$per, function(q) I(round(q$kme[m, j], 3))));
  });
  list(studies = I(res$studies), skipped = I(res$skipped), n = I(res$n), K = K, colors = I(WGCNA::labels2colors(seq_len(K))), sizes = I(res$sizes),
       nFeat = length(feats), power = res$power, fit = I(unname(res$fit)), scaleFree = res$scaleFree, pars = res$pars,
       r = lapply(res$per, function(q) I(round(unname(q$r), 3))), p = lapply(res$per, function(q) I(signif(unname(q$p), 3))),
       coherence = lapply(res$per, function(q) I(round(q$coh, 3))),
       combined = list(r = I(round(res$combined$r, 3)), p = I(signif(res$combined$p, 3)), fdr = I(signif(stats::p.adjust(res$combined$p, "BH"), 3)), agree = I(unname(res$combined$agree))),
       hubs = hubs);
}
