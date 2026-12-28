##################################################
## R scripts for OmicsAnalyst
## Description: Horizontal integration -- statistical meta-analysis.
##              Per-study limma (Reference vs Case), then combined across studies by
##              p-values (Stouffer / Fisher) or effect sizes (random / fixed effects).
##
## The section marked PORTED is copied verbatim from ExpressAnalyst
## (ExpressAnalystR/R/meta_methods.R @ 5cec185: combinePvals, combineES, f.Q.NA, tau2.NA,
## f.Q, effectsize). Keep it in sync so the two tools give the same numbers.
## Data and study state come from util_meta_horizontal.R (meta.set.qs).
##
## Sourced on demand (RDataUtils) together with util_meta_horizontal.R.
###################################################

########################## PORTED (keep in sync) ##########################

combinePvals <- function(pvalonesided,nrep,BHth=0.05, method) {
  listres <- vector("list",3);
  nbstudies <- length(pvalonesided);
  nbreptot <- sum(nrep);
  if (nbreptot <2) {
    AddErrMsg("The argument \"nrep\" must be a vector with at least two values higher than 1");
    return(0);
  }
  
  weight <- sqrt(nrep/nbreptot);
  fstatmeta <- function(g){
    vecptime=unlist(lapply(pvalonesided, FUN = function(x) x[g]));
    vec <- qnorm(1 - vecptime);
    stattestg <- sum(weight[1:length(pvalonesided)] * vec[1:length(pvalonesided)], na.rm = TRUE);
    stattestg;
  }
  
  fishersum <- function(pvec){
    return(sum(-2*log(pvec)))
  }
  
  if(method=="stouffer"){
    statpvalc=-unlist(lapply(rep(1:length(as.vector(pvalonesided[[1]])), 1), function(x) fstatmeta(x)));
    rpvalpvalc=2*pnorm(-abs(statpvalc));   # not 1-pnorm: that is 0 for |z| > 8.3
  }else{ # fisher
    data <- data.frame(pvalonesided);
    #data[data == 0] <- 1*10^-10;
    
    #note, p value are calculated for one side
    # pt (lower.tail=T by default) which tests if group A < group B
    # for one side
    fsum1 <- apply(data, 1, fishersum);
    rpvalpvalc1 <- pchisq(fsum1, df=(ncol(data)*2), lower.tail=FALSE);
    
    # for the other side
    data <- 1-data;
    fsum2 <- apply(data, 1, fishersum);
    rpvalpvalc2 <- pchisq(fsum2, df=(ncol(data)*2), lower.tail=FALSE);
    
    # report the min of two direction calculation
    # both directions were tested, so double the smaller p (otherwise the type I error is 2x nominal)
    rpvalpvalc <- pmin(1, 2 * pmin(rpvalpvalc1, rpvalpvalc2));
    
    # adding direction information
    statpvalc <- pmax(fsum1, fsum2);
    # if A<B sig, then it should be negative 
    statpvalc[statpvalc == fsum1]<- -statpvalc[statpvalc == fsum1];
  }
  
  rpvalpvalc <- p.adjust(rpvalpvalc,method="BH");
  res <- which(rpvalpvalc<=BHth);
  listres[[1]] <- res
  listres[[2]] <- statpvalc;
  listres[[3]] <- rpvalpvalc
  names(listres) <- c("DEindices", "CombinedStat", "CombinedP")
  listres
}

#combine effect size
combineES <- function (ES, varES, BHth = 0.05, method){
  if(method == "rem"){
    useREM <- TRUE;
  }else{
    useREM <- FALSE;
  }
  
  num.studies <- dim(ES)[2];
  
  Qvals <- f.Q.NA(ES, varES)
  if (useREM) {
    varES <- varES + tau2.NA(Qvals, num.studies, my.weights = 1/varES)
  }
  wt <- 1/varES
  MUvals <- rowSums(ES * wt, na.rm = TRUE)/rowSums(wt, na.rm = TRUE)
  MUsES <- sqrt(abs(1/rowSums(wt, na.rm = TRUE)))
  zSco <- MUvals/MUsES
  rpvalESc <- 2 * pnorm(-abs(zSco))
  res <- which(p.adjust(rpvalESc, method = "BH") <= BHth);
  listres <- list();
  listres[[1]] <- res
  listres[[2]] <- zSco
  listres[[3]] <- MUvals; # pool effect size
  listres[[4]] <- wt; # wt for each studies, it is matrix with one column for each studies
  names(listres) <- c("DEindices", "TestStatistic", "PooledEffectSize", "Weights")
  listres
}

# first two biased ES, var, last two unbiased

f.Q.NA <- function(dadj, varadj) {
  w <- 1/varadj
  tmp1 <- w * dadj
  mu <- rowSums(tmp1, na.rm = TRUE)/rowSums(w, na.rm = TRUE)
  Q <- rowSums(w * (dadj - mu)^2, na.rm = TRUE)
}

tau2.NA <- function(Q, num.studies, my.weights) {
  vwts <- rowSums(my.weights, na.rm = TRUE)
  tmp2 <- rowSums(my.weights^2, na.rm = TRUE)
  tau2 <- pmax(0, (Q - (num.studies - 1))/(vwts - tmp2/vwts))
  return(tau2)
}

##################################
# functions for estimating Cochran’s Q
##################################


#computes Cochran’s Q gene by gene
#dadj and varadj must be matrices, in which every study is a column,
#every row a gene
f.Q <- function(dadj, varadj){
  w<-1/varadj
  tmp1<-w*dadj
  mu<-rowSums(tmp1)/rowSums(w)
  Q<-rowSums(w*(dadj - mu)^2)
}

effectsize <- function(tstat,ntilde,m){
  # m = degrees of freedom of the moderated t (df.prior + df.residual: the moderated effect size of
  # Marot et al. 2009, metaMA). Computed via lgamma and capped: gamma() overflowed for m > ~343
  # (large studies, or limma's df.prior = Inf), which made every effect size NaN.
  m <- pmin(m, 1e6)
  cm=exp(lgamma(m/2) - lgamma((m-1)/2))/sqrt(m/2)
  d=tstat/sqrt(ntilde)
  dprime=cm*d
  terme1=m/((m-2)*ntilde)
  vard=terme1+d^2*(terme1*ntilde-1/cm^2)
  vardprime=cm^2*(terme1+dprime^2*(terme1*ntilde-1/cm^2))
  result=cbind(d,vard,dprime,vardprime)
  colnames(result)=c("d","vard","dprime","vardprime")
  result
}

########################## OmicsAnalyst glue ##########################

.meta.res.file <- "meta.res.qs"

# Per-study limma on the features shared by all studies, Reference vs Case.
# Raw counts go through voom; unlogged intensities are log2-transformed; log-scale and
# centered data are used as is. Returns per-study fits + group sizes, aligned features.
.meta.prepare <- function(ms, adjust = TRUE) {
  suppressMessages(library(limma))
  S <- ms$studies
  if (length(S) < 2) stop("A meta-analysis needs at least 2 studies.")
  mats <- lapply(S, function(st) {
    X <- if (!is.null(st$mapped)) st$mapped else st$data
    v <- if (!is.na(st$factor) && st$factor %in% names(st$meta)) st$meta[[st$factor]] else rep(NA, ncol(X))
    keep <- v %in% c(st$ref, st$case)
    cv <- if (adjust) .meta.cov.frame(st, keep) else NULL
    if (!is.null(cv)) keep[keep] <- cv$complete           # samples with a missing covariate are left out
    grp <- factor(ifelse(v[keep] %in% st$case, "Case", "Reference"), levels = c("Reference", "Case"))
    if (any(table(grp) < 2)) stop(sprintf("Study '%s' needs at least 2 Reference and 2 Case samples%s.", st$name,
                                          if (!is.null(cv) && any(!cv$complete)) " with complete covariate values" else ""))
    blk <- if (adjust && !is.null(st$block) && !is.na(st$block) && st$block %in% names(st$meta)) st$meta[[st$block]][keep] else NULL
    if (!is.null(blk)) {
      if (st$block %in% st$covars)
        stop(sprintf("Study '%s': '%s' cannot be both a covariate and the blocking factor; choose one.", st$name, st$block))
      if (!(st$block %in% .meta.block.options(st)))
        stop(sprintf("Study '%s': '%s' is not usable as a blocking factor: it needs at least 3 groups (e.g. subjects), most with 2 or more samples.", st$name, st$block))
    }
    if (!is.null(blk) && anyNA(blk)) stop(sprintf("Study '%s': the blocking factor '%s' has missing values.", st$name, st$block))
    list(X = X[, keep, drop = FALSE], grp = grp, scale = .meta.study.scale(st),
         cov = if (is.null(cv)) NULL else cv$df[cv$complete, , drop = FALSE], block = blk, name = st$name)
  })
  # features measured (>= 2 values per group) in every study
  ok.feat <- lapply(mats, function(m) {
    n.ref <- rowSums(is.finite(m$X[, m$grp == "Reference", drop = FALSE]))
    n.case <- rowSums(is.finite(m$X[, m$grp == "Case", drop = FALSE]))
    rownames(m$X)[n.ref >= 2 & n.case >= 2]
  })
  feats <- Reduce(intersect, ok.feat)
  if (length(feats) < 10) stop(sprintf("Only %d features are measured in every study.", length(feats)))
  fits <- lapply(names(mats), function(nm) {
    m <- mats[[nm]]
    X <- m$X[feats, , drop = FALSE]
    design <- .meta.cov.design(m)                # coefficient 2 = Case - Reference
    cor <- NA_real_
    if (m$scale == "counts") {
      X[!is.finite(X)] <- 0
      v <- voom(X, design)
      if (!is.null(m$block)) {   # limma guide: voom and duplicateCorrelation twice, the second voom aware of the block
        cor <- duplicateCorrelation(v, design, block = m$block)$consensus
        v <- voom(X, design, block = m$block, correlation = cor)
        cor <- duplicateCorrelation(v, design, block = m$block)$consensus
        fit <- lmFit(v, design, block = m$block, correlation = cor)
      } else fit <- lmFit(v, design)
      E <- v$E                                    # log2-CPM: the scale used when studies are merged
    } else {
      if (m$scale == "unlogged intensity") X <- log2(pmax(X, 0) + 1)
      if (!is.null(m$block)) { cor <- duplicateCorrelation(X, design, block = m$block)$consensus
                               fit <- lmFit(X, design, block = m$block, correlation = cor) }
      else fit <- lmFit(X, design)
      E <- X
    }
    fit <- eBayes(fit)
    list(fit = fit, n.ref = sum(m$grp == "Reference"), n.case = sum(m$grp == "Case"), E = E, grp = m$grp, scale = m$scale,
         covars = if (is.null(m$cov)) character(0) else colnames(m$cov), block.cor = cor)
  })
  names(fits) <- names(mats)
  list(features = feats, fits = fits)
}

# Covariate values of a study's compared samples: numeric for continuous columns, factors otherwise.
.meta.cov.frame <- function(st, keep) {
  cvs <- setdiff(intersect(if (is.null(st$covars)) character(0) else st$covars, names(st$meta)), st$factor)
  if (!length(cvs)) return(NULL)
  opts <- .meta.cov.options(st); types <- setNames(vapply(opts, function(o) o$type, ""), vapply(opts, function(o) o$name, ""))
  df <- as.data.frame(lapply(setNames(cvs, cvs), function(cn) {
    v <- st$meta[[cn]][keep]
    if (isTRUE(types[cn] == "cont")) suppressWarnings(as.numeric(v)) else factor(v)
  }), check.names = FALSE)
  list(df = df, complete = stats::complete.cases(df))
}

# Design: intercept + Case indicator (coefficient 2) + covariates. Stops when a covariate is
# confounded with the comparison or leaves too few residual degrees of freedom.
.meta.cov.design <- function(m) {
  if (is.null(m$cov) || !ncol(m$cov)) return(stats::model.matrix(~ m$grp))
  df <- m$cov
  df[] <- lapply(df, function(v) if (is.factor(v)) droplevels(v) else v)
  df <- df[, vapply(df, function(v) length(unique(v)) > 1, logical(1)), drop = FALSE]
  if (!ncol(df)) return(stats::model.matrix(~ m$grp))
  design <- stats::model.matrix(stats::as.formula(paste("~ grp +", paste(sprintf("`%s`", colnames(df)), collapse = " + "))),
                                data = cbind(grp = m$grp, df))
  if (qr(design)$rank < ncol(design)) {
    q0 <- qr(stats::model.matrix(~ m$grp))$rank
    bad <- colnames(df)[vapply(colnames(df), function(cn) {
      d <- stats::model.matrix(stats::as.formula(sprintf("~ grp + `%s`", cn)), data = cbind(grp = m$grp, df[, cn, drop = FALSE]))
      qr(d)$rank < ncol(d)
    }, logical(1))]
    stop(sprintf("Study '%s': %s cannot be adjusted for: %s.", m$name,
                 if (length(bad)) paste(sprintf("'%s'", bad), collapse = ", ") else "the covariates",
                 if (length(bad)) "it is completely confounded with the Reference/Case comparison" else "together they are redundant"))
  }
  if (nrow(design) - ncol(design) < 2)
    stop(sprintf("Study '%s': too many covariates for %d samples (fewer than 2 residual degrees of freedom).", m$name, nrow(design)))
  colnames(design)[2] <- "Case"
  design
}

# Settings that determine the per-study fits; the saved fits are reused only while these match.
.meta.prep.file <- "meta.prep.qs"
.meta.prep.signature <- function(ms) {
  list(settings = ms$settings, studies = lapply(ms$studies, function(st) list(
    name = st$name, factor = st$factor, ref = sort(st$ref), case = sort(st$case),
    covars = if (is.null(st$covars)) character(0) else st$covars, block = if (is.null(st$block)) NA_character_ else st$block,
    catCols = st$catCols, scaleSet = st$scaleSet,
    dim = dim(if (is.null(st$mapped)) st$data else st$mapped), ids = rownames(if (is.null(st$mapped)) st$data else st$mapped)[1:5])))
}
# The fits saved by MetaPerStudyAnalysis() when still current, else NULL.
.meta.prep.cached <- function(ms) {
  if (!file.exists(.meta.prep.file)) return(NULL)
  pc <- tryCatch(qs::qread(.meta.prep.file), error = function(e) NULL)
  if (is.null(pc) || !identical(pc$signature, .meta.prep.signature(ms))) return(NULL)
  pc$prep
}

#' Feature view on the per-study page, ported from ExpressAnalyst's PlotSelectedGene (meta-analysis
#' branch, plot_violin_utils.R): violin + points of one feature by Reference / Case, one panel per
#' study, from the saved per-study fits (analysed scale). Differences from ExpressAnalyst: each panel
#' has its own y axis (scales = "free"), since studies here are not merged onto one scale, and the
#' panel label adds the study's FDR. The feature is set first (MetaSetFeature) so the plotting
#' command, re-run for high-resolution export, carries no feature ID.
MetaSetFeature <- function(id) {
  prep <- .meta.prep.cached(.meta.get())
  if (is.null(prep)) { msg.vec <<- "Run the per-study analysis first."; return(0L) }
  if (!(id %in% prep$features)) { msg.vec <<- sprintf("Feature '%s' not found.", id); return(0L) }
  meta.feature.id <<- id
  1L
}

PlotMetaSelectedGene <- function(imgName, format = "png", dpi = 72) {
  suppressMessages({ require(ggplot2); require(Cairo) })
  ms <- .meta.get()
  prep <- .meta.prep.cached(ms)
  if (is.null(prep) || !exists("meta.feature.id")) { msg.vec <<- "Run the per-study analysis first."; return(0L) }
  gene.id <- meta.feature.id
  cmpdNm <- gene.id
  default.type <- if (is.null(ms$settings$idType)) "NA" else ms$settings$idType
  if (any(vapply(ms$studies, .meta.study.idtype, character(1), default = default.type) != "NA")) {
    data.org <<- ms$settings$org
    cmpdNm <- tryCatch(doEntrez2SymbolMapping(gene.id), error = function(e) gene.id)
  }
  imgName <- paste0(imgName, "dpi", dpi, ".", format)
  num <- length(prep$fits)
  h <- 420; w <- if (num <= 3) 630 else num * 170
  Cairo(file = imgName, width = w * dpi / 72, height = h * dpi / 72, type = format, bg = "white", dpi = dpi)

  nms <- names(prep$fits)
  lbls <- vapply(nms, function(nm) {
    f <- prep$fits[[nm]]
    fdr <- p.adjust(f$fit$p.value[, 2], "BH")[gene.id]
    sprintf("%s ( n= %d )\nFDR %s", abbreviate(nm, 16), ncol(f$E), format(signif(fdr, 2)))
  }, character(1))
  alldata <- do.call(rbind, lapply(nms, function(nm) {
    f <- prep$fits[[nm]]
    data.frame(Dataset = lbls[[nm]], value = as.numeric(f$E[gene.id, ]), Factor = as.character(f$grp), stringsAsFactors = FALSE)
  }))
  alldata$Dataset <- factor(alldata$Dataset, levels = unname(lbls))
  alldata$Factor <- factor(alldata$Factor, levels = c("Reference", "Case"))
  col <- tryCatch(unique(GetColorSchema(as.character(alldata$Factor))), error = function(e) c("#2563eb", "#dc2626"))

  p.time <- ggplot(alldata, aes(x = Factor, y = value, fill = Factor)) +
    theme_bw() +
    geom_violin(trim = FALSE, aes(color = Factor)) +
    geom_jitter(height = 0, width = 0.05, show.legend = FALSE) +
    scale_fill_manual(values = col) + scale_color_manual(values = col) +
    theme(axis.title.x = element_blank(),
          axis.text.x = element_blank(),
          plot.title = element_text(size = 11, hjust = 0.5, face = "bold"),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_blank()) +
    ggtitle(cmpdNm) +
    ylab("Expression (analysed scale)")
  p.time <- p.time + facet_wrap(~ Dataset, scales = "free")
  myplot <- p.time + theme(plot.margin = margin(t = 0.15, r = 0.25, b = 0.15, l = 0.25, "cm"), axis.text = element_text(size = 10))
  invisible(print(myplot))
  invisible(dev.off())
  1L
}

# Each study's values on the scale it is tested on (counts and unlogged intensities as log2), drawn as Harmonization's density plot.
PlotMetaDensity <- function(imgName, format = "png", dpi = 72) {
  suppressMessages({ require(ggplot2); require(Cairo) })
  S <- .meta.get()$studies
  if (!length(S)) { msg.vec <<- "Add studies first."; return(0L) }
  mats <- lapply(S, function(st) if (.meta.study.scale(st) %in% c("counts", "unlogged intensity")) log2(pmax(st$data, 0) + 1) else st$data)
  names(mats) <- vapply(S, function(st) st$name, character(1))
  dpi <- as.numeric(dpi)
  Cairo(file = paste0(imgName, "dpi", dpi, ".", format), width = 10, height = 6, type = format, bg = "white", unit = "in", dpi = dpi)
  invisible(print(.qc.density.plot(mats) + labs(colour = "Study")))
  invisible(dev.off())
  1L
}

# Each study's own PCA, as the page's maps (from MetaIntegrityCheck): Reference and Case in the maps' colours, possible
# outliers circled (Mahalanobis distance on PC1-PC2 beyond qchisq(0.975, 2), as PlotMultiPCA).
PlotMetaStudyPCA <- function(imgName, format = "png", dpi = 72) {
  suppressMessages({ require(ggplot2); require(Cairo) })
  q <- tryCatch(qs::qread(.meta.qcplot.file), error = function(e) NULL)
  if (is.null(q) || !length(q$studies)) { msg.vec <<- "Run the integrity check first."; return(0L) }
  df <- do.call(rbind, lapply(q$studies, function(p) {
    sc <- cbind(p$x, p$y); S <- stats::cov(sc)
    out <- if (nrow(sc) > 3 && det(S) > 0) stats::mahalanobis(sc, colMeans(sc), S) > stats::qchisq(0.975, 2) else FALSE
    data.frame(View = sprintf("%s\nPC1 %s%%, PC2 %s%%", p$name, p$pct[1], p$pct[2]), PC1 = p$x, PC2 = p$y,
               Group = q$meta[p$id, "Group"], out = out)
  }))
  df$View <- factor(df$View, levels = unique(df$View))
  nc <- min(4, length(q$studies)); nr <- ceiling(length(q$studies) / nc)
  g <- ggplot(df, aes(PC1, PC2, colour = Group)) +
    geom_point(size = 2.6, alpha = 0.8) +
    geom_point(data = df[df$out, , drop = FALSE], shape = 1, size = 5, stroke = 1.1, colour = "#1e3c4a") +
    facet_wrap(~ View, scales = "free", ncol = nc) +
    scale_colour_manual(values = c(Reference = "#0288D1", Case = "#F57C00"), drop = FALSE) +
    theme_bw() +
    theme(aspect.ratio = 1, panel.grid.minor = element_blank(), strip.text = element_text(size = 10.5), legend.position = "bottom")
  dpi <- as.numeric(dpi)
  Cairo(file = paste0(imgName, "dpi", dpi, ".", format), width = 3.2 * nc + 0.6, height = 3.5 * nr + 0.8, type = format, bg = "white", unit = "in", dpi = dpi)
  invisible(print(g))
  invisible(dev.off())
  1L
}

# How many studies measure each feature (the page's Feature overlap), from MetaIntegrityCheck.
PlotMetaOverlap <- function(imgName, format = "png", dpi = 72) {
  suppressMessages({ require(ggplot2); require(Cairo) })
  q <- tryCatch(qs::qread(.meta.qcplot.file), error = function(e) NULL)
  if (is.null(q) || is.null(q$overlap)) { msg.vec <<- "Run the integrity check first."; return(0L) }
  k <- vapply(q$overlap$inK, function(r) r$k, numeric(1))
  lab <- ifelse(k == q$n, paste("All", q$n), paste(k, "of", q$n))
  df <- data.frame(In = factor(lab, levels = lab), n = vapply(q$overlap$inK, function(r) r$n, numeric(1)), all = k == q$n)
  g <- ggplot(df, aes(In, n, fill = all)) +
    geom_col(width = 0.7) +
    scale_fill_manual(values = c(`TRUE` = "#2563eb", `FALSE` = "#94a3b8"), guide = "none") +
    labs(x = "Present in", y = "Features", title = "Studies measuring each feature") +
    theme_bw() +
    theme(text = element_text(size = 13), panel.grid.major.x = element_blank(), plot.title = element_text(hjust = 0.5, size = 13))
  dpi <- as.numeric(dpi)
  Cairo(file = paste0(imgName, "dpi", dpi, ".", format), width = 8, height = 4.5, type = format, bg = "white", unit = "in", dpi = dpi)
  invisible(print(g))
  invisible(dev.off())
  1L
}

# Static PCA of all samples pooled, before and after ComBat (two square panels; one if ComBat could
# not run), from the scores saved by MetaIntegrityCheck(), after ExpressAnalyst's PlotMetaPCA.
# colorBy / shapeBy: a column of the pooled metadata (Group, Study, Group label, shared columns), or
# "none". Numeric columns get a continuous colour scale.
PlotMetaPooledPCA <- function(imgName, format = "png", dpi = 72, colorBy = "Group", shapeBy = "Study") {
  suppressMessages({ require(ggplot2); require(Cairo) })
  p <- tryCatch(qs::qread(.meta.pooled.file), error = function(e) NULL)
  if (is.null(p) || is.null(p$before)) { msg.vec <<- "Run the integrity check first."; return(0L) }
  md <- if (is.null(p$meta)) data.frame(Group = p$group, Study = p$study, check.names = FALSE) else p$meta
  if (!colorBy %in% names(md)) colorBy <- "none"
  if (!shapeBy %in% names(md)) shapeBy <- "none"
  dpi <- as.numeric(dpi)
  imgName <- paste0(imgName, "dpi", dpi, ".", format)
  panels <- list(before = "Before ComBat", after = "After ComBat")
  panels <- panels[!vapply(p[names(panels)], is.null, logical(1))]
  lbl <- vapply(names(panels), function(k) sprintf("%s\nPC1 %s%%, PC2 %s%%", panels[[k]], p[[k]]$var[1], p[[k]]$var[2]), character(1))

  lvl <- function(v, first = NULL) factor(ifelse(is.na(v), "(missing)", v), levels = unique(c(first, sort(unique(v[!is.na(v)])), if (anyNA(v)) "(missing)")))
  as.num <- function(v) suppressWarnings(as.numeric(v))
  col.v <- if (colorBy == "none") NULL else md[[colorBy]]
  col.num <- !is.null(col.v) && !anyNA(as.num(col.v[!is.na(col.v)])) && length(unique(col.v[!is.na(col.v)])) > 8
  first <- function(cl) switch(cl, Group = c("Reference", "Case"), Study = unique(p$study), NULL)
  df <- do.call(rbind, lapply(names(panels), function(k) data.frame(View = lbl[[k]], PC1 = p[[k]]$x, PC2 = p[[k]]$y)))
  df$View <- factor(df$View, levels = unname(lbl))
  rep2 <- function(v) rep(v, length(panels))
  if (!is.null(col.v)) df$Colour <- rep2(if (col.num) as.num(col.v) else as.character(lvl(col.v, first(colorBy))))
  if (!is.null(col.v) && !col.num) df$Colour <- factor(df$Colour, levels = levels(lvl(col.v, first(colorBy))))
  shp.v <- if (shapeBy == "none") NULL else md[[shapeBy]]
  shapes <- c(16, 17, 15, 18, 1, 2, 0, 5, 6, 3, 4, 8, 7, 9, 10, 12, 13, 14)
  if (!is.null(shp.v) && nlevels(lvl(shp.v)) > length(shapes)) { shp.v <- NULL; shapeBy <- "none" }
  if (!is.null(shp.v)) df$Shape <- factor(rep2(as.character(lvl(shp.v, first(shapeBy)))), levels = levels(lvl(shp.v, first(shapeBy))))

  m <- list(x = quote(PC1), y = quote(PC2))
  if (!is.null(col.v)) m$colour <- quote(Colour)
  if (!is.null(shp.v)) m$shape <- quote(Shape)
  pt <- list(size = 2.6, stroke = 1, alpha = 0.8)
  if (is.null(col.v)) pt$colour <- "#334155"
  g <- ggplot(df, do.call(aes, m)) +
    do.call(geom_point, pt) +
    facet_wrap(~ View, scales = "free", nrow = 1) +
    theme_bw() +
    theme(aspect.ratio = 1, panel.grid.minor = element_blank(), strip.text = element_text(size = 10.5),
          legend.position = "right", legend.text = element_text(size = 9.5))
  if (!is.null(col.v)) g <- g + labs(colour = colorBy)
  if (!is.null(shp.v)) g <- g + labs(shape = shapeBy)
  if (!is.null(col.v)) {
    if (col.num) g <- g + scale_colour_viridis_c(na.value = "#cbd5e1")
    else {
      pal <- c("#2563eb", "#dc2626", "#16a34a", "#d97706", "#7c3aed", "#0891b2", "#db2777", "#65a30d", "#475569", "#ea580c")
      lv <- levels(df$Colour)
      cols <- if (length(lv) <= length(pal)) pal[seq_along(lv)] else grDevices::hcl.colors(length(lv), "Dark 3")
      names(cols) <- lv
      if ("(missing)" %in% lv) cols[["(missing)"]] <- "#cbd5e1"
      g <- g + scale_colour_manual(values = cols)
    }
  }
  if (!is.null(shp.v)) g <- g + scale_shape_manual(values = shapes[seq_len(nlevels(df$Shape))])
  w <- if (length(panels) == 2) 9.5 else 5.8
  Cairo(file = imgName, width = w, height = 4.8, type = format, bg = "white", unit = "in", dpi = dpi)
  invisible(print(g))
  invisible(dev.off())
  1L
}

#' Per-study analysis (required step before combining): limma in each study, Case vs Reference,
#' with the chosen covariates / blocking factor. Saves the fits for PerformMetaAnalysis() and
#' writes jsonName: per study counts, a PCA of its samples, volcano points and -- when adjusted --
#' the comparison with the unadjusted model. Returns 1, or 0 when a model cannot be fitted.
MetaPerStudyAnalysis <- function(jsonName = "meta_perstudy.json", BHth = 0.05) {
  msg.vec <<- character(0)
  ms <- .meta.get()
  unlink(.meta.prep.file)
  adj <- tryCatch(.meta.prepare(ms, adjust = TRUE), error = function(e) { msg.vec <<- conditionMessage(e); NULL })
  if (is.null(adj)) {
    jsonlite::write_json(list(ok = FALSE, BHth = BHth, error = msg.vec, studies = list()), jsonName, auto_unbox = TRUE, null = "null")
    return(0L)
  }
  anyAdj <- any(vapply(ms$studies, function(st) length(st$covars) > 0 || isTRUE(!is.na(st$block) && nzchar(st$block)), logical(1)))
  un <- if (anyAdj) tryCatch(.meta.prepare(ms, adjust = FALSE), error = function(e) NULL) else adj
  qs::qsave(list(signature = .meta.prep.signature(ms), prep = adj), .meta.prep.file)

  # feature labels (gene symbols when IDs were mapped to Entrez), for the per-study tables
  feats <- adj$features; labels <- feats
  default.type <- if (is.null(ms$settings$idType)) "NA" else ms$settings$idType
  if (any(vapply(ms$studies, .meta.study.idtype, character(1), default = default.type) != "NA")) {
    data.org <<- ms$settings$org
    labels <- tryCatch(doEntrez2SymbolMapping(feats), error = function(e) feats)
  }
  names(labels) <- feats
  base <- sub("\\.json$", "", jsonName)

  # agreement between studies: rank correlation of the per-study moderated t. Negative = the
  # differences run the opposite way (Reference and Case swapped?) -- a MetaQC-style consistency
  # check (Kang, Sibille & Tseng 2012, CQCg).
  agreement <- NULL; anotes <- list()
  if (length(adj$fits) >= 2) {
    Tm <- sapply(adj$fits, function(f) f$fit$t[, 2])
    R <- suppressWarnings(stats::cor(Tm, method = "spearman", use = "pairwise.complete.obs"))
    R[!is.finite(R)] <- 0
    k <- ncol(R)
    med <- vapply(seq_len(k), function(i) stats::median(R[i, -i]), numeric(1)); names(med) <- colnames(R)
    for (nm in names(med)) {
      if (med[[nm]] < -0.1)
        anotes[[length(anotes) + 1]] <- list(level = "warn", study = nm, text = sprintf(
          "Its differences run opposite to %s (rank correlation of t-statistics %.2f). Check that Reference and Case are not swapped (step 3 on the studies page).",
          if (k == 2) "the other study" else "the other studies", med[[nm]]))
      else if (k > 2 && med[[nm]] < 0.1)
        anotes[[length(anotes) + 1]] <- list(level = "info", study = nm, text = sprintf(
          "Agrees only weakly with the other studies (median rank correlation of t-statistics %.2f). It may be underpowered or measure a different effect; check heterogeneity after the meta-analysis.", med[[nm]]))
    }
    agreement <- list(studies = colnames(R), r = lapply(seq_len(k), function(i) round(unname(R[i, ]), 3)), notes = anotes)
  }

  studies <- lapply(names(ms$studies), function(nm) {
    st <- ms$studies[[nm]]
    f <- adj$fits[[nm]]
    covs <- f$covars
    blk <- if (is.null(st$block) || is.na(st$block)) "" else st$block
    out <- list(name = nm, covariates = I(covs), block = blk, scale = f$scale, nRef = f$n.ref, nCase = f$n.case,
                nFeatures = length(adj$features), notes = list())
    note <- function(level, text) out$notes[[length(out$notes) + 1]] <<- list(level = level, text = text)
    p <- f$fit$p.value[, 2]; lfc <- f$fit$coefficients[, 2]; q <- p.adjust(p, "BH")
    sig <- q <= BHth
    # full per-study table (limma), sorted by p
    tt <- data.frame(Feature = names(p), Label = unname(labels[names(p)]), logFC = signif(lfc, 5),
                     AveExpr = signif(f$fit$Amean, 5), t = signif(f$fit$t[, 2], 5), P.Value = signif(p, 5), FDR = signif(q, 5),
                     check.names = FALSE, stringsAsFactors = FALSE)
    out$csv <- sprintf("%s_%s.csv", base, gsub("[^A-Za-z0-9._-]", "_", nm))
    utils::write.csv(tt[order(tt$P.Value), , drop = FALSE], out$csv, row.names = FALSE)
    out$nSig <- sum(sig, na.rm = TRUE); out$nUp <- sum(sig & lfc > 0, na.rm = TRUE); out$nDown <- sum(sig & lfc < 0, na.rm = TRUE)
    # shape of the p-value distribution (not plotted): a spike near 0 over a flat background is healthy;
    # a hump or a pile near 1 is not
    h <- graphics::hist(p, breaks = seq(0, 1, 0.05), plot = FALSE)$counts
    out$pi0 <- round(tryCatch(limma::propTrueNull(p[is.finite(p)]), error = function(e) NA_real_), 3)
    mid <- stats::median(h[6:18])
    if (sum(h) >= 500 && mid >= 10) {   # too few features per bin otherwise: the shape is noise
      if (h[20] > 2 * mid)
        note("info", "P-values pile up near 1. This can indicate a misspecified model (e.g. outlier samples, a missing covariate or block, or data on the wrong scale); worth a look at the study's samples.")
      else if (max(h[6:18]) > 2.5 * mid && h[1] < 1.5 * mid)
        note("info", "The p-values have a hump away from 0, which can indicate a normalization or sample problem in this study.")
    }
    # PCA of the study's compared samples: shows outliers, mislabelled samples or a hidden batch inside the study
    pc <- tryCatch(.meta.study.pca(f), error = function(e) NULL)
    if (!is.null(pc)) {
      out$pca <- pc
      # possible outliers: unusually far from their own group's centre on PC1-2
      # (distance > Q3 + 3 IQR of the group's distances; groups of 5 or more only)
      xy <- cbind(pc$x, pc$y); isfar <- logical(nrow(xy))
      for (gl in unique(pc$group)) {
        ix <- which(pc$group == gl); if (length(ix) < 5) next
        dd <- sqrt(rowSums(sweep(xy[ix, , drop = FALSE], 2, apply(xy[ix, , drop = FALSE], 2, stats::median))^2))
        q <- stats::quantile(dd, c(0.25, 0.75)); isfar[ix] <- dd > q[2] + 3 * (q[2] - q[1])
      }
      far <- pc$sample[isfar]
      if (length(far)) note("info", sprintf("Possible outlier sample%s in the PCA: %s. Check %s before relying on this study.",
                                            if (length(far) > 1) "s" else "", paste(head(far, 5), collapse = ", "), if (length(far) > 1) "them" else "it"))
    }
    if (out$nSig == 0) note("info", "No feature is significant in this study on its own; it can still contribute to the combined analysis.")
    if (f$n.ref < 3 || f$n.case < 3) note("info", sprintf("Small groups (%d reference, %d case): the estimates are imprecise.", f$n.ref, f$n.case))
    # volcano: all significant + an even sample of the rest (max ~3000 points)
    o <- order(p); k <- length(p)
    take <- sort(unique(c(o[seq_len(min(1500, k))], round(seq(1, k, length.out = min(1500, k))))))
    out$volcano <- list(x = round(unname(lfc[take]), 3), y = round(-log10(unname(p[take])), 3), sig = unname(sig[take]),
                        id = names(p)[take], label = unname(labels[names(p)[take]]))
    out$adjusted <- length(covs) > 0 || !is.na(f$block.cor)
    if (!is.na(f$block.cor)) note("info", sprintf("Within-block correlation (%s): %.2f.", blk, f$block.cor))
    if (out$adjusted && !is.null(un)) {
      fu <- un$fits[[nm]]
      pu <- fu$fit$p.value[, 2]
      common <- intersect(names(pu), names(p))
      su <- p.adjust(pu, "BH")[common] <= BHth; sa <- q[common] <= BHth
      out$nSigUnadj <- sum(su, na.rm = TRUE); out$nUnadj <- fu$n.ref + fu$n.case
      out$adjOnly <- sum(!su & sa, na.rm = TRUE); out$unadjOnly <- sum(su & !sa, na.rm = TRUE)
      if (f$n.ref + f$n.case < out$nUnadj) note("warn", sprintf("%d samples with a missing covariate value are left out.", out$nUnadj - f$n.ref - f$n.case))
      v <- st$meta[[st$factor]]; keep <- v %in% c(st$ref, st$case); g <- v[keep] %in% st$case
      cvf <- .meta.cov.frame(st, keep)
      if (!is.null(cvf)) for (cn in colnames(cvf$df)) {
        x <- cvf$df[[cn]]; ok <- !is.na(x)
        pv <- tryCatch(if (is.numeric(x)) stats::wilcox.test(x[ok & g], x[ok & !g], exact = FALSE)$p.value
                       else { tb <- table(droplevels(x[ok]), g[ok])   # exact test; chi-squared only if the table is too large
                              tryCatch(stats::fisher.test(tb, workspace = 2e7)$p.value,
                                       error = function(e) suppressWarnings(stats::chisq.test(tb)$p.value)) },
                       error = function(e) NA_real_)
        if (isTRUE(pv < 0.05))
          note("warn", sprintf("'%s' differs between Reference and Case (p = %.2g). Adjusting removes its confounding if it influences both, but removes part of the real effect if it is a consequence of the condition.", cn, pv))
      }
      if (f$n.ref + f$n.case < 30 && length(covs) > 1)
        note("info", sprintf("With %d samples, adjusting for more than one covariate costs a lot of power.", f$n.ref + f$n.case))
      oo <- order(pmin(pu[common], p[common]))
      tk <- common[sort(unique(c(oo[seq_len(min(1500, length(oo)))], round(seq(1, length(common), length.out = min(1500, length(common)))))))]
      out$adjScatter <- list(x = round(-log10(pu[tk]), 3), y = round(-log10(p[tk]), 3),
                             sig = ifelse(su[tk] & sa[tk], "both", ifelse(sa[tk], "adj", ifelse(su[tk], "unadj", "none"))))
    }
    out
  })
  replication <- tryCatch(.meta.replication(adj, BHth), error = function(e) list(error = conditionMessage(e)))
  jsonlite::write_json(list(ok = TRUE, BHth = BHth, nFeatures = length(adj$features), agreement = agreement, replication = replication, studies = studies),
                       jsonName, auto_unbox = TRUE, na = "null", null = "null", digits = NA)
  1L
}

# ---- replication: does the whole-profile effect replicate, and do the individual markers? ----
# Diet-microbiome cohorts typically show both at once: the condition shifts the whole profile in
# every study, yet only a few of each study's significant features recur in the others. Per study,
# PERMANOVA R2 of Case vs Reference (Euclidean on the analysed scale; covariates not included);
# pooled, the same after the study term, permuting within studies. Per pair of studies, how many
# of A's significant features are also significant in B in the same direction, against chance, and
# the log fold changes of both for a concordance scatter. Per feature, in how many studies it is
# significant in the same direction.
.meta.replication <- function(prep, BHth = 0.05, perm = 999) {
  fits <- prep$fits; feats <- prep$features; nms <- names(fits); K <- length(nms)
  set.seed(1)
  perma <- function(E, grp, strata = NULL, extra = NULL) {
    E <- E[apply(E, 1, function(x) all(is.finite(x))), , drop = FALSE]
    if (nrow(E) < 2) return(NULL)
    d <- stats::dist(t(E))
    m <- if (is.null(extra)) data.frame(grp = grp) else data.frame(study = extra, grp = grp)
    pm <- if (is.null(strata)) perm else permute::how(nperm = perm, blocks = strata)
    fit <- vegan::adonis2(d ~ ., data = m, permutations = pm, by = "terms")
    list(r2 = signif(fit$R2[rownames(fit) == "grp"], 4), p = signif(fit$`Pr(>F)`[rownames(fit) == "grp"], 3), n = ncol(E), features = nrow(E))
  }
  studies <- lapply(nms, function(nm) {
    f <- fits[[nm]]; r <- tryCatch(perma(f$E[feats, , drop = FALSE], f$grp), error = function(e) NULL)
    c(list(name = nm), if (is.null(r)) list(r2 = NULL, p = NULL) else r)
  })
  P <- .meta.pool(prep)
  pooled <- tryCatch(perma(P$X, P$grp, strata = P$study, extra = P$study), error = function(e) NULL)

  lfc <- sapply(fits, function(f) f$fit$coefficients[feats, 2])
  q <- sapply(fits, function(f) p.adjust(f$fit$p.value[feats, 2], "BH"))
  sig <- q <= BHth; sig[is.na(sig)] <- FALSE
  up <- sig & lfc > 0; dn <- sig & lfc < 0
  pairs <- list()
  for (i in seq_len(K)) for (j in seq_len(K)) {
    if (i >= j) next
    a <- nms[i]; b <- nms[j]
    both <- sig[, a] & sig[, b]; same <- both & sign(lfc[, a]) == sign(lfc[, b])
    nA <- sum(sig[, a]); nB <- sum(sig[, b]); N <- length(feats)
    # expected overlap in the same direction if the two studies' hits were unrelated
    expd <- (sum(up[, a]) * sum(up[, b]) + sum(dn[, a]) * sum(dn[, b])) / N
    o <- order(-(sig[, a] | sig[, b]), stats::runif(N))
    take <- o[seq_len(min(N, 2500))]
    cls <- ifelse(same, "same", ifelse(both, "opposite", ifelse(sig[, a], "a", ifelse(sig[, b], "b", "none"))))
    pairs[[length(pairs) + 1]] <- list(a = a, b = b, nA = nA, nB = nB, both = sum(both), same = sum(same), opposite = sum(both & !same),
      expected = round(expd, 1), rho = round(suppressWarnings(stats::cor(lfc[, a], lfc[, b], method = "spearman", use = "complete.obs")), 3),
      scatter = list(x = round(unname(lfc[take, a]), 3), y = round(unname(lfc[take, b]), 3), cls = unname(cls[take]), id = feats[take]))
  }
  kc <- pmax(rowSums(up), rowSums(dn))
  list(perm = perm, studies = studies, pooled = pooled, pairs = pairs,
       consistent = lapply(seq_len(K), function(k) list(k = k, n = sum(kc == k))), nFeatures = length(feats))
}

# ---- direct merging (pooled samples) ----
# All studies' samples in one matrix, on the analysed scale (log2; log2-CPM for counts),
# restricted to the features measured in every study.
.meta.pool <- function(prep) {
  nms <- names(prep$fits)
  X <- do.call(cbind, lapply(prep$fits, function(f) f$E[prep$features, , drop = FALSE]))
  study <- factor(rep(nms, vapply(prep$fits, function(f) ncol(f$E), integer(1))), levels = nms)
  grp <- factor(unlist(lapply(prep$fits, function(f) as.character(f$grp))), levels = c("Reference", "Case"))
  colnames(X) <- make.unique(paste(study, colnames(X), sep = ":"))
  list(X = X, study = study, grp = grp)
}

# ComBat (sva) location/scale adjustment per study, keeping the Reference/Case difference in the
# model. Features with no variance inside a study cannot be adjusted and are left as they are.
.meta.combat <- function(P) {
  ok <- apply(P$X, 1, function(x) all(tapply(x, P$study, function(v) stats::var(v, na.rm = TRUE) > 0)) && all(is.finite(x)))
  ok[is.na(ok)] <- FALSE
  if (sum(ok) < 2) stop("ComBat needs features that vary within every study.")
  Xc <- P$X
  Xc[ok, ] <- suppressMessages(sva::ComBat(dat = P$X[ok, , drop = FALSE], batch = P$study,
                                           mod = stats::model.matrix(~ P$grp), par.prior = TRUE, prior.plots = FALSE))
  attr(Xc, "nAdjusted") <- sum(ok)
  Xc
}

# First two principal components of samples (features centred, not scaled).
# PCA of one study's compared samples (analysed scale, 1,000 most variable features): the per-study page and Harmonization's maps
.meta.study.pca <- function(f) {
  E <- f$E[, , drop = FALSE]; E <- E[apply(E, 1, function(x) all(is.finite(x))), , drop = FALSE]
  v <- apply(E, 1, stats::var); E <- E[order(v, decreasing = TRUE)[seq_len(min(1000, nrow(E)))], , drop = FALSE]
  pr <- stats::prcomp(t(E), center = TRUE, scale. = FALSE, rank. = 2)
  list(x = round(unname(pr$x[, 1]), 3), y = round(unname(pr$x[, 2]), 3),
       var = round(100 * pr$sdev[1:2]^2 / sum(pr$sdev^2), 1), group = as.character(f$grp), sample = colnames(E))
}

.meta.pca2 <- function(X) {
  X <- X[apply(X, 1, function(x) all(is.finite(x)) && stats::var(x) > 0), , drop = FALSE]
  pc <- stats::prcomp(t(X), center = TRUE, scale. = FALSE, rank. = 2)
  ve <- 100 * pc$sdev^2 / sum(pc$sdev^2)
  list(x = round(unname(pc$x[, 1]), 4), y = round(unname(pc$x[, 2]), 4), var = round(ve[1:2], 1))
}

# Pooled limma on the merged samples: study as a covariate ("cov"), or ComBat-corrected data ("combat").
.meta.merge.fit <- function(P, how = c("cov", "combat")) {
  how <- match.arg(how)
  if (how == "combat") { X <- .meta.combat(P); design <- stats::model.matrix(~ P$grp) }
  else { X <- P$X; design <- stats::model.matrix(~ P$grp + P$study) }
  fit <- limma::eBayes(limma::lmFit(X, design))
  list(t = fit$t[, 2], p = fit$p.value[, 2], logFC = fit$coefficients[, 2], df = fit$df.prior + fit$df.residual,
       n.ref = sum(P$grp == "Reference"), n.case = sum(P$grp == "Case"))
}

# Random effects with the Hartung-Knapp-Sidik-Jonkman adjustment: DerSimonian-Laird weights, the
# pooled estimate's variance from the weighted residuals, and a t distribution with k - 1 df. With
# few studies the plain DerSimonian-Laird z-test is too liberal (IntHout, Ioannidis & Borm 2014).
# Unmodified form, as recommended there: flooring the scaling factor at 1 (the "modified" HKSJ)
# made the test far too conservative with 3 studies (null rejection ~0.0001 at alpha 0.05).
# Offered as an option, not the default: with 2-3 studies its t test on k - 1 df cannot reach
# p-values that survive FDR correction over thousands of features (0 hits on the examples).
.meta.hksj <- function(g, vg) {
  ce <- combineES(g, vg, 1, "rem")
  w <- ce$Weights; mu <- ce$PooledEffectSize
  kk <- rowSums(is.finite(g) & is.finite(vg))
  df <- pmax(kk - 1, 1)
  q <- rowSums(w * (g - mu)^2, na.rm = TRUE) / df
  se <- sqrt(q / rowSums(w, na.rm = TRUE))
  list(mu = mu, se = se, t = mu / se, p = 2 * stats::pt(-abs(mu / se), df = df), crit = stats::qt(0.975, df))
}

# Per-study logFC, moderated t, one-sided p and BH-adjusted p (coefficient "Case").
.meta.study.stats <- function(f) {
  fit <- f$fit
  t <- fit$t[, 2]; df <- fit$df.prior + fit$df.residual
  list(logFC = fit$coefficients[, 2], t = t, df = df,
       p = fit$p.value[, 2], fdr = p.adjust(fit$p.value[, 2], "BH"),
       p1 = pt(t, df = df))     # one-sided, as in ExpressAnalyst's PerformPvalCombination
}

#' Statistical meta-analysis across the uploaded studies (Reference vs Case in each).
#' @param method "stouffer" or "fisher" (combine p-values), "rem" or "fem" (combine effect sizes),
#'   "merge_cov" or "merge_combat" (merge the samples: pooled limma with study as a covariate,
#'   or on ComBat-corrected data)
#' @param BHth FDR threshold for calling features significant
#' @param jsonName results summary for the page
#' @return number of significant features (>= 0), or -1 on error (msg.vec)
PerformMetaAnalysis <- function(method = "rem", BHth = 0.05, jsonName = "meta_result.json") {
  msg.vec <<- character(0)
  ms <- .meta.get()
  prep <- .meta.prep.cached(ms)     # the fits reviewed in the per-study step
  if (is.null(prep)) prep <- tryCatch(.meta.prepare(ms), error = function(e) { msg.vec <<- conditionMessage(e); NULL })
  if (is.null(prep)) return(-1L)
  feats <- prep$features
  nms <- names(prep$fits)
  st <- lapply(prep$fits, .meta.study.stats)
  k <- length(nms)

  # effect sizes (unbiased Hedges' g) for every method: forest plots + heterogeneity
  ES <- array(dim = c(length(feats), 4, k))
  for (i in seq_len(k)) {
    f <- prep$fits[[i]]
    ES[, , i] <- effectsize(st[[i]]$t, (f$n.ref * f$n.case) / (f$n.ref + f$n.case), st[[i]]$df)
  }
  g <- matrix(ES[, 3, ], ncol = k); vg <- matrix(ES[, 4, ], ncol = k)
  dimnames(g) <- dimnames(vg) <- list(feats, nms)
  Q <- f.Q.NA(g, vg)
  I2 <- ifelse(Q > 0, pmax(0, (Q - (k - 1)) / Q), 0)
  Qp <- pchisq(Q, df = k - 1, lower.tail = FALSE)

  if (method %in% c("stouffer", "fisher")) {
    nrep <- vapply(prep$fits, function(f) f$n.ref + f$n.case, numeric(1))
    cp <- combinePvals(lapply(st, function(s) s$p1), nrep, BHth, method)
    stat <- cp$CombinedStat; fdr <- cp$CombinedP
    stat[is.infinite(stat)] <- sign(stat[is.infinite(stat)]) * max(abs(stat[is.finite(stat)])) * 2
    fdr[fdr == 0] <- min(fdr[fdr > 0]) / 2
    # effect size shown alongside (random effects); significance comes from the p-values
    ce <- combineES(g, vg, BHth, "rem")
    pooled <- ce$PooledEffectSize; pooled.se <- sqrt(1 / rowSums(ce$Weights, na.rm = TRUE))
  } else if (method %in% c("merge_cov", "merge_combat")) {
    mf <- tryCatch(.meta.merge.fit(.meta.pool(prep), sub("^merge_", "", method)),
                   error = function(e) { msg.vec <<- paste("Direct merging failed:", conditionMessage(e)); NULL })
    if (is.null(mf)) return(-1L)
    stat <- mf$t; fdr <- p.adjust(mf$p, "BH")
    # effect size of the merged comparison on the same scale as the per-study ones (Hedges' g)
    em <- effectsize(mf$t, (mf$n.ref * mf$n.case) / (mf$n.ref + mf$n.case), mf$df)
    pooled <- em[, "dprime"]; pooled.se <- sqrt(em[, "vardprime"])
  } else if (method == "rem_hk") {
    hk <- .meta.hksj(g, vg)
    stat <- hk$t; fdr <- p.adjust(hk$p, "BH"); pooled <- hk$mu; pooled.se <- hk$se; ci.mult <- hk$crit
  } else {                                     # "rem" (DerSimonian-Laird, z-test) or "fem"
    method.es <- method
    ce <- combineES(g, vg, BHth, method.es)
    stat <- ce$TestStatistic; pooled <- ce$PooledEffectSize
    pooled.se <- sqrt(1 / rowSums(ce$Weights, na.rm = TRUE))
    fdr <- p.adjust(2 * pnorm(-abs(stat)), "BH")
  }
  names(stat) <- names(fdr) <- names(pooled) <- feats
  if (!exists("ci.mult", inherits = FALSE)) ci.mult <- stats::qnorm(0.975)
  ci.mult <- rep_len(ci.mult, length(feats))

  lfc <- sapply(st, function(s) s$logFC); sfdr <- sapply(st, function(s) s$fdr)
  dimnames(lfc) <- dimnames(sfdr) <- list(feats, nms)
  labels <- feats
  default.type <- if (is.null(ms$settings$idType)) "NA" else ms$settings$idType
  if (any(vapply(ms$studies, .meta.study.idtype, character(1), default = default.type) != "NA")) {
    data.org <<- ms$settings$org
    labels <- tryCatch(doEntrez2SymbolMapping(feats), error = function(e) feats)
  }

  sig.meta <- feats[fdr <= BHth]
  sig.ind <- lapply(nms, function(nm) feats[sfdr[, nm] <= BHth])
  names(sig.ind) <- nms
  any.ind <- unique(unlist(sig.ind))
  gained <- setdiff(sig.meta, any.ind)   # significant only after combining
  lost <- setdiff(any.ind, sig.meta)     # significant in a study, not overall
  # direction agreement: studies with the same logFC sign as the combined statistic
  agree <- rowSums(sign(lfc) == sign(stat), na.rm = TRUE)

  tab <- data.frame(id = feats, label = labels, stat = stat, pooledES = pooled, pooledSE = pooled.se, ciMult = ci.mult,
                    fdr = fdr, I2 = I2, Qp = Qp, agree = agree, check.names = FALSE, stringsAsFactors = FALSE)
  tab <- tab[order(tab$fdr, -abs(tab$stat)), , drop = FALSE]

  # recorded for the analysis summary (meta.set.qs holds only the study list); a subgroup test of an earlier run no longer applies
  unlink("meta.moderator.qs")
  tryCatch(qs::qsave(list(method = method, fdr = BHth, nStudies = k, nFeatures = length(feats), nSig = length(sig.meta),
                          nGained = length(gained), nLost = length(lost), nHet = sum(tab$fdr <= BHth & tab$I2 > 0.5),
                          studies = lapply(setNames(nms, nms), function(nm) {
                            f <- prep$fits[[nm]]
                            list(nRef = f$n.ref, nCase = f$n.case, nSig = length(sig.ind[[nm]]), covariates = f$covars,
                                 blocked = !is.na(f$block.cor), scale = f$scale)
                          })),
                     "meta.result.qs"), error = function(e) NULL)

  out.csv <- data.frame(Feature = tab$id, Label = tab$label,
                        CombinedStat = signif(tab$stat, 5),
                        PooledEffectSize = signif(tab$pooledES, 5),
                        CI95_Low = signif(tab$pooledES - tab$ciMult * tab$pooledSE, 5),
                        CI95_High = signif(tab$pooledES + tab$ciMult * tab$pooledSE, 5),
                        FDR = signif(tab$fdr, 5), I2 = round(tab$I2, 3), HeterogeneityP = signif(tab$Qp, 5),
                        StudiesAgreeing = tab$agree,
                        signif(lfc[tab$id, , drop = FALSE], 5), signif(sfdr[tab$id, , drop = FALSE], 5),
                        check.names = FALSE)
  colnames(out.csv)[-(1:10)] <- c(paste0(nms, "_logFC"), paste0(nms, "_FDR"))
  csvName <- sub("\\.json$", ".csv", jsonName)      # per-run name, like the JSON
  utils::write.csv(out.csv, csvName, row.names = FALSE)

  scales <- unname(vapply(prep$fits, function(f) f$scale, character(1)))
  qs::qsave(list(method = method, BHth = BHth, features = feats, g = g, vg = vg, lfc = lfc, sfdr = sfdr, scales = scales,
                 tab = tab, nms = nms, n = lapply(prep$fits, function(f) c(ref = f$n.ref, case = f$n.case))),
            .meta.res.file)

  method.label <- c(stouffer = "Combined p-values (Stouffer)", fisher = "Combined p-values (Fisher)",
                    rem = "Combined effect sizes (random effects)", rem_hk = "Combined effect sizes (random effects, Hartung-Knapp)",
                    fem = "Combined effect sizes (fixed effects)",
                    merge_cov = "Direct merging (study as covariate)", merge_combat = "Direct merging (ComBat-corrected)")[[method]]
  top <- head(tab, 2000)
  res <- list(
    method = method, methodLabel = method.label, BHth = BHth, nFeatures = length(feats), nStudies = k, csv = csvName,
    scales = unname(vapply(prep$fits, function(f) f$scale, character(1))),
    studies = lapply(nms, function(nm) list(name = nm, nRef = prep$fits[[nm]]$n.ref, nCase = prep$fits[[nm]]$n.case,
                                            nSig = length(sig.ind[[nm]]), covariates = I(prep$fits[[nm]]$covars),
                                            blocked = !is.na(prep$fits[[nm]]$block.cor))),
    nSigMeta = length(sig.meta), nGained = length(gained), nLost = length(lost), nAnyStudy = length(any.ind),
    highHeterogeneity = sum(tab$fdr <= BHth & tab$I2 > 0.5),
    volcano = list(es = round(tab$pooledES, 3), fc = round(rowMeans(lfc[tab$id, , drop = FALSE], na.rm = TRUE), 3),
                   nlp = round(-log10(pmax(tab$fdr, 1e-300)), 3), label = tab$label),
    rows = lapply(seq_len(nrow(top)), function(i) {
      r <- top[i, ]
      list(id = r$id, label = r$label, stat = round(r$stat, 4), es = round(r$pooledES, 4), fdr = signif(r$fdr, 3),
           i2 = round(r$I2, 3), agree = r$agree, gained = r$id %in% gained,
           lfc = unname(round(lfc[r$id, ], 3)), sfdr = unname(signif(sfdr[r$id, ], 3)))
    }))
  jsonlite::write_json(res, jsonName, auto_unbox = TRUE, na = "null", null = "null", digits = NA)
  return(length(sig.meta))
}

#' Forest-plot data for one feature from the last meta-analysis.
GetMetaForestJson <- function(id, jsonName = "meta_forest.json") {
  if (!file.exists(.meta.res.file)) { msg.vec <<- "Run the meta-analysis first."; return(0L) }
  r <- qs::qread(.meta.res.file)
  if (!(id %in% r$features)) { msg.vec <<- sprintf("Feature '%s' not found.", id); return(0L) }
  g <- r$g[id, ]; se <- sqrt(r$vg[id, ])
  w <- 1 / r$vg[id, ]
  tr <- r$tab[r$tab$id == id, ]
  pooled <- tr$pooledES; pse <- tr$pooledSE     # REM estimate for the p-value methods
  cm <- if (!is.null(tr$ciMult)) tr$ciMult else 1.96   # t quantile for Hartung-Knapp, 1.96 otherwise
  out <- list(id = id, label = tr$label, method = r$method, I2 = round(tr$I2, 3), Qp = signif(tr$Qp, 3), fdr = signif(tr$fdr, 3),
              studies = lapply(seq_along(r$nms), function(i) list(
                name = r$nms[i], es = round(g[i], 4), lo = round(g[i] - 1.96 * se[i], 4), hi = round(g[i] + 1.96 * se[i], 4),
                weight = round(100 * w[i] / sum(w, na.rm = TRUE), 1), logFC = round(r$lfc[id, i], 4), fdr = signif(r$sfdr[id, i], 3),
                nRef = r$n[[i]][["ref"]], nCase = r$n[[i]][["case"]])),
              pooled = list(es = round(pooled, 4), lo = round(pooled - cm * pse, 4), hi = round(pooled + cm * pse, 4)))
  jsonlite::write_json(out, jsonName, auto_unbox = TRUE, na = "null", null = "null", digits = NA)
  return(1L)
}

########################## Why do the studies disagree? ##########################
# Study-level information (tissue, platform, population, ...) typed on the results page: a data frame with one
# row per study, kept in meta.set.qs (ms$info; not part of the per-study fit signature, so no refit).
MetaSetStudyInfo <- function(json) {
  ms <- .meta.get()
  j <- jsonlite::fromJSON(json, simplifyVector = FALSE)
  cols <- trimws(as.character(unlist(j$cols)))
  nms <- vapply(ms$studies, function(st) st$name, character(1))
  df <- data.frame(row.names = nms, check.names = FALSE)
  for (i in seq_along(cols)) {
    if (cols[i] == "" || cols[i] %in% colnames(df)) next
    df[[cols[i]]] <- vapply(nms, function(nm) { v <- unlist(j$rows[[nm]]); if (length(v) >= i) trimws(as.character(v[[i]])) else "" },
                            character(1), USE.NAMES = FALSE)
  }
  ms$info <- df
  .meta.put(ms)
  1L
}

MetaGetStudyInfoJson <- function() {
  ms <- .meta.get(); df <- ms$info
  nms <- vapply(ms$studies, function(st) st$name, character(1))
  cols <- if (is.null(df)) character(0) else colnames(df)
  rows <- lapply(setNames(nms, nms), function(nm)
    I(if (length(cols) && nm %in% rownames(df)) unname(as.character(unlist(df[nm, cols]))) else rep("", length(cols))))
  as.character(jsonlite::toJSON(list(cols = I(cols), rows = rows), auto_unbox = TRUE))
}

# Mixed-effects subgroup test for every feature: one between-study variance shared by the subgroups (DerSimonian-Laird
# from the heterogeneity left within the subgroups), then a Wald test of the subgroup means. Same as
# metafor::rma(yi, vi, mods = ~ factor(grp), method = "DL") and its QM test; a shared variance is the recommended
# choice when subgroups hold few studies (Borenstein et al. 2009, ch. 19).
.meta.subgroup <- function(g, vg, grp) {
  lv <- unique(grp); k <- length(grp)
  w <- 1 / vg; Qw <- 0; C <- 0
  for (l in lv) {
    i <- grp == l; wi <- w[, i, drop = FALSE]; yi <- g[, i, drop = FALSE]
    sw <- rowSums(wi); m <- rowSums(wi * yi) / sw
    Qw <- Qw + rowSums(wi * (yi - m)^2); C <- C + sw - rowSums(wi^2) / sw
  }
  tau2 <- if (k > length(lv)) pmax(0, (Qw - (k - length(lv))) / C) else rep(0, nrow(g))
  ws <- 1 / (vg + tau2)                      # tau2 recycles down the rows: one value per feature
  W <- matrix(sapply(lv, function(l) rowSums(ws[, grp == l, drop = FALSE])), ncol = length(lv))
  mu <- matrix(sapply(lv, function(l) rowSums(ws[, grp == l, drop = FALSE] * g[, grp == l, drop = FALSE])), ncol = length(lv)) / W
  colnames(mu) <- lv
  QM <- rowSums(W * (mu - rowSums(W * mu) / rowSums(W))^2)
  list(tau2 = tau2, mu = mu, QM = QM, p = if (length(lv) > 1) pchisq(QM, length(lv) - 1, lower.tail = FALSE) else rep(NA_real_, nrow(g)))
}

#' Does a study-level variable explain the disagreement between studies? For the last meta-analysis's effect sizes
#' (Hedges' g, computed for every method), a subgroup test per feature, the share of the between-study variance it
#' explains (R², as metafor), and whether studies in the same group agree more (Spearman correlation of logFC).
MetaModeratorAnalysis <- function(moderator, jsonName = "meta_moderator.json") {
  msg.vec <<- character(0)
  r <- tryCatch(.meta.res.get(), error = function(e) NULL)
  if (is.null(r)) { msg.vec <<- "Run the meta-analysis first."; return(-1L) }
  df <- .meta.get()$info
  if (is.null(df) || !(moderator %in% colnames(df))) { msg.vec <<- "Fill in the study information first."; return(-1L) }
  v <- as.character(df[r$nms, moderator]); v[is.na(v)] <- ""
  use <- v != ""; grp <- v[use]; tb <- table(grp)
  if (sum(use) < 3) { msg.vec <<- sprintf("At least 3 studies need a value for '%s'.", moderator); return(-1L) }
  if (length(tb) < 2) { msg.vec <<- sprintf("'%s' has the same value in every study, so there is nothing to compare.", moderator); return(-1L) }
  if (all(tb < 2)) {
    msg.vec <<- sprintf("Every value of '%s' has a single study, so a difference between the groups cannot be told apart from a difference between individual studies. At least one value needs 2 or more studies.", moderator)
    return(-1L)
  }
  g <- r$g[, use, drop = FALSE]; vg <- r$vg[, use, drop = FALSE]
  sg <- .meta.subgroup(g, vg, grp)
  tau2.all <- .meta.subgroup(g, vg, rep("all", length(grp)))$tau2
  R2 <- ifelse(tau2.all > 0, pmax(0, 1 - sg$tau2 / tau2.all), NA_real_)
  fdr <- p.adjust(sg$p, "BH")
  tr <- r$tab[match(r$features, r$tab$id), ]
  BH <- r$BHth
  meta.sig <- tr$fdr <= BH; het <- meta.sig & tr$I2 > 0.5; hit <- !is.na(fdr) & fdr <= BH
  rho <- suppressWarnings(stats::cor(r$lfc[, use, drop = FALSE], method = "spearman", use = "pairwise.complete.obs"))
  same <- outer(grp, grp, "=="); up <- upper.tri(rho)
  avg <- function(x) if (length(x)) round(mean(x, na.rm = TRUE), 3) else NULL
  o <- order(sg$p, -abs(tr$pooledES))
  top <- head(o[!is.na(sg$p[o])], 1000)
  res <- list(moderator = moderator, BHth = BH, nStudies = sum(use), excluded = I(r$nms[!use]),
              groups = lapply(names(tb), function(l) list(name = l, n = as.integer(tb[[l]]), studies = I(r$nms[use][grp == l]))),
              nTested = sum(!is.na(sg$p)), nHit = sum(hit), nMetaSig = sum(meta.sig, na.rm = TRUE), nMetaSigHit = sum(meta.sig & hit, na.rm = TRUE),
              nHet = sum(het, na.rm = TRUE), nHetHit = sum(het & hit, na.rm = TRUE),
              medianR2 = if (any(het & !is.na(R2), na.rm = TRUE)) round(stats::median(R2[het & !is.na(R2)]), 3) else NULL,
              rhoWithin = avg(rho[up & same]), rhoBetween = avg(rho[up & !same]),
              studyGroups = as.list(setNames(grp, r$nms[use])),
              rows = lapply(top, function(i) list(id = r$features[i], label = tr$label[i], es = round(tr$pooledES[i], 3), metaFdr = signif(tr$fdr[i], 3),
                                                   i2 = round(tr$I2[i], 3), mu = unname(round(sg$mu[i, names(tb)], 3)),
                                                   r2 = if (is.na(R2[i])) NULL else round(R2[i], 3), p = signif(sg$p[i], 3), fdr = signif(fdr[i], 3))))
  jsonlite::write_json(res, jsonName, auto_unbox = TRUE, na = "null", null = "null", digits = NA)
  tryCatch(qs::qsave(res[c("moderator", "BHth", "groups", "nTested", "nHit", "nHet", "nHetHit", "rhoWithin", "rhoBetween")],
                     "meta.moderator.qs"), error = function(e) NULL)   # for the analysis summary
  sum(hit)
}

########################## Visual analytics (ExpressAnalyst viewers) ##########################
# Each builder writes the JSON schema the ported ExpressAnalyst viewer reads
# (Secure/vis/html/_meta_*_viewer.html), from the last PerformMetaAnalysis() run.

.meta.res.get <- function() {
  if (!file.exists(.meta.res.file)) stop("Run the meta-analysis first.")
  qs::qread(.meta.res.file)
}

# Average log2 fold change across studies (x-axis of ExpressAnalyst's meta volcano).
.meta.avg.fc <- function(r) rowMeans(r$lfc[r$features, , drop = FALSE], na.rm = TRUE)

#' Volcano: x = average log2FC across studies, y = -log10 combined FDR.
MetaPrepareVolcanoJson <- function(fileNm, fcThresh = 0) {
  r <- tryCatch(.meta.res.get(), error = function(e) { msg.vec <<- conditionMessage(e); NULL })
  if (is.null(r)) return(0L)
  ids <- r$features
  # x axis: average log2FC when all studies share a scale; otherwise the pooled effect size, since an
  # average of log fold changes on different scales is not meaningful
  mixed <- length(unique(r$scales)) > 1
  fc <- if (mixed) setNames(r$tab$pooledES, r$tab$id)[ids] else .meta.avg.fc(r)
  fdr <- setNames(r$tab$fdr, r$tab$id)[ids]
  fdr[fdr <= 0] <- min(fdr[fdr > 0]) / 10
  lab <- setNames(r$tab$label, r$tab$id)[ids]
  sig <- fdr <= r$BHth & abs(fc) >= fcThresh
  up <- sig & fc > 0; down <- sig & fc < 0
  kv <- function(v) as.list(setNames(v, ids))
  res <- list(`fc.log` = kv(round(fc, 4)), `p.log` = kv(round(-log10(fdr), 4)), `p.raw` = kv(signif(fdr, 4)),
              `inx.p` = kv(sig), `inx.up` = kv(up), `inx.down` = kv(down),
              sigUpIds = I(ids[up]), sigDownIds = I(ids[down]), nonSigIds = I(ids[!sig]),
              conv = list(`anot.id` = I(ids), symbol = I(unname(lab))),
              `raw.threshx` = fcThresh, `raw.threshy` = r$BHth, `thresh.y` = -log10(r$BHth),
              analType = "metadata", org = if (exists("data.org")) data.org else "NA",
              method = r$method, naviString = "Volcano Plot",
              xLabel = if (mixed) "Pooled effect size (Hedges' g)" else "Average log2FC across studies")
  jsonlite::write_json(res, paste0(fileNm, ".json"), auto_unbox = TRUE, digits = NA, na = "null")
  return(1L)
}

#' UpSet: one set per study (features significant in that study alone) plus the
#' meta-analysis set. Output: [[{sets, name, entrez}], [colours]] as in ExpressAnalyst.
MetaPrepareUpsetJson <- function(fileNm, includeMeta = TRUE) {
  r <- tryCatch(.meta.res.get(), error = function(e) { msg.vec <<- conditionMessage(e); NULL })
  if (is.null(r)) return(0L)
  sets <- lapply(r$nms, function(nm) r$features[!is.na(r$sfdr[, nm]) & r$sfdr[, nm] <= r$BHth])
  names(sets) <- r$nms
  if (isTRUE(includeMeta)) sets[["Meta-analysis"]] <- r$tab$id[r$tab$fdr <= r$BHth]
  all.ids <- unique(unlist(sets))
  if (!length(all.ids)) { msg.vec <<- "No feature is significant in any study or in the meta-analysis."; return(0L) }
  lab <- setNames(r$tab$label, r$tab$id)
  member <- vapply(sets, function(s) all.ids %in% s, logical(length(all.ids)))
  if (is.null(dim(member))) member <- matrix(member, nrow = 1, dimnames = list(NULL, names(sets)))
  rows <- lapply(seq_along(all.ids), function(i)
    list(sets = I(names(sets)[member[i, ]]), name = unname(lab[all.ids[i]]), entrez = all.ids[i]))
  cols <- grDevices::hcl.colors(max(3, length(sets)), "Dark 3")[seq_along(sets)]
  jsonlite::write_json(list(rows, I(cols)), paste0(fileNm, ".json"), auto_unbox = TRUE, digits = NA)
  return(1L)
}

#' Heatmap of features across all studies' Reference/Case samples, z-scored within each
#' study (so platform/scale differences do not dominate), in ExpressAnalyst's meta schema.
#' @param displayOpt "sig" (meta-significant), "top100", "top1000" (smallest FDR)
MetaPrepareHeatmapJson <- function(fileNm, displayOpt = "sig") {
  r <- tryCatch(.meta.res.get(), error = function(e) { msg.vec <<- conditionMessage(e); NULL })
  if (is.null(r)) return(0L)
  ms <- .meta.get()
  ord <- r$tab$id                                       # sorted by FDR
  sig.ids <- ord[r$tab$fdr <= r$BHth]
  gene.vec <- switch(displayOpt, top100 = head(ord, 100), top1000 = head(ord, 1000), head(sig.ids, 5000))
  if (length(gene.vec) < 2) { msg.vec <<- "Fewer than 2 significant features; choose the top-100 option instead."; return(0L) }

  blocks <- list(); anno <- list()
  for (nm in r$nms) {
    st <- ms$studies[[nm]]
    X <- if (!is.null(st$mapped)) st$mapped else st$data
    v <- st$meta[[st$factor]]
    keep <- v %in% c(st$ref, st$case)
    X <- X[gene.vec, keep, drop = FALSE]
    sc <- .meta.study.scale(st)
    if (sc == "counts") X <- log2(sweep(X, 2, pmax(colSums(st$data[, keep, drop = FALSE], na.rm = TRUE), 1), "/") * 1e6 + 1)
    else if (sc == "unlogged intensity") X <- log2(pmax(X, 0) + 1)
    Z <- t(scale(t(X)))
    Z[!is.finite(Z)] <- 0                                 # constant or missing within this study
    blocks[[nm]] <- Z
    anno[[nm]] <- data.frame(Study = nm, Group = ifelse(v[keep] %in% st$case, "Case", "Reference"), stringsAsFactors = FALSE)
  }
  dat <- do.call(cbind, unname(blocks))
  colnames(dat) <- make.unique(colnames(dat))
  annotation <- do.call(rbind, unname(anno)); rownames(annotation) <- colnames(dat)
  dat <- dat[apply(dat, 1, stats::var) > 0, , drop = FALSE]

  ids <- rownames(dat)
  lab <- setNames(r$tab$label, r$tab$id)[ids]
  fdr <- setNames(r$tab$fdr, r$tab$id)[ids]
  fc <- .meta.avg.fc(r)[ids]
  orig.smpl.nms <- colnames(dat); orig.gene.nms <- ids
  rk <- function(d, m, nms) { o <- stats::hclust(d, m)$order; match(nms, nms[o]) }
  if (nrow(dat) > 1) {
    dg <- stats::dist(dat); ds <- stats::dist(t(dat))
    gene.cluster <- list(pval = as.numeric(fdr), fc = as.numeric(fc),   # aligned with rows (EA's are not)
                         ward = rk(dg, "ward.D", orig.gene.nms), average = rk(dg, "ave", orig.gene.nms),
                         single = rk(dg, "single", orig.gene.nms), complete = rk(dg, "complete", orig.gene.nms))
    sample.cluster <- list(ward = rk(ds, "ward.D", orig.smpl.nms), average = rk(ds, "ave", orig.smpl.nms),
                           single = rk(ds, "single", orig.smpl.nms), complete = rk(ds, "complete", orig.smpl.nms))
  } else {
    gene.cluster <- list(pval = matrix(fdr), fc = matrix(fc), ward = matrix(1), average = matrix(1), single = matrix(1), complete = matrix(1))
    sample.cluster <- list(ward = seq_along(orig.smpl.nms), average = seq_along(orig.smpl.nms),
                           single = seq_along(orig.smpl.nms), complete = seq_along(orig.smpl.nms))
  }
  # metadata coded as in ExpressAnalyst: discrete levels -> numbers >= 100 with a code->label map
  grps <- colnames(annotation); nmeta <- meta.vec <- NULL
  for (g in grps) {
    cls <- factor(annotation[[g]], levels = unique(annotation[[g]]))
    meta.vec <- c(meta.vec, as.character(cls))
    nmeta <- c(nmeta, paste(g, as.numeric(cls) + 99))
    sample.cluster[[g]] <- order(cls)
  }
  nmeta <- as.numeric(as.factor(nmeta)) + 99
  unik <- !duplicated(nmeta)
  meta_anot <- meta.vec[unik]; names(meta_anot) <- nmeta[unik]
  nmeta <- matrix(nmeta, ncol = length(grps), byrow = FALSE); colnames(nmeta) <- grps

  res <- t(apply(dat, 1, function(x) as.numeric(cut(x, breaks = 30))))
  one <- function(x) if (length(x) == 1) matrix(x) else x
  json.res <- list(
    data.type = "array", gene.id = one(as.character(lab)), gene.entrez = one(ids), gene.name = one(as.character(lab)),
    gene.cluster = gene.cluster, sample.cluster = sample.cluster, sample.names = orig.smpl.nms,
    meta = data.frame(nmeta), meta.anot = meta_anot, data.lbl = r$nms, data = res,
    sigInx = which(ids %in% sig.ids) - 1,
    org = if (exists("data.org")) data.org else "NA", analType = "metadata", naviString = "Heatmap Clustering")
  sink(fileNm); cat(RJSONIO::toJSON(json.res)); sink()
  return(1L)
}
