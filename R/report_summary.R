## =========================================================================
## analysis_summary.txt  --  consolidated, human-readable analysis report
## -------------------------------------------------------------------------
## Writes a single plain-text summary into the session working directory. The
## Downloads page lists every file by extension (DownloadBean.OnlyExt accepts
## .txt), so this file is offered for download with no JSF change beyond the
## call that triggers it (DownloadBean.setupDownloadTable -> WriteAnalysisSummary).
##
## The file opens with a data-overview block (one line per uploaded omics
## layer) and then carries one section per analysis that has actually been run.
## Every section is reconstructed from persisted state on each call
## (reductionSet in rdt.set.qs, the per-layer dataSet qs files, the mdata.all
## global, plus a few per-analysis qs/JSON files), so the file always reflects
## whatever the user has done so far and is regenerated whenever the Downloads
## page is opened.
##
## Every accessor is defensive: a missing field yields "NA" or an omitted
## section and never aborts the calling request. Pairs with Rhistory.R, which
## records the exact R commands that reproduce the analysis.
## =========================================================================

# Safe field getter for a list/environment-like object.
.oa_g <- function(obj, field, default = "NA") {
  tryCatch({
    if (is.null(obj)) return(default)
    v <- obj[[field]]
    if (is.null(v) || length(v) == 0) return(default)
    if (is.character(v) && length(v) == 1 && !nzchar(v)) return(default)
    v
  }, error = function(e) default)
}

# "Label:                         value"  (label padded to a fixed width).
.oa_line <- function(label, value) {
  value <- tryCatch(paste(as.character(value), collapse = "; "),
                    error = function(e) "NA")
  if (is.null(value) || length(value) == 0 || !nzchar(value)) value <- "NA"
  sprintf("%-36s%s", paste0(label, ":"), value)
}

# nrow() that tolerates matrices, data.frames and NULL.
.oa_nrow <- function(x) {
  tryCatch({
    if (is.null(x)) return(NA_integer_)
    d <- dim(x)
    if (!is.null(d)) return(d[1])
    length(x)
  }, error = function(e) NA_integer_)
}

# The selected (included) omics layers; keys of the mdata.all global with value 1.
.oa_sel_layers <- function() {
  tryCatch({
    if (!exists("mdata.all") || is.null(mdata.all)) return(character(0))
    nms <- names(mdata.all)[mdata.all == 1]
    nms[!is.na(nms)]
  }, error = function(e) character(0))
}

.oa_org <- function() {
  tryCatch(if (exists("data.org") && !is.null(data.org) && nzchar(as.character(data.org)))
             as.character(data.org) else "NA",
           error = function(e) "NA")
}

# Readable labels for the processing options stored on each dataSet (the codes
# are what NormalizingDataOmics/ScalingDataOmics/FilterDataMultiOmicsHarmonization
# persist; the friendly strings mirror those functions).
.oa_blank <- function(x) is.null(x) || length(x) == 0 ||
  identical(as.character(x)[1], "NA") || !nzchar(as.character(x)[1]) ||
  identical(as.character(x)[1], "none")

.oa_norm_label <- function(opt) {
  if (.oa_blank(opt)) return("none")
  switch(as.character(opt),
    log       = "Log2 transformation",
    vsn       = "VSN normalization",
    quantile  = "Quantile normalization",
    combined  = "VSN + quantile normalization",
    logcount  = "Log2-CPM (limma voom)",
    rle       = "RLE normalization",
    TMM       = "TMM normalization",
    clr       = "Centered log-ratio (CLR)",
    LogNorm   = "Log normalization",
    CrNorm    = "Cubic-root normalization",
    as.character(opt))
}
.oa_colnorm_label <- function(opt) {
  if (.oa_blank(opt)) return("none")
  switch(as.character(opt),
    SumNorm    = "Normalization to constant sum",
    MedianNorm = "Normalization to sample median",
    as.character(opt))
}
.oa_scale_label <- function(opt) {
  if (.oa_blank(opt)) return("none")
  switch(as.character(opt),
    MeanCenter    = "Mean centering",
    AutoNorm      = "Autoscaling (z-score)",
    ParetoNorm    = "Pareto scaling",
    RangeNorm     = "Range scaling",
    colsum        = "Total-sum normalization",
    upperquartile = "Upper-quartile normalization",
    CSS           = "Cumulative-sum scaling (CSS)",
    as.character(opt))
}
# Readable label for an omics type code (as used on var.exp columns and meta settings).
.oa_omics_label <- function(code) {
  code <- as.character(code); b <- .base.type(code)
  lab <- switch(b,
    rna_b = "Transcriptomics", rna = "Transcriptomics", prot = "Proteomics",
    met_t = "Metabolomics (targeted)", met_u = "Metabolomics (untargeted)", met = "Metabolomics",
    mic_m = "Microbiome", mirna = "miRNA", code)
  if (b != code && lab != code) paste(lab, substring(code, nchar(b) + 1)) else lab   # a second table of a kind: "Proteomics 2"
}

.oa_filter_label <- function(method, percent) {
  if (.oa_blank(method)) return("none")
  pct <- suppressWarnings(as.numeric(percent))
  if (!is.na(pct) && pct <= 0) return("zero-variance features removed only")
  if (identical(as.character(method), "variance"))
    sprintf("low-variance: bottom %s%% removed", if (is.na(pct)) "?" else pct)
  else
    sprintf("low %s: bottom %s%% removed", toupper(as.character(method)), if (is.na(pct)) "?" else pct)
}

# The per-layer processing lines (filtering / normalization / scaling), emitted
# only for the options that were actually chosen and persisted.
# the layer's significant-features test (limma, CovariateScatter.Anal): comparison, covariates, cutoff, count
.oa_sigfeat_line <- function(d) {
  cov <- .oa_g(.oa_g(d, "analSet", NULL), "cov", NULL)
  var <- .oa_g(d, "analysis.var", NULL)
  if (is.null(cov) || .oa_blank(var)) return(character(0))
  adj <- .oa_g(d, "de.adj", NULL)
  adj <- if (.oa_blank(adj) || identical(adj, "NA")) "nothing" else paste(adj, collapse = ", ")
  .oa_line("  Significant features", sprintf("%s by %s (%s, adjusted for %s; %s < %s)", .oa_g(cov, "sig.num"), var,
           .oa_g(d, "de.method", "limma"), adj, if (identical(.oa_g(cov, "pval.type"), "raw")) "p" else "FDR", .oa_g(cov, "raw.thresh")))
}

.oa_proc_lines <- function(d) {
  fm <- .oa_g(d, "filter.method", NULL)
  no <- .oa_g(d, "norm.opt", NULL)
  cn <- .oa_g(d, "col.norm", NULL)
  so <- .oa_g(d, "scale.opt", NULL)
  lines <- character(0)
  if (!is.null(fm) && !.oa_blank(fm))
    lines <- c(lines, .oa_line("  Feature filter", .oa_filter_label(fm, .oa_g(d, "filter.percent", NULL))))
  if (!is.null(no) && !.oa_blank(no))
    lines <- c(lines, .oa_line("  Normalization", .oa_norm_label(no)))
  if (!is.null(cn) && !.oa_blank(cn))
    lines <- c(lines, .oa_line("  Sample-wise normalization", .oa_colnorm_label(cn)))
  if (!is.null(so) && !.oa_blank(so))
    lines <- c(lines, .oa_line("  Scaling", .oa_scale_label(so)))
  if (isTRUE(.oa_g(d, "norm.imputed", FALSE)))   # filled during normalization (util_harmonize_norm.R)
    lines <- c(lines, .oa_line("  Missing values", paste0("imputed (", .impute.labs[.oa_g(d, "impute.used", "qrilc")], ")")))
  # Harmonization's Feature selection: the integration methods' most variable features (dataSet$max.feat, .dr.cap)
  k <- suppressWarnings(as.integer(.oa_g(d, "max.feat", NA)))
  nf <- .oa_nrow(.oa_g(d, "data.proc", NULL))
  if (!is.na(k) && !is.na(nf))
    lines <- c(lines, .oa_line("  Feature selection", if (nf > k) sprintf("the %s most variable features, for the integration methods", format(k, big.mark = ","))
                                                     else "all features, for the integration methods"))
  lines
}

## ---- Data overview (one block per uploaded layer) ----------------------
.oa_dataset_section <- function(reductionSet) {
  sel <- .oa_sel_layers()
  if (length(sel) == 0) return(NULL)

  ds <- .oa_g(reductionSet, "dataSet", NULL)
  shared  <- .oa_g(ds, "shared.samples", NULL)
  partial <- .oa_g(ds, "partial.overlap", NULL)

  lines <- c("== Data Overview ==",
    .oa_line("Organism", .oa_org()),
    .oa_line("Number of omics layers", length(sel)))
  if (!is.null(shared) && !identical(shared, "NA"))
    lines <- c(lines, .oa_line("Shared samples across layers", length(shared)))
  if (!is.null(partial) && !identical(partial, "NA"))
    lines <- c(lines, .oa_line("Partial sample overlap",
                               if (isTRUE(as.logical(partial))) "yes" else "no"))
  # batch-effect correction (limma removeBatchEffect) persisted by RemoveTechnicalEffects
  tech <- .oa_g(ds, "tech.removed", NULL)
  if (!is.null(tech) && !identical(tech, "NA")) {
    bcols <- .oa_g(tech, "cols", NULL)
    bkeep <- .oa_g(tech, "keep", NULL)
    if (!is.null(bcols) && !identical(bcols, "NA") && length(bcols) > 0) {
      keep.txt <- if (!.oa_blank(bkeep)) paste0(" (group differences kept: ", bkeep, ")") else ""
      lines <- c(lines, .oa_line("Batch-effect correction",
                                 paste0("removed: ", paste(bcols, collapse = ", "), keep.txt)))
    }
  }

  for (nm in sel) {
    d <- tryCatch(readDataset(nm), error = function(e) NULL)
    if (is.null(d)) next
    mat <- .oa_g(d, "data.proc", NULL)
    nf  <- .oa_nrow(mat)
    ns  <- tryCatch(if (is.null(dim(mat))) NA_integer_ else ncol(mat),
                    error = function(e) NA_integer_)
    lines <- c(lines, "",
      .oa_line("Layer", .oa_g(d, "name", nm)),
      .oa_line("  Omics type", .oa_g(d, "readableType", .oa_g(d, "type"))),
      .oa_line("  ID type", .oa_g(d, "idType")),
      .oa_line("  Features", nf),
      .oa_line("  Samples", ns),
      .oa_proc_lines(d),
      .oa_sigfeat_line(d))
  }
  lines
}

## ---- Multi-omics integration (dimension reduction) ---------------------
.oa_integration_section <- function(reductionSet) {
  opt <- .oa_g(reductionSet, "reductionOpt", NULL)
  if (is.null(opt) || identical(as.character(opt), "NA")) return(NULL)
  opt <- as.character(opt)
  readable <- switch(opt,
    mcia          = "MCIA (multiple co-inertia analysis)",
    mofa          = "MOFA (multi-omics factor analysis)",
    diablo        = "DIABLO (supervised, mixOmics)",
    consensus_pca = "Consensus PCA",
    fast_nmf      = "Fast NMF",
    semi_nmf      = "Semi-NMF",
    opt)
  level <- switch(opt,
    fast_nmf = "low (early) integration",
    semi_nmf = "low (early) integration",
    diablo   = "middle (intermediate) integration, supervised",
    "middle (intermediate) integration")

  res  <- .oa_g(reductionSet, opt, NULL)       # reductionSet[[opt]]
  pos  <- .oa_g(res, "pos.xyz", NULL)
  nfac <- tryCatch(if (is.null(dim(pos))) NA_integer_ else ncol(pos),
                   error = function(e) NA_integer_)
  nsmp <- tryCatch(if (is.null(dim(pos))) NA_integer_ else nrow(pos),
                   error = function(e) NA_integer_)

  lines <- c("== Multi-Omics Integration ==",
    .oa_line("Method", readable),
    .oa_line("Integration level", level),
    .oa_line("Factors / components", if (is.na(nfac)) 5 else nfac),
    .oa_line("Samples in factor space", nsmp))
  # the factor summary's measure for every method (GetLayerFactorR2, factors x layer files); var.exp differs by method
  ve.line <- tryCatch({
    r2 <- GetLayerFactorR2()
    if (is.null(r2) || !ncol(r2)) NULL else {
      tot <- colSums(r2, na.rm = TRUE)
      paste(sprintf("%s %.0f%%", vapply(names(tot), function(nm) .oa_omics_label(readDataset(nm)$type), character(1)), 100 * tot), collapse = ", ")
    }
  }, error = function(e) NULL)
  if (!is.null(ve.line)) lines <- c(lines, .oa_line("Variance explained per layer (sum over factors)", ve.line))
  if (identical(opt, "diablo")) {
    lines <- c(lines,
      .oa_line("Design variable (Y)", .oa_g(reductionSet, "diabloMeta")),
      .oa_line("Covariance (design) parameter", .oa_g(reductionSet, "diabloPar")))
  }
  lines
}

## ---- Clustering ---------------------------------------------------------
.oa_clustering_section <- function(reductionSet) {
  cv <- .oa_g(reductionSet, "clustVec", NULL)
  if (is.null(cv) || identical(cv, "NA") || length(cv) <= 1) return(NULL)
  tb <- tryCatch(table(cv[!is.na(cv)]), error = function(e) NULL)
  k <- if (!is.null(tb)) length(tb) else NA_integer_
  sizes <- if (!is.null(tb) && length(tb))
             paste(paste0("cluster ", names(tb), ": ", as.integer(tb)), collapse = ", ")
           else "NA"
  method <- .oa_g(reductionSet, "clustType", NULL)
  c("== Clustering ==",
    if (!.oa_blank(method)) .oa_line("Method", method),
    .oa_line("Number of clusters", k),
    .oa_line("Cluster sizes", sizes),
    .oa_line("Samples assigned", length(cv)))
}

## ---- Correlation network ------------------------------------------------
.oa_corr_section <- function(reductionSet) {
  cm <- .oa_g(reductionSet, "cor.method", NULL)
  if (is.null(cm) || identical(cm, "NA")) return(NULL)   # set only by DoOmicsCorrelation
  # edge count from the exported network table (Id1 Id2 Correlation, one edge per line)
  edges <- tryCatch({
    f <- "omicsanalyst_net_0.json"
    if (file.exists(f)) { con <- file(f, "r"); on.exit(close(con)); max(0L, length(readLines(con)) - 1L) } else NA_integer_
  }, error = function(e) NA_integer_)
  c("== Correlation Network ==",
    .oa_line("Correlation approach", cm),
    .oa_line("Correlation statistic", .oa_g(reductionSet, "cor.stat")),
    if (!is.na(edges)) .oa_line("Edges in network", edges))
}

## ---- Pathway / enrichment ----------------------------------------------
.oa_pathway_section <- function() {
  prm <- tryCatch(if (exists("pathway.res.mat")) pathway.res.mat else NULL,
                  error = function(e) NULL)
  if (is.null(prm)) return(NULL)
  c("== Pathway / Enrichment ==",
    .oa_line("Terms in result", .oa_nrow(prm)),
    .oa_line("Multiple-testing correction", "Benjamini-Hochberg (FDR)"))
}

## ---- Classification / biomarkers ---------------------------------------
.oa_classification_section <- function() {
  f <- "oa_clf_state.qs"
  if (!file.exists(f)) return(NULL)
  st <- tryCatch(qs::qread(f), error = function(e) NULL)
  if (is.null(st)) return(NULL)
  times <- .oa_g(st, "times", NULL)
  folds <- .oa_g(st, "folds", NULL)
  cv.line <- if (!.oa_blank(times))
               paste0(if (!.oa_blank(folds)) paste0(folds, "-fold, ") else "",
                      times, "x repeated cross-validation")
             else "cross-validation"
  lines <- c("== Classification / Biomarkers ==",
    .oa_line("Outcome", .oa_g(st, "outcome")),
    .oa_line("Validation", cv.line))
  # best model (lowest balanced error rate) from the performance table
  perf <- tryCatch(utils::read.csv("oa_clf_performance.csv", stringsAsFactors = FALSE),
                   error = function(e) NULL)
  if (!is.null(perf) && nrow(perf) > 0 && "ber" %in% colnames(perf)) {
    perf <- perf[order(suppressWarnings(as.numeric(perf$ber))), , drop = FALSE]
    b <- perf[1, ]
    auc.v <- suppressWarnings(as.numeric(b$auc))
    auc.txt <- if ("auc" %in% colnames(perf) && length(auc.v) && is.finite(auc.v))
                 paste0(", AUC ", b$auc) else ""
    lines <- c(lines,
      .oa_line("Models evaluated", nrow(perf)),
      .oa_line("Best model", paste0(b$model, " (", b$layer, ")")),
      .oa_line("Best performance",
               paste0("balanced error rate ", b$ber, auc.txt, " (cross-validated)")))
  } else {
    lines <- c(lines, .oa_line("Performance", "see oa_clf_performance.csv"))
  }
  lines
}

## ---- Mediation ----------------------------------------------------------
.oa_mediation_section <- function(reductionSet) {
  med <- .oa_g(reductionSet, "mediation", NULL)
  if (is.null(med) || identical(med, "NA")) return(NULL)
  lines <- c("== Mediation Analysis ==",
    .oa_line("Method", .oa_g(med, "method")),
    .oa_line("Predictor", .oa_g(med, "predictor")),
    .oa_line("Mediator", .oa_g(med, "mediator")),
    .oa_line("Outcome", .oa_g(med, "outcome")))
  # the actual finding: indirect effect (ACME) and proportion mediated
  r <- tryCatch(as.data.frame(.oa_g(med, "result", NULL)), error = function(e) NULL)
  if (!is.null(r) && "Effect" %in% colnames(r) && "Estimate" %in% colnames(r)) {
    pick <- function(pat, col) { i <- grep(pat, r$Effect)[1]; if (is.na(i) || !(col %in% colnames(r))) NA else suppressWarnings(as.numeric(r[[col]][i])) }
    acme <- pick("ACME", "Estimate"); acme.p <- pick("ACME", "p.value"); prop <- pick("Prop", "Estimate")
    if (!is.na(acme))
      lines <- c(lines, .oa_line("Indirect effect (ACME)",
                 paste0(signif(acme, 3), if (!is.na(acme.p)) paste0(" (p = ", signif(acme.p, 3), ")") else "")))
    if (!is.na(prop))
      lines <- c(lines, .oa_line("Proportion mediated", signif(prop, 3)))
  }
  lines
}

## ---- Causal discovery ---------------------------------------------------
.oa_causal_section <- function(reductionSet) {
  pc <- .oa_g(reductionSet, "pc.result", NULL)
  if ((is.null(pc) || identical(pc, "NA")) && file.exists("pc.result.qs"))
    pc <- tryCatch(qs::qread("pc.result.qs"), error = function(e) NULL)
  if (is.null(pc) || identical(pc, "NA")) return(NULL)
  nd <- suppressWarnings(as.numeric(.oa_g(pc, "n.directed", NA)))
  nu <- suppressWarnings(as.numeric(.oa_g(pc, "n.undirected", NA)))
  tot <- if (is.finite(nd) && is.finite(nu)) nd + nu else NA
  edge.txt <- if (is.na(tot)) "NA"
              else paste0(tot, " (", if (is.finite(nd)) nd else "?", " directed, ",
                          if (is.finite(nu)) nu else "?", " undirected)")
  c("== Causal Discovery ==",
    .oa_line("Method", paste0("PC-stable (", .oa_g(pc, "ci.test"), "), alpha ", .oa_g(pc, "alpha"))),
    .oa_line("Nodes", .oa_g(pc, "n.features")),
    .oa_line("Edges", edge.txt),
    .oa_line("Directed-edge prior", .oa_g(pc, "tier.prior")))
}

## ---- Meta-analysis (horizontal) ----------------------------------------
## The study list lives in meta.set.qs (ms$studies, ms$settings); the analysis functions record the rest:
## meta.integrity.qs (MetaIntegrityCheck), meta.result.qs (PerformMetaAnalysis), meta.moderator.qs (MetaModeratorAnalysis).
.oa_meta_section <- function() {
  f <- "meta.set.qs"
  if (!file.exists(f)) return(NULL)
  ms <- tryCatch(qs::qread(f), error = function(e) NULL)
  studies <- .oa_g(ms, "studies", NULL)
  if (is.null(studies) || identical(studies, "NA") || length(studies) == 0) return(NULL)
  settings <- .oa_g(ms, "settings", NULL)
  omics.readable <- .oa_omics_label(.oa_g(settings, "omics", "NA"))
  nms <- tryCatch(names(studies), error = function(e) NULL)
  lines <- c("== Meta-analysis (horizontal) ==",
    .oa_line("Omics type", omics.readable),
    .oa_line("ID type", .oa_g(settings, "idType")),
    .oa_line("Number of studies", length(studies)),
    .oa_line("Studies", if (is.null(nms) || !length(nms)) "NA" else paste(nms, collapse = ", ")))
  # the combined result (meta.set.qs holds only the study list)
  mr <- if (file.exists("meta.result.qs"))
          tryCatch(qs::qread("meta.result.qs"), error = function(e) NULL) else NULL
  # the integrity check's warnings and notes (MetaIntegrityCheck)
  ic <- if (file.exists("meta.integrity.qs")) tryCatch(qs::qread("meta.integrity.qs"), error = function(e) NULL) else NULL
  if (length(ic))
    lines <- c(lines, "Data checks:", vapply(ic, function(c)
      paste0("  - ", c(block = "Problem", warn = "Warning", info = "Note")[[c$level]],
             if (!is.null(c$study) && !is.na(c$study)) paste0(" (", c$study, ")") else "", ": ", c$text), ""))
  if (!is.null(mr)) {
    sig <- .oa_g(mr, "nSig")
    if (!is.null(mr$nGained))
      sig <- sprintf("%s (%d only after combining; %d significant in a study but not overall)", sig, mr$nGained, mr$nLost)
    lines <- c(lines,
      .oa_line("Combination method", .oa_meta_method_label(.oa_g(mr, "method"))),
      .oa_line("Significance", paste0("FDR < ", .oa_g(mr, "fdr"))),
      .oa_line("Features tested", .oa_g(mr, "nFeatures")),
      .oa_line("Significant features", sig))
    if (!is.null(mr$nHet))
      lines <- c(lines, .oa_line("Heterogeneous (I2 > 50%)", sprintf("%d of the significant features", mr$nHet)))
    if (length(mr$studies))
      lines <- c(lines, "Per study (analysed alone, then combined):", vapply(names(mr$studies), function(nm) {
        st <- mr$studies[[nm]]
        adj <- c(st$covariates, if (isTRUE(st$blocked)) "repeated samples (blocked)")
        sprintf("  - %s: %d reference / %d case, %d significant, scale: %s, adjusted for %s", nm, st$nRef, st$nCase, st$nSig,
                st$scale, if (length(adj)) paste(adj, collapse = ", ") else "nothing")
      }, ""))
  }
  # the last "Why do the studies disagree?" subgroup test on this result (MetaModeratorAnalysis)
  md <- if (file.exists("meta.moderator.qs")) tryCatch(qs::qread("meta.moderator.qs"), error = function(e) NULL) else NULL
  if (!is.null(md))
    lines <- c(lines,
      .oa_line("Subgroup test (study information)", md$moderator),
      .oa_line("  Groups", paste(vapply(md$groups, function(g) sprintf("%s (%d %s)", g$name, g$n, if (g$n == 1) "study" else "studies"), ""), collapse = ", ")),
      .oa_line("  Features differing by group", sprintf("%d of %d (FDR < %s)", md$nHit, md$nTested, md$BHth)),
      .oa_line("  Of the heterogeneous ones", sprintf("%d of %d", md$nHetHit, md$nHet)),
      .oa_line("  Study agreement (Spearman)", if (is.null(md$rhoWithin) || is.null(md$rhoBetween)) "NA"
               else sprintf("%.2f within a group, %.2f between groups", md$rhoWithin, md$rhoBetween)))
  lines
}

.oa_meta_method_label <- function(m) {
  switch(as.character(m),
    stouffer     = "Stouffer (combine p-values)",
    fisher       = "Fisher (combine p-values)",
    rem          = "Random-effects (combine effect sizes)",
    fem          = "Fixed-effects (combine effect sizes)",
    rem_hk       = "Random-effects (Hartung-Knapp-Sidik-Jonkman)",
    merge_cov    = "Direct merge (covariate-adjusted)",
    merge_combat = "Direct merge (ComBat)",
    as.character(m))
}

## ---- Variance partition -------------------------------------------------
.oa_varpart_section <- function(reductionSet) {
  an <- .oa_g(reductionSet, "analSet", NULL)
  vp <- .oa_g(an, "varPart.df", NULL)
  if (is.null(vp) || identical(vp, "NA")) return(NULL)
  cn <- tryCatch(colnames(vp), error = function(e) NULL)
  covs <- setdiff(cn, c("ID", "Symbol"))
  # mean fraction of variance each covariate (incl. Residuals) explains across features
  mean.line <- tryCatch({
    mu <- sort(colMeans(data.matrix(vp[, covs, drop = FALSE]), na.rm = TRUE), decreasing = TRUE)
    paste(sprintf("%s %.0f%%", names(mu), 100 * mu), collapse = ", ")
  }, error = function(e) "")
  c("== Variance Partition ==",
    .oa_line("Features analyzed", .oa_g(an, "varPart.topNum", .oa_nrow(vp))),
    .oa_line("Mean variance explained",
             if (nzchar(mean.line)) mean.line else paste(covs, collapse = ", ")))
}

## ---- Interaction modelling (IntLIM) ------------------------------------
.oa_intlim_section <- function(reductionSet) {
  il <- .oa_g(reductionSet, "intLim", NULL)
  if (is.null(il) || identical(il, "NA")) return(NULL)
  nsig <- .oa_nrow(.oa_g(reductionSet, "intLim_sigmat", NULL))
  pos <- .oa_g(reductionSet, "intLim_sigpos", NULL)
  neg <- .oa_g(reductionSet, "intLim_signeg", NULL)
  nline <- if (!is.na(nsig)) {
    ud <- if (!.oa_blank(pos) && !.oa_blank(neg))
            paste0(" (", pos, " positive / ", neg, " negative)") else ""
    paste0(nsig, ud)
  } else "NA"
  c("== Interaction Modelling (IntLIM) ==",
    .oa_line("Interaction variable", .oa_g(il, "stype")),
    .oa_line("Significance", paste0("p < ", .oa_g(il, "pvalcutoff"))),
    .oa_line("R-squared cutoff", .oa_g(il, "rsquaredCutoff")),
    .oa_line("Significant feature pairs", nline))
}

## ---- Regulator activity (TF / miRNA) -----------------------------------
## Not persisted to reductionSet; the session global reg.last holds the
## activity matrix (set by GetRegulatorActivity) for the current R session.
.oa_regulator_section <- function() {
  rl <- tryCatch(if (exists("reg.last") && !is.null(reg.last)) reg.last else NULL,
                 error = function(e) NULL)
  if (is.null(rl)) return(NULL)
  A <- .oa_g(rl, "A", NULL)
  ns <- tryCatch(if (is.null(dim(A))) NA_integer_ else ncol(A), error = function(e) NA_integer_)
  tested <- .oa_g(rl, "tested", NULL); sig <- .oa_g(rl, "sig", NULL)
  cnt <- function(x) if (is.null(x) || identical(x, "NA")) NULL
    else paste0("TF ", .oa_g(x, "tf", 0), ", miRNA ", .oa_g(x, "mir", 0))
  c("== Regulator Activity ==",
    .oa_line("Variable", .oa_g(rl, "var")),
    .oa_line("TF source", .oa_g(rl, "tfSource")),
    if (!is.null(cnt(tested))) .oa_line("Regulators tested", cnt(tested)) else .oa_line("Regulators scored", .oa_nrow(A)),
    if (!is.null(cnt(sig)))    .oa_line("Significant (FDR<0.05)", cnt(sig)),
    .oa_line("Samples", ns),
    .oa_line("Output", "activity matrix (see regulator_activity.csv)"))
}

## ---- Systems genetics (QTL / GWAS) -------------------------------------
## Not persisted to reductionSet; the session global .sg.state holds the
## changed features and loci (set by GetSysGenAnalysis).
.oa_sysgen_section <- function() {
  ss <- tryCatch(if (exists(".sg.state") && !is.null(.sg.state)) .sg.state else NULL,
                 error = function(e) NULL)
  if (is.null(ss)) return(NULL)
  lines <- c("== Systems Genetics ==",
    .oa_line("Variable", .oa_g(ss, "var")),
    .oa_line("FDR cutoff", .oa_g(ss, "fdr")),
    .oa_line("Features with genetic support", .oa_nrow(.oa_g(ss, "F", NULL))),
    .oa_line("Loci", .oa_nrow(.oa_g(ss, "loci", NULL))),
    .oa_line("Cross-layer links", .oa_g(ss, "nLinks")))
  layers <- .oa_g(ss, "layers", NULL)
  if (!is.null(layers) && !identical(layers, "NA") && length(layers)) {
    for (L in layers) {
      lab <- .oa_g(L, "label", .oa_g(L, "name"))
      fo <- .oa_g(L, "fold", NULL); foP <- .oa_g(L, "foldP", NULL)
      enr <- if (!.oa_blank(fo))
               paste0(", genetic support ", fo, "x that of matched features", if (!.oa_blank(foP)) paste0(" (p ", foP, ")") else "")
             else ""
      lines <- c(lines, .oa_line(paste0("  ", lab),
                 paste0(.oa_g(L, "nSig", 0), " changed / ", .oa_g(L, "nMapped", 0), " QTL-mapped", enr)))
    }
  }
  lines
}

## ---- High-dimensional mediation (HIMA) ---------------------------------
.oa_hima_section <- function(reductionSet) {
  h <- .oa_g(reductionSet, "hima", NULL)
  if (is.null(h) || identical(h, "NA")) return(NULL)
  nsig <- .oa_nrow(.oa_g(h, "result", NULL))
  c("== High-Dimensional Mediation (HIMA) ==",
    .oa_line("Exposure", .oa_g(h, "exposure")),
    .oa_line("Outcome", .oa_g(h, "outcome")),
    .oa_line("Outcome type", .oa_g(h, "outcome_type")),
    .oa_line("Candidate mediators tested", .oa_g(h, "n.mediators")),
    .oa_line("Significant mediators", if (is.na(nsig)) "NA" else nsig),
    .oa_line("FDR cutoff", .oa_g(h, "fdr_alpha")))
}

## ---- Several tables of one kind (util_platforms.R: one state file per kind, plat_<kind>.qs; Harmonization's card) ----
.oa_platform_section <- function() {
  fs <- list.files(pattern = "^plat_.+\\.qs$")
  labs <- c(met = "Metabolomics", rna_b = "Transcriptomics", prot = "Proteomics", mirna = "miRNA", mic_m = "Microbiome")
  unlist(lapply(fs, function(f) {
    ps <- tryCatch(qs::qread(f), error = function(e) NULL)
    P <- .oa_g(ps, "platforms", NULL)
    if (!length(P) || identical(P, "NA")) return(NULL)
    k <- sub("^plat_(.+)\\.qs$", "\\1", f)
    kinds <- c(compound = "compounds", spectral = "spectral bands", peaks = "peaks", feature = "features")
    lines <- c(sprintf("== Platform check (%s) ==", if (k %in% names(labs)) labs[[k]] else k),
      .oa_line("Tables", paste(vapply(P, function(p) sprintf("%s (%d %s)", p$name, nrow(p$data), kinds[[p$kind]]), ""), collapse = ", ")))
    sh <- .oa_g(.oa_g(ps, "check", NULL), "shared", NULL)
    if (!.oa_blank(sh) && !identical(sh, "NA")) lines <- c(lines, .oa_line("Samples in every table", length(sh)))
    pn <- .oa_g(.oa_g(ps, "check", NULL), "prepNote", NULL)
    if (length(pn) && !identical(pn, "NA")) lines <- c(lines, .oa_line("Each table cleaned on its own (for the check)", paste(sprintf("%s: %s", names(pn), unlist(pn)), collapse = "; ")))
    mg <- .oa_g(ps, "merge", NULL)
    if (identical(.oa_g(ps, "route", "NA"), "merged")) {
      w <- c(mfa = "MFA (each table's first eigenvalue)", equalsd = "equal sum of SDs (favours the smaller table)", sqrtp = "equal total variance", none = "none")
      o <- c(keep = "every measurement kept, labelled by table", best = "the table with fewer missing values",
             average = "average of the tables (standardised)")
      lines <- c(lines, .oa_line("Combined as", "one merged table"),
                 .oa_line("  Block weighting", w[[.oa_g(mg, "weighting", "mfa")]]),
                 .oa_line("  Features in several tables", o[[.oa_g(mg, "overlapRule", "average")]]))
    } else lines <- c(lines, .oa_line("Combined as", "separate layers (one per table)"))
    lines
  }))
}

## ---- Single-cell RNA-seq, cell level (pipeline output in sc/) ----------
.oa_sc_section <- function() {
  rd <- function(f) { f <- file.path("sc", f); if (file.exists(f)) tryCatch(jsonlite::fromJSON(f), error = function(e) NULL) else NULL }
  q <- rd("qc_summary.json")
  if (is.null(q)) return(NULL)
  st <- q$studies
  lines <- c("== Single-cell RNA-seq (cell level) ==",
    .oa_line("Studies", paste(sprintf("%s (%s, %d donors)", st$study, st$technology, st$donors), collapse = ", ")),
    .oa_line("Cells", sprintf("%s kept of %s uploaded (%s doublets removed); %s genes", format(q$cells, big.mark = ","),
             format(sum(st$cellsIn), big.mark = ","), format(sum(st$doublets), big.mark = ","), format(q$genes, big.mark = ","))),
    .oa_line("Ambient RNA correction", if (.oa_blank(q$ambient) || identical(q$ambient, "none")) "none" else paste(q$ambient, "(droplet studies)")))
  ig <- rd("integrate_summary.json")
  if (!is.null(ig)) lines <- c(lines, .oa_line("Integration", sprintf("Harmony on %s; %d variable genes; %d PCs",
                                                                      paste(ig$harmonyVars, collapse = ", "), ig$nHvg, ig$nPcs)))
  cl <- rd("cluster_summary.json")
  if (!is.null(cl)) lines <- c(lines, .oa_line("Clustering", sprintf("resolution %s; %d clusters; mean study mixing %.2f",
                                                                     cl$resolution, cl$nClusters, cl$meanMixing)))
  an <- rd("annotation.json")
  if (!is.null(an)) lines <- c(lines, .oa_line("Cell-type annotation", paste("reference:", sub("^study:", "the labels of study ", an$reference))))
  latest <- function(pat) { f <- list.files("sc", pattern = pat, full.names = TRUE); if (length(f)) f[which.max(file.mtime(f))] else NULL }
  f <- latest("^sc_composition_[0-9]+\\.json$")
  if (!is.null(f)) {
    co <- jsonlite::fromJSON(f)
    lines <- c(lines, .oa_line(sprintf("Composition (%s vs %s)", co$case, co$ref),
               sprintf("%d %s / %d %s donors; %d of %d cell types differ (FDR < 0.05)", co$nCase, co$case, co$nRef, co$ref,
                       sum(co$table$fdr < 0.05), nrow(co$table))))
  }
  f <- latest("^sc_pseudobulk_[0-9]+\\.json$")
  if (!is.null(f)) {
    pb <- jsonlite::fromJSON(f); g <- pb$groups[pb$groups$tested, , drop = FALSE]
    lines <- c(lines, .oa_line(sprintf("Pseudobulk DE (%s vs %s)", pb$case, pb$ref),
               sprintf("edgeR per cell type, donors with %d+ cells; %d of %d cell types tested", pb$minCells, nrow(g), nrow(pb$groups))),
               sprintf("  - %s: %d up, %d down (FDR < 0.05)", g$group, g$nUp, g$nDown))
  }
  lines
}

## ---- Network modules of the knowledge network (GenerateNetworkModules) --
.oa_netmod_section <- function() {
  if (!file.exists("network_modules.qs")) return(NULL)
  x <- tryCatch(qs::qread("network_modules.qs"), error = function(e) NULL)
  if (is.null(x)) return(NULL)
  c("== Network modules (knowledge network) ==",
    .oa_line("Network", sprintf("%d nodes, %d of them your features", x$nNodes, x$nSeeds)),
    .oa_line("Partners kept", sprintf("%d of %d (Steiner-forest connectors, Omics Integrator 2 settings; random features pick them in <= 1 of 10 runs)", x$partnersKept, x$partnersIn)),
    .oa_line("Modules", sprintf("%d (consensus Leiden, resolution %s)", x$nModules, x$resolution)),
    if (!is.null(x$links)) .oa_line("Links among your features", sprintf("%d database interactions vs %s on average for random measured molecules of the same degrees (p %s); modules are not tested one by one",
                                    x$links$edges, x$links$expected, signif(x$links$p, 2))),
    .oa_line("Linked to metadata", sprintf("%d modules (FDR < 0.05)%s", x$nLinked,
             if (.oa_blank(x$adjustedFor)) "" else paste0(", adjusted for ", paste(x$adjustedFor, collapse = ", ")))),
    .oa_line("Tables", "network_modules.csv, network_module_members.csv"))
}

## ---- Top-level entry point ---------------------------------------------
#' Write the consolidated analysis_summary.txt for the Downloads page.
#'
#' Reconstructs a data-overview block and one section per analysis that has
#' been run from persisted state, and writes them to `out.file` in the working
#' (session) directory. Best-effort: on any error it still writes a short
#' placeholder rather than propagating the failure to the caller.
#' @param out.file output file name (relative to the session working dir).
#' @return the output file name, invisibly.
WriteAnalysisSummary <- function(out.file = "analysis_summary.txt") {
  res <- tryCatch({
    reductionSet <- tryCatch(.get.rdt.set(), error = function(e) NULL)
    sel <- .oa_sel_layers()

    # Nothing uploaded yet: don't leave an empty/NA file behind.
    if (is.null(reductionSet) && length(sel) == 0) return(invisible(out.file))

    add <- function(acc, sec) if (is.null(sec)) acc else c(acc, sec, "")
    body <- NULL
    body <- add(body, .oa_dataset_section(reductionSet))
    body <- add(body, .oa_varpart_section(reductionSet))
    body <- add(body, .oa_integration_section(reductionSet))
    body <- add(body, .oa_clustering_section(reductionSet))
    body <- add(body, .oa_corr_section(reductionSet))
    body <- add(body, .oa_intlim_section(reductionSet))
    body <- add(body, .oa_pathway_section())
    body <- add(body, .oa_regulator_section())
    body <- add(body, .oa_sysgen_section())
    body <- add(body, .oa_classification_section())
    body <- add(body, .oa_mediation_section(reductionSet))
    body <- add(body, .oa_hima_section(reductionSet))
    body <- add(body, .oa_causal_section(reductionSet))
    body <- add(body, .oa_meta_section())
    body <- add(body, .oa_platform_section())
    body <- add(body, .oa_netmod_section())
    body <- add(body, .oa_sc_section())

    header <- c("OmicsAnalyst - Analysis Summary",
                paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
                strrep("=", 60), "")
    footer <- c(strrep("-", 60),
                "Notes:",
                " - Adjusted p-values use the Benjamini-Hochberg (FDR) procedure.",
                " - Thresholds and options shown are the values applied in the current session.",
                " - See Rhistory.R for the exact R commands that reproduce this analysis.")

    writeLines(c(header, body, footer), con = out.file, useBytes = TRUE)
    out.file
  }, error = function(e) {
    tryCatch(writeLines(paste("Analysis summary unavailable:", conditionMessage(e)),
                        out.file), error = function(e2) NULL)
    out.file
  })
  invisible(res)
}
