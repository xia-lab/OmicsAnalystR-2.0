## Per-layer normalization for vertical integration (Harmonization page), ported from OmicsAssist.
## opt = "auto": a layer that is still raw (counts / intensities) gets the transform its omics type
## needs, after the low-abundance filter for that type (.prefilter.raw), with missing values imputed
## (QRILC, below detection) where the type expects them; a layer
## that is already normalized is left as it is; a method set on the layer (SetLayerState) overrides
## Auto for that layer. opt = "none": no transform; the layer must then have no missing values. The
## result is saved per layer and is what the filter and scaling steps start from (.harm.input), so
## the order on the page is normalize -> filter -> scale -> remove technical effects.

NormalizeDataMultiOmics <- function(nm, opt = "auto", rare = TRUE){   # rare: FALSE keeps a raw layer's rare features
  sel.nms <- if(nm == "NA") names(mdata.all) else nm;
  msg.vec <<- character(0);
  for(n in sel.nms){
    dataSet <- readDataset(n);
    mat <- as.matrix(qs::qread(dataSet$data.annotated.path));
    # with partial overlap the layer's own samples too: the per-layer tests read them from here (.layer.data)
    mat <- mat[, colnames(mat) %in% c(colnames(dataSet$data.proc.origin), dataSet$extra.samples), drop = FALSE];
    state <- "manual"; tag <- "none"; dataSet$prefilter.n <- NULL;
    meth <- if(identical(opt, "auto")) dataSet$norm.method;   # a method set on the page for this layer
    if(!is.null(meth)){
      tag <- meth;
      if(!identical(tag, "none")){   # a method for raw values: the low-abundance filter as Auto runs it
        n0 <- nrow(mat);
        if(!identical(rare, FALSE) && !identical(rare, "false")) mat <- .prefilter.raw(mat, dataSet$type, .primary.group(colnames(mat)));
        dataSet$prefilter.n <- c(n0, nrow(mat));
      }
    } else if(identical(opt, "auto")){
      declared <- dataSet$declared.state;   # the user's correction on the page ("raw" / "normalized")
      state <- if(.is.clin(dataSet$type)) "normalized" else if(isTRUE(declared %in% c("raw", "normalized"))) declared else .OmicsLayerState(mat);   # clinical: z-scored on reading
      dataSet$state.declared <- isTRUE(declared %in% c("raw", "normalized"));
      if(identical(state, "uncertain"))
        msg.vec <<- c(msg.vec, paste0(dataSet$name, ": could not tell whether the values are raw or already normalized, so they were left as they are. If they are raw, set this layer to Raw."));
      if(identical(state, "raw")){
        tag <- .OmicsTypeNormPlan(mat, dataSet$type);
        n0 <- nrow(mat);
        if(!identical(rare, FALSE) && !identical(rare, "false")) mat <- .prefilter.raw(mat, dataSet$type, .primary.group(colnames(mat)));
        dataSet$prefilter.n <- c(n0, nrow(mat));
      }
      if(identical(state, "scaled"))
        msg.vec <<- c(msg.vec, paste0(dataSet$name, " looks already scaled (each feature mean 0, SD 1); upload normalized, unscaled values so the variance filter can rank features."));
    }
    if(!identical(tag, "none")){   # MS methods leave zeros as missing
      mat <- tryCatch(.OmicsApplyNorm(mat, tag, impute = "none"), error = function(e){ msg.vec <<- paste0(dataSet$name, ": ", conditionMessage(e)); NULL });
      if(is.null(mat)) return(0);
    }
    imputed <- anyNA(mat);
    how <- if(is.null(dataSet$impute.method)) "qrilc" else dataSet$impute.method;
    if(imputed){
      if(identical(opt, "none") || identical(meth, "none")){
        msg.vec <<- paste0(dataSet$name, " has missing values. Choose Auto or a method for it (missing values are then imputed), or upload a table without them.");
        return(0);
      }
      mat <- .impute(mat, how);   # never leaves missing values for scaling and integration
    }
    path <- paste0(sub("\\.[^.]*$", "", n), "_data_norm.qs");
    qs::qsave(as.data.frame(mat), path);
    dataSet$data.norm.path <- path;
    dataSet$norm.tag <- tag; dataSet$input.state <- state;
    dataSet$norm.imputed <- imputed; dataSet$impute.used <- how;
    dataSet$norm.opt <- .norm.label(dataSet);   # shown in analysis_summary.txt
    RegisterData(dataSet);
  }
  return(1);
}

# The user's correction of the detected state for one layer: "detect", "raw" or "normalized"; and the
# normalization method set for it: "auto", "none" or one of .norm.choices; and how its missing values are filled.
SetLayerState <- function(nm, state = "detect", method = "auto", impute = "qrilc"){
  dataSet <- readDataset(nm);
  dataSet$declared.state <- if(state %in% c("raw", "normalized")) state else NULL;
  dataSet$norm.method <- if(method %in% c("none", names(.norm.menu))) method else NULL;
  dataSet$impute.method <- if(impute %in% names(.impute.labs)) impute else NULL;
  dataSet$state.by <- NULL;   # now the user's choice, not the platform check's
  RegisterData(dataSet);
  return(1);
}

# The matrix the harmonization filter starts from: the normalized one once normalization has run.
.harm.input <- function(dataSet){
  p <- dataSet$data.norm.path;
  qs::qread(if(!is.null(p) && file.exists(p)) p else dataSet$data.annotated.path);
}

# What normalization did to each layer, for the page and the analysis summary.
GetNormalizationSummary <- function(){
  paste(vapply(names(mdata.all), function(n){ d <- readDataset(n);
    paste0(if(is.null(d$readableType)) n else d$readableType, ": ", .norm.label(d)) }, ""), collapse = "; ");
}

# (the _qrilc tags: zeros count as missing; the filling is the layer's own choice, .impute)
.norm.labs <- c(none = "none", logcpm = "TMM log2-CPM", rle = "RLE log2-CPM", uq = "upper quartile log2-CPM", cpm = "log2-CPM",
                vst = "VST (DESeq2)", log = "log2", clr = "centred log-ratio",
                tss_log = "relative abundance + log2", vsn = "VSN", vsn_qrilc = "VSN", pqn_log_qrilc = "PQN + log2",
                sum_log_qrilc = "total sum + log2", log_median_qrilc = "log2 + median centring",
                log_quantile_qrilc = "log2 + quantile", log_qrilc = "log2");
.impute.labs <- c(qrilc = "QRILC", knn = "KNN", halfmin = "half-minimum");
.imp.note <- function(d) if(!isTRUE(d$norm.imputed)) "" else
  paste0(", missing values imputed (", .impute.labs[[if(is.null(d$impute.used)) "qrilc" else d$impute.used]], ")");
# Short names for the per-layer menu (missing values are imputed whatever the method, so the menu leaves it out).
.norm.menu <- c(logcpm = "TMM log2-CPM", rle = "RLE log2-CPM", uq = "Upper quartile log2-CPM", cpm = "log2-CPM, library size only",
                vst = "VST (DESeq2)", log = "log2", clr = "Centred log-ratio (CLR)",
                tss_log = "Relative abundance, log2", vsn = "VSN", vsn_qrilc = "VSN", pqn_log_qrilc = "PQN, log2",
                sum_log_qrilc = "Total sum, log2", log_median_qrilc = "log2, median centring", log_quantile_qrilc = "log2, quantile",
                log_qrilc = "log2");

# The methods a layer's menu offers, by omics type (Auto's pick, .OmicsTypeNormPlan, is always one of them).
.norm.choices <- function(mat, omicsType = ""){
  t <- tolower(as.character(omicsType));
  if(grepl("^mic", t)) return(c("clr", "tss_log"));
  # RNA: ExpressAnalyst's count methods (its median-of-ratios left out: RLE is the same scaling) and its VSN for arrays
  if(grepl("rna|seq|count|gene", t)) return(if(.is.counts(mat)) c("logcpm", "rle", "uq", "cpm", "vst", "log") else c("log", "log_quantile_qrilc", "vsn"));
  if(grepl("prot", t)) return(c("vsn_qrilc", "log_median_qrilc", "log_quantile_qrilc", "log_qrilc"));
  if(grepl("^met|lipid", t)) return(c("pqn_log_qrilc", "sum_log_qrilc", "log_median_qrilc", "log_qrilc"));
  c("vsn", "log", "log_quantile_qrilc");
}

# What Auto normalization would do with a layer: its detected state and the transform its omics type
# gets when raw. Run on the upload page (GetUploadCheckJson) and kept on the dataset for Harmonization.
.norm.preview <- function(d, ann = NULL){
  if(is.null(ann)) ann <- as.matrix(qs::qread(d$data.annotated.path));
  list(state = if(.is.clin(d$type)) "normalized" else .OmicsLayerState(ann), tag = .OmicsTypeNormPlan(ann, d$type), na = anyNA(ann), type = d$type);
}

# One row per layer for the Harmonization table: size and missing values as uploaded, then (once applied)
# the values found, the transform, and the features kept by the low-abundance and the page's filter.
GetHarmonizationRows <- function(){
  rows <- lapply(names(mdata.all), function(n){
    d <- readDataset(n);
    ann <- as.matrix(qs::qread(d$data.annotated.path));
    ann <- ann[, colnames(ann) %in% colnames(d$data.proc.origin), drop = FALSE];
    st <- d$input.state; tg <- d$norm.tag; na.pct <- round(100 * mean(is.na(ann)), 1);
    zero.pct <- round(100 * mean(ann == 0, na.rm = TRUE), 1);   # in raw values a zero is usually "not detected"
    grp <- .primary.group(colnames(ann));
    tf <- paste0(if(is.null(tg) || tg == "none") "left as is" else .norm.labs[[tg]], .imp.note(d));
    # Before Apply: what Auto would do (checked on the upload page, .norm.preview).
    plan <- detected <- plan.kept <- NA;
    pv <- if(identical(d$norm.preview$type, d$type)) d$norm.preview else .norm.preview(d, ann);
    if(is.null(tg)){
      if(pv$state == "raw") plan.kept <- nrow(.prefilter.raw(ann, d$type, grp));   # what Auto's low-abundance filter would keep
      plan <- .norm.labs[[pv$tag]];
      detected <- if(.is.clin(d$type)) "left as is (z-scored when read)" else if(pv$state == "raw") paste0(plan, " (values look raw)") else
        paste0("left as is (", c(normalized = "they look already normalized", scaled = "they look already scaled",
                                 uncertain = "unclear whether raw; set Raw to normalize")[[pv$state]], ")");
    }
    ch <- if(.is.clin(d$type)) character(0) else .norm.choices(ann, d$type);
    list(name = n, label = if(is.null(d$readableType)) n else d$readableType,
         methods = data.frame(tag = ch, label = unname(.norm.menu[ch]), stringsAsFactors = FALSE),
         labels = as.list(.norm.menu[ch]),   # tag -> name, for the table before Apply
         n_in = nrow(ann), na_pct = na.pct, zero_pct = zero.pct,
         can_miss = !.is.clin(d$type) && (na.pct > 0 || zero.pct > 0 && grepl("prot|^met|lipid", d$type)),   # values to fill: missing, or MS zeros
         plan_kept = plan.kept, rare_why = .prefilter.why(d$type, !is.null(grp)),
         applied = !is.null(tg),
         # the "Values are" menu's guess: what Auto found once applied, else what it will find (the user's choice aside)
         guess = if(is.null(st) || st == "manual" || isTRUE(d$state.declared)) pv$state else st,
         transform = tf,
         plan = plan, plan_detect = detected,
         auto = unname(.norm.menu[pv$tag]),   # Auto's method when the values are raw, applied or not (the settings menu's Auto item)
         n_prefilter = if(length(d$prefilter.n) == 2) d$prefilter.n[2] else NA,
         n_kept = if(is.null(d$data.filt) || !is.matrix(d$data.filt) && !is.data.frame(d$data.filt)) NA else nrow(d$data.filt));
  });
  jsonlite::toJSON(rows, auto_unbox = TRUE, na = "null");
}

# Who set a layer's state: the user on the page, or the platform check (which normalizes each platform on its own).
.declared.note <- function(d) if(!isTRUE(d$state.declared)) "" else if(is.null(d$state.by)) " (as set)" else paste0(" (", d$state.by, ")");

.norm.label <- function(d){
  lab <- .norm.labs;
  st <- if(is.null(d$input.state)) "manual" else d$input.state;
  tg <- if(is.null(d$norm.tag)) "none" else d$norm.tag;
  if(st == "manual") return(paste0(if(tg == "none") "none (uploaded values)" else paste0("as set → ", lab[[tg]]),
    if(length(d$prefilter.n) == 2) sprintf(" (%d of %d features kept by the low-abundance filter)", d$prefilter.n[2], d$prefilter.n[1]) else "",
    .imp.note(d)));
  paste0(c(raw = "raw values", normalized = "already normalized", scaled = "already scaled",
           uncertain = "unclear whether raw")[[st]], .declared.note(d), " → ",
         if(tg == "none") "left as is" else lab[[tg]],
         if(length(d$prefilter.n) == 2 && st == "raw") sprintf(" (%d of %d features kept by the low-abundance filter)", d$prefilter.n[2], d$prefilter.n[1]) else "",
         .imp.note(d));
}

# Low-abundance filter for a RAW layer, by omics type (OmicsAssist's PrefilterOmicsByType): sequencing
# counts edgeR filterByExpr (sized on the smallest group); microbiome taxa above 0.01% in >= 10% of
# samples; metabolomics present in >= 80% and proteomics in >= 70% of the samples of at least one
# group; other layers missing or zero in at most half the samples. Never leaves fewer than 10 features.
.prefilter.raw <- function(m, omicsType = "", group = NULL, min.keep = 10L){
  m <- as.matrix(m); t <- tolower(as.character(omicsType)); nS <- ncol(m);
  if(nrow(m) <= min.keep || nS < 5L) return(m);
  if(!is.null(group) && (length(group) != nS || length(unique(group)) < 2L)) group <- NULL;
  present.in <- function(min.prop){
    p <- is.finite(m) & m > 0;
    grps <- if(is.null(group)) list(seq_len(nS)) else split(seq_len(nS), group);
    Reduce(`|`, lapply(grps, function(i) rowMeans(p[, i, drop = FALSE]) >= min.prop));
  }
  keep <- if(grepl("^mic", t)){
    cs <- colSums(m, na.rm = TRUE); cs[cs <= 0] <- NA;
    rowMeans(sweep(m, 2, cs, "/") > 1e-4, na.rm = TRUE) >= 0.10;
  } else if(grepl("rna|seq|count|gene", t)){   # also normalized counts: its rule is on counts per million
    cnt <- m; cnt[is.na(cnt)] <- 0;
    tryCatch(edgeR::filterByExpr(cnt, group = group), error = function(e) rep(TRUE, nrow(m)));
  } else if(grepl("^met|lipid", t)){
    present.in(0.80);
  } else if(grepl("prot", t)){
    present.in(0.70);
  } else {
    rowMeans(!is.finite(m) | m == 0) <= 0.5;
  }
  keep[is.na(keep)] <- FALSE;
  if(sum(keep) >= min.keep) m[keep, , drop = FALSE] else m;
}

# Why .prefilter.raw removes a layer's features, in words for the Harmonization table ("59 <why>").
.prefilter.why <- function(omicsType = "", grouped = TRUE){
  t <- tolower(as.character(omicsType)); of <- if(grouped) "of the samples of every group" else "of the samples";
  if(grepl("^mic", t)) "rare (above 0.01% in under 10% of the samples)"
  else if(grepl("rna|seq|count|gene", t)) "with too few counts (edgeR filterByExpr)"
  else if(grepl("^met|lipid", t)) paste("detected in under 80%", of)
  else if(grepl("prot", t)) paste("detected in under 70%", of)
  else "missing or zero in over half the samples";
}

# Primary factor (first metadata column) for the layer's samples, or NULL when it is continuous.
.primary.group <- function(smpls){
  rdt <- tryCatch(.get.rdt.set(), error = function(e) NULL);
  rs <- rdt$dataSet;
  meta <- if(is.list(rs)) .meta.all(rdt) else NULL;   # with partial overlap, the samples of one layer only too
  if(!is.data.frame(meta) || ncol(meta) < 1L || !all(smpls %in% rownames(meta))) return(NULL);
  col <- colnames(meta)[1];
  if(identical(unname(rs$meta.types[col]), "cont")) return(NULL);
  as.character(meta[smpls, col]);
}

# log2 an intensity matrix; zeros / non-positive values are below detection: NA, then QRILC.
.OmicsLogQrilc <- function(m, impute = "qrilc"){
  m[!is.finite(m) | m <= 0] <- NA;
  .impute(log2(m), impute);
}

# Fill missing values: "qrilc" from below the detection limit (left-censored, mass spectrometry), "knn" from the 10
# most similar features (missing at random), "halfmin" half each feature's smallest value; "none" leaves them.
.impute <- function(m, how = "qrilc"){
  if(identical(how, "none") || !anyNA(m)) return(m);
  if(identical(how, "knn")) return(withr::with_seed(123L, impute::impute.knn(as.matrix(m), k = 10)$data));
  if(identical(how, "halfmin")) return(.half.min(m));
  qrilc_impute(m);
}

.OmicsApplyNorm <- function(mat, tag, impute = "qrilc"){
  mat <- as.matrix(mat); out <- mat;
  if(tag %in% c("logcpm", "rle", "uq", "cpm", "vst", "log", "clr", "tss_log", "pqn_log_qrilc", "sum_log_qrilc")) mat[!is.na(mat) & mat < 0] <- 0;
  if(tag %in% c("logcpm", "rle", "uq", "cpm")){
    cnt <- round(mat); cnt[is.na(cnt)] <- 0;
    y <- suppressWarnings(edgeR::calcNormFactors(edgeR::DGEList(counts = cnt), method = c(logcpm = "TMM", rle = "RLE", uq = "upperquartile", cpm = "none")[[tag]]));
    f <- y$samples$norm.factors;
    if(!all(is.finite(f) & f > 0))   # RLE: every gene has a zero somewhere; upper quartile: a sample's upper quartile is zero
      stop(.norm.menu[[tag]], " found no scaling factor for ", sum(!is.finite(f) | f <= 0), " samples (too many zero counts). Choose TMM log2-CPM.");
    out <- edgeR::cpm(y, log = TRUE, prior.count = 2);
  } else if(tag == "vst"){
    cnt <- round(mat); cnt[is.na(cnt)] <- 0; storage.mode(cnt) <- "integer";
    dds <- DESeq2::DESeqDataSetFromMatrix(cnt, data.frame(row.names = colnames(cnt)), ~1);
    dds <- DESeq2::estimateSizeFactors(dds, type = "poscounts");   # copes with a zero in every gene
    v <- suppressMessages(tryCatch(DESeq2::vst(dds, blind = TRUE), error = function(e) DESeq2::varianceStabilizingTransformation(dds, blind = TRUE)));   # vst needs 1000 genes above 5 counts
    out <- SummarizedExperiment::assay(v);
  } else if(tag == "log"){
    mat[!is.na(mat) & mat <= 0] <- min(mat[mat > 0], na.rm = TRUE) / 10;
    out <- log2(mat);
  } else if(tag == "clr"){
    # total-sum scaling, pseudo-count at the zeros (half the smallest proportion), then centred log2
    out <- apply(mat, 2, function(col){
      s <- sum(col, na.rm = TRUE); if(!is.finite(s) || s <= 0) return(rep(0, length(col)));
      p <- col / s; nzp <- p[is.finite(p) & p > 0];
      p[!is.finite(p) | p <= 0] <- if(length(nzp)) min(nzp) / 2 else 1e-6;
      l <- log2(p); l - mean(l);
    });
  } else if(tag %in% c("vsn", "vsn_qrilc")){
    out <- vsn::justvsn(mat);   # per-sample calibration + glog2 (what limma::normalizeVSN runs); leaves NAs
    if(tag == "vsn_qrilc") out <- .impute(out, impute);
  } else if(tag == "tss_log"){
    out <- apply(mat, 2, function(col){
      s <- sum(col, na.rm = TRUE); if(!is.finite(s) || s <= 0) return(rep(0, length(col)));
      p <- col / s; nzp <- p[is.finite(p) & p > 0];
      p[!is.finite(p) | p <= 0] <- if(length(nzp)) min(nzp) / 2 else 1e-6;
      log2(p);
    });
  } else if(tag == "pqn_log_qrilc"){
    out <- .OmicsLogQrilc(PQNNorm(mat), impute);
  } else if(tag == "sum_log_qrilc"){
    s <- colSums(mat, na.rm = TRUE); s[!is.finite(s) | s <= 0] <- NA;
    out <- .OmicsLogQrilc(sweep(mat, 2, s / stats::median(s, na.rm = TRUE), "/"), impute);   # each sample to the median total
  } else if(tag %in% c("log_median_qrilc", "log_quantile_qrilc", "log_qrilc")){
    l <- mat; l[!is.finite(l) | l <= 0] <- NA; l <- log2(l);
    if(tag == "log_median_qrilc"){ med <- apply(l, 2, stats::median, na.rm = TRUE); l <- sweep(l, 2, med - stats::median(med, na.rm = TRUE)); }
    if(tag == "log_quantile_qrilc") l <- limma::normalizeQuantiles(l);
    out <- .impute(l, impute);
  }
  dimnames(out) <- dimnames(mat);
  out;
}

# Raw layer -> plan by omics type (OmicsAnalyst type codes: rna_b, mirna, prot, met_t, met_u, mic_m, ...).
#   RNA-seq / miRNA: TMM log2-CPM for integer counts, log2 for TPM/FPKM-like values; proteomics: VSN
#   then QRILC; metabolomics / lipids: PQN, log2, QRILC; microbiome: centred log-ratio; anything else: VSN.
.OmicsTypeNormPlan <- function(mat, omicsType = ""){
  t <- tolower(as.character(omicsType));
  if(grepl("^mic", t)) return("clr");
  if(grepl("rna|seq|count|gene", t)) return(if(.is.counts(mat)) "logcpm" else "log");
  if(grepl("prot", t)) return("vsn_qrilc");
  if(grepl("^met|lipid", t)) return("pqn_log_qrilc");
  "vsn";
}

.is.counts <- function(m){
  nz <- m[is.finite(m) & m > 0]; if(length(nz) > 2000L) nz <- nz[seq_len(2000L)];
  length(nz) > 0L && mean(nz == round(nz)) > 0.95 && min(m, na.rm = TRUE) >= 0;
}

# Input state of a layer: "raw" (counts / intensities / proportions -> transform), "normalized" (e.g.
# log values from a single-omics workflow -> left as is), "scaled" (already z-scored) or "uncertain"
# (left as is, with a warning to declare it). Raw data show a mean-variance trend (log SD rises with
# log mean, slope ~1) and right-skewed features; log-scale data do not. Checked on 47 tables of known
# state (tools/test_layer_state.R).
.OmicsLayerState <- function(mat){
  m <- suppressWarnings(matrix(as.numeric(as.matrix(mat)), nrow = nrow(mat)));
  if(all(is.na(m))) return("normalized");
  rmean <- rowMeans(m, na.rm = TRUE); rsd <- apply(m, 1, stats::sd, na.rm = TRUE);
  ok <- is.finite(rmean) & is.finite(rsd) & rsd > 0;
  if(sum(ok) >= 5L && stats::median(abs(rmean[ok])) < 0.15 && abs(stats::median(rsd[ok]) - 1) < 0.25) return("scaled");
  if(mean(m < 0, na.rm = TRUE) > 0.10) return("normalized");   # centred log values
  if(.is.counts(m)) return("raw");
  mx <- max(m, na.rm = TRUE);
  if(!.raw.signature(m, rmean, rsd)) return("normalized");
  if(mx <= 1 || mx >= 20) return("raw");   # proportions, or a range no log scale reaches
  "uncertain";                             # raw-looking but in a log-like range (1-20): do not risk a second log
}

# Mean-variance slope >= 0.75 and median feature skewness >= 0.3 (raw); both ~0 after a log transform.
# 10 features are enough: at the former 20 a targeted NMR panel of 18 urine concentrations stayed unlogged; random
# 10-18-feature panels of the example tables are called raw in 82-100% of raw ones and 0% of normalized ones.
.raw.signature <- function(m, rmean, rsd){
  ok <- is.finite(rmean) & is.finite(rsd) & rmean > 0 & rsd > 0;
  if(sum(ok) < 10L) return(FALSE);
  slope <- unname(stats::coef(stats::lm(log(rsd[ok]) ~ log(rmean[ok])))[2]);
  sk <- apply(m[ok, , drop = FALSE], 1, function(v){ v <- v[is.finite(v)]; s <- stats::sd(v);
    if(length(v) < 5L || !is.finite(s) || s == 0) NA else mean((v - mean(v))^3) / s^3 });
  isTRUE(slope >= 0.75) && isTRUE(stats::median(sk, na.rm = TRUE) >= 0.3);
}

# Probabilistic quotient normalization (dilution): divide each sample by its median quotient to the median sample.
PQNNorm <- function(data, ref = NULL){
  data <- as.matrix(data);
  if(is.null(ref)) ref <- apply(data, 1, stats::median, na.rm = TRUE);
  ref[!is.finite(ref) | ref <= 0] <- NA;
  quo <- sweep(data, 1, ref, FUN = "/"); quo[!is.finite(quo) | quo <= 0] <- NA;
  f <- apply(quo, 2, stats::median, na.rm = TRUE); f[!is.finite(f) | f <= 0] <- 1;
  sweep(data, 2, f, FUN = "/");
}

# Impute missing values on the log scale from the low tail (QRILC, imputeLCMD); half-minimum fallback.
qrilc_impute <- function(logmat, seed = 123L){
  logmat <- as.matrix(logmat);
  if(!anyNA(logmat)) return(logmat);
  if(!requireNamespace("imputeLCMD", quietly = TRUE)) return(.half.min(logmat));
  tryCatch({ set.seed(seed); out <- imputeLCMD::impute.QRILC(logmat)[[1]];
    dimnames(out) <- dimnames(logmat); if(anyNA(out)) .half.min(out) else out },
    error = function(e) .half.min(logmat));
}
# Half each feature's smallest value, on the log2 scale (its minimum - 1); 0 for a feature with no value.
.half.min <- function(m){
  m <- as.matrix(m);
  for(r in seq_len(nrow(m))){ na <- is.na(m[r, ]);
    if(any(na)){ mn <- suppressWarnings(min(m[r, !na])); m[r, na] <- if(is.finite(mn)) mn - 1 else 0 } }
  m;
}

# The Harmonization page's "Edit metadata" tab title: what the metadata hold, and what may need fixing.
# Returns c(title, "1" when the tab should open: the first (default comparison) column has a group under
# 3 samples or missing values, or a group column looks like numbers).
GetMetaSummary <- function(){
  ds <- .get.rdt.set()$dataSet; meta <- ds$meta.info;
  if(is.null(meta) || !ncol(meta)) return(c("Metadata: none", "0"));
  ty <- ds$meta.types[colnames(meta)]; ty[is.na(ty)] <- "disc";
  na <- colnames(meta)[vapply(meta, function(v) any(is.na(v) | trimws(as.character(v)) %in% c("", "NA")), TRUE)];
  num <- colnames(meta)[ty == "disc" & vapply(meta, function(v){ v <- as.character(v[!is.na(v)]);
    length(unique(v)) > 10 && !anyNA(suppressWarnings(as.numeric(v))) }, TRUE)];
  num <- setdiff(num, .id.columns());
  p <- colnames(meta)[1]; tab <- table(meta[[1]]);
  small <- ty[[1]] == "disc" && length(tab) && min(tab) < 3;
  fix <- c(if(small) paste0(p, " has a group with ", min(tab), " sample", if(min(tab) == 1) "" else "s"),
           if(p %in% na) paste0(p, " has missing values"),
           if(length(num)) paste0(paste(num, collapse = ", "), if(length(num) == 1) " looks" else " look", " like numbers but is set as groups"));
  n <- ncol(meta); nd <- sum(ty == "disc");
  title <- paste0("Metadata: ", n, " column", if(n == 1) "" else "s", " (", paste(c(if(nd) paste0(nd, " group column", if(nd == 1) "" else "s"), if(n > nd) paste(n - nd, "numeric")), collapse = ", "), ")",
                  if(length(na)) paste0(" · ", length(na), " with missing values") else "",
                  if(length(fix)) paste0(" · check: ", paste(fix, collapse = "; ")) else " · edit if needed");
  c(title, if(length(fix)) "1" else "0");
}
