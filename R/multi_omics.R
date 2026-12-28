

DoIntegrativeAnalysis <- function(method, sign="both", threshold=0.6, nComp){
  load_igraph();
  intRes <- DoDimensionReductionIntegrative(method);
  threshold <- as.numeric(threshold)
  sel.inx <- mdata.all==1;
  sel.nms <- names(mdata.all)[sel.inx]
  data <- list()
  labels <- vector();
  for(i in 1:length(sel.nms)){
    dataSet <- readDataset(sel.nms[i])
    dat <- dataSet$data.proc
    df <- data.frame(dat, stringsAsFactors = FALSE)
    df <- t(df)
    data[[sel.nms[i]]] <- df
    labels <- c(labels, dataSet$enrich_ids)
  }
  reductionSet<-.get.rdt.set();
  res <- reductionSet$dim.res
  net.res <- mixOmics:::network(res, cutoff = threshold, save="jpeg")
  
  cor_edge_list <- igraph:::as_data_frame(net.res$gR, 'edges');
  if(sign == "both"){
    cor.inx <- abs(cor_edge_list$weight) > threshold
  }else if(sign == "positive"){
    cor.inx <- cor_edge_list$weight > threshold
  }else{
    cor.inx <- cor_edge_list$weigth < -threshold
  }
  
  only_sig <- cor_edge_list[cor.inx, ];
  new_g <- graph_from_data_frame(only_sig, F);
  
  type.list <- list()
  for(i in 1:length(sel.nms)){
    type.list[[sel.nms[[i]]]] <- unique(cor_edge_list[,i]);
  }
  ProcessGraphFile(new_g, labels, type.list, T);
}

NormalizeDataWrapper <-function (nm, opt, colNorm){
  if(nm == "NA"){
    sel.nms <- names(mdata.all)
  }else{
    sel.nms <- c(nm);
  }
  for(i in 1:length(sel.nms)){
    dataSet = readDataset(sel.nms[i])
    data <- NormalizingDataOmics(dataSet$data.filtered, opt, colNorm, "NA")
    dataSet$data.proc <- data;
    if(exists("m2m",dataSet)){
      data.norm.taxa <- lapply(dataSet$dataSet$data.filt.taxa, function(x) {
        NormalizingDataOmics(x, opt, colNorm, "NA")
      }
      )
      dataSet$data.proc.taxa <- data.norm.taxa
    }
    fast.write(data, paste0("table_", dataSet$name));
    dataSet$norm.opt <- opt;      # recorded for the analysis summary / reproducibility
    dataSet$col.norm <- colNorm;
    RegisterData(dataSet)
  }
  return(1)
}

######## Partial sample overlap ########
# SanityCheckMeta reduces every layer (data.proc) and the metadata (meta.info) to the samples all
# layers share; joint methods (MCIA, DIABLO, NMF, correlation, ...) use those. When layers overlap
# only partly, per-layer analyses can use each layer's own samples instead:
#   .layer.data(dataSet)  the layer's data on its shared + own extra samples
#   .meta.all()           metadata rows for those samples
# Extra samples are rebuilt from the annotated data with the features and scaling of data.proc, the
# source FilterDataMultiOmicsHarmonization also filters. Shared samples deleted on the metadata page
# or left out by the analysis plan are no longer in data.proc / meta.info and stay out.

.partial.overlap <- function(rdtSet = .get.rdt.set()) isTRUE(rdtSet$dataSet$partial.overlap)

.layer.data <- function(dataSet, rdtSet = .get.rdt.set(), scaled = TRUE) {
  extra <- dataSet$extra.samples;
  if (!.partial.overlap(rdtSet) || length(extra) == 0) return(if (scaled) dataSet$data.proc else .unscaled(dataSet));
  ann <- .harm.input(dataSet);
  cols <- intersect(c(colnames(dataSet$data.proc), extra), colnames(ann));
  rows <- intersect(rownames(dataSet$data.proc), rownames(ann));
  m <- as.matrix(ann[rows, cols, drop = FALSE]);
  so <- dataSet$scale.opt;
  if (scaled && !is.null(so) && so != "NA") m <- NormalizingDataOmics(m, "NA", "NA", so);
  m;
}

# The layer before scaling (data.filt: normalized, transformed and filtered) on X's rows and columns; X itself when the
# unscaled copy does not line up. Scaling is AutoNorm by default, so every feature of data.proc has variance 1: fold
# changes and "the N most variable features" must come from these values (.layer.data(..., scaled = FALSE), .feature.var).
.unscaled <- function(ds, X = ds$data.proc) {
  U <- ds$data.filt;
  if (is.null(U) || !all(rownames(X) %in% rownames(U)) || !all(colnames(X) %in% colnames(U))) return(as.matrix(X));
  as.matrix(U)[rownames(X), colnames(X), drop = FALSE];
}
# each feature's variance before scaling (rows of X, features x samples), for "keep the N most variable" caps
.feature.var <- function(ds, X = ds$data.proc) {
  apply(.unscaled(ds, X), 1, stats::var, na.rm = TRUE);
}

.meta.all <- function(rdtSet = .get.rdt.set()) {
  mi <- rdtSet$dataSet$meta.info;
  ex <- rdtSet$dataSet$meta.extra;
  if (!.partial.overlap(rdtSet) || is.null(ex) || nrow(ex) == 0) return(mi);
  ex <- ex[!(rownames(ex) %in% rownames(mi)), , drop = FALSE];
  # the metadata page may have changed column types or added columns: follow meta.info
  out <- as.data.frame(lapply(colnames(mi), function(cn) {
    a <- mi[[cn]];
    b <- if (cn %in% colnames(ex)) ex[[cn]] else rep(NA, nrow(ex));
    if (is.factor(a)) factor(c(as.character(a), as.character(b)))
    else if (is.numeric(a)) c(a, suppressWarnings(as.numeric(as.character(b))))
    else c(as.character(a), as.character(b))
  }), stringsAsFactors = FALSE, check.names = FALSE);
  colnames(out) <- colnames(mi);
  rownames(out) <- c(rownames(mi), rownames(ex));
  out;
}

# Sample counts behind the "partial overlap" notes: shared, all (per layer and overall).
GetPartialOverlapSummary <- function() {
  rdtSet <- .get.rdt.set();
  if (!.partial.overlap(rdtSet)) return(c(0));
  per <- vapply(names(mdata.all), function(n) {
    ds <- readDataset(n); ncol(ds$data.proc) + length(ds$extra.samples)
  }, numeric(1));
  c(nrow(rdtSet$dataSet$meta.info), nrow(.meta.all(rdtSet)), per);
}

ScaleDataWrapper <-function (nm, scaleNorm){
  if(nm == "NA"){
    sel.nms <- names(mdata.all)
  }else{
    sel.nms <- c(nm);
  }
  for(i in 1:length(sel.nms)){
    dataSet = readDataset(sel.nms[i])
    data <- NormalizingDataOmics(dataSet$data.filt, "NA", "NA", scaleNorm)
    dataSet$data.proc <- data;
    dataSet$scale.opt <- scaleNorm;   # reapplied by .layer.data to the layer's own samples
    if(exists("m2m",dataSet)){
      data.norm.taxa <- lapply(dataSet$dataSet$data.filt.taxa, function(x) {
        NormalizingDataOmics(x, "NA", "NA", scaleNorm)
      })
      dataSet$data.proc.taxa <- data.norm.taxa
    }
    RegisterData(dataSet)
  }
  return(1);
}

# tech, keep: the batch columns the page will remove (RemoveTechnicalEffects); the features are ranked with their
# effects removed, so a feature varying mostly between batches does not take a place (MOFA FAQ). Values stay as they are.
# maxFeat: Feature selection, the integration methods' share of the layer (its most variable features, .dr.cap); NA: the default
FilterDataMultiOmicsHarmonization <- function(dataName,filterMethod, filterPercent = 0, tech = "", keep = "", maxFeat = NA){
  filterPercent <- as.numeric(filterPercent);
  if(dataName == "NA"){
    sel.nms <- names(mdata.all)
  } else {
    sel.nms <- c(dataName);
  }
  tech <- trimws(strsplit(tech, ",", fixed = TRUE)[[1]]); tech <- tech[nzchar(tech)];
  if(filterPercent > 0 && length(tech)){
    rdt <- .get.rdt.set(); meta <- rdt$dataSet$meta.info;
    tech <- intersect(tech, colnames(meta));
    if(!nzchar(keep) || !(keep %in% colnames(meta)) || keep %in% tech) keep <- "";
    all.ds <- lapply(names(mdata.all), readDataset);
  }

  for(i in 1:length(sel.nms)){
    dataSet <- readDataset(sel.nms[i])
    int.mat <- .harm.input(dataSet);   # normalized layer when normalization has run
    int.mat <- int.mat[,colnames(int.mat) %in% colnames(dataSet$data.proc.origin)];
    rank.mat <- int.mat;
    if(filterPercent > 0 && length(tech)){
      tm <- .tech.model(dataSet, tech, keep, colnames(int.mat), meta, rdt$dataSet$meta.types, all.ds, dataSet$readableType %||% sel.nms[i]);
      if(is.list(tm) && !is.null(tm$Tm)) rank.mat <- limma::removeBatchEffect(as.matrix(int.mat), covariates = tm$Tm, design = tm$D);
    }

    if(filterPercent <= 0){
      data <- as.matrix(int.mat);   # nothing to remove: keep every feature, also when the layer was uploaded autoscaled
    }else if(filterMethod == "variance"){
      data <- FilterDataByVariance(rank.mat, filterPercent);
    }else{
      # OPTIMIZED: Use matrixStats::rowVars() for 60-100x speedup
      if(!is.matrix(int.mat)) int.mat <- as.matrix(int.mat)
      if(requireNamespace("matrixStats", quietly = TRUE)){
        featVar <- matrixStats::rowVars(int.mat);
      } else {
        featVar <- apply(int.mat, 1, var);
      }
      if(var(featVar) < 0.001){
        print("Detected autoscale");
        msg.vec <<- paste0(dataSet$name, " appears to be autoscaled. Filtering can not be performed on autoscaled dataset!");
        return(2);
      }
      res <- PerformFeatureFilter(t(rank.mat), filterMethod, filterPercent, "", T);
      data <- t(res$data);
    }
    if(any(class(data) == "character")){
      msg.vec <<- paste0(dataSet$name, " appears to be autoscaled. Filtering can not be performed on autoscaled dataset!");
      print("Detected autoscale");
      return(2)
    }
    if(!identical(rank.mat, int.mat)) data <- as.matrix(int.mat)[rownames(data), , drop = FALSE];   # the kept features, uncorrected
    dataSet$data.filt <- data;
    dataSet$filter.method <- filterMethod;      # recorded for the analysis summary / reproducibility
    dataSet$filter.percent <- filterPercent;
    dataSet$max.feat <- if(is.na(as.integer(maxFeat))) NULL else max(2L, as.integer(maxFeat));
    if(exists("m2m",dataSet)){
      data.norm.taxa <- lapply(dataSet$dataSet$data.annotated.taxa, function(x) {
        if(filterMethod == "variance"){
          data <- FilterDataByVariance(x, filterPercent);
        }else{
          res <- PerformFeatureFilter(t(x), filterMethod, filterPercent, "", T);   # takes the percent itself
          data <- t(res$data);
        }
        return(data);
      })
      dataSet$data.filt.taxa <- data.norm.taxa
    }

    RegisterData(dataSet)
  }
  return(1)
}

FilterDataByVariance <- function(data, filterPercent){
  # OPTIMIZED: Use matrixStats::rowVars() for 60-100x speedup
  if(!is.matrix(data)) data <- as.matrix(data)
  if(requireNamespace("matrixStats", quietly = TRUE)){
    featVar <- matrixStats::rowVars(data);
  } else {
    featVar <- apply(data, 1, var);
  }
  if(var(featVar) < 0.001){
    return("Already autoscaled");
  }
  if(filterPercent <= 0){
    return(data);   # 0%: keep every feature (the 0% quantile is the minimum, and "> minimum" dropped the lowest one)
  }
  varThresh <- quantile(featVar, (filterPercent/100));
  featKeep <- which(featVar > varThresh);
  data <- data[featKeep, ];
  return(data);
}

#'Plot PCA plot for multi-omics samples
#'@description 
#'@param imgNm name of the image to output
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
#'

# QC plot labels for the layers: the omics type ("Transcriptomics"); the file name is added only when
# two layers have the same type.
.qc.layer.labels <- function(nms){
  lab <- vapply(nms, function(nm){
    ds <- tryCatch(readDataset(nm), error = function(e) NULL);
    l <- "";
    if(!is.null(ds)){
      if(!is.null(ds$readableType) && (isTRUE(ds$platform) || .is.clin(ds$type) || grepl("[0-9]$|^met_u", ds$type) || grepl("(", ds$readableType, fixed = TRUE))) { l <- ds$readableType; }   # "Metabolomics (GC-MS)", "Clinical labs", "Proteomics 2", "Metabolomics (C8_pos)"
      else {
        t <- sub("^(met_[tu])[0-9]+$", "\\1", if(is.null(ds$type)) "" else as.character(ds$type));
        map <- c(rna_b = "Transcriptomics", prot = "Proteomics", met_t = "Metabolomics", met_u = "Metabolomics",
                 mirna = "miRNA", mic_m = "Microbiome", clin = "Clinical/phenotype", cpg = "Methylation", lipid = "Lipidomics");
        if(t %in% names(map)) l <- unname(map[t]);
      }
    }
    if(is.null(l) || !nzchar(l)) nm else l;
  }, "");
  dup <- lab %in% lab[duplicated(lab)];
  lab[dup] <- paste0(lab[dup], " (", sub("\\.[^.]*$", "", nms[dup]), ")");
  unname(lab);
}

PlotMultiPCA <- function(imgNm, dpi=72, format="png",factor="1", interactive=F, stage="current"){   # stage "uploaded": the values as uploaded (Harmonization's "before")
  load_cairo();
  load_ggplot();
  dpi<-as.numeric(dpi)
  jsonNm <- paste0(imgNm, "pca.json");   # the same maps, interactive on Harmonization (oa_pca_maps.js)
  imgNm <- paste(imgNm, "dpi", dpi, ".", format, sep="");
  
  sel.nms <- names(mdata.all)
  fig.list <- list()
  
  pca.list<- list()
  pct <- list();
  all_data <- list()
  metas <- list()   # each layer's metadata rows: what the possible outliers have in common
  pcts <- list()

  for(i in 1:length(sel.nms)){
    print(i)
    dataSet = readDataset(sel.nms[i])
    x <- if(identical(stage, "uploaded") && !is.null(dataSet$data.proc.origin)) dataSet$data.proc.origin else dataSet$data.proc
   
    pca <- prcomp(t(na.omit(x)), center=T, scale=F);   # not rescaled here: "after" shows the page's scaling, "before" the values as uploaded
    imp.pca<-summary(pca)$importance;
    pcts[[i]] <- round(100 * unname(imp.pca[2, 1:2]), 1);
    xlabel <- paste0("PC1"," (", 100*round(imp.pca[2,][1], 3), "%)")
    ylabel <- paste0("PC2"," (", 100*round(imp.pca[2,][2], 3), "%)")
    names <- colnames(x);
    pca.res <- as.data.frame(pca$x);
    pca.res <- pca.res[,c(1,2)]
    
    xlim <- GetExtendRange(pca.res$PC1);
    ylim <- GetExtendRange(pca.res$PC2);
    
    Factor <- dataSet$meta[,1];
    metas[[i]] <- dataSet$meta;
    pca.rest <- pca.res
    pca.rest$Conditions <- Factor
    pca.rest$names <- rownames(pca.res)
    pca.rest$dataset <- .qc.layer.labels(sel.nms)[i] # panel title: the layer ("Proteomics"), not the file name
    all_data[[i]] <- pca.rest

    #pcafig <- ggplot(pca.rest, aes(x=PC1, y=PC2,  color=Conditions)) +
    #  geom_point(size=3, alpha=0.5) + 
    #  xlim(xlim) + 
    #  ylim(ylim) + 
    #  xlab(xlabel) + 
    #  ylab(ylabel) +
    #  ggtitle(dataSet$name)+
    #  theme_bw()+
    #  theme(text=element_text(size=13), plot.title = element_text(hjust = 0.5));
    
    #fig.list[[i]] <- pcafig
    
    #computing 3d pca
    #pos.xyz = data.frame(x=pca$x[,1], y=pca$x[,2], z=pca$x[,3]);
    #loading.pos.xyz = data.frame(pca$rotation[,c(1:3)]);
    #loadingNames = rownames(pca$rotation);
    
    #pos.xyz <- as.data.frame(pos.xyz);
    #pos.xyz <- unitAutoScale(pos.xyz);
    #rownames(pos.xyz) = rownames(dataSet$meta);
    #dataSet$pos.xyz = pos.xyz;
    
    #loadingNames <- rownames(loading.pos.xyz);
    #loading.pos.xyz <- as.data.frame(loading.pos.xyz);
    #loading <- unitAutoScale(loading.pos.xyz);
    #rownames(loading) <- loadingNames;
    #nm <- paste0("pca_", dataSet$type);
    #pca.list[[nm]][["score"]] <- pos.xyz * 1000;
    #pca.list[[nm]][["loading"]] <- loading* 1000;    
    
    #pct2Nm <- paste0("pca_", dataSet$type)
    #pct[[pct2Nm]] <- unname(round(imp.pca[2,],3))[c(1:3)]*100;
  }

  pca.list$pct2 <- pct;
  qs::qsave(pca.list, file="pca.scatter.qs");
  
  #h<-6*round(length(sel.nms)/2)
  h<-6
  #library("ggpubr")
  #p1 <- ggarrange(plotlist=fig.list, ncol = 2, nrow = round(length(fig.list)/2))
  combined_data <- do.call(rbind, all_data)
  combined_data$dataset <- factor(combined_data$dataset, levels = unique(.qc.layer.labels(sel.nms)))   # the page's table order, not alphabetical
  primary <- colnames(readDataset(sel.nms[1])$meta)[1];
  
  # Outlier detection per dataset using Mahalanobis distance
  library(ggrepel)
  threshold <- qchisq(0.975, df = 2)
  qc_outliers <- list()

  for(i in 1:length(all_data)) {
    dd <- all_data[[i]]
    sc_mat <- as.matrix(dd[, c("PC1", "PC2")])
    mu <- colMeans(sc_mat)
    sigma <- cov(sc_mat)
    maha <- mahalanobis(sc_mat, mu, sigma)
    outlier_mask <- maha > threshold
    ds_name <- dd$dataset[1]

    outlier_df <- data.frame(
      Sample = dd$names[outlier_mask],
      Distance = round(maha[outlier_mask], 2),
      Group = as.character(dd$Conditions[outlier_mask]),
      stringsAsFactors = FALSE
    )
    if(nrow(outlier_df) > 0) {
      outlier_df <- outlier_df[order(-outlier_df$Distance), ]
    }
    qc_outliers[[ds_name]] <- list(
      dataset = ds_name,
      n_outliers = nrow(outlier_df),
      n_samples = nrow(dd),
      threshold = round(threshold, 2),
      expected = round(nrow(dd) * 0.025, 1),   # beyond the 97.5% cut-off by chance alone
      note = .qc.outliers.shared(metas[[i]], dd$names, dd$names[outlier_mask]),
      outliers = outlier_df
    )
    # Mark outliers on the combined_data for plotting
    combined_data$is_outlier[combined_data$dataset == ds_name] <- outlier_mask
  }
  # a sample flagged in another layer too: more likely the sample than one measurement
  for(nm in names(qc_outliers)){
    o <- qc_outliers[[nm]]$outliers;
    if(nrow(o) == 0) next;
    o$Also <- vapply(o$Sample, function(s) paste(setdiff(names(qc_outliers)[vapply(qc_outliers, function(q) s %in% q$outliers$Sample, TRUE)], nm), collapse = ", "), "");
    qc_outliers[[nm]]$outliers <- o;
  }

  # the groups in the app's colours (overview3d.js GROUPS_DARK; control-like groups first, as the metadata's levels), the key underneath
  grp.pal <- c("#0288D1", "#F57C00", "#689F38", "#C2185B", "#7B1FA2", "#F9A825", "#00796B", "#D32F2F", "#546E7A", "#6D4C41");
  col.scale <- if(is.numeric(combined_data$Conditions)) scale_color_viridis_c(name = primary) else
    scale_color_manual(name = primary, values = rep(grp.pal, length.out = max(1, length(unique(combined_data$Conditions)))))
  p1 <- ggplot(combined_data, aes(x=PC1, y=PC2, color=Conditions)) +
    geom_point(size=3, alpha=0.6) +
    facet_wrap(~ dataset, scales = "free") +
    col.scale +
    theme_bw() +
    theme(text=element_text(size=13), legend.position = "bottom")

  # Add outlier markers
  outlier_data <- combined_data[combined_data$is_outlier == TRUE, , drop = FALSE]
  if(nrow(outlier_data) > 0) {
    p1 <- p1 +
      geom_point(data = outlier_data, aes(x = PC1, y = PC2),
                 shape = 1, size = 5, stroke = 1.2, color = "#1e3c4a", inherit.aes = FALSE) +
      geom_text_repel(data = outlier_data, aes(x = PC1, y = PC2, label = names),
                      size = 2.8, color = "#1e3c4a", fontface = "bold",
                      box.padding = 0.5, point.padding = 0.6, min.segment.length = 0, segment.color = "#1e3c4a",
                      segment.linetype = 2, max.overlaps = 20, inherit.aes = FALSE)
  }

  if(interactive){
    library(plotly);
        m <- list(
                l = 50,
                r = 50,
                b = 20,
                t = 20,
                pad = 0.5
            )

    ggp_build <- layout(ggplotly(p1), autosize = FALSE, width = 1000, height = 600, margin = m)
    return(ggp_build);
  }else{
  if(length(sel.nms) > 3) h <- 9;   # two rows of layers
  Cairo(file=imgNm, width=13, height=h, type=format, bg="white", unit="in", dpi=dpi);   # 936 px at 72 dpi: within the page's panel
  print(p1)
  dev.off();
  common <- Reduce(intersect, lapply(metas, colnames));
  md <- do.call(rbind, lapply(metas, function(m) m[, common, drop = FALSE]));
  .qc.pca.json(jsonNm, lapply(seq_along(all_data), function(i) list(name = as.character(all_data[[i]]$dataset[1]), pct = pcts[[i]],
      id = all_data[[i]]$names, x = round(all_data[[i]]$PC1, 5), y = round(all_data[[i]]$PC2, 5))), md[!duplicated(rownames(md)), , drop = FALSE]);
  infoSet <- readSet(infoSet, "infoSet");
  infoSet$imgSet$qc_multi_pca <- imgNm;
  infoSet$imgSet$qc_outliers <- qc_outliers;
  saveSet(infoSet);
  }
}

GetQCOutlierJson <- function() {
  infoSet <- readSet(infoSet, "infoSet")
  qc_outliers <- infoSet$imgSet$qc_outliers
  if (is.null(qc_outliers)) return("NA")

  result <- list()
  for (nm in names(qc_outliers)) {
    entry <- qc_outliers[[nm]]
    item <- list(
      dataset = entry$dataset,
      n_outliers = entry$n_outliers,
      n_samples = entry$n_samples,
      threshold = entry$threshold,
      expected = if(is.null(entry$expected)) 0 else entry$expected,   # rjson writes NA as bare NA (not JSON)
      note = if(is.null(entry$note)) "" else entry$note
    )
    if (entry$n_outliers > 0) {
      # Convert data.frame to list of row-objects for proper JSON array serialization
      # rjson::toJSON serializes data.frames as column-oriented objects,
      # but the JS frontend expects a row-oriented array of objects
      df <- entry$outliers
      item$outliers <- lapply(seq_len(nrow(df)), function(i) as.list(df[i, , drop = FALSE]))
    }
    result[[length(result) + 1]] <- item
  }
  return(rjson::toJSON(result))
}

# What most of a layer's possible outliers share, when it is uncommon among all its samples (a time point, a
# group): "9 of 10 are Timepoint Month_12" says the flags follow biology, not faulty samples. "" when nothing stands out.
# PCA panels for the interactive sample maps (oa_pca_maps.js): each panel's scores, and the samples' metadata with each
# group column's levels in order (control-like first); number columns with more than 8 values stay numbers (a gradient)
.qc.pca.spec <- function(panels, md, color = NULL){
  lev <- list();
  for(cl in names(md)){
    v <- md[[cl]]; num <- suppressWarnings(as.numeric(as.character(v)));
    if(!is.numeric(v) && !anyNA(num[!is.na(v)]) && length(unique(num[!is.na(num)])) > 8){
      md[[cl]] <- num;
    }else if(!is.numeric(v)){
      lev[[cl]] <- if(is.factor(v)) levels(droplevels(v)) else unique(as.character(v[!is.na(v)]));
    }
  }
  rows <- lapply(seq_len(nrow(md)), function(i) unname(lapply(md[i, , drop = FALSE], function(v) if(is.factor(v)) as.character(v) else v)));
  names(rows) <- rownames(md);
  list(panels = panels, meta = list(cols = I(names(md)), levels = lapply(lev, I), rows = rows), color = color);
}
.qc.pca.json <- function(file, panels, md){
  jsonlite::write_json(.qc.pca.spec(panels, md), file, auto_unbox = TRUE, digits = NA, na = "null", null = "null");
}

.qc.outliers.shared <- function(meta, all, flagged){
  if(length(flagged) < 4 || !is.data.frame(meta) || nrow(meta) != length(all)) return("");
  best <- ""; lift <- 0;
  for(cn in colnames(meta)){
    v <- as.character(meta[[cn]]);
    if(is.numeric(meta[[cn]]) || length(unique(na.omit(v))) < 2 || length(unique(na.omit(v))) > 12) next;
    f <- v[all %in% flagged]; tb <- sort(table(f), decreasing = TRUE);
    if(!length(tb)) next;
    k <- tb[[1]]; lev <- names(tb)[1]; share.all <- mean(v == lev, na.rm = TRUE);
    if(k / length(flagged) >= 0.6 && (k / length(flagged)) / share.all >= 2 && (k / length(flagged)) / share.all > lift){   # twice as common among them as overall
      lift <- (k / length(flagged)) / share.all; best <- sprintf("%d of %d are %s %s", k, length(flagged), cn, lev);
    }
  }
  best
}

# one thin density line per sample and a thick one per layer (or study, PlotMetaDensity); mats: named list of feature x sample matrices
# The curves are computed here as stat = "density" would (512 points over the range of all the values): the same plot in half the time
.qc.density.plot <- function(mats){
  mats <- lapply(mats, function(X) as.matrix(if (nrow(X) > 5000) X[round(seq(1, nrow(X), length.out = 5000)), , drop = FALSE] else X))   # the curves look the same from 5000 features
  rng <- range(unlist(lapply(mats, range, finite = TRUE)))
  curve <- function(nm, v, id){
    v <- v[is.finite(v)]
    if (length(v) < 2) return(NULL)
    d <- density(v, from = rng[1], to = rng[2], n = 512)
    data.frame(values = d$x, density = d$y, ind = paste(nm, id), Dataset = factor(nm, levels = names(mats)))   # a sample in two layers: two lines
  }
  samples <- do.call(rbind, lapply(names(mats), function(nm) do.call(rbind, lapply(seq_len(ncol(mats[[nm]])), function(j) curve(nm, mats[[nm]][, j], j)))))
  layers <- do.call(rbind, lapply(names(mats), function(nm) curve(nm, c(mats[[nm]]), "all")))
  ggplot(samples, aes(x=values, y=density)) +
    geom_line(aes(color=Dataset, group=ind), alpha=0.1) +
    geom_line(data=layers, aes(color=Dataset), alpha=0.7, size=3) +
    theme_bw() +
    theme(text=element_text(size=13))
}

PlotMultiDensity <- function(imgNm, dpi=72, format="png",factor="1", interactive=F, stage="current"){
  load_cairo();
  load_ggplot();
  dpi <- as.numeric(dpi)
  factor <- as.numeric(factor)
  imgNm <- paste(imgNm, "dpi", dpi, ".", format, sep="");
  sel.nms <- names(mdata.all)
  mats <- lapply(sel.nms, function(nm){
    dataSet <- readDataset(nm)
    if(identical(stage, "uploaded") && !is.null(dataSet$data.proc.origin)) dataSet$data.proc.origin else dataSet$data.proc
  })
  names(mats) <- .qc.layer.labels(sel.nms)
  g <- .qc.density.plot(mats)



  if(interactive){
    library(plotly);
        m <- list(
                l = 50,
                r = 50,
                b = 20,
                t = 20,
                pad = 0.5
            )

    ggp_build <- layout(ggplotly(g), autosize = FALSE, width = 1000, height = 600, margin = m)
    return(ggp_build);
  }else{
  Cairo(file=imgNm, width=10, height=6, type=format, bg="white", dpi=dpi, unit="in");
  print(g)
  dev.off();
  infoSet <- readSet(infoSet, "infoSet");
  infoSet$imgSet$qc_multi_density <- imgNm;
  saveSet(infoSet);
  }
} 

CheckMetaIntegrity <- function(){
  sel.nms <- names(mdata.all)
  
  data.list <- list()
  cnms <- list()
  metas <- list();
  for(i in 1:length(sel.nms)){
    dat = readDataset(sel.nms[i])
    cnms[[i]] <- colnames(dat$data.proc);
    metas[[i]] <- dat$meta;
  }
  
  if(length(metas) == 0){
    msg.vec <<- paste0('Please make sure row(s) corresponding to meta-data start with "#CLASS" or to include a metadata file.' );
    return(0)
  }
  
  for(i in 1:length(sel.nms)){
    for(j in 1:length(sel.nms)){
      bool <- SameElements(cnms[[i]], cnms[[j]])
      if(!bool){
        msg.vec <<- paste0("Please make sure the sample names are consistent and reupload the data sets. ", sel.nms[i], ": ", unique(cnms[[i]]),"; ", sel.nms[j], ": ", unique(cnms[[j]]));
        return(0)
      }
      boolMeta <- identical(metas[[i]],metas[[j]])
      #print(boolMeta);
      if(!boolMeta){
        msg.vec <<- "Please make sure the meta data is consistent across all uploaded data sets.";
        return(0)
      }
    }
  }
  return(1)
  
}

SameElements <- function(a, b) return(identical(sort(a), sort(b)));

#'Plot t-sne plot for multi-omics samples
#'@description 
#'@param imgNm name of the image to output
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
#'

PlotMultiTsne <- function(imgNm, dpi=72, format="png",factor="1"){
  load_cairo();
  load_ggplot();
  library(Rtsne)
  dpi<-as.numeric(dpi)
  imgNm <- paste(imgNm, "dpi", dpi, ".", format, sep="");
  
  sel.nms <- names(mdata.all)
  fig.list <- list()
  
  pca.list<- list()
  pct <- list();
  
  for(i in 1:length(sel.nms)){
    dataSet = readDataset(sel.nms[i])
    
    x <- t(dataSet$data.proc)
    max.perx <- floor((nrow(x)-1)/3);
    if(max.perx > 30){
      max.perx <- 30;
    }
    tsne_out <- Rtsne(x,pca=FALSE,perplexity=max.perx,theta=0.0, check_duplicates=F) # Run TSNE
    xlabel <- "tsne1"
    ylabel <-"tsne2"
    names <- colnames(x);
    pca.res <- as.data.frame(tsne_out$Y);
    pca.res <- pca.res[,c(1,2)]
    colnames(pca.res) <- c("tsne1", "tsne2")
    xlim <- GetExtendRange(pca.res[,1]);
    ylim <- GetExtendRange(pca.res[,2]);
    
    Factor <- dataSet$meta[,1];
    pca.rest <- pca.res
    pca.rest$Conditions <- Factor
    pca.rest$names <- rownames(pca.res)
    
    pcafig <- ggplot(pca.rest, aes(x=tsne1, y=tsne2,  color=Conditions)) +
      geom_point(size=3, alpha=0.5) + 
      xlim(xlim) + 
      ylim(ylim) + 
      xlab(xlabel) + 
      ylab(ylabel) +
      theme_bw()
    fig.list[[i]] <- pcafig
  }
  
  h<-6*round(length(fig.list)/2)
  Cairo(file=imgNm, width=14, height=h, type=format, bg="white", unit="in", dpi=dpi);
  library("ggpubr")
  p1 <- ggarrange(plotlist=fig.list, ncol = 2, nrow = round(length(fig.list)/2), labels=sel.nms)
  print(p1)
  dev.off();
  
}

##################################################
## Technical effects removed for the integration methods only (harmonization page). Each layer keeps
## data.proc for the statistical tests, which put the same columns in the model instead (removing them
## first and then testing would overstate the degrees of freedom); data.nobatch is what MOFA, MCIA,
## DIABLO, consensus PCA, NMF, the clustering methods and the factor summaries see (.int.data).
##################################################

# Integration data of a layer: the technical-effect-removed copy when it was made from the current
# data.proc, else data.proc (a re-filter or re-scale makes it stale). A plan that leaves samples out
# subsets data.proc: those columns are taken from the copy (corrected on all samples).
.int.data <- function(ds){
  .block.weighted(.int.data.unweighted(ds), ds);
}
# A merged metabolomics-platform layer (util_platforms.R): each platform's rows weighted as a block, for
# the analyses that use all features at once (integration, clustering, distances). X otherwise.
.block.weighted <- function(X, ds){
  if(is.null(ds$blocks)) return(X);
  if(!exists(".plat.apply.blocks", mode = "function"))
    tryCatch(source("../../rscripts/OmicsAnalystR/R/util_platforms.R"), error = function(e) NULL);
  if(!exists(".plat.apply.blocks", mode = "function")) return(X);
  .plat.apply.blocks(X, ds);
}
.int.data.unweighted <- function(ds){
  X <- ds$data.proc;
  if(!.nobatch.ok(ds, X)) return(X);
  ds$data.nobatch[, colnames(X), drop = FALSE];
}
# the technical-effect-removed copy was made from the current data.proc
.nobatch.ok <- function(ds, X = ds$data.proc){
  key <- ds$nobatch.key;
  if(is.null(ds$data.nobatch) || is.null(key) || !identical(rownames(X), key$rows) || !all(colnames(X) %in% names(key$colsum))) return(FALSE);
  k <- .proc.key(X);
  isTRUE(all.equal(k$colsum, key$colsum[colnames(X)], tolerance = 1e-10)) && isTRUE(all.equal(k$colss, key$colss[colnames(X)], tolerance = 1e-10));
}
.proc.key <- function(X) list(rows = rownames(X), colsum = colSums(X, na.rm = TRUE), colss = colSums(X^2, na.rm = TRUE));

# Each feature's variance before scaling, for the "N most variable" caps of the integration methods: with the technical
# effects removed when that copy is current (MOFA FAQ: remove technical factors before picking the most variable
# features, or features varying mostly between batches take the places), else .feature.var.
.int.feature.var <- function(ds){
  v <- ds$nobatch.var; X <- ds$data.proc;
  if(is.null(v) || !all(rownames(X) %in% names(v)) || !.nobatch.ok(ds, X)) return(.feature.var(ds));
  v[rownames(X)];
}

# removeBatchEffect expects log-scale values (limma docs), so remove the effects from the unscaled filtered data and then
# scale as the layer is scaled; falls back to the scaled data X when the unscaled copy does not line up with it.
# attr "var": each feature's variance after removal, before scaling (NULL on the fallback).
.nobatch.rescaled <- function(ds, X, Tm, D){
  X0 <- ds$data.filt; so <- ds$scale.opt;
  Xc <- NULL; v <- NULL;
  if(!is.null(X0) && all(rownames(X) %in% rownames(X0)) && all(colnames(X) %in% colnames(X0))){
    Xc <- limma::removeBatchEffect(as.matrix(X0)[rownames(X), colnames(X), drop = FALSE], covariates = Tm, design = D);
    v <- apply(Xc, 1, stats::var, na.rm = TRUE);
    if(!is.null(so) && !identical(so, "NA")) Xc <- as.matrix(NormalizingDataOmics(Xc, "NA", "NA", so));
    if(!identical(dim(Xc), dim(X))){ Xc <- NULL; v <- NULL; }
  }
  if(is.null(Xc)) Xc <- limma::removeBatchEffect(X, covariates = Tm, design = D);
  dimnames(Xc) <- dimnames(X);
  attr(Xc, "var") <- v;
  Xc;
}

# The model RemoveTechnicalEffects fits on a layer's samples smp: Tm, the technical columns that apply to it (sum-to-zero
# contrasts and centred numbers, so the layer keeps its overall level), and D, the group whose differences are kept (an
# intercept when none). NULL when no column applies; Tm NULL when they are all constant; a string (the reason) when the
# model cannot be fitted.
.tech.model <- function(ds, cols, keep, smp, meta, types, all.ds, lab = ds$readableType){
  lc <- if(length(cols)) .cols.for.layer(ds, cols, meta, smp, all.ds) else character(0);
  if(length(lc) == 0) return(NULL);
  colOf <- function(cn, m){
    if(identical(unname(types[cn]), "cont")) suppressWarnings(as.numeric(as.character(m[[cn]]))) else factor(as.character(m[[cn]]));
  }
  m <- meta[match(smp, rownames(meta)), , drop = FALSE];
  tech <- as.data.frame(lapply(stats::setNames(lc, lc), colOf, m = m), check.names = FALSE);
  miss <- lc[vapply(tech, function(v) any(is.na(v)), TRUE)];
  if(length(miss)) return(sprintf("%s has missing values in %s; fill them in on the metadata table first.", paste(miss, collapse = ", "), lab));
  tech <- tech[, vapply(tech, function(v) if(is.numeric(v)) stats::sd(v) > 0 else nlevels(droplevels(v)) > 1, TRUE), drop = FALSE];
  if(ncol(tech) == 0) return(list(lc = lc, Tm = NULL));
  ctr <- lapply(Filter(is.factor, tech), function(v) "contr.sum");
  tech[] <- lapply(tech, function(v) if(is.numeric(v)) v - mean(v) else droplevels(v));
  Tm <- stats::model.matrix(~ ., data = tech, contrasts.arg = if(length(ctr)) ctr else NULL)[, -1, drop = FALSE];
  g <- if(nzchar(keep)) colOf(keep, m) else NULL;
  if(!is.null(g) && (anyNA(g) || length(unique(g)) < 2)) g <- NULL;   # shortcut: gaps or one group in this layer protect nothing; fill the gaps to protect them
  D <- if(is.null(g)) matrix(1, length(smp), 1) else stats::model.matrix(~ g);
  if(qr(cbind(D, Tm))$rank < ncol(D) + ncol(Tm))
    return(sprintf("In %s, %s cannot be separated from %s: removing it would remove those differences too. Analyse the batches separately and combine them (meta-analysis) instead.",
                   lab, paste(lc, collapse = ", "), if(nzchar(keep)) keep else "the other columns"));
  list(lc = lc, Tm = Tm, D = D, g = g);
}

# The metadata columns that apply to a layer: filled in for some of its samples and, when a column's name
# names a layer (Batch_urineGC for "Metabolomics (urine GC)"), only that layer. Lets each platform or
# biofluid carry its own batch column in one metadata table.
.cols.for.layer <- function(ds, cols, meta, smp = colnames(ds$data.proc), all.ds = lapply(names(mdata.all), readDataset)){
  # a layer's keys: its name's part in brackets ("Metabolomics (urine GC)"), and its file's name (urine_GC.csv: the upload
  # page's numbered layers, "Metabolomics 2"), each matched in a column's name (Batch_urineGC)
  key <- function(d){ s <- d$readableType %||% d$type %||% ""; if(grepl("\\(.+\\)", s)) s <- sub(".*\\((.+)\\).*", "\\1", s);
    unique(gsub("[^a-z0-9]", "", tolower(c(s, sub("\\.[^.]*$", "", d$name %||% ""))))) }
  keys <- unique(Filter(function(k) nchar(k) >= 3, unlist(lapply(all.ds, key))));
  mine <- key(ds);
  Filter(function(cn){
    v <- meta[match(smp, rownames(meta)), cn];
    if(all(is.na(v) | as.character(v) %in% c("", "NA"))) return(FALSE);
    named <- keys[vapply(keys, function(k) grepl(k, gsub("[^a-z0-9]", "", tolower(cn)), fixed = TRUE), TRUE)];
    length(named) == 0 || any(mine %in% named);
  }, cols);
}

#' Remove technical metadata columns (batch, plate, run, ...) from every layer for the integration methods.
#' Each layer removes only the columns that apply to it (.cols.for.layer).
#' @param cols comma-separated metadata columns; "" undoes the removal
#' @param keep a metadata column whose differences are kept (estimated together with the technical
#'   columns, so they are not removed where batches and groups overlap); "" for none
#' @return 1 done, 0 not done (reason in tech.removal.msg)
RemoveTechnicalEffects <- function(cols = "", keep = ""){
  cols <- trimws(strsplit(cols, ",", fixed = TRUE)[[1]]); cols <- cols[nzchar(cols)];
  rdt <- .get.rdt.set();
  meta <- rdt$dataSet$meta.info;
  cols <- intersect(cols, colnames(meta));
  if(!nzchar(keep) || !(keep %in% colnames(meta)) || keep %in% cols) keep <- "";
  types <- rdt$dataSet$meta.types;
  sel.nms <- names(mdata.all);
  all.ds <- lapply(sel.nms, readDataset);
  done <- list(); byLayer <- list();
  for(i in seq_along(sel.nms)){
    nm <- sel.nms[i]; ds <- all.ds[[i]];
    X <- as.matrix(ds$data.proc);
    tm <- .tech.model(ds, cols, keep, colnames(X), meta, types, all.ds, ds$readableType %||% nm);
    if(is.null(tm)){
      if(!is.null(ds$data.nobatch)){ ds$data.nobatch <- NULL; ds$nobatch.key <- NULL; ds$nobatch.var <- NULL; RegisterData(ds); }
      next;
    }
    if(is.character(tm)){ tech.removal.msg <<- tm; return(0); }
    if(is.null(tm$Tm)) next;
    lc <- tm$lc; Tm <- tm$Tm; D <- tm$D; g <- tm$g;
    Xc <- .nobatch.rescaled(ds, X, Tm, D);
    ds$nobatch.var <- attr(Xc, "var"); attr(Xc, "var") <- NULL;
    ds$data.nobatch <- Xc;
    ds$nobatch.key <- .proc.key(ds$data.proc);
    RegisterData(ds);
    byLayer[[ds$readableType %||% nm]] <- lc;
    done[[length(done) + 1]] <- list(layer = ds$readableType %||% nm, cols = lc, before = .tech.r2(X, Tm), after = .tech.r2(Xc, Tm),
                                     keepBefore = if(is.null(g)) NA else .tech.r2(X, D[, -1, drop = FALSE]),
                                     keepAfter = if(is.null(g)) NA else .tech.r2(Xc, D[, -1, drop = FALSE]));
  }
  rdt <- .get.rdt.set();
  rdt$dataSet$tech.removed <- if(length(cols)) list(cols = cols, keep = keep, byLayer = byLayer) else NULL;
  .set.rdt.set(rdt);
  # the page's status line already says what was removed; this adds the effect and where the tests stand
  own <- any(vapply(done, function(d) length(d$cols) < length(cols), TRUE));   # some layer removes only its own columns
  tech.removal.msg <<- if(length(cols) == 0) "" else
    paste0("Variance explained by ", if(own) "each layer's own column" else paste(cols, collapse = ", "), if(any(!is.na(vapply(done, function(d) d$keepBefore, 0)))) paste0(" (", keep, " differences kept)") else "", ": ",
           paste(vapply(done, function(d) sprintf("%s%s %.0f%% → %.0f%%%s", d$layer, if(own) paste0(", ", paste(d$cols, collapse = " + ")) else "", 100 * d$before, 100 * d$after,
                                                  if(is.na(d$keepBefore)) "" else sprintf(" (%s %.0f%% → %.0f%%)", keep, 100 * d$keepBefore, 100 * d$keepAfter)), ""),
                 collapse = "; "), ". Statistical tests use the uncorrected data and adjust for ", if(own) "each layer's own columns" else paste(cols, collapse = ", "), " instead.");
  # meant for technical columns (MOFA FAQ); a biological one (age, sex, BMI) is better related to the factors afterwards
  bio <- cols[!grepl("batch|^run$|plate|lane|chip|center|centre|^site$|array|slide|extraction", cols, ignore.case = TRUE)];   # as util_study_design.R
  if(length(bio)) tech.removal.msg <<- paste0(tech.removal.msg, " ", paste(bio, collapse = ", "), if(length(bio) == 1) " does" else " do",
                                              " not look technical: removing a biological column also removes its signal from the factors and clusters. The factor pages test such columns against the factors instead.");
  return(1);
}

# share of a layer's variance (summed over features) explained by the columns of Tm; features with
# missing values are left out
.tech.r2 <- function(X, Tm){
  X <- X[stats::complete.cases(X), , drop = FALSE];
  if(nrow(X) == 0) return(NA_real_);
  Xc <- X - rowMeans(X);
  Q <- qr.Q(qr(scale(Tm, scale = FALSE)));
  fit <- Xc %*% Q;
  sum(fit^2) / sum(Xc^2);
}

GetTechRemovalMsg <- function(){ if(exists("tech.removal.msg")) tech.removal.msg else "" }

#' PCA of each layer before and after the technical columns were removed, coloured by the first removed
#' column: its groups should mix after removal.
#' @return 1 drawn, 0 nothing removed
PlotTechRemovalPCA <- function(imgNm, dpi = 72, format = "png"){
  rdt <- .get.rdt.set();
  tr <- rdt$dataSet$tech.removed;
  if(is.null(tr) || length(tr$cols) == 0) return(0);
  load_cairo(); load_ggplot();
  dpi <- as.numeric(dpi);
  imgNm <- paste(imgNm, "dpi", dpi, ".", format, sep = "");
  meta <- rdt$dataSet$meta.info;
  colOf <- function(layer) (tr$byLayer[[layer]] %||% tr$cols)[1];   # each layer coloured by its own column
  pcs <- function(X, layer, when, col){
    X <- X[stats::complete.cases(X), , drop = FALSE];
    X <- X[apply(X, 1, stats::sd) > 0, , drop = FALSE];
    p <- stats::prcomp(t(X), center = TRUE, scale. = TRUE);
    v <- round(100 * summary(p)$importance[2, 1:2], 1);
    v1 <- meta[match(colnames(X), rownames(meta)), col];
    data.frame(PC1 = p$x[, 1], PC2 = p$x[, 2], layer = layer,
               when = sprintf("%s (PC1 %.1f%%, PC2 %.1f%%)", when, v[1], v[2]),
               panel = paste(layer, when, sep = "\n"),
               col = as.character(v1), stringsAsFactors = FALSE);
  }
  dd <- list(); used <- character(0);
  for(nm in names(mdata.all)){
    ds <- readDataset(nm);
    if(is.null(ds$data.nobatch)) next;
    layer <- ds$readableType %||% nm; cl <- colOf(layer); used <- c(used, cl);
    dd[[length(dd) + 1]] <- pcs(as.matrix(ds$data.proc), layer, "Before", cl);
    dd[[length(dd) + 1]] <- pcs(as.matrix(.int.data(ds)), layer, paste(cl, "removed"), cl);
  }
  if(length(dd) == 0) return(0);
  d <- do.call(rbind, dd);
  used <- unique(used); col <- if(length(used) == 1) used else "Batch (each layer's own column)";
  d$col <- if(all(rdt$dataSet$meta.types[used] %in% "cont")) suppressWarnings(as.numeric(d$col)) else factor(d$col);
  d$panel <- factor(d$panel, levels = unique(d$panel));
  lab <- function(x){ w <- d$when[match(x, d$panel)]; paste(d$layer[match(x, d$panel)], w, sep = "\n") };
  p <- ggplot(d, aes(x = PC1, y = PC2, color = col)) +
    geom_point(size = 2.6, alpha = 0.6) +
    facet_wrap(~ panel, scales = "free", ncol = 2, labeller = as_labeller(lab)) +
    labs(color = col) + theme_bw() + theme(text = element_text(size = 13));
  nl <- length(dd) / 2;
  Cairo(file = imgNm, width = 11, height = 4.2 * nl + 0.4, type = format, bg = "white", unit = "in", dpi = dpi);
  print(p);
  dev.off();
  infoSet <- readSet(infoSet, "infoSet");
  infoSet$imgSet$qc_tech_pca <- imgNm;
  saveSet(infoSet);
  return(1);
}
