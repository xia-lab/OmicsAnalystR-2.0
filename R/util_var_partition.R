PlotPercentBars <- function(dataNm, top_n = 10, fileName = "", dpi = 72, format = "png") {

  print(sprintf(">>> PLOTPERCENTBARS START: %.1f MB", as.numeric(pryr::mem_used())/(1024^2)))

  library(ggplot2)
  library(Cairo)
  library(scales)

  print(sprintf(">>> PLOTPERCENTBARS AFTER LOADING LIBS: %.1f MB", as.numeric(pryr::mem_used())/(1024^2)))

  rdtSet <- .get.rdt.set()

  # varPart.df has Symbol, ID, then covariates
  vp <- rdtSet$analSet$varPart.df[, -c(1:2), drop = FALSE]

  # ensure vp is a data frame (cbind with matrix produces matrix, lapply on matrix iterates elements not columns)
  if (!is.data.frame(vp)) {
    vp <- as.data.frame(vp, stringsAsFactors = FALSE)
  }

  # ensure numeric
  vp <- as.data.frame(lapply(vp, function(x) as.numeric(as.character(x))), check.names = FALSE)
  rownames(vp) <- rdtSet$analSet$varPart.df$Symbol

  # guard: no covariate columns
  if (ncol(vp) == 0) {
    warning("PlotPercentBars: varPart.df has no covariate columns after removing Symbol/ID.")
    return(0)
  }

  # order by FIRST covariate column (matches variancePartition default behavior)
  first_col <- colnames(vp)[1]
  if (is.na(first_col) || first_col == "") {
    warning("PlotPercentBars: first covariate column name is missing.")
    return(0)
  }
  if (!is.numeric(vp[[first_col]])) {
    vp[[first_col]] <- suppressWarnings(as.numeric(vp[[first_col]]))
  }
  if (length(vp[[first_col]]) == 0) {
    warning("PlotPercentBars: first covariate column is empty.")
    return(0)
  }
  vp <- vp[order(vp[[first_col]], decreasing = TRUE), , drop = FALSE]
  vp <- vp[1:min(top_n, nrow(vp)), , drop = FALSE]

  # dynamic covariate order from matrix, but Residuals always last
  cov_order <- colnames(vp)
  if ("Residuals" %in% cov_order) {
    cov_order <- c(cov_order[cov_order != "Residuals"], "Residuals")
  }

  # long format without reshape2 (avoid extra dependency)
  plot_data <- do.call(rbind, lapply(rownames(vp), function(g) {
    data.frame(
      Gene = g,
      Covariate = cov_order,
      VarExplained = as.numeric(vp[g, cov_order]),
      stringsAsFactors = FALSE
    )
  }))

  # gene order (top at top after flip)
  plot_data$Gene <- factor(plot_data$Gene, levels = rev(rownames(vp)))

  # keep legend order = cov_order
  plot_data$Covariate <- factor(plot_data$Covariate, levels = cov_order)

  # variancePartition-like palette:
  # - use ggplot hue palette for non-Residuals in cov_order
  # - Residuals fixed grey
  non_res <- cov_order[cov_order != "Residuals"]
  pal <- scales::hue_pal()(length(non_res))
  names(pal) <- non_res
  if ("Residuals" %in% cov_order) pal <- c(pal, Residuals = "#CCCCCC")

  imgName <- paste(fileName, "dpi", dpi, ".", format, sep = "")

  # height logic (your original)
  if (top_n < 10) {
    h <- 6
  } else if (top_n < 15) {
    h <- top_n/1.6
  } else if (top_n < 20) {
    h <- top_n/1.8
  } else if (top_n < 25) {
    h <- top_n/2
  } else if (top_n < 30) {
    h <- top_n/2.2
  } else if (top_n < 40) {
    h <- top_n/2.5
  } else {
    h <- top_n/4.5
  }

  Cairo::Cairo(file = imgName, type = format, dpi = dpi, width = 10, height = h, units = "in", bg = "white")

  p <- ggplot(plot_data, aes(x = Gene, y = VarExplained, fill = Covariate)) +
    geom_bar(stat = "identity", position = position_stack(reverse = TRUE)) +
    coord_flip() +
    scale_fill_manual(values = pal, breaks = cov_order) +
    scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
    labs(x = "", y = "Variance Explained", fill = "Covariate") +
    theme_minimal() +
    theme(
      axis.text.y = element_text(size = 8),
      axis.text.x = element_text(size = 12),
      axis.title.x = element_text(size = 14),
      axis.title.y = element_text(size = 14),
      legend.text  = element_text(size = 12),
      legend.title = element_text(size = 14),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank()
    )

  print(p)
  dev.off()

  gc(FALSE)
  print(sprintf(">>> MEMORY AFTER PLOTPERCENTBARS: %.1f MB", as.numeric(pryr::mem_used())/(1024^2)))

  dataSet <- readDataset(dataNm)
  dataSet$varPar$topNum <- top_n
  RegisterData(dataSet)

  return(1)
}


PerformVarPartOverview <- function(selectedData,selMeta, top_n = 1000, fileName = "variance_partition_plot", dpi = 300, format = "png",color) {
  # NOTE: This function prepares data for subprocess - actual VP runs in separate process 
  
  rdtSet <- .get.rdt.set() 
  print(sprintf(">>> MEMORY START: %.1f MB", as.numeric(pryr::mem_used())/ (1024^2))) 

  dataSet <- readDataset(selectedData);
  # unscaled for the top-N variance ranking (the fractions do not depend on scale); all the layer's samples under partial overlap
  df <- .layer.data(dataSet, rdtSet, scaled = FALSE)
  sanitized_names <- gsub("[[:cntrl:]]|[^[:ascii:]]", "_", rownames(df), perl = TRUE)  
  sanitized_names <- names(dataSet[["enrich_ids"]])[match(sanitized_names,dataSet$enrich_ids)]
  uniqFeats <- paste0( dataSet$type,".",sanitized_names)
  rownames(df) <- uniqFeats;

  gene_expr <- df
  feature_variances <- apply( gene_expr, 1, var)
  ordinx <- order(feature_variances, decreasing = TRUE)
  gene_expr <-  gene_expr[ordinx,]
  
  if(nrow(gene_expr)>top_n){
    gene_expr <-  gene_expr[1:top_n,]
  }
     
  meta_data <- .meta.all(rdtSet)
  meta_types <- rdtSet$dataSet$meta.types
  
  if (exists("fixed_effects.vec") && length(fixed_effects.vec) == 0 && 
      exists("random_effects.vec") && length(random_effects.vec) == 0) {
      fixed_effects <- colnames(meta_data)
      random_effects <- "";
  }else{
    if (exists("fixed_effects.vec") && length(fixed_effects.vec) == 0) {
      fixed_effects <- ""
    } else {
      fixed_effects <- fixed_effects.vec
    }
    
    if (exists("random_effects.vec") && length(random_effects.vec) == 0) {
      random_effects <- ""
    } else {
      random_effects <- random_effects.vec
    }
  }
 
  common_samples <- intersect(colnames(gene_expr), rownames(meta_data))
  gene_expr <- gene_expr[, common_samples, drop = FALSE]
  meta_data <- meta_data[common_samples, , drop = FALSE]
  
  if (!all(colnames(gene_expr) == rownames(meta_data))) {
    stop("Sample names between gene expression data and metadata do not match.")
  }
  
  if (length(fixed_effects) == 0) {
    stop("At least one fixed effect must be specified.")
  }
  # with a random effect, variancePartition needs every categorical variable random (the page always sends its primary column as fixed)
  if(any(random_effects != "")){
    disc <- intersect(fixed_effects, names(meta_types)[meta_types == "disc"]);
    random_effects <- unique(c(disc, random_effects[random_effects != ""]));
    fixed_effects <- setdiff(fixed_effects, disc);
    if(!length(fixed_effects)) fixed_effects <- "";
  }
  
  formula_fixed <- paste(fixed_effects, collapse = " + ")
  if(any(random_effects != "")){   # several random effects can be chosen
    formula_random <- paste(paste0("(1 | ", random_effects, ")"), collapse = " + ")
  }else{
    formula_random <- "";
  }
  if (formula_fixed != "" && formula_random != "") {
    formula <- as.formula(paste("~", formula_fixed, "+", formula_random))
  } else if (formula_fixed != "") {
    formula <- as.formula(paste("~", formula_fixed))
  } else if (formula_random != "") {
    formula <- as.formula(paste("~", formula_random))
  } else {
    stop("No valid covariates found in metadata.")
  }

  # only a missing value in a variable of the model leaves a sample out; VarAnalBean shows msg.vec[1]
  msg.vec <<- character(0);
  meta_data[meta_data == "NA"] <- NA
  model.cols <- setdiff(c(fixed_effects, random_effects), "")
  keep <- stats::complete.cases(meta_data[, model.cols, drop = FALSE])
  if (!all(keep)) {
    AddMsg(sprintf("%d of %d samples were left out of the variance decomposition: no value for %s.", sum(!keep), length(keep),
                   paste(model.cols[colSums(is.na(meta_data[, model.cols, drop = FALSE])) > 0], collapse = ", ")))
    meta_data <- meta_data[keep, , drop = FALSE]
    gene_expr <- gene_expr[, rownames(meta_data), drop = FALSE]
  }

  for (col in colnames(meta_data)) {
    if (meta_types[col] == "disc") {
      meta_data[[col]] <- as.factor(meta_data[[col]])
    } else {
      meta_data[[col]] <- as.numeric(meta_data[[col]])
    }
  }
  
  # Prepare data for subprocess
  dataType <- dataSet$type
  enrich_ids <- dataSet$enrich_ids
  
  # Save all necessary data for subprocess
  save(gene_expr, formula, meta_data, selMeta, fileName, dpi, format, dataType, enrich_ids, 
       file = "variance_partition_input.RData")
  
  # Save markers for loading results back
  rdtSet$analSet$varPart.selectedData <- selectedData
  rdtSet$analSet$varPart.topNum <- top_n
  
  print(sprintf(">>> MEMORY BEFORE SUBPROCESS: %.1f MB", as.numeric(pryr::mem_used())/ (1024^2)))
  print(">>> Data prepared for subprocess. Java will now call subprocess.")
  
  .set.rdt.set(rdtSet) 
    
  RegisterData(dataSet)
  .set.rdt.set(rdtSet)
  return(1)
}

PrepareVarData <- function(type="NA"){
  rdtSet <- .get.rdt.set();
  
  data.list <- list();
  omics.vec <- vector();
  featureNms <- vector();
  uniqFeats <- vector();
  
  rdtSet$dataSet$meta.info.proc <- process_metadata(rdtSet$dataSet$meta.info);
  meta.sel.inx <- mmeta.all == 1;
  meta.sel.nms <- c();
  print(c(mmeta.all ,"mmeta.all "))
  if(length(meta.sel.nms) > 0) {
    for(i in 1:length(meta.sel.nms)){
      data.list[[meta.sel.nms[i]]] <- rdtSet$dataSet$meta.info.proc[,meta.sel.nms[i]]
      if(i == 1){       
        featureNms <- meta.sel.nms[i]
        omics.vec <- meta.sel.nms[i]
        uniqFeats <- meta.sel.nms[i]
      } else {
        featureNms <- c(featureNms, meta.sel.nms[i]);
        omics.vec <- c(omics.vec, meta.sel.nms[i]);
        uniqFeats <- c(uniqFeats, meta.sel.nms[i])
      }
    }
  }
  
  sel.inx <- mdata.all == 1;
  sel.nms <- names(mdata.all)[sel.inx];
  
  for(i in 1:length(sel.nms)){
    dataSet = readDataset(sel.nms[i])
    
    sanitized_names <- gsub("[[:cntrl:]]|[^[:ascii:]]", "_", rownames(dataSet$data.proc), perl = TRUE)
    rownames(dataSet$data.proc) <- sanitized_names;
    
    feature_variances <- apply(dataSet$data.proc, 1, var)
    ordinx <- order(feature_variances, decreasing = TRUE)
    dataSet$data.proc <-  dataSet$data.proc[ordinx,]

    data.list[[dataSet$type]] <- dataSet$data.proc
    
    if(i == 1){       
      featureNms <- rownames(dataSet$data.proc);
      omics.vec <- rep(dataSet$type, nrow(dataSet$data.proc));
      uniqFeats <- paste0(rownames(dataSet$data.proc), "_", dataSet$type)
    } else {
      featureNms <- c(featureNms, rownames(dataSet$data.proc));
      omics.vec <- c(omics.vec, rep(dataSet$type, nrow(dataSet$data.proc)));
      uniqFeats <- c(uniqFeats, paste0(rownames(dataSet$data.proc), "_", dataSet$type))
    }
  }
   
  for (i in seq_along(data.list)) {
    if (is.vector(data.list[[i]])) {
      data.list[[i]] <- data.frame(value = data.list[[i]])
    }
  }
  
  merged_data <- do.call(rbind, data.list)
  
  new.inx <- is.na(rdtSet$dataSet$cls.all) | rdtSet$dataSet$cls.all == "";
  if(sum(new.inx) > 0){
    rdtSet$dataSet$new.samples <- TRUE;
    rdtSet$dataSet$new.data <- rdtSet$dataSet$norm.all[new.inx, , drop = F];
    rdtSet$dataSet$norm <- merged_data;
    rdtSet$dataSet$cls <- factor(rdtSet$dataSet$meta.info[,1])
  }else{
    rdtSet$dataSet$new.samples <- FALSE;
    rdtSet$dataSet$new.data <- NULL;
    rdtSet$dataSet$norm <- merged_data;
    rdtSet$dataSet$cls <- rdtSet$dataSet$meta.info[,1]; 
  }
  
  return(.set.rdt.set(rdtSet));
}

GetVarMat <- function() {
  rdtSet <- .get.rdt.set()

  if (is.null(rdtSet$analSet$varPart.df)) {
    stop("Variance partition matrix not found.")
  }

  varPart_matrix <- as.matrix(rdtSet$analSet$varPart.df[ , -c(1:2), drop = FALSE])

  # Safe-Handshake: Arrow save with verification
  tryCatch({
    arrow_save(varPart_matrix, "var_mat.arrow");
  }, error = function(e) { warning(paste("Arrow save failed:", e$message)); })

  return(varPart_matrix)
}

GetVarIds <- function() {
  rdtSet <- .get.rdt.set()
  
  if (is.null(rdtSet$analSet$varPart.df)) {
    stop("Variance partition matrix not found.")
  }
 
  varPart_ids <-  rdtSet$analSet$varPart.ids
  return(varPart_ids)
}

GetVarSymbols <- function() {
  rdtSet <- .get.rdt.set()
  
  if (is.null(rdtSet$analSet$varPart.df)) {
    stop("Variance partition matrix not found.")
  }
  
  varPart_symbols <- rdtSet$analSet$varPart.df$ID
  return(varPart_symbols)
}

GetVarLables <- function() {
  rdtSet <- .get.rdt.set()
  
  if (is.null(rdtSet$analSet$varPart.df)) {
    stop("Variance partition matrix not found.")
  }
  
  varPart_symbols <- rdtSet$analSet$varPart.df$Symbol
  return(varPart_symbols)
}

GetVarColNames <- function() {
  rdtSet <- .get.rdt.set()
  
  if (is.null(rdtSet$analSet$varPart.df)) {
    stop("Variance partition matrix not found.")
  }
  
  varPart_colnames <- colnames(rdtSet$analSet$varPart.df)[-c(1:2)]
  
  return(varPart_colnames)
}

GetVarFileName <- function() {
  rdtSet <- .get.rdt.set()
  
  if (is.null(rdtSet$analSet$varPart.fileName)) {
    stop("Variance partition results file name not found.")
  }
  
  return(rdtSet$analSet$varPart.fileName)
}

PlotVarPartFeature <- function(feature_name, symbol, fileName = "varpart_feature_plot",  format = "png", dpi=72) {
  library(ggplot2)
  library(Cairo)
  
  rdtSet <- .get.rdt.set()
  
  if (is.null(rdtSet$analSet$varPart.df)) {
    stop("Variance partition matrix not found.")
  }
  
  varPart <- rdtSet$analSet$varPart.df
  
  if (!(feature_name %in% rownames(varPart))) {
    stop(paste("Feature", feature_name, "not found in the variance partition matrix."))
  }
  
  feature_varPart <- varPart[feature_name, -1, drop = FALSE]
  
  feature_varPart_df <- data.frame(
    Covariate = colnames(feature_varPart),
    VarianceExplained = as.numeric(feature_varPart)
  )
  
  imgName <- paste(fileName, "dpi", dpi, ".", format, sep = "")
  
  Cairo::Cairo(file = imgName, type = format, dpi = dpi, width = 8, height = 6, units = "in", bg = "white")
  
  p <- ggplot(feature_varPart_df, aes(x = Covariate, y = VarianceExplained)) +
    geom_bar(stat = "identity", fill = "steelblue") +
    theme_minimal() +
    labs(title = paste("Variance Partitioning for", feature_name),
         x = "Covariates",
         y = "Variance Explained (%)") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  print(p)
  
  dev.off()
  
  return(imgName)
}

# Load variance partition results from subprocess
LoadVarPartResults <- function() {
  print(sprintf(">>> MEMORY BEFORE LOADING RESULTS: %.1f MB", as.numeric(pryr::mem_used())/ (1024^2)))
  
  # Load results from subprocess
  if (!file.exists("variance_partition_output.RData")) {
    stop("Variance partition output file not found. Subprocess may have failed.")
  }
  
  load("variance_partition_output.RData")
  
  rdtSet <- .get.rdt.set()
  
  # Store results in rdtSet
  rdtSet$analSet$varPart.symbols <- symbols
  rdtSet$analSet$varPart.ids <- ids
  rdtSet$analSet$varPart.fileName <- "varPart_results.csv"
  rdtSet$analSet$varPart.df <- varPart_with_ids
  
  # Also store in dataSet if we saved the selectedData
  if (!is.null(rdtSet$analSet$varPart.selectedData)) {
    selectedData <- rdtSet$analSet$varPart.selectedData
    dataSet <- readDataset(selectedData)
    dataSet$varPar$symbols <- symbols
    dataSet$varPar$ids <- ids
    dataSet$varPar$varPart.df <- varPart_with_ids
    
    if (!is.null(rdtSet$analSet$varPart.topNum)) {
      dataSet$varPar$topNum <- rdtSet$analSet$varPart.topNum
    }
    
    RegisterData(dataSet)
  }
  
  .set.rdt.set(rdtSet)
  
  print(sprintf(">>> MEMORY AFTER LOADING RESULTS: %.1f MB", as.numeric(pryr::mem_used())/ (1024^2)))
  
  return(1)
}
