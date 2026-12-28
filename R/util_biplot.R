
PerformOrdination <- function(method,predictor,dataName) {
  return(.perform.ordination(method,predictor,dataName,includeMeta));
}


.perform.ordination <- function(method = "RDA",
                              predictor,
                              dataName,includeMeta) {
  #print(includeMeta)
  # Load or prepare your data
  dataSet <- readDataset(dataName)
  rdtSet  <- .get.rdt.set()
  
  # Feature table, transposed, etc.
  feature_table <- t(dataSet$data.proc)
  colnames(feature_table) <- names(dataSet$enrich_ids)[
    match(colnames(feature_table), dataSet$enrich_ids)
  ]
  
  meta <- rdtSet$dataSet$meta.info

  #print(c(predictor=="null",predictor))
  if(predictor=="null"){
  predictor <- colnames(meta)[1]

}
 
  # If you use some includeMeta logic
  if (!(exists("includeMeta") && length(includeMeta) == 0)) {
    meta <- meta[, c(predictor, includeMeta)]
  } else {
    meta <- meta[, predictor, drop = FALSE]
  }
 
  # Convert continuous metadata columns to numeric
  idx <- which(rdtSet$dataSet$meta.types[colnames(meta)] == "cont")
  if (length(idx) > 0) {
    meta[, idx] <- apply(meta[, idx, drop = FALSE], 2, as.numeric)
  }
  
  # Perform the ordination + significance tests
  if (method == "RDA") {
    # RDA
    library(vegan)
    rda_result <- vegan::rda(feature_table ~ ., data = meta)
    anova_res  <- anova.cca(rda_result, step = 10000, by = "term")
    
    if (is.na(anova_res$F[1])) {
      stats_msg <- "The model is overfitted with no unconstrained (residual) component."
    } else {
      stats_msg <- paste0("[Constrained Permutational ANOVA] F-value: ",
                          round(anova_res$F[1], 3),
                          "; p-value: ", anova_res$`Pr(>F)`[1])
    }
    
    # Store results
    rdtSet$analSet$RDA_res <- list(
      method     = "RDA",
      model      = rda_result,
      meta       = meta,
      featureTbl = feature_table,
      stats      = stats_msg
    )
    
  } else {
    # PCA
    library(factoextra)
    library(vegan)
    #print("here")
    pca_result <- prcomp(feature_table, scale = FALSE)
    data_dist  <- dist(feature_table, method = "euclidean")
    adonis_res <- adonis2(data_dist ~ ., data = meta, permutations = 999)
  
    if (is.na(adonis_res$F[1])) {
      stats_msg <- "The model is overfitted with no unconstrained (residual) component."
    } else {
      stats_msg <- paste0("[PERMANOVA] F-value: ",
                          round(adonis_res$F[1], 5),
                          "; R-squared: ", signif(adonis_res$R2[1], 5),
                          "; p-value: ", adonis_res$`Pr(>F)`[1])
    }

    # Store results
    rdtSet$analSet$PCA_res <- dataSet$PCA_res <- list(
      method     = "PCA",
      model      = pca_result,
      meta       = meta,
      featureTbl = feature_table,
      stats      = stats_msg,
      meta_types = rdtSet$dataSet$meta.types[[predictor]]
    )
  }
   # Save it back
  .set.rdt.set(rdtSet)
  RegisterData(dataSet)
  # Return some summary stats if you like:
  resnm <- paste0(method, "_res")
  return(rdtSet$analSet[[resnm]]$stats)
}




 
PlotBiplot <- function( method,topN=10,fileName = "biplot", format = "png",dpi = 300,colorGradient="d3") {
  
 rdtSet  <- .get.rdt.set()
  resnm <- paste0(method,"_res")

  if (is.null(rdtSet$analSet[[resnm]])) {
    stop("No ordination results found! Please run PerformOrdination() first.")
  }

  ordRes  <- rdtSet$analSet[[resnm]]

 
  meta          <- ordRes$meta
  feature_table <- ordRes$featureTbl
  stats         <- ordRes$stats 

color_scale <- if (rdtSet$dataSet$meta.types[colnames(meta)[1]] == "cont") {
    if (colorGradient == "gray") {
      scale_color_gradientn(colors = c("grey90", "grey10"))
    } else if (colorGradient == "byr") {
      scale_color_gradientn(colors = rev(RColorBrewer::brewer.pal(10, "RdYlBu")))
    } else if (colorGradient == "viridis") {
      # Using the built-in scale_color_viridis_c
      scale_color_viridis_c(option = "viridis")
    } else if (colorGradient == "plasma") {
     scale_color_viridis_c(option = "plasma")
    } else if (colorGradient == "npj") {
      scale_color_gradientn(colors = c("#00A087FF", "white", "#E64B35FF"))
    } else if (colorGradient == "aaas") {
      scale_color_gradientn(colors = c("#4DBBD5FF", "white", "#E64B35FF"))
    } else if (colorGradient == "d3") {
      scale_color_gradientn(colors = c("#2CA02CFF", "white", "#FF7F0EFF"))
    } else {
      # default
      scale_color_gradientn(colors = rev(RColorBrewer::brewer.pal(10, "RdBu")))
    }
} else {
   if (colorGradient == "gray") {
        scale_color_manual(values = c("grey90","grey70","grey50","grey30","grey10"))
    } else if (colorGradient == "byr") {
       scale_color_brewer(palette = "RdYlBu")
    } else if (colorGradient == "viridis") {
      # Discrete viridis
       scale_color_viridis_d(option = "viridis")
    } else if (colorGradient == "plasma") {
      scale_color_viridis_d(option = "plasma")
    } else if (colorGradient == "npj") {
       ggsci::scale_color_npg()
    } else if (colorGradient == "aaas") {
      ggsci::scale_color_aaas()
    } else if (colorGradient == "d3") {
      ggsci::scale_color_d3("category10")
    } else {
      # default
     scale_color_brewer(palette="Set1")
    }
}
 
  library(ggplot2)
  library(ggrepel)
  library(vegan)
  print(method)

  if (method == "RDA") {
    # Extract RDA model
    rda_obj <- ordRes$model
    
    # Use scores() function to extract coordinates - this is the fix for newer vegan versions
    # Extract species (features) scores
    sp <- as.data.frame(scores(rda_obj, display = "species", choices = 1:2))
    
    # Extract site (sample) scores
    st <- as.data.frame(scores(rda_obj, display = "sites", choices = 1:2))
    
    # Extract biplot (environmental) scores
    yz <- as.data.frame(scores(rda_obj, display = "bp", choices = 1:2))
    
    # Check if we have proper column names, if not assign them
    if(ncol(sp) >= 2) {
      if(!("RDA1" %in% colnames(sp))) {
        colnames(sp) <- c("RDA1", "RDA2")
      }
    }
    
    if(ncol(st) >= 2) {
      # Check for PC1 naming (happens with unconstrained axis)
      if("PC1" %in% colnames(st)) {
        ylab <- "PC1"
        colnames(st) <- c("RDA1", "RDA2")
        colnames(sp) <- c("RDA1", "RDA2")
        if(ncol(yz) >= 2) {
          colnames(yz) <- c("RDA1", "RDA2")
        }
      } else {
        ylab <- "RDA2"
        if(!("RDA1" %in% colnames(st))) {
          colnames(st) <- c("RDA1", "RDA2")
        }
      }
    }
    
    if(ncol(yz) >= 2) {
      if(!("RDA1" %in% colnames(yz))) {
        colnames(yz) <- c("RDA1", "RDA2")
      }
    }
    
    # Decide topN features by their loadings
    importance   <- apply(abs(sp), 1, sum)
    top_features <- names(sort(importance, decreasing = TRUE))[1:min(topN, length(importance))]

    # Scale arrows
    scaling_factor <- max(abs(st$RDA1), abs(st$RDA2), na.rm = TRUE) / 
                      max(abs(sp$RDA1), abs(sp$RDA2), na.rm = TRUE)
    sp <- sp[rownames(sp) %in% top_features, , drop = FALSE] * scaling_factor
    
    scaling_factor2 <- max(abs(st$RDA1), abs(st$RDA2), na.rm = TRUE) / 
                       max(abs(yz$RDA1), abs(yz$RDA2), na.rm = TRUE)
    yz <- yz * scaling_factor2
    
    # If your predictor is the 1st (or only) column in meta
    predictor <- colnames(meta)[1]
    
    # Get summary for variance explained
    ii <- summary(rda_obj)
    
    # Extract variance explained - handle both old and new vegan versions
    if(!is.null(ii$cont)) {
      var_exp_1 <- format(100*ii$cont[[1]][2,1], digits=4)
      var_exp_2 <- format(100*ii$cont[[1]][2,2], digits=4)
    } else if(!is.null(ii$concont)) {
      var_exp_1 <- format(100*ii$concont$importance[2,1], digits=4)
      var_exp_2 <- format(100*ii$concont$importance[2,2], digits=4)
    } else {
      # Fallback calculation
      eig <- eigenvals(rda_obj)
      var_exp_1 <- format(100 * eig[1] / sum(eig), digits=4)
      var_exp_2 <- format(100 * eig[2] / sum(eig), digits=4)
    }

    p <- ggplot() +
      geom_point(data = st,
                 aes(x = RDA1, y = RDA2, color = meta[, predictor]),
                 size = 3, alpha = 0.8) +
      color_scale +
      labs(color = predictor) +
      theme_minimal() +
      # Feature arrows
      geom_segment(data = sp,
                   aes(x = 0, y = 0, xend = RDA1, yend = RDA2),
                   arrow = arrow(angle=10, length = unit(0.3, "cm"), type = "closed"),
                   linetype=1, size=0.3, colour="#000078ff", alpha=1) +
      geom_text_repel(data = sp,
                      aes(RDA1, RDA2, label = row.names(sp)),
                      size=3, color="#000078ff", segment.color='grey',
                      fontface='italic') +
      # Biplot arrows
      geom_segment(data = yz,
                   aes(x = 0, y = 0, xend = RDA1, yend = RDA2),
                   arrow = arrow(angle=10, length = unit(0.3, "cm"), type = "closed"),
                   linetype=1, size=0.3, colour="#006000ff", alpha=1) +
      geom_text_repel(data = yz,
                      aes(RDA1, RDA2, label=row.names(yz)),
                      size=3, color="#006000ff", segment.color='grey') +
      labs(x = paste0("RDA1 (", var_exp_1, "%)"),
           y = paste0("RDA2 (", var_exp_2, "%)"),
           title ="") +
      geom_hline(yintercept=0, linetype=3, size=0.5, color='gray') +
      geom_vline(xintercept=0, linetype=3, size=0.5, color='gray') +
      theme(
        panel.border = element_rect(color="black", fill=NA),
        axis.line = element_blank()
      )

  } else {
 
    # PCA route
    library(dplyr)
    pca_obj <- ordRes$model
    predictor <- colnames(meta)[1]
    
    # Identify topN via PC1+PC2 loadings
    contrib <- factoextra::get_pca_var(pca_obj)$contrib
    contrib_pc1_pc2 <- contrib[,1] + contrib[,2]
    top_features <- names(sort(contrib_pc1_pc2, decreasing=TRUE))[1:topN]

    # Scores for individuals
    scores  <- pca_obj$x
    choices <- c(1, 2)
    lam     <- pca_obj$sdev[choices]
    n       <- NROW(scores)
    lam     <- lam * sqrt(n)
    ind_data <- data.frame(
      PC1 = scores[, choices[1]] / lam[1],
      PC2 = scores[, choices[2]] / lam[2]
    )

    # Loadings for variables
    loadings <- pca_obj$rotation
    var_data <- data.frame(
      PC1 = loadings[, choices[1]] * lam[1],
      PC2 = loadings[, choices[2]] * lam[2]
    ) %>%
      filter(rownames(.) %in% top_features)
    
    # Scale the arrows so they fit
    scaling_factor <- max(abs(ind_data$PC1), abs(ind_data$PC2)) /
                      max(abs(var_data$PC1), abs(var_data$PC2))
    var_data$PC1 <- var_data$PC1 * scaling_factor
    var_data$PC2 <- var_data$PC2 * scaling_factor
    
    # Build plot
    p <- ggplot() +
      geom_point(data=ind_data,
                 aes(x=PC1, y=PC2, color=meta[, predictor]),
                 size=3, alpha=0.8) +
      color_scale +
      labs(color = predictor) +
      theme_minimal() +
      geom_segment(data = var_data,
                   aes(x=0, y=0, xend=PC1, yend=PC2),
                   arrow = arrow(angle=10, length = unit(0.2,"cm"), type="closed"),
                   linetype=1, size=0.4, colour="#000078ff", alpha=1) +
      geom_text_repel(data = var_data,
                      aes(PC1, PC2, label=rownames(var_data)),
                      size=3, color="#000078ff", segment.color='grey',
                      fontface='italic') +
      labs(
        x = paste0("PC1 (",
                   round(summary(pca_obj)$importance[2,1] * 100, 2), "%)"),
        y = paste0("PC2 (",
                   round(summary(pca_obj)$importance[2,2] * 100, 2), "%)"),
        title = ""
      ) +
      geom_hline(yintercept=0, linetype=3, size=0.5, color='gray') +
      geom_vline(xintercept=0, linetype=3, size=0.5, color='gray') +
      theme(
        panel.border = element_rect(color="black", fill=NA),
        axis.line = element_blank()
      )
  }

  # --- Mark outlier samples on the plot ---
  if (method == "RDA") {
    sc_mat <- as.matrix(st[, c("RDA1", "RDA2")])
    outlier_plot_df <- data.frame(X = st$RDA1, Y = st$RDA2, Sample = rownames(st), stringsAsFactors = FALSE)
  } else {
    sc_mat <- as.matrix(ind_data[, c("PC1", "PC2")])
    outlier_plot_df <- data.frame(X = ind_data$PC1, Y = ind_data$PC2, Sample = rownames(ind_data), stringsAsFactors = FALSE)
  }
  mu <- colMeans(sc_mat)
  sigma <- cov(sc_mat)
  maha <- mahalanobis(sc_mat, mu, sigma)
  threshold <- qchisq(0.975, df = 2)
  outlier_mask <- maha > threshold
  if (any(outlier_mask)) {
    outlier_pts <- outlier_plot_df[outlier_mask, , drop = FALSE]
    p <- p +
      geom_point(data = outlier_pts, aes(x = X, y = Y),
                 shape = 1, size = 5, stroke = 1.2, color = "#1e3c4a") +
      geom_text_repel(data = outlier_pts, aes(x = X, y = Y, label = Sample),
                      size = 2.8, color = "#1e3c4a", fontface = "bold",
                      nudge_y = 0.01, segment.color = "#1e3c4a", segment.linetype = 2,
                      max.overlaps = 20)
  }

  # --- Save the plot ---
  imgName <- paste0(fileName, "dpi", dpi, ".", format)
  Cairo::Cairo(file = imgName,
               type = format,
               dpi = dpi,
               width = 7.5,
               height = 6,
               units = "in",
               bg = "white")
  print(p)
  dev.off()

  # Save the final coordinates if you want
  # For RDA: st is from scores()
  # For PCA: st is pca_obj$x
  # We'll store them generically as ordination coords
  if (method == "RDA") {
    st <- scores(ordRes$model, display = "sites")
  } else {
    st <- ordRes$model$x
  }

  rdtSet$analSet$biplot_method     <- method
  rdtSet$analSet$biplot_fileName   <- "biplot_ordination.csv"
  rdtSet$analSet$biplot_ordination <- st

  fast.write.csv(st, file = "biplot_ordination.csv")
  .set.rdt.set(rdtSet)

  # Return the overall stats from the ordination
  return(stats)
}


GetBiplotStats <- function(method) {
  rdtSet <- .get.rdt.set()
  resnm <- paste0(method, "_res")
  res <- rdtSet$analSet[[resnm]]
  if (is.null(res)) return("NA")
  return(res$stats)
}

GetBiplotOutlierJson <- function() {
  rdtSet <- .get.rdt.set()
  outlier_df <- rdtSet$analSet$biplot.outliers
  if (is.null(outlier_df)) return("NA")
  threshold <- rdtSet$analSet$biplot.threshold
  n_samples <- rdtSet$analSet$biplot.n_samples
  outlier_result <- list(
    n_outliers = nrow(outlier_df),
    n_samples = n_samples,
    threshold = threshold
  )
  if (nrow(outlier_df) > 0) {
    # Convert data.frame to list of row-objects for proper JSON array serialization
    outlier_result$outliers <- lapply(seq_len(nrow(outlier_df)), function(i) as.list(outlier_df[i, , drop = FALSE]))
  }
  return(rjson::toJSON(outlier_result))
}

GetBiplotSummary <- function(method, topN=50) {
  rdtSet <- .get.rdt.set()
  resnm <- paste0(method, "_res")
  ordRes <- rdtSet$analSet[[resnm]]
  if (is.null(ordRes)) return("error")

  meta <- ordRes$meta
  feature_table <- ordRes$featureTbl
  predictor <- colnames(meta)[1]

  if (method == "RDA") {
    rda_obj <- ordRes$model
    sp <- as.data.frame(scores(rda_obj, display = "species", choices = 1:2))
    st <- as.data.frame(scores(rda_obj, display = "sites", choices = 1:2))
    if (!("RDA1" %in% colnames(sp))) colnames(sp) <- c("RDA1", "RDA2")
    if (!("RDA1" %in% colnames(st))) colnames(st) <- c("RDA1", "RDA2")

    importance <- apply(abs(sp), 1, sum)
    top_idx <- head(order(importance, decreasing = TRUE), topN)
    # Feature labels are row names in the species scores
    feat_labels <- rownames(sp)[top_idx]

    loading_df <- data.frame(
      ID = feat_labels,
      Label = feat_labels,
      Axis1 = round(sp$RDA1[top_idx], 4),
      Axis2 = round(sp$RDA2[top_idx], 4),
      Contribution = round(importance[top_idx] / sum(importance) * 100, 2),
      stringsAsFactors = FALSE
    )
    sample_scores <- st
  } else {
    pca_obj <- ordRes$model
    contrib <- factoextra::get_pca_var(pca_obj)$contrib
    contrib_sum <- contrib[,1] + contrib[,2]
    top_idx <- head(order(contrib_sum, decreasing = TRUE), topN)
    loadings <- pca_obj$rotation
    feat_labels <- rownames(loadings)[top_idx]

    loading_df <- data.frame(
      ID = feat_labels,
      Label = feat_labels,
      Axis1 = round(loadings[top_idx, 1], 4),
      Axis2 = round(loadings[top_idx, 2], 4),
      Contribution = round(contrib_sum[top_idx], 2),
      stringsAsFactors = FALSE
    )
    sample_scores <- data.frame(
      RDA1 = pca_obj$x[,1],
      RDA2 = pca_obj$x[,2]
    )
    rownames(sample_scores) <- rownames(pca_obj$x)
  }

  # Try to map labels back to IDs using enrich_ids
  # In feature_table, colnames are labels (mapped from enrich_ids)
  # We need to find original IDs
  feat_names <- colnames(feature_table)
  # The original data has enrich_ids: names = labels, values = IDs
  # But after the mapping in PerformOrdination, colnames became labels
  # So we try to reverse-lookup from the stored dataSet
  tryCatch({
    dataName <- ordRes$featureTbl
    # Try to get the original mapping from any available dataset
    sel.nms <- names(mdata.all)
    if (length(sel.nms) > 0) {
      dataSet <- readDataset(sel.nms[1])
      if (!is.null(dataSet$enrich_ids)) {
        # enrich_ids: named vector, names=labels, values=IDs
        ids_map <- dataSet$enrich_ids
        matched_ids <- ids_map[match(loading_df$Label, names(ids_map))]
        valid <- !is.na(matched_ids)
        if (any(valid)) {
          loading_df$ID[valid] <- as.character(matched_ids[valid])
        }
      }
    }
  }, error = function(e) {
    # If mapping fails, ID stays as label
  })

  # Outlier detection via Mahalanobis distance
  sc_mat <- as.matrix(sample_scores[, 1:2])
  mu <- colMeans(sc_mat)
  sigma <- cov(sc_mat)
  maha <- mahalanobis(sc_mat, mu, sigma)
  # Chi-squared threshold (df=2, p=0.025)
  threshold <- qchisq(0.975, df = 2)
  outlier_idx <- which(maha > threshold)
  outlier_df <- data.frame(
    Sample = rownames(sample_scores)[outlier_idx],
    Distance = round(maha[outlier_idx], 2),
    Group = as.character(meta[outlier_idx, predictor]),
    stringsAsFactors = FALSE
  )
  outlier_df <- outlier_df[order(-outlier_df$Distance), ]

  # Store in rdtSet for Java getter functions to access
  rdtSet$analSet$biplot.df <- loading_df
  rdtSet$analSet$biplot.ids <- loading_df$ID
  rdtSet$analSet$biplot.outliers <- outlier_df
  rdtSet$analSet$biplot.threshold <- round(threshold, 2)
  rdtSet$analSet$biplot.n_outliers <- nrow(outlier_df)
  rdtSet$analSet$biplot.n_samples <- nrow(sample_scores)

  # Save CSV for download
  write.csv(loading_df, file = "biplot_loadings.csv", row.names = FALSE)
  rdtSet$analSet$biplot.fileName <- "biplot_loadings.csv"

  .set.rdt.set(rdtSet)

  # Return outlier summary as JSON for inline display
  outlier_result <- list(
    n_outliers = nrow(outlier_df),
    n_samples = nrow(sample_scores),
    threshold = round(threshold, 2)
  )
  if (nrow(outlier_df) > 0) {
    outlier_result$outliers <- outlier_df
  }
  return(rjson::toJSON(outlier_result))
}

# ---- Getter functions for Java DetailsBean (feature detail table) ----

GetBiplotIds <- function() {
  rdtSet <- .get.rdt.set()
  rdtSet$analSet$biplot.ids
}

GetBiplotSymbols <- function() {
  rdtSet <- .get.rdt.set()
  rdtSet$analSet$biplot.df$ID
}

GetBiplotLabels <- function() {
  rdtSet <- .get.rdt.set()
  rdtSet$analSet$biplot.df$Label
}

GetBiplotColNames <- function() {
  rdtSet <- .get.rdt.set()
  colnames(rdtSet$analSet$biplot.df)[-c(1:2)]
}

GetBiplotMat <- function() {
  rdtSet <- .get.rdt.set()
  as.matrix(rdtSet$analSet$biplot.df[, -c(1:2), drop = FALSE])
}

GetBiplotFileName <- function() {
  rdtSet <- .get.rdt.set()
  rdtSet$analSet$biplot.fileName
}

PreparePCAScatter <- function(plotnm){
  print(plotnm)
  sel.nms <- names(mdata.all);
  dataSetList <- lapply(sel.nms, readDataset);

 pca_res <- lapply(dataSetList,function(x) x[["PCA_res"]])  

pca_df <- lapply(pca_res, function(x) {
  df <- data.frame(x$model$x[, 1:3], x$meta[, 1])
  names(df)[4] <- colnames(x$meta)[1]
  df$sample <- rownames(df)
  return(list(pca_res=df,stats=x[["stats"]],meta_type = x[["meta_types"]],colorOpt = "default"))
})

jsonObj <- rjson::toJSON(pca_df);
  sink(paste0(plotnm,".json"));
  cat(jsonObj);
  sink();


}


UpdatePCAScatter <- function(plotnm,colorMeta,colorOpt){
 
  sel.nms <- names(mdata.all);
  dataSetList <- lapply(sel.nms, readDataset);
 rdtSet  <- .get.rdt.set()
 pca_res <- lapply(dataSetList,function(x) x[["PCA_res"]])  
 
 meta_df <- rdtSet$dataSet$meta.info
 
pca_df <- lapply(pca_res, function(x) {
 
 
  meta <- meta_df[[colorMeta]][match(rownames(x$model$x),rownames(meta_df))]
  
  df <- data.frame(x$model$x[, 1:3],meta)
  names(df)[4] <- colorMeta
  df$sample <- rownames(df)
  return(list(pca_res=df,stats=x[["stats"]],meta_type = unname(rdtSet$dataSet$meta.types[colorMeta]),colorOpt = colorOpt))
})

 jsonObj <- rjson::toJSON(pca_df);
  sink(paste0(plotnm,".json"));
  cat(jsonObj);
  sink();


}


PlotFeatPCA <- function(plotnm,idx,feat,jsonnm){
 
idx <- as.numeric(idx)+1
  pcafile <- RJSONIO::fromJSON(paste0("pcaplot_0_",".json"))
   
  sel.nms <- names(mdata.all);
   dataSet <- readDataset(sel.nms[idx])
  
 feat_val <- dataSet[["PCA_res"]]$featureTbl[,feat]
 
  pcafile[[idx]]$pca_res[[4]]<- unname(feat_val[match(  pcafile[[idx]]$pca_res[[5]],names(feat_val))])
  names(pcafile[[idx]]$pca_res)[4] <- feat
pcafile[[as.numeric(idx)]]$meta_type <- "cont"

 jsonObj <- rjson::toJSON(pcafile);
  sink(paste0(plotnm,".json"));
  cat(jsonObj);
  sink();

return("okay")
}
