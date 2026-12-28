##################################################
## R scripts for OmicsAnalyst
## Description: Related to correlation analysis
## Author: Guangyan Zhou, guangyan.zhou@mail.mcgill.ca
###################################################

#default feature selection based on sig genes

DoFeatSelectionForCorr <- function(type="default", retainedNumber=20, retainedComp="1,2,3") {
 sel.inx <- mdata.all==1;
  sel.nms <- names(mdata.all)[sel.inx];
#if(!exists("mem.featSelectionForCorr")){
 #   require("memoise");
  #  mem.featSelectionForCorr <<- memoise(.do.feat.selectionForCorr);
 # }
  return(.do.feat.selectionForCorr(type,retainedNumber,retainedComp,sel.nms));
 
}


.do.feat.selectionForCorr <- function(type="default", retainedNumber=20, retainedComp="1,2,3",sel.nms){
  #print(c(type,"DoFeatSelectionForCorr"))
  sel.dats <- list();
  labels <- vector();
  reductionSet <- .get.rdt.set()
 
  if(type %in% c("default","custom","var","all")){
    # Pre-allocate lists to avoid sequential rbind (memory optimization)
    data.list <- vector("list", length(sel.nms))
    sig.list <- vector("list", length(sel.nms))
    dataset.list <- vector("list", length(sel.nms))
    type.vec <- vector("character", length(sel.nms))

    # First pass: collect data and sig matrices
    for(i in 1:length(sel.nms)){
      dataName = sel.nms[i];
      dataSet <- readDataset(dataName);
      data.list[[i]] <- dataSet$data.proc
      dataset.list[[i]] <- dataSet  # Store entire dataset for later use
      type.vec[i] <- dataSet$type

      if(type == "default"){
        sig.mat <- dataSet$sig.mat
      }else if(type == "all"){
        # every feature, most variable before scaling first (scaled features all have variance 1); above 1000, those 1000
        sig.mat <- dataSet$data.proc[order(-.feature.var(dataSet)), , drop = FALSE];
      }else if(type == "var"){
        sig.mat <- dataSet$varPar$varPart.df[1:dataSet$varPar$topNum,];
        rownames(sig.mat) <-  sig.mat$ID
      }else{
        sig.mat <- dataSet$custom.sig.mat
      }

      # Guard against NULL sig.mat (no significance results available)
      if(is.null(sig.mat) || length(nrow(sig.mat)) == 0){
        sig.mat <- dataSet$data.proc[order(-.feature.var(dataSet)), , drop = FALSE]
      }
      # most significant first: the caps here and downstream (differential network, MGM) keep the top of this order
      if("P.Value" %in% colnames(sig.mat)) sig.mat <- sig.mat[order(sig.mat[, "P.Value"]), , drop = FALSE];

      #if more than 1000 sig features, then limit to top 1000 only
      if(!is.null(sig.mat) && nrow(sig.mat) > 1000){
        sig.mat <- sig.mat[c(1:1000),];
      }

      sig.list[[i]] <- sig.mat
    }

    # Combine all data matrices once (instead of sequential rbind)
    all.mat <- do.call(rbind, data.list)

    # Second pass: apply filtering logic
    for(i in 1:length(sel.nms)){
      dataSet <- dataset.list[[i]]  # Retrieve stored dataset
      sig.mat <- sig.list[[i]]

      inxAll = which(rownames(all.mat) %in% rownames(sig.mat));
      inx <- match(rownames(sig.mat), rownames(data.list[[i]])); inx <- inx[!is.na(inx)];   # in sig.mat's order

      all.mat <- all.mat[inxAll, ];
      dat <- data.list[[i]][inx, ];
      rownames(dat) <- sprintf("%s_%s", rownames(dat), type.vec[i]);   # sprintf: a layer with no significant features stays empty (paste0 gave one name)
      sel.dats[[i]] <- dat
      labels <- c(labels, rownames(dat));
            
      # per-rank tables come only from the older microbiome processing; without them (Harmonization) the taxa are used as features
      if(exists("m2m",dataSet) && length(dataSet$data.proc.taxa) > 0){ 
        
        all.mat.taxa <- dataSet$data.proc.taxa

        if(type == "default"){
          sig.mat.taxa <- dataSet$sig.mat.tax
        }else{
          sig.mat <- dataSet$custom.sig.mat
        }
        inxAll <- list()
        inx <- list()
        sel.dats.taxa <- list()
        labels.taxa <- list()
        for(j in 1:length(all.mat.taxa)){
          inxAll[[j]] = which(rownames(all.mat.taxa[[j]]) %in% rownames(sig.mat.taxa[[j]]));
          inx[[j]] = which(rownames(dataSet$data.proc.taxa[[j]]) %in% rownames(sig.mat.taxa[[j]]));
          all.mat.taxa[[j]] <- all.mat.taxa[[i]][inxAll[[j]], ]
          sel.dats.taxa[[j]] <- dataSet$data.proc.taxa[[j]][inx[[j]], ]
          
        }
        names(sel.dats.taxa)<- colnames(dataSet$taxa_table)
        reductionSet$selDatsCorr.taxa <- sel.dats.taxa
        reductionSet$micidx<-i
        reductionSet$residx<-3-i
      }
      
    }
  }else{
    sel.dats <- list();
    reductionSet$corr.axis.nms <- list();
  
    for(i in 1:length(sel.nms)){
      dataName = sel.nms[i]
      dataSet <- readDataset(dataName);
      inx = which(reductionSet[[type]]$loading.pos.xyz$ids %in% rownames(dataSet$data.proc));
      loading.df <- reductionSet[[type]]$loading.pos.xyz[inx, ]
      
      if(retainedNumber > nrow(loading.df)){
        numToKeep <- nrow(loading.df);
      }else{
        numToKeep <- retainedNumber
      }
      
      compIndices <- as.integer(strsplit(as.character(retainedComp), ",")[[1]])
      toKeep <- c()
      for(idx in seq_along(compIndices)){
        j <- compIndices[idx]
        loading <- loading.df[,j]
        # Key loadings by the bare feature id ($ids), NOT the data-frame rownames.
        # For mcia/consensus/mofa the rownames can differ from the feature ids, so
        # matching toKeep against data.proc rownames below must use $ids.
        names(loading) <- loading.df$ids
        loading <- loading[order(-abs(loading))]
        reductionSet$corr.axis.nms[[idx]] <- names(loading)[c(1:numToKeep)]
        toKeep <- c(toKeep, names(loading)[c(1:numToKeep)])
      }
       library(stringr)
      
      # Check if all elements start with "X"
      all_start_with_x <- all(str_detect(toKeep, "^X"))
      if(all_start_with_x){
        toKeep <- substring(toKeep, 2, nchar(toKeep))
      }
      #print(type)
      dat <- dataSet$data.proc
      # toKeep now holds bare feature ids (see $ids fix above), which match the
      # data.proc rownames directly for every reduction method (mofa/mcia/
      # consensus/default). drop=FALSE keeps dat a matrix even if a single
      # feature is retained, avoiding a "dimnames length" error on the rownames<-.
      dat <- dat[intersect(toKeep, rownames(dat)), , drop=FALSE]   # top loadings of the first component first
      rownames(dat) <- paste0(rownames(dat), "_", dataSet$type);
     
      sel.dats[[i]] <- dat
    }
   
  }
 
  names(sel.dats) = sel.nms
  reductionSet$selDatsCorr <- sel.dats;
  reductionSet$feat.sel.type <- type;
   .set.rdt.set(reductionSet);
  return(1)
}


DoCorrelationFilter <- function(corSign="both", crossOmicsOnly="false", networkInfer="NA", threshold.inter=0.5,
                                threshold.intra=0.9, numToKeep=2000, updateRes="false", taxlvl="genus", datagem="agora"){

    if(!exists("my.correlation.filter")){ # public web on same user dir
        source("../../rscripts/OmicsAnalystR/R/util_correlation_filter.R");
    }
    return(my.correlation.filter(corSign, crossOmicsOnly, networkInfer, threshold.inter, threshold.intra, numToKeep, updateRes, taxlvl, datagem));
}

# Residuals of every feature of each layer on the metadata columns in adjust (comma-separated; groups as factors, numbers
# as numbers), on the samples that have all of them; NULL when there is nothing to adjust for or too few samples left.
# Returns the residualized layers, the columns used, the number of samples and the model's rank (df = n - rank - 1).
.cor.residualize <- function(sel.dats, ds, adjust = ""){
  cols <- intersect(trimws(strsplit(as.character(adjust), ",", fixed = TRUE)[[1]]), colnames(ds$meta.info));
  if(!length(cols)) return(NULL);
  smp <- Reduce(intersect, lapply(sel.dats, colnames));
  mi <- ds$meta.info[smp, cols, drop = FALSE];
  for(cn in cols){
    v <- as.character(mi[[cn]]); v[v %in% c("", "NA")] <- NA;
    mi[[cn]] <- if(identical(unname(ds$meta.types[cn]), "cont")) suppressWarnings(as.numeric(v)) else factor(v);
  }
  ok <- stats::complete.cases(mi); mi <- droplevels(mi[ok, , drop = FALSE]);
  keep <- vapply(mi, function(v) if(is.numeric(v)) stats::sd(v) > 0 else nlevels(v) > 1, TRUE);
  if(!any(keep)) return(NULL);
  H <- qr(stats::model.matrix(~ ., data = mi[, keep, drop = FALSE]));
  if(sum(ok) - H$rank < 5){ msg.vec <<- "Too few samples are left once these metadata effects are removed."; return(NULL); }
  list(dats = lapply(sel.dats, function(x) t(qr.resid(H, t(as.matrix(x[, smp[ok], drop = FALSE]))))),
       cols = cols[keep], n = sum(ok), rank = H$rank);
}

# two-sided p of correlations r on df degrees of freedom (t test of r)
.r.to.p <- function(r, df){
  r <- as.matrix(r);
  p <- 2 * stats::pt(-abs(r * sqrt(df / pmax(1 - r^2, 1e-12))), df);
  dimnames(p) <- dimnames(r); diag(p) <- NA;
  p;
}

GenerateNetworkJson <- function(fileName="omicsanalyst_net_0.json"){
     intres <- convertIgraph2JSONAnal(current.net.nm , fileName);
    # Also emit a static PNG of the network (correlation or causal) for reports.
    # Best-effort: never let a plotting failure affect the JSON result.
    tryCatch({
        img.base <- sub("\\.json$", "", fileName);
        .RenderOmicsNetworkPNG(current.net.nm, img.base, title = "");
    }, error = function(e){ print(paste("[NetImg] network image skipped:", e$message)); });
    return(intres);
}

ExportOmicsPairs <- function(fileName, type){
  
  cor.list <- qs::qread("cor.list.qs");
  cor.obj <- cor.list[[type]];
  colnames(cor.obj) = c("Id1", "Id2", "Correlation");
  write.table(cor.obj,row.name=F, file=fileName);
  
}


DoOmicsCorrelation <- function(cor.method="univariate",cor.stat="pearson",ifAll="true",metaSel,group, adjust = ""){
  labels <- vector(); 
  sel.inx <- mdata.all==1;
  sel.nms <- names(mdata.all)[sel.inx];

  m2midx<-0
  for(i in 1:length(sel.nms)){
    dataName = sel.nms[i]
    dataSet <- readDataset(dataName);
    labels <- c(labels, dataSet$enrich_ids);
    if(exists("m2m",dataSet)){
      labels.taxa <- lapply(dataSet$data.taxa, function(x) rownames(x))
      labels.taxa <-  lapply(labels.taxa, function(x) setNames(x,x))
    }else if(exists("labels.taxa")){
      labels.taxa <- lapply(labels.taxa, function(x) c(x,dataSet$enrich_ids))
    }
  }
  
  reductionSet <- .get.rdt.set();
  reductionSet$cor.stat <- cor.stat;
  reductionSet$cor.method <- cor.method;
  sel.dats <- reductionSet$selDatsCorr;
  load_igraph();
  unlink(c("corr.mat.qs", "corr.p.mat.qs"));   # a failed run must not leave the filter the last run's links


  if(ifAll != "true"){
    meta.info = reductionSet$dataSet$meta.info
    sampleInclude = row.names(meta.info[which(meta.info[[metaSel]]==group),])


    if(length(sampleInclude)<4){
         msg.vec <<- "This group has fewer than 4 samples.";
         return(-1)
    }else{
     sel.dats <- lapply(sel.dats,function(x){
         return(x[,sampleInclude])
     })
   
   }
   }

  # remove the effects of chosen metadata columns (e.g. the individual and the time point) from every feature first: a
  # link then shows features that vary together within those groups, not a group difference that both of them share
  adj <- .cor.residualize(sel.dats, reductionSet$dataSet, adjust);
  if(!is.null(adj)) sel.dats <- adj$dats;
  reductionSet$corr.adjusted <- if(is.null(adj)) character(0) else adj$cols;
  # the p values below count every sample as independent: say so when individuals have several and were not removed
  if(!exists(".study.design.facts", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_study_design.R");
  person <- attr(.person.of(Reduce(intersect, lapply(sel.dats, colnames)), reductionSet), "column");
  reductionSet$corrNote <- if(is.null(person) || person %in% reductionSet$corr.adjusted) "" else
    sprintf("&#9888; Some individuals (%s) have several samples, and the p values count each sample as independent, so they are too small. %s", person,
            if(person %in% trimws(strsplit(as.character(adjust), ",", fixed = TRUE)[[1]])) "Removing the chosen effects left too few samples, so nothing was removed."
            else paste("Add", person, "to Remove effects of to correlate changes within individuals."));

  residx <- reductionSet$residx

  if(cor.method == "shrinkage"){
    if(!CheckRPackages("corpcor", "Shrinkage correlation")){
      return(-1)
    }
    library(corpcor)
    # Shrinkage-based correlation: Ledoit-Wolf on rank-transformed data (Spearman-based)
    # Best for high-dimensional data with small sample sizes (p >> n)
    corr.result <- tryCatch({
      transposed_data <- cbind(t(sel.dats[[1]]), t(sel.dats[[2]]))
      # Always rank-transform for robustness
      transposed_data <- apply(transposed_data, 2, rank)

      shrink.cor <- cor.shrink(transposed_data, verbose = FALSE)
      corr.mat <- as.matrix(shrink.cor)
      rownames(corr.mat) <- colnames(corr.mat) <- colnames(transposed_data)

      # a shrunk r has no known null distribution (Fisher's z does not apply): links pass on |r| alone
      corr.p.mat <- matrix(NA_real_, nrow(corr.mat), ncol(corr.mat), dimnames = dimnames(corr.mat))

      rm(transposed_data)
      gc(verbose = FALSE)
      list(corr.mat = corr.mat, corr.p.mat = corr.p.mat)
    }, error = function(e){
      msg.vec <<- paste0("Shrinkage correlation failed: ", e$message)
      return(NULL)
    })

    if(is.null(corr.result)){
      return(-1)
    }
    corr.mat <- corr.result$corr.mat
    corr.p.mat <- corr.result$corr.p.mat

    if(exists("selDatsCorr.taxa",reductionSet)){
      corr.mat.taxa <- lapply(reductionSet$selDatsCorr.taxa, function(x){
        transposed_taxa <- cbind(t(x), t(sel.dats[[residx]]))
        transposed_taxa <- apply(transposed_taxa, 2, rank)
        shrink.cor <- cor.shrink(transposed_taxa, verbose = FALSE)
        result <- as.matrix(shrink.cor)
        rownames(result) <- colnames(result) <- colnames(transposed_taxa)
        rm(transposed_taxa)
        return(result)
      })
      reductionSet$corr.mat.taxa <- corr.mat.taxa
    }

  } else if(cor.method == "bicor"){
    if(!CheckRPackages("WGCNA", "Biweight midcorrelation")){
      return(-1)
    }
    library(WGCNA)
    # Biweight midcorrelation: median-based, highly robust to outliers
    corr.result <- tryCatch({
      transposed_data <- cbind(t(sel.dats[[1]]), t(sel.dats[[2]]))
      bicor.res <- bicorAndPvalue(transposed_data)
      corr.mat <- bicor.res$bicor
      corr.p.mat <- bicor.res$p
      rownames(corr.mat) <- colnames(corr.mat) <- colnames(transposed_data)
      rownames(corr.p.mat) <- colnames(corr.p.mat) <- colnames(transposed_data)
      diag(corr.p.mat) <- NA
      rm(transposed_data, bicor.res)
      gc(verbose = FALSE)
      list(corr.mat = corr.mat, corr.p.mat = corr.p.mat)
    }, error = function(e){
      msg.vec <<- paste0("Bicor correlation failed: ", e$message)
      return(NULL)
    })

    if(is.null(corr.result)){
      return(-1)
    }
    corr.mat <- corr.result$corr.mat
    corr.p.mat <- corr.result$corr.p.mat

    if(exists("selDatsCorr.taxa",reductionSet)){
      corr.mat.taxa <- lapply(reductionSet$selDatsCorr.taxa, function(x){
        transposed_taxa <- cbind(t(x), t(sel.dats[[residx]]))
        result <- bicor(transposed_taxa)
        rownames(result) <- colnames(result) <- colnames(transposed_taxa)
        rm(transposed_taxa)
        return(result)
      })
      reductionSet$corr.mat.taxa <- corr.mat.taxa
    }

  } else if(cor.method == "univariate"){

   # corr.mat <- cor(cbind(t(sel.dats[[1]]), t(sel.dats[[2]])), method=cor.stat);
    if(exists("selDatsCorr.taxa",reductionSet)){
      # Optimize: transpose once and reuse to avoid multiple temporary copies
      corr.mat.taxa <- lapply(reductionSet$selDatsCorr.taxa, function(x){
        transposed_taxa <- cbind(t(x), t(sel.dats[[residx]]))
        result <- cor(transposed_taxa, method=cor.stat)
        rm(transposed_taxa)  # Clean up transpose immediately
        return(result)
      })

      reductionSet$corr.mat.taxa <- corr.mat.taxa
    }

  library(Hmisc)

    # Transpose once and reuse to avoid creating multiple copies
    transposed_data <- cbind(t(sel.dats[[1]]), t(sel.dats[[2]]))
    res = rcorr(as.matrix(transposed_data), type = cor.stat);
    rm(transposed_data)  # Clean up transpose immediately

    corr.mat <- res$r
    corr.p.mat <- res$P
    rm(res)  # Clean up rcorr result object
    gc(verbose = FALSE)  # Force garbage collection

  }else if(cor.method == "MI"){
    library(parmigene)
    # Combine data once and reuse
    combined_data <- rbind(sel.dats[[1]], sel.dats[[2]])
    res = knnmi.all(combined_data, k=5)
    rm(combined_data)  # Clean up immediately

    scale = 1/max(res)
    corr.mat = res * scale
    rm(res, scale)  # Clean up MI result and scale
    gc(verbose = FALSE)

    if(exists("selDatsCorr.taxa",reductionSet)){
      corr.mat.taxa <- list()
      for(j in 1:length(reductionSet$selDatsCorr.taxa)){
        combined_taxa <- rbind(reductionSet$selDatsCorr.taxa[[j]], sel.dats[[residx]])
        res = knnmi.all(combined_taxa, k=5)
        rm(combined_taxa)
        scale = 1/max(res)
        corr.mat.taxa[[j]] = res * scale
        rm(res, scale)
      }
      reductionSet$corr.mat.taxa <- corr.mat.taxa
      gc(verbose = FALSE)
    }


  }else if(cor.method == "partial"){
    library(ppcor);
    # Partial correlation: each pairwise correlation is conditioned on ALL other variables.
    # Uses ppcor::pcor() with method = "pearson" or "spearman".
    # Note: requires n > p (more samples than features). Unstable when features >> samples.
    sel.res <- cbind(t(sel.dats[[1]]), t(sel.dats[[2]]))
    # its p values have n - p df (fewer after "Remove effects of", as below); without them they are NaN
    df <- (if(is.null(adj)) nrow(sel.res) else adj$n - adj$rank + 1) - ncol(sel.res);
    if(df < 3){
      msg.vec <<- sprintf("Partial correlation needs more samples than features: %d features from the two layers, %d samples%s. Choose fewer features (a stricter cutoff on the Significant features page) or another method.",
                          ncol(sel.res), nrow(sel.res), if(is.null(adj)) "" else sprintf(", %d of them spent on the metadata effects removed", adj$rank - 1));
      return(-1);
    }
    res <- pcor(sel.res, method=cor.stat);
    corr.mat <- res$estimate;
    corr.p.mat <- res$p.value;
    rm(res)  # Clean up pcor result

    rownames(corr.mat) <-    colnames(corr.mat) <- colnames(sel.res)
    rownames(corr.p.mat) <-    colnames(corr.p.mat) <-colnames(sel.res)
    rm(sel.res)  # Clean up transposed data
    gc(verbose = FALSE)
    
    if(exists("selDatsCorr.taxa",reductionSet)){
      
      sel.res <- lapply(reductionSet$selDatsCorr.taxa, function(x){
        cbind(t(x), t(sel.dats[[residx]]))
      })
      res <- lapply(sel.res, function(x){pcor(x, method=cor.stat)})
      corr.mat.taxa <- lapply(res, function(x) x$estimate);
      for(j in 1:length(corr.mat.taxa)){

        rownames(corr.mat.taxa[[j]]) <- colnames(sel.res[[j]])
        colnames(corr.mat.taxa[[j]]) <- colnames(sel.res[[j]])
      }
      reductionSet$corr.mat.taxa <- corr.mat.taxa

      # Clean up transposed data and pcor results
      rm(sel.res, res)
      gc(verbose = FALSE)
    }
  }
  reductionSet$labels <- labels
  reductionSet$corr.mat.path <- "corr.mat.qs"
  if(!is.null(adj) && cor.method != "shrinkage" && exists("corr.p.mat", inherits = FALSE) && !is.null(corr.p.mat)){
    # the removed columns use up degrees of freedom (an individual per level); partial correlation also conditions on the rest
    corr.p.mat <- .r.to.p(corr.mat, adj$n - adj$rank - 1 - (if(cor.method == "partial") ncol(corr.mat) - 2 else 0));
  }

  # Save correlation matrices to disk
  qs::qsave(corr.mat, "corr.mat.qs");
  qs::qsave(corr.p.mat,"corr.p.mat.qs")

  # CRITICAL: Free large correlation matrices from memory after saving to disk
  # This is the single biggest memory optimization for multi-user environments
  # For 2000 features: ~90 MB per user freed here
  rm(corr.mat, corr.p.mat, labels)
  gc(verbose = FALSE)

  .set.rdt.set(reductionSet);

  return(1);
}

PlotCorrViolin <- function(imgNm, dpi=72, format="png", corNetOpt="default"){
  dpi<-as.numeric(dpi)
  imgNm <- paste(imgNm, "dpi", dpi, ".", format, sep="");
  
  load_ggplot();
  library(scales)
  
  reductionSet <- .get.rdt.set();

 if(corNetOpt=="intLim"){
  df_res <- reductionSet$intLim_filtres[,c(1,2,3,5)]

  colnames(df_res) <- c("source", "target","correlation","pval");
  df_res <- df_res[rownames(df_res) %in% rownames(reductionSet$intLim_sigmat),]
  df_res$type <-  "Between-omics coefficient";
  threshold1 <- min( df_res$correlation[df_res$correlation>0])
  threshold2 <- max( df_res$correlation[ df_res$correlation<0])
  sig.pos <- oob_censor(df_res$correlation, c(threshold1, max(df_res$correlation)))
  sig.neg <- oob_censor(df_res$correlation, c(min(df_res$correlation), threshold2))
  sig.pos.num <- length(na.omit(sig.pos))
  sig.neg.num <- length(na.omit(sig.neg))
   fig.list<-list()
  fig.list[[1]] <- ggplot2::ggplot(df_res, aes(x = type, y = correlation, fill = type)) +
    geom_violin(trim = FALSE, fill = "#d3d3d3", show.legend = FALSE) + 
    labs(x = "Between-omics coefficient") +labs(y=paste0("coefficient (p-value <",reductionSet$intLim$pvalcutoff,")"))+
    geom_jitter(height = 0, width = 0.05, alpha=0,show.legend = FALSE) +
    theme(legend.position = "none") +     scale_x_discrete(labels = NULL) +
    scale_y_continuous(limits = c(min(df_res$correlation), max(df_res$correlation))) +
    geom_hline(yintercept = threshold1, linetype = "dashed", color = "red", size = 0.5) +
    annotate("text", x =0.5, y = threshold1, label = sig.pos.num, vjust = -1) +
    geom_hline(yintercept = threshold2, linetype = "dashed", color = "red", size = 0.5) +
    annotate("text", x =0.5, y = threshold2, label = sig.neg.num, vjust = 1.5) +
    theme_bw()+
    theme(text=element_text(size=13), plot.title = element_text(size = 11, hjust=0.5), panel.grid.minor = element_blank(), panel.grid.major = element_blank())
  fig.list[[2]] <- ggplot() + theme_void()
  load_cairo();
  library(ggpubr)
  Cairo(file=imgNm, width=10, height=8, unit="in", type="png", bg="white", dpi=dpi);
  p1 <- ggarrange(plotlist=fig.list, ncol = 2)
  print(p1)
  dev.off();
  
  infoSet <- readSet(infoSet, "infoSet");
  infoSet$imgSet$correlation_distribution <- imgNm;
  saveSet(infoSet);
  return(1);
}



  graphs <- qs::qread(reductionSet$corr.graph.path);

  
  fig.list <- list();
  for( i in 1:2){
    if(i == 1){
      g <- graphs$corr.graph.inter 
      titleText <- "Between-omics correlation"
      threshold <- reductionSet$threshold.inter
    }else{
      g <- graphs$corr.graph.intra
      titleText <- "Intra-omics correlation"
      threshold <- reductionSet$threshold.intra
      
    }
    
    df_res <- data.frame(as_edgelist(g),  as.numeric(E(g)$correlation))
    df_res <- df_res[!duplicated(df_res), ]
    colnames(df_res) <- c("source", "target","correlation");
    df_res$type <- titleText;
    
    sig.pos <- oob_censor(df_res$correlation, c(threshold, 1))
    sig.neg <- oob_censor(df_res$correlation, c(-1, -threshold))
    sig.pos.num <- length(na.omit(sig.pos))
    sig.neg.num <- length(na.omit(sig.neg))
    
    fig.list[[i]] <- ggplot2::ggplot(df_res, aes(x = type, y = correlation, fill = type)) +
      geom_violin(trim = FALSE, fill = "#d3d3d3", show.legend = FALSE) + 
      labs(x = titleText) +
      geom_jitter(height = 0, width = 0.05, alpha=0,show.legend = FALSE) +
      theme(legend.position = "none") + 
      scale_x_discrete(labels = NULL) +
      scale_y_continuous(limits = c(-1, 1)) +
      geom_hline(yintercept = threshold, linetype = "dashed", color = "red", size = 0.5) +
      annotate("text", x =0.5, y = threshold, label = sig.pos.num, vjust = -1) +
      geom_hline(yintercept = -threshold, linetype = "dashed", color = "red", size = 0.5) +
      annotate("text", x =0.5, y = -threshold, label = sig.neg.num, vjust = 1.5) +
      theme_bw()+
      theme(text=element_text(size=13), plot.title = element_text(size = 11, hjust=0.5), panel.grid.minor = element_blank(), panel.grid.major = element_blank())
  }
  load_cairo();
  library(ggpubr)
  Cairo(file=imgNm, width=10, height=8, unit="in", type="png", bg="white", dpi=dpi);
  p1 <- ggarrange(plotlist=fig.list, ncol = 2)
  print(p1)
  dev.off();
  
  infoSet <- readSet(infoSet, "infoSet");
  infoSet$imgSet$correlation_distribution <- imgNm;
  saveSet(infoSet);

}


PlotDegreeHistogram <- function(imgNm, netNm = "NA", dpi=72, format="png"){
  dpi<-as.numeric(dpi)
  imgNm <- paste(imgNm, "dpi", dpi, ".", format, sep="");
  Cairo(file=imgNm, width=400, height=400, type="png", bg="white");
  load_ggplot();
  G.degrees <- degree(overall.graph)
  
  G.degree.histogram <- as.data.frame(table(G.degrees))
  G.degree.histogram[,1] <- as.numeric(G.degree.histogram[,1])
  
  p <- ggplot(G.degree.histogram, aes(x = G.degrees, y = Freq)) +
    geom_point() +
    scale_x_continuous("Degree\n(nodes containing that amount of connections)",
                       breaks = c(1, 3, 10, 30, 100, 300),
                       trans = "log10") +
    scale_y_continuous("Frequency\n(number of nodes)",
                       breaks = c(1, 3, 10, 30, 100, 300, 1000),
                       trans = "log10") +
    ggtitle("Degree Distribution (log-log)") +
    theme_bw()  +
    theme(plot.title = element_text(hjust = 0.5))
  print(p)
  dev.off();

  infoSet <- readSet(infoSet, "infoSet");
  infoSet$imgSet$degree_distribution <- imgNm;
  saveSet(infoSet);
}

PlotBetweennessHistogram <- function(imgNm, netNm = "NA", dpi=72, format="png"){
  dpi<-as.numeric(dpi)
  imgNm <- paste(imgNm, "dpi", dpi, ".", format, sep="");
  Cairo(file=imgNm, width=400, height=400, type="png", bg="white");
  load_ggplot();
  if(netNm != "NA"){
    overall.graph <- ppi.comps[[netNm]];
  }
 
  G.degrees <- betweenness(overall.graph)
  
  G.degree.histogram <- as.data.frame(table(G.degrees))
  G.degree.histogram[,1] <- as.numeric(G.degree.histogram[,1])
  
  p <- ggplot(G.degree.histogram, aes(x = G.degrees, y = Freq)) +
    geom_point() +
    scale_x_continuous("Betweenness\n(nodes with that amount of betweenness)",
                       breaks = c(1, 3, 10, 30, 100, 300,1000,3000,10000,30000),
                       trans = "log10") +
    scale_y_continuous("Frequency\n(number of nodes)",
                       breaks = c(1, 3, 10, 30, 100, 300, 1000),
                       trans = "log10") +
    ggtitle("Betweenness Distribution (log-log)") +
    theme_bw()  +
    theme(plot.title = element_text(hjust = 0.5))
  print(p)
  dev.off();

  infoSet <- readSet(infoSet, "infoSet");
  infoSet$imgSet$betweenness_distribution <- imgNm;
  saveSet(infoSet);
}

GetNetworkTopology <- function(netnm){
  g <- ppi.comps[[netnm]];
  globalProperties <-list();
  globalProperties[["Diameter"]] <-diameter(g);
  globalProperties[["Radius"]] <-radius(g);
  globalProperties[["Average path length"]] <-signif(mean_distance(g), 3);
  globalProperties[["Clustering coefficient"]] <- transitivity(g, type="global");
  propertiesVector <- c(globalProperties[[1]], globalProperties[[2]], globalProperties[[3]], globalProperties[[4]]);
  return(propertiesVector)
}

#expand non-square adjancy matrix to square
expand.matrix <- function(A){
  m <- nrow(A)
  n <- ncol(A)
  B <- matrix(0,nrow = m, ncol = m)
  C <- matrix(0,nrow = n, ncol = n)
  cbind(rbind(B,t(A)),rbind(A,C))
}



###########generate chordgram
GenerateChordGram <- function(thresh=0.5,maxN,pval,imgName = "chordgram", format = "png", dpi = 300){
  #print(c(maxN,pval))
  plotjs <- paste0(imgName, ".json");
  reductionSet <- .get.rdt.set();

  # Load correlation matrices from disk
  corr.mat <- qs::qread("corr.mat.qs");
  corr.p.mat<- qs::qread("corr.p.mat.qs");

  # Convert to long format for filtering
  corr.mat.melted <- reshape2::melt(corr.mat)
  corr.p.mat.melted <- reshape2::melt(corr.p.mat)

  # CRITICAL: Free original large matrices immediately after melting
  # Original matrices: ~90 MB per user
  # Melted format: ~same size but will be filtered down
  rm(corr.mat, corr.p.mat)
  gc(verbose = FALSE)

  # Add p-values to correlation data
  corr.mat.melted$pval <- corr.p.mat.melted$value
  rm(corr.p.mat.melted)  # Clean up p-value melted data

  sel.inx <- mdata.all==1;
  sel.nms <- names(mdata.all)[sel.inx];

  sel.dats <- reductionSet$selDatsCorr[sel.nms];

  # Filter to significant correlations only (reduces from ~90 MB to ~1-2 MB)
  # between-layer pairs only, the family the diagram is drawn from; pval is a BH FDR threshold over them
  corr.mat <- corr.mat.melted[corr.mat.melted$Var1 %in% rownames(sel.dats[[1]]) & corr.mat.melted$Var2 %in% rownames(sel.dats[[2]]),]
  rm(corr.mat.melted)  # Clean up unfiltered data
  gc(verbose = FALSE)
  corr.mat$pval <- p.adjust(corr.mat$pval, "BH")
  corr.mat <- corr.mat[abs(corr.mat$value)>thresh & !is.na(corr.mat$pval) & corr.mat$pval < pval,]
  corr.mat <- corr.mat[order(abs(corr.mat$value),decreasing = T),]

  if(nrow(corr.mat)>maxN){
    corr.mat <- corr.mat[1:maxN,]
  }

  dataSetList <- lapply(sel.nms, readDataset);
 
corr.mat$Var1 <- sub(paste0("_", dataSetList[[1]]$type, "$"), "", corr.mat$Var1);
corr.mat$Var1 <- names(dataSetList[[1]]$enrich_ids)[match(corr.mat$Var1,dataSetList[[1]]$enrich_ids)]

corr.mat$Var2 <- sub(paste0("_", dataSetList[[2]]$type, "$"), "", corr.mat$Var2);
corr.mat$Var2 <- names(dataSetList[[2]]$enrich_ids)[match(corr.mat$Var2,dataSetList[[2]]$enrich_ids)]


  reductionSet$chordGram <- corr.mat
  write.csv(corr.mat,"chord_diagram.csv",row.names=F)
  library(jsonlite)
  write_json(corr.mat,plotjs, pretty = TRUE)
  .set.rdt.set(reductionSet);
  return(nrow(corr.mat))
}


###############Functions for generating differential chord diagram
###############
DoOmicsDiffCorrelation <- function(cor.method="univariate",cor.stat="pearson",comp.meta="Diagnosis",selnm1,selnm2,adjust=""){
  # No memoisation — feature selection may change between calls with same params
  cat(paste0("[DIFFCORR] DoOmicsDiffCorrelation called: method=", cor.method, " stat=", cor.stat, "\n"))
  res <- .do.omics.diffcorr(cor.method, cor.stat, comp.meta, selnm1, selnm2, adjust);
  return(res);
}


# Order of a column's groups: its levels when the user set them (metadata editor, UpdateMetaOrder), else natural order,
# so that numbered groups follow their numbers (Baseline, Month_4, Month_6, Month_12; alphabetically Month_12 comes first).
.group.levels <- function(x){
  lv <- if(is.factor(x)) levels(droplevels(x)) else sort(unique(as.character(x)));
  if(!identical(lv, sort(lv))) return(lv);
  num <- suppressWarnings(as.numeric(ifelse(grepl("[0-9]", lv), sub("^[^0-9]*([0-9]+(\\.[0-9]+)?).*$", "\\1", lv), NA)));
  lv[order(sub("[0-9].*$", "", lv), num, lv, na.last = FALSE)]
}

.do.omics.diffcorr <- function(cor.method="univariate",cor.stat="pearson",comp.meta="Diagnosis",selnm1,selnm2,adjust=""){
  labels <- vector();
  sel.nms <- c(selnm1,selnm2);

  m2midx<-0
  for(i in 1:length(sel.nms)){
    dataName = sel.nms[i]
    dataSet <- readDataset(dataName);
    labels <- c(labels, dataSet$enrich_ids);
    if(exists("m2m",dataSet)){
      labels.taxa <- lapply(dataSet$data.taxa, function(x) rownames(x))
      labels.taxa <-  lapply(labels.taxa, function(x) setNames(x,x))
    }else if(exists("labels.taxa")){
      labels.taxa <- lapply(labels.taxa, function(x) c(x,dataSet$enrich_ids))
    }
  }
  
  reductionSet <- .get.rdt.set();
  reductionSet$cor.stat <- cor.stat;
  reductionSet$cor.method <- cor.method;
  sel.dats <- reductionSet$selDatsCorr;
  sel.dats <- sel.dats[names(sel.dats) %in% sel.nms]
  sel.dats <- lapply(sel.dats, function(x){
    if(nrow(x)>500){
      return(x[1:500,])   # the selection lists the most significant (or most variable, or top loadings) first
    }else{
      return(x)
    }
  })
  load_igraph();
 
  residx <- reductionSet$residx
  
  meta.info =  reductionSet$dataSet$meta.info
  grp <- meta.info[[comp.meta]];
  adj <- setdiff(trimws(strsplit(as.character(adjust), ",", fixed = TRUE)[[1]]), c("", comp.meta));
  unlink("diffnet.perm.qs");   # GenerateDiffNet must not read the last run's test
  # a numeric column (age, BMI): the network is drawn in its thirds, and a link differs when its features' co-movement rises
  # or falls along the column (.dn.lastat, all samples); "Remove effects of" then applies to all samples at once
  cont <- identical(unname(reductionSet$dataSet$meta.types[comp.meta]), "cont");
  mval <- NULL; dfc <- 0;
  if(cont){
    mval <- suppressWarnings(as.numeric(as.character(grp))); names(mval) <- rownames(meta.info);
    smp <- intersect(names(mval)[is.finite(mval)], Reduce(intersect, lapply(sel.dats, colnames)));
    if(length(adj)){
      a <- .cor.residualize(lapply(sel.dats, function(x) x[, smp, drop = FALSE]), reductionSet$dataSet, paste(adj, collapse = ","));
      if(!is.null(a)){ for(j in seq_along(sel.dats)) sel.dats[[j]][, colnames(a$dats[[j]])] <- a$dats[[j]]; smp <- colnames(a$dats[[1]]); dfc <- a$rank - 1; }
    }
    br <- unique(stats::quantile(mval[smp], c(1/3, 2/3), names = FALSE));
    if(length(smp) < 20 || length(br) < 2 || length(unique(mval[smp])) < 4){
      msg.vec <<- paste0(comp.meta, " needs at least 20 samples and 4 different values for this analysis.");
      return(-1);
    }
    f <- function(x) format(signif(x, 3), big.mark = ",");
    th <- cut(mval[smp], c(-Inf, br, Inf), labels = c(paste(comp.meta, "≤", f(br[1])), paste0(comp.meta, " ", f(br[1]), "–", f(br[2])), paste(comp.meta, ">", f(br[2]))));
    corr.ls <- split(smp, th);
  } else {
    corr.ls <- split(rownames(meta.info), factor(as.character(grp), levels = .group.levels(grp)))   # panels and layers in this order
  }

  # notes for the page (GenerateDiffNet's summary$warn): groups left out, small groups, a failed shuffle test
  unit <- if(cont) "third" else "group"; n.all <- lengths(corr.ls);
  notes <- if(any(n.all <= 4)) sprintf("Left out, as a %s needs at least 5 samples: %s.", unit, paste0(names(n.all)[n.all <= 4], " (", n.all[n.all <= 4], ")", collapse = ", ")) else character(0);
  corr.ls <- corr.ls[n.all > 4]
  # "Remove effects of": within each group, every feature residualized on these columns (.cor.residualize, as on the
  # Correlation page), so a group that mixes, e.g., breast- and formula-fed infants does not link every pair of features
  # that both differ by feeding; the group's size for the test of the difference and its p values lose the df spent
  df.lost <- setNames(rep(dfc, length(corr.ls)), names(corr.ls));
  for(g in if(length(adj) && !cont) names(corr.ls) else character(0)){
    a <- .cor.residualize(lapply(sel.dats, function(x) x[, intersect(corr.ls[[g]], colnames(x)), drop = FALSE]), reductionSet$dataSet, paste(adj, collapse = ","));
    if(is.null(a)) next;   # none of the columns varies within this group: left as it is
    for(j in seq_along(sel.dats)) sel.dats[[j]][, colnames(a$dats[[j]])] <- a$dats[[j]];
    corr.ls[[g]] <- colnames(a$dats[[1]]); df.lost[g] <- a$rank - 1;
  }
  reductionSet$diffnet.adjust <- adj;
  reductionSet$diffnet.n <- lengths(corr.ls) - df.lost;   # group sizes, for the test of the difference (GenerateDiffNet)
  sm <- reductionSet$diffnet.n[reductionSet$diffnet.n < 10];
  if(length(sm)) notes <- c(notes, sprintf("Fewer than 10 samples (%s): a correlation from so few samples is uncertain, so only large differences can be found.",
                                           paste0(names(sm), " ", sm, collapse = ", ")));

  
 
  # Debug log for diffcorr - print to Rserve console
  .diffcorr.log <- function(msg) {
    cat(paste0("[DIFFCORR] ", msg, "\n"))
  }
  .diffcorr.log(paste("do.omics.diffcorr: method=", cor.method, "stat=", cor.stat, "groups=", length(corr.ls),
                       "group_sizes=", paste(sapply(corr.ls, length), collapse=",")))

  if(cor.method == "shrinkage"){
    if(!CheckRPackages("corpcor", "Shrinkage correlation")){
      .diffcorr.log("ERROR: corpcor not installed")
      return(-1)
    }
    library(corpcor)
    .diffcorr.log("corpcor loaded, starting shrinkage computation...")
    # Shrinkage-based correlation: robust for high-dimensional data with small sample sizes
    # Uses Ledoit-Wolf shrinkage estimator on rank-transformed (Spearman) data
    corr.mat.ls <- tryCatch({
      lapply(corr.ls, function(samp){
        transposed_samp <- cbind(t(sel.dats[[1]][,samp]), t(sel.dats[[2]][,samp]))
        # Rank-transform for robustness (Spearman-based shrinkage)
        transposed_samp <- apply(transposed_samp, 2, rank)

        # Compute shrinkage correlation matrix
        shrink.cor <- cor.shrink(transposed_samp, verbose = FALSE)
        r.mat <- as.matrix(shrink.cor)
        rownames(r.mat) <- colnames(r.mat) <- colnames(transposed_samp)

        # Compute p-values using Fisher's z-transformation
        n <- nrow(transposed_samp)
        p.dim <- ncol(transposed_samp)
        rv <- matrix(as.vector(r.mat), nrow = p.dim)   # without cor.shrink's attributes
        P.mat <- 2 * pnorm(-abs(0.5 * log((1 + rv) / (1 - rv)) / (1 / sqrt(n - 3))))
        dimnames(P.mat) <- list(colnames(transposed_samp), colnames(transposed_samp))
        diag(P.mat) <- NA

        rm(transposed_samp)
        return(list(r = r.mat, P = P.mat, n = n))
      })
    }, error = function(e){
      .diffcorr.log(paste("ERROR shrinkage failed:", e$message))
      msg.vec <<- paste0("Shrinkage correlation failed: ", e$message)
      return(NULL)
    })

    if(is.null(corr.mat.ls)){
      return(-1)
    }
    .diffcorr.log(paste("Shrinkage completed successfully.", length(corr.mat.ls), "groups"))

    if(exists("selDatsCorr.taxa",reductionSet)){
      corr.mat.taxa <- lapply(reductionSet$selDatsCorr.taxa, function(x){
        transposed_taxa <- cbind(t(x), t(sel.dats[[residx]]))
        transposed_taxa <- apply(transposed_taxa, 2, rank)
        shrink.cor <- cor.shrink(transposed_taxa, verbose = FALSE)
        result <- as.matrix(shrink.cor)
        rownames(result) <- colnames(result) <- colnames(transposed_taxa)
        rm(transposed_taxa)
        return(result)
      })
      reductionSet$corr.mat.taxa <- corr.mat.taxa
    }

  } else if(cor.method == "bicor"){
    if(!CheckRPackages("WGCNA", "Biweight midcorrelation")){
      return(-1)
    }
    library(WGCNA)
    # Biweight midcorrelation: median-based, highly robust to outliers
    corr.mat.ls <- tryCatch({
      lapply(corr.ls, function(samp){
        transposed_samp <- cbind(t(sel.dats[[1]][,samp]), t(sel.dats[[2]][,samp]))
        bicor.res <- bicorAndPvalue(transposed_samp)
        r.mat <- bicor.res$bicor
        P.mat <- bicor.res$p
        rownames(r.mat) <- colnames(r.mat) <- colnames(transposed_samp)
        rownames(P.mat) <- colnames(P.mat) <- colnames(transposed_samp)
        diag(P.mat) <- NA
        n <- nrow(transposed_samp)
        rm(transposed_samp, bicor.res)
        return(list(r = r.mat, P = P.mat, n = n))
      })
    }, error = function(e){
      msg.vec <<- paste0("Bicor correlation failed: ", e$message)
      return(NULL)
    })

    if(is.null(corr.mat.ls)){
      return(-1)
    }

    if(exists("selDatsCorr.taxa",reductionSet)){
      corr.mat.taxa <- lapply(reductionSet$selDatsCorr.taxa, function(x){
        transposed_taxa <- cbind(t(x), t(sel.dats[[residx]]))
        result <- bicor(transposed_taxa)
        rownames(result) <- colnames(result) <- colnames(transposed_taxa)
        rm(transposed_taxa)
        return(result)
      })
      reductionSet$corr.mat.taxa <- corr.mat.taxa
    }

  } else if(cor.method == "univariate"){
    library(Hmisc)
    # Optimize: transpose once per sample group instead of repeatedly
    corr.mat.ls <- lapply(corr.ls, function(samp){
      transposed_samp <- cbind(t(sel.dats[[1]][,samp]), t(sel.dats[[2]][,samp]))
      res = rcorr(as.matrix(transposed_samp), type = cor.stat);
      rm(transposed_samp)  # Clean up transpose immediately
      return(res)
    })

    if(exists("selDatsCorr.taxa",reductionSet)){
      corr.mat.taxa <- lapply(reductionSet$selDatsCorr.taxa, function(x){
        # Transpose once and reuse
        transposed_taxa <- cbind(t(x), t(sel.dats[[residx]]))
        result <- cor(transposed_taxa, method=cor.stat)
        rm(transposed_taxa)
        return(result)
      })

      reductionSet$corr.mat.taxa <- corr.mat.taxa
    }

  } else if(cor.method == "partial"){
    # each pair given all the other features of both layers (ppcor::pcor, as on the Correlation page); needs more samples than features
    p.all <- sum(vapply(sel.dats, nrow, 1));
    if(min(lengths(corr.ls)) - df.lost[which.min(lengths(corr.ls))] <= p.all + 2){
      msg.vec <<- sprintf("Partial correlation needs more samples in each group than features (%d features, smallest group %d samples). Choose fewer features or another method.", p.all, min(lengths(corr.ls)));
      return(-1);
    }
    corr.mat.ls <- tryCatch(lapply(corr.ls, function(samp){
      X <- cbind(t(sel.dats[[1]][, samp]), t(sel.dats[[2]][, samp]));
      res <- suppressWarnings(ppcor::pcor(X, method = cor.stat));
      r <- res$estimate; P <- res$p.value; dimnames(r) <- dimnames(P) <- list(colnames(X), colnames(X)); diag(P) <- NA;
      list(r = r, P = P, n = nrow(X));
    }), error = function(e){ msg.vec <<- paste0("Partial correlation failed: ", e$message); NULL });
    if(is.null(corr.mat.ls)) return(-1);
  }

  # p values on the df left after "Remove effects of" (rcorr counted every sample); shortcut: the other methods keep their own p
  if(cor.method == "univariate" && any(df.lost > 0))
    corr.mat.ls <- Map(function(x, g){ if(df.lost[g] > 0) x$P <- .r.to.p(x$r, length(corr.ls[[g]]) - df.lost[g] - 2); x }, corr.mat.ls, names(corr.mat.ls));

  # The test of each link's difference, the features' change scores (util_diffnet.R) and what the page shows about the data
  # behind the links. Individuals with several samples (a person column) are shuffled whole; where an individual has several
  # samples in a group, the groups' own p values allow for the inflation the shuffles measured (lambda; 1 when an individual's
  # samples are as different as two individuals', as the infants' visits). shortcut: partial correlation keeps its own p.
  if(!exists(".dn.test", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_diffnet.R");
  if(!exists(".study.design.facts", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_study_design.R");
  smp <- unlist(corr.ls, use.names = FALSE);
  lab <- factor(rep(names(corr.ls), lengths(corr.ls)), levels = names(corr.ls));
  person <- .person.of(smp, reductionSet);
  tryCatch({
    d1 <- readDataset(selnm1); d2 <- readDataset(selnm2);
    A <- t(sel.dats[[selnm1]][, smp, drop = FALSE]); B <- t(sel.dats[[selnm2]][, smp, drop = FALSE]);
    if(cont && cor.stat != "pearson"){ ns <- function(X) apply(X, 2, function(v) stats::qnorm((rank(v) - 0.5) / length(v))); A <- ns(A); B <- ns(B) }   # normal scores
    tst <- .dn.test(A, B, if(cont) mval[smp] else lab, person, cont, cor.method, cor.stat, df.lost);
    if(tst$lambda > 1 && cor.method != "partial")
      for(g in names(corr.mat.ls)){ r <- corr.mat.ls[[g]]$r; n <- length(corr.ls[[g]]) - df.lost[g];
        corr.mat.ls[[g]]$P <- 2 * stats::pnorm(-abs(atanh(pmax(pmin(r, 0.999999), -0.999999))) * sqrt((n - 3) / (tst$lambda * .dn.vf(cor.method, cor.stat)))) }
    key <- function(ids, ds) sub(paste0("_", ds$type, "$"), "", ids);
    lbl <- function(ids, ds){ k <- key(ids, ds); l <- names(ds$enrich_ids)[match(k, ds$enrich_ids)]; ifelse(is.na(l) | l == "", k, l) };
    tst$feat$key <- c(key(colnames(A), d1), key(colnames(B), d2));
    tst$feat$label <- c(lbl(colnames(A), d1), lbl(colnames(B), d2));
    # share of each group's samples at 0 or missing in the uploaded values, and each feature's SD in the group over its largest
    zero <- do.call(rbind, lapply(list(list(A, d1), list(B, d2)), function(x){
      raw <- tryCatch(as.matrix(qs::qread(x[[2]]$data.annotated.path)), error = function(e) NULL);
      k <- key(colnames(x[[1]]), x[[2]]);
      vapply(corr.ls, function(s){ if(is.null(raw)) return(rep(NA_real_, length(k))); v <- raw[match(k, rownames(raw)), intersect(s, colnames(raw)), drop = FALSE]; rowMeans(is.na(v) | v == 0) }, numeric(length(k)));
    }));
    X <- cbind(t(sel.dats[[selnm1]][, smp, drop = FALSE]), t(sel.dats[[selnm2]][, smp, drop = FALSE]));
    sds <- vapply(corr.ls, function(s) apply(X[s, , drop = FALSE], 2, stats::sd), numeric(ncol(X)));
    sds <- matrix(sds, ncol = length(corr.ls), dimnames = list(colnames(X), names(corr.ls)));
    zero <- matrix(zero, ncol = length(corr.ls), dimnames = list(colnames(X), names(corr.ls)));
    qs::qsave(c(tst, list(zero = zero, sdr = sds / pmax(apply(sds, 1, max), 1e-12), X = X, smp = smp, lab = as.character(lab), cont = cont,
                          m = if(cont) unname(mval[smp]) else NULL, comp = comp.meta, adjust = adj, groups = names(corr.ls), n = lengths(corr.ls),
                          person = attr(person, "column"), nInd = if(is.null(person)) NA else length(unique(person)),
                          layerNames = c(if(is.null(d1$readableType)) d1$type else d1$readableType, if(is.null(d2$readableType)) d2$type else d2$readableType))),
             "diffnet.perm.qs");
  }, error = function(e){   # GenerateDiffNet then falls back to Fisher's test
    print(paste("[diffnet test]", conditionMessage(e)));
    notes <<- c(notes, sprintf("The shuffle test failed (%s), so links were compared with Fisher's test of the %ss' correlations%s.", conditionMessage(e), unit,
                               if(is.null(person)) "" else paste0(", which counts each sample as independent although individuals (", attr(person, "column"), ") have several")));
  });
  reductionSet$diffnet.notes <- notes;
  reductionSet$diffnet.mat.path <- "diffnet.mat.qs"

  # Save differential network matrices to disk
  .diffcorr.log(paste("Saving diffnet.mat.qs, corr.mat.ls length:", length(corr.mat.ls)))
  qs::qsave(corr.mat.ls, "diffnet.mat.qs");
  .diffcorr.log(paste("Saved. File exists:", file.exists("diffnet.mat.qs"), "size:", file.info("diffnet.mat.qs")$size))

  # CRITICAL: Free correlation list from memory after saving
  rm(corr.mat.ls)
  gc(verbose = FALSE)

  .set.rdt.set(reductionSet);
  return(1);
}
 
# Does a link's correlation differ between the groups? Fisher z of each group's r, weighted by n - 3 (Spearman and the
# rank-based shrinkage: 1.06 / (n - 3), Fieller et al. 1957); chi-square test of homogeneity with k - 1 df (two groups:
# the usual z test of r1 vs r2); FDR over all pairs. Groups that share individuals make the test conservative.
.diffcorr.test <- function(corr.mat.ls, n, cor.stat, cor.method){
  k <- length(corr.mat.ls);
  if(k < 2 || length(n) != k || any(is.na(n)) || any(n < 5)) return(NULL);
  vf <- if(identical(cor.stat, "pearson") && !identical(cor.method, "shrinkage")) 1 else 1.06;
  w <- (n - 3) / vf;
  Z <- sapply(corr.mat.ls, function(x) atanh(pmax(pmin(x$value, 0.999999), -0.999999)));
  Z <- matrix(Z, ncol = k);
  zbar <- as.vector(Z %*% w) / sum(w);
  q <- as.vector(((Z - zbar)^2) %*% w);
  list(q = q, fdr = p.adjust(pchisq(q, df = k - 1, lower.tail = FALSE), "BH"));
}

GenerateDiffNet <- function(corr_thresh=0.7,p_thresh=0.05,imgName = "diffnet", format = "png", dpi = 300,dt1,dt2,topN = 100,layout="kk"){

  # Debug log for GenerateDiffNet - print to Rserve console
  .diffnet.log <- function(msg) {
    cat(paste0("[DIFFNET] ", msg, "\n"))
  }
  .diffnet.log(paste("GenerateDiffNet called: thresh=", corr_thresh, "p=", p_thresh, "dt1=", dt1, "dt2=", dt2))

  plotjs <- paste0(imgName, ".json");
  reductionSet <- .get.rdt.set();
  sel.dats <- reductionSet$selDatsCorr[c(dt1,dt2)];
  dataSetList <- lapply(c(dt1,dt2), readDataset);
  type1 <- dataSetList[[1]][["type"]]
  type2 <- dataSetList[[2]][["type"]]

  if(!file.exists("diffnet.mat.qs")){
    .diffnet.log("ERROR: diffnet.mat.qs not found - correlation step likely failed")
    msg.vec <<- "Correlation computation failed to produce results. Please try a different method."
    return(0)
  }

  corr.mat.ls <- tryCatch(qs::qread("diffnet.mat.qs"), error = function(e){
    .diffnet.log(paste("ERROR reading diffnet.mat.qs:", e$message))
    return(NULL)
  })

  if(is.null(corr.mat.ls)){
    msg.vec <<- "Failed to read correlation results."
    return(0)
  }

  .diffnet.log(paste("Loaded corr.mat.ls with", length(corr.mat.ls), "groups:", paste(names(corr.mat.ls), collapse=", ")))
  .diffnet.log(paste("First group has components:", paste(names(corr.mat.ls[[1]]), collapse=", ")));

  # Melt correlation and p-value matrices for each group
  # Debug: check name matching between corr matrix and sel.dats
  corr.names <- rownames(corr.mat.ls[[1]]$r)
  sd1.names <- rownames(sel.dats[[1]])
  sd2.names <- rownames(sel.dats[[2]])
  overlap1 <- sum(corr.names %in% sd1.names)
  overlap2 <- sum(corr.names %in% sd2.names)
  .diffnet.log(paste("Name check - corr.names:", length(corr.names),
                      "sd1:", length(sd1.names), "overlap:", overlap1,
                      "sd2:", length(sd2.names), "overlap:", overlap2))
  .diffnet.log(paste("corr.names[1:3]:", paste(head(corr.names,3), collapse=", ")))
  .diffnet.log(paste("sd1.names[1:3]:", paste(head(sd1.names,3), collapse=", ")))
  .diffnet.log(paste("sd2.names[1:3]:", paste(head(sd2.names,3), collapse=", ")))

  corr.mat.ls <- tryCatch({
    grp.idx <- 0
    lapply(corr.mat.ls, function(x){
      grp.idx <<- grp.idx + 1
      # Force r to plain numeric matrix — cor.shrink returns class "shrinkage"
      r.plain <- matrix(as.numeric(x$r), nrow=nrow(x$r), ncol=ncol(x$r),
                        dimnames=list(rownames(x$r), colnames(x$r)))
      p.plain <- as.matrix(x$P)

      cat(paste0("[DIFFNET] Group ", grp.idx, ": r dim=", nrow(r.plain), "x", ncol(r.plain),
                 " P dim=", nrow(p.plain), "x", ncol(p.plain), "\n"))

      corr.mat <- reshape2::melt(r.plain)
      p.mat <- reshape2::melt(p.plain)

      cat(paste0("[DIFFNET] Group ", grp.idx, ": melt r rows=", nrow(corr.mat),
                 " melt P rows=", nrow(p.mat), "\n"))

      # Print head of melted table
      cat(paste0("[DIFFNET] Head corr.mat:\n"))
      print(head(corr.mat, 3))
      cat(paste0("[DIFFNET] Head p.mat:\n"))
      print(head(p.mat, 3))

      corr.mat$pval <- p.mat$value
      corr.mat$Var1 <- as.character(corr.mat$Var1)
      corr.mat$Var2 <- as.character(corr.mat$Var2)

      match1 <- sum(corr.mat$Var1 %in% sd1.names)
      match2 <- sum(corr.mat$Var2 %in% sd2.names)
      both <- sum(corr.mat$Var1 %in% sd1.names & corr.mat$Var2 %in% sd2.names)
      cat(paste0("[DIFFNET] Group ", grp.idx, ": Var1 in sd1=", match1,
                 " Var2 in sd2=", match2, " both=", both, "\n"))

      corr.mat <- corr.mat[corr.mat$Var1 %in% sd1.names & corr.mat$Var2 %in% sd2.names,]
      corr.mat$pval <- p.adjust(corr.mat$pval, "BH")   # FDR over this group's between-layer pairs
      cat(paste0("[DIFFNET] Group ", grp.idx, ": filtered rows=", nrow(corr.mat), "\n"))
      return(corr.mat)
    })
  }, error = function(e){
    .diffnet.log(paste("ERROR melting correlation matrices:", e$message))
    msg.vec <<- paste0("Error processing correlation results: ", e$message)
    return(NULL)
  })

  if(is.null(corr.mat.ls)){
    .diffnet.log("ERROR: corr.mat.ls is NULL after melt")
    return(0)
  }
  .diffnet.log(paste("Melt done. Groups:", length(corr.mat.ls), "First group rows:", nrow(corr.mat.ls[[1]])))

  # Links whose correlation differs between the groups, strong (|r| > corr_thresh) in at least one of them
  # the test of the last DoOmicsDiffCorrelation (.dn.test: shuffles when individuals repeat, the trend test for a numeric
  # column), by pair name; Fisher's test of the groups' r when it is missing
  pm <- if(file.exists("diffnet.perm.qs")) tryCatch(qs::qread("diffnet.perm.qs"), error = function(e) NULL) else NULL;
  if(!is.null(pm) && !identical(pm$groups, names(corr.mat.ls))) pm <- NULL;
  if(!is.null(pm)){
    ij <- cbind(match(corr.mat.ls[[1]]$Var1, rownames(pm$q)), match(corr.mat.ls[[1]]$Var2, colnames(pm$q)));
    dt <- list(q = pm$q[ij], fdr = stats::p.adjust(pm$p[ij], "BH"));
  } else dt <- .diffcorr.test(corr.mat.ls, reductionSet$diffnet.n[names(corr.mat.ls)], reductionSet$cor.stat, reductionSet$cor.method);
  if(is.null(dt)){
    msg.vec <<- "The differential network needs at least two groups with 5 or more samples each."
    return(0)
  }
  rmax <- do.call(pmax, lapply(corr.mat.ls, function(x) abs(x$value)))
  sig.idx <- which(dt$fdr < p_thresh & rmax > corr_thresh)
  .diffnet.log(paste("sig.idx length:", length(sig.idx), "with thresh:", corr_thresh, "p:", p_thresh))

  if(length(sig.idx) == 0){
    .diffnet.log("No differential edges found - returning 0")
    msg.vec <<- sprintf("No link's correlation %s at these thresholds: of %s cross-layer pairs, %s differ at FDR < %s, none with |r| > %s in a %s. Try a lower correlation cutoff or a higher FDR cutoff.",
                        if(isTRUE(pm$cont)) paste("changes along", pm$comp) else "differs between the groups",
                        format(sum(!is.na(dt$fdr)), big.mark = ","), format(sum(dt$fdr < p_thresh, na.rm = TRUE), big.mark = ","), p_thresh, corr_thresh,
                        if(isTRUE(pm$cont)) "third" else "group")
    return(0)
  }

  .diffnet.log(paste("Significant edges found:", length(sig.idx)))

  # Wrap the rest in tryCatch for full error capture
  res <- tryCatch({

    # Subset all groups to the union edge set
    corr.mat.ls <- lapply(corr.mat.ls, function(x){
      x <- x[sig.idx,]
      names(x) <- c("source","target","corr","pval")
      x$pdiff <- dt$fdr[sig.idx]   # FDR of the difference between the groups
      x$source <- as.character(x$source)
      x$target <- as.character(x$target)
      return(x)
    })
    .diffnet.log(paste("Subset done. First group rows:", nrow(corr.mat.ls[[1]])))

    # what changed on each link (.dn.class), and a note where a feature is mostly zero or missing, or barely varies, in a group
    # in which the link is absent while present in another (.dn.sparse): the link's absence may only reflect that
    if(!exists(".dn.short", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_diffnet.R");
    grpN <- names(corr.mat.ls); nS <- length(sig.idx);
    Rm <- matrix(vapply(corr.mat.ls, function(x) x$corr, numeric(nS)), ncol = length(grpN));
    Sm <- matrix(vapply(corr.mat.ls, function(x) abs(x$corr) > corr_thresh & x$pval < p_thresh, logical(nS)), ncol = length(grpN));
    Sm[is.na(Sm)] <- FALSE;
    cls <- .dn.class(Rm, Sm, grpN);
    src.all <- corr.mat.ls[[1]]$source; tgt.all <- corr.mat.ls[[1]]$target;
    lab.of <- if(!is.null(pm)) stats::setNames(.dn.short(pm$feat$label), pm$feat$id) else stats::setNames(c(src.all, tgt.all), c(src.all, tgt.all));   # taxa by their last rank
    flag.txt <- vapply(seq_len(nS), function(i){
      if(is.null(pm) || !any(Sm[i, ]) || all(Sm[i, ])) return("");
      out <- character();
      for(g in which(!Sm[i, ])) for(v in c(src.all[i], tgt.all[i])){
        if(!v %in% rownames(pm$zero)) next;
        z <- pm$zero[v, g]; sr <- pm$sdr[v, g];
        if(!isTRUE(.dn.sparse(z, sr))) next;
        out <- c(out, if(!is.na(z) && z >= 0.5) sprintf("%s is 0 or missing in %d%% of the %s samples", lab.of[[v]], round(100 * z), grpN[g])
                      else sprintf("%s barely varies in %s (SD %d%% of its largest)", lab.of[[v]], grpN[g], round(100 * sr)));
      }
      paste(unique(out), collapse = "; ");
    }, "");

    # Rank edges by how much their correlation differs between the groups, then limit to topN
    edge.order <- order(-dt$q[sig.idx])
    if(length(edge.order) > topN){
      keep.idx <- edge.order[1:topN]
    } else {
      keep.idx <- edge.order
    }
    .diffnet.log(paste("TopN filter: keeping", length(keep.idx), "of", length(edge.order), "edges"))

    # Apply the shared topN filter and add metadata to all groups
    corr.mat.ls <- lapply(corr.mat.ls, function(x){
      df <- x[keep.idx,]
      df$weight <- abs(df$corr)
      df$type1 <- type1
      df$type2 <- type2
      df$label1 <- gsub(paste0("_",type1,"$"),"",df$source)
      df$label2 <- gsub(paste0("_",type2,"$"),"",df$target)
      df$label1 <- names(dataSetList[[1]]$enrich_ids)[match(df$label1, dataSetList[[1]]$enrich_ids)]
      df$label2 <- names(dataSetList[[2]]$enrich_ids)[match(df$label2, dataSetList[[2]]$enrich_ids)]
      df$significant <- abs(df$corr) > corr_thresh & df$pval < p_thresh
      return(df)
    })

    # Build unified node list from all edges across all groups
    all.sources <- unique(unlist(lapply(corr.mat.ls, function(x) x$source)))
    all.targets <- unique(unlist(lapply(corr.mat.ls, function(x) x$target)))
    all.node.ids <- unique(c(all.sources, all.targets))
    .diffnet.log(paste("Nodes:", length(all.node.ids)))

    node.types <- ifelse(all.node.ids %in% rownames(sel.dats[[1]]), type1, type2)
    node.labels <- all.node.ids
    node.labels <- gsub(paste0("_",type1,"$"), "", node.labels)
    node.labels <- gsub(paste0("_",type2,"$"), "", node.labels)

    for(i in seq_along(node.labels)){
      nid <- all.node.ids[i]
      clean.id <- gsub(paste0("_",type1,"$"), "", nid)
      clean.id <- gsub(paste0("_",type2,"$"), "", clean.id)
      lbl1 <- names(dataSetList[[1]]$enrich_ids)[match(clean.id, dataSetList[[1]]$enrich_ids)]
      lbl2 <- names(dataSetList[[2]]$enrich_ids)[match(clean.id, dataSetList[[2]]$enrich_ids)]
      if(!is.na(lbl1)) node.labels[i] <- lbl1
      else if(!is.na(lbl2)) node.labels[i] <- lbl2
    }

    # Compute layout using igraph on the union graph
    load_igraph()
    edge.df <- data.frame(from = corr.mat.ls[[1]]$source, to = corr.mat.ls[[1]]$target, stringsAsFactors = FALSE)
    node.df <- data.frame(id = all.node.ids, stringsAsFactors = FALSE)
    g <- graph_from_data_frame(edge.df, directed = FALSE, vertices = node.df)
    n.nodes <- vcount(g)
    .diffnet.log(paste("Computing FR layout for", n.nodes, "nodes..."))
    layout_mat <- layout_with_fr(g, niter = 800)
    scale_factor <- max(2, n.nodes^0.75)
    layout_mat <- layout_mat * scale_factor
    .diffnet.log("Layout done")

    # Build nodes JSON list
    nodes.out <- lapply(seq_along(all.node.ids), function(i){
      list(
        id = all.node.ids[i],
        label = node.labels[i],
        molType = node.types[i],
        x = layout_mat[i,1],
        y = layout_mat[i,2]
      )
    })

    # Build per-group edges JSON
    groups.out <- list()
    for(grp.name in names(corr.mat.ls)){
      df <- corr.mat.ls[[grp.name]]
      edges.out <- lapply(1:nrow(df), function(j){
        list(
          source = df$source[j],
          target = df$target[j],
          corr = round(df$corr[j], 4),
          pval = round(df$pval[j], 4),
          significant = df$significant[j]
        )
      })
      groups.out[[grp.name]] <- list(edges = edges.out)
    }

    # the links shown: what changed, the FDR of the difference, the note above, and microbe-metabolite pairs other studies
    # found too (.cor.link.evidence, as on the Correlation page; the direction compared with the group of largest |r|)
    Rk <- Rm[keep.idx, , drop = FALSE];
    ev <- tryCatch({
      if(!exists(".cor.link.evidence", mode = "function")){
        f <- "../../rscripts/OmicsAnalystR/R/util_correlation_filter";
        source(paste0(f, ".R"));
      }
      clean <- function(v) gsub(paste0("_", type2, "$"), "", gsub(paste0("_", type1, "$"), "", v));
      gv <- igraph::graph_from_data_frame(data.frame(from = src.all[keep.idx], to = tgt.all[keep.idx], stringsAsFactors = FALSE), directed = FALSE,
                                          vertices = data.frame(name = all.node.ids, type = node.types, featureId = clean(all.node.ids), stringsAsFactors = FALSE));
      igraph::E(gv)$correlation <- Rk[cbind(seq_along(keep.idx), max.col(abs(Rk), "first"))];
      .cor.link.evidence(gv, dataSetList);
    }, error = function(e){ print(paste("[diffnet evidence]", conditionMessage(e))); NULL });
    links.out <- lapply(seq_along(keep.idx), function(j){ i <- keep.idx[j];
      list(source = src.all[i], target = tgt.all[i], change = cls[i], pdiff = signif(dt$fdr[sig.idx][i], 3),
           flag = flag.txt[i], support = if(is.null(ev)) "" else ev$edge[j]) });
    ty.s <- node.types[match(src.all[keep.idx], all.node.ids)]; ty.t <- node.types[match(tgt.all[keep.idx], all.node.ids)];
    micmet <- sum((grepl("^mic", ty.s) & grepl("^met_", ty.t)) | (grepl("^met_", ty.s) & grepl("^mic", ty.t)));   # microbe-metabolite links shown

    feats.out <- list(); samples.out <- NULL;
    if(!is.null(pm)){
      # every tested feature, by its change score: the sum of its pairs' statistics against the shuffles (.dn.test)
      fe <- pm$feat;
      cnt <- function(v){ t <- table(v); x <- as.integer(t[fe$id]); x[is.na(x)] <- 0L; x };
      nDiff <- cnt(c(src.all, tgt.all));
      per <- matrix(vapply(seq_along(grpN), function(g) cnt(c(src.all[Sm[, g]], tgt.all[Sm[, g]])), integer(nrow(fe))), ncol = length(grpN));
      qsig <- dt$q[sig.idx];
      top <- vapply(fe$id, function(v){ i <- which(src.all == v | tgt.all == v); if(!length(i)) return(""); i <- i[which.max(qsig[i])];
                                        unname(lab.of[if(src.all[i] == v) tgt.all[i] else src.all[i]]) }, "");
      feats.out <- lapply(order(fe$p, -fe$z), function(i) list(id = fe$id[i], label = unname(lab.of[fe$id[i]]), layer = c(type1, type2)[fe$layer[i]],
                                                             score = round(fe$z[i], 2), p = signif(fe$p[i], 2), fdr = signif(fe$fdr[i], 2),
                                                             nDiff = nDiff[i], byGroup = I(per[i, ]), top = top[[i]]));
      # each shown feature's analysed values (after "Remove effects of") and zero share by group: the link's scatter plot
      for(i in seq_along(nodes.out)){
        v <- all.node.ids[i];
        if(v %in% colnames(pm$X)){ nodes.out[[i]]$v <- I(signif(unname(pm$X[, v]), 4)); nodes.out[[i]]$zero <- I(round(unname(pm$zero[v, ]), 2)) }
      }
      samples.out <- list(id = I(pm$smp), group = I(pm$lab), m = if(isTRUE(pm$cont)) I(signif(pm$m, 4)) else NULL);
    }
    tab <- sort(table(cls), decreasing = TRUE);
    summ <- list(test = if(is.null(pm)) "fisher" else pm$test, shuffle = pm$shuffle, nperm = pm$nperm, person = pm$person, nInd = pm$nInd, lambda = pm$lambda,
                 cont = isTRUE(pm$cont), comp = pm$comp, adjust = I(as.character(pm$adjust)), n = if(is.null(pm)) NULL else as.list(pm$n),
                 nPairs = sum(!is.na(dt$fdr)), nDiff = nS, nShown = length(keep.idx), pThresh = p_thresh, rThresh = corr_thresh,
                 classes = as.list(stats::setNames(as.integer(tab), names(tab))), nFlag = sum(nzchar(flag.txt)),
                 nFlagShown = sum(nzchar(flag.txt[keep.idx])), nFeatSig = if(is.null(pm)) 0 else sum(pm$feat$fdr < 0.05),
                 micmet = micmet, support = if(is.null(ev)) 0 else sum(nzchar(ev$edge)), supportSame = if(is.null(ev)) 0 else sum(ev$same),
                 warn = I(as.character(reductionSet$diffnet.notes)));

    result <- list(
      nodes = nodes.out,
      groups = groups.out,
      type1 = type1,
      type2 = type2,
      links = links.out,
      features = feats.out,
      samples = samples.out,
      summary = summ
    )

    reductionSet$diffList <- corr.mat.ls
    .set.rdt.set(reductionSet);
    library(jsonlite)
    write_json(result, plotjs, pretty = TRUE, auto_unbox = TRUE, digits = I(4))
    .diffnet.log(paste("JSON written to", plotjs, "- SUCCESS"))

    # Also emit one static PNG per condition group (shared layout) for reports.
    # Best-effort: a plotting failure must not fail the JSON pipeline.
    tryCatch({
      imgs <- .RenderDiffNetPNG(all.node.ids, node.labels, node.types, layout_mat, corr.mat.ls);
      .diffnet.log(paste("DiffNet images written:", paste(imgs, collapse=", ")))
    }, error = function(e){ .diffnet.log(paste("DiffNet image render skipped:", e$message)) })

    return(1)

  }, error = function(e){
    .diffnet.log(paste("ERROR in GenerateDiffNet:", e$message))
    .diffnet.log(paste("Traceback:", paste(capture.output(traceback()), collapse="\n")))
    msg.vec <<- paste0("Network generation failed: ", e$message)
    return(0)
  })

  return(res);
}

plot_graph_with_fixed_layout <- function(graph, layout_df, title,node_colors,node_shapes) {
  # Merge layout_df to preserve positions for all nodes
  layout_sub <- merge(data.frame(name = V(graph)$name), layout_df, by = "name", sort = FALSE)
  edge_colors <- ifelse(E(graph)$corr > 0, "red", "blue")  
  # Set 'name' explicitly as vertex labels
  E(graph)$color <- edge_colors  # Scale edge width
  V(graph)$color <- node_colors[V(graph)$type]  # Node fill color
  V(graph)$border.color <- V(graph)$color 
  V(graph)$degree <- degree(graph) 
  E(graph)$width <- E(graph)$weight 
 
  # Plot the graph
  ggraph(graph, layout = "manual", x = layout_sub$x, y = layout_sub$y) +
    # Edges: color and width based on correlation and weight
    geom_edge_link0(aes(edge_color = color, edge_width = width), alpha = 0.8) +
    
    # Nodes: Shape and fill dynamically mapped to 'type'
    geom_node_point(aes(shape = type, fill = type,size=4 ),  color = "black", stroke = 0.5) +
    
    # Node labels
     geom_node_text(aes(label = label), size = 2.5, color = "black", repel = TRUE) +
    
    # Scales for edge and node properties
    scale_edge_color_identity(guide = "none") +  # Use edge colors directly
    scale_edge_width(range = c(0.5, 1.2)) +  # Scale edge width
    scale_shape_manual(values = node_shapes) +  # Shapes by type
    scale_fill_manual(values = node_colors) +   # Fill colors by type
    scale_size_continuous(range = c(2, 6)) +
    ggtitle(title)+
    
    theme_void() +
    theme(plot.title = element_text(hjust = 0.5, size = 13,margin = margin(t = 10, b = 10)),
          legend.position = "none" )
}


## ---------------------------------------------------------------------------
## R-side static PNG rendering of network views (correlation / causal / diffnet)
## These are best-effort: they never break the JSON pipeline. Each renderer is
## wrapped in tryCatch by its caller so a plotting failure only skips the image.
## ---------------------------------------------------------------------------

# Distinct colour per omics type (falls back to a repeating palette).
.omics_palette <- function(types){
  base <- c("#2563EB", "#F97316", "#0D9488", "#7C3AED",
            "#DC2626", "#16A34A", "#CA8A04", "#0EA5E9");
  types <- as.character(types);
  stats::setNames(base[(seq_along(types) - 1) %% length(base) + 1], types);
}

# Render the current correlation / causal network (ppi.comps[[net.nm]]) to PNG.
# Reuses the SAME layout the JSON viewer uses (PerformLayOut) so the image
# matches the browser. Draws arrowheads for PC-directed (causal) edges.
.RenderOmicsNetworkPNG <- function(net.nm, img.base, title = "", dpi = 300){
  require("igraph"); require("Cairo");
  if(!exists("ppi.comps") || is.null(ppi.comps[[net.nm]])) return(invisible(NULL));
  g <- ppi.comps[[net.nm]];
  if(igraph::vcount(g) < 1) return(invisible(NULL));

  # layout: reuse the viewer's coordinates when available
  pos <- tryCatch(PerformLayOut(net.nm, "Default"), error = function(e) NULL);
  if(is.null(pos) || nrow(pos) != igraph::vcount(g)) pos <- igraph::layout_with_fr(g);

  # omics type for colouring (coalesce across possible attribute names)
  ntype <- igraph::V(g)$moltype;
  if(is.null(ntype)) ntype <- igraph::V(g)$type;
  if(is.null(ntype)) ntype <- rep("feature", igraph::vcount(g));
  ntype[is.na(ntype) | ntype %in% c("circle", "square", "")] <- "feature";
  utypes <- unique(ntype);
  pal <- .omics_palette(utypes);
  vcol <- unname(pal[ntype]);

  dg <- igraph::degree(g);
  vsize <- 5 + 10 * (dg / max(dg, 1));
  vlab <- igraph::V(g)$label; if(is.null(vlab)) vlab <- igraph::V(g)$name;
  if(igraph::vcount(g) > 150) vlab <- NA;   # avoid label clutter on big nets

  ecorr <- igraph::E(g)$correlation; if(is.null(ecorr)) ecorr <- igraph::E(g)$corr;
  if(!is.null(ecorr)){
    ecol <- ifelse(ecorr >= 0, "#CC4444", "#4444CC");
    ewid <- 0.6 + 2 * abs(ecorr);
  } else {
    ecol <- "#9AA4AB"; ewid <- 0.8;
  }
  pcdir <- igraph::E(g)$pc_directed;
  is.dir <- !is.null(pcdir) & pcdir %in% c(TRUE, "true", "TRUE", 1);
  amode <- if(any(is.dir)) ifelse(is.dir, 2, 0) else 0;   # 2 = forward arrow

  img.nm <- paste0(img.base, "_dpi", dpi, ".png");
  Cairo::Cairo(file = img.nm, unit = "in", dpi = dpi, width = 9, height = 8,
               type = "png", bg = "white");
  op <- graphics::par(mar = c(0.5, 0.5, if(nzchar(title)) 2.2 else 0.5, 0.5));
  igraph::plot.igraph(g, layout = pos,
      vertex.color = vcol, vertex.frame.color = "grey30", vertex.size = vsize,
      vertex.label = vlab, vertex.label.cex = 0.45, vertex.label.color = "black",
      edge.color = ecol, edge.width = ewid, edge.arrow.size = 0.35,
      edge.arrow.mode = amode,
      main = if(nzchar(title)) title else NULL);
  if(length(utypes) > 1){
    graphics::legend("bottomleft", legend = utypes, col = unname(pal[utypes]),
                     pch = 19, pt.cex = 1.1, cex = 0.6, bty = "n");
  }
  graphics::par(op); grDevices::dev.off();
  print(paste0("[NetImg] wrote ", img.nm));
  return(img.nm);
}

# Render one PNG per condition group for the differential network, all on the
# shared fixed layout so panels are directly comparable. Non-significant edges
# are dashed grey; significant edges are red (positive) / blue (negative).
.RenderDiffNetPNG <- function(all.node.ids, node.labels, node.types, layout_mat,
                              corr.mat.ls, dpi = 300){
  require("igraph"); require("Cairo");
  if(length(all.node.ids) < 1) return(invisible(NULL));
  pal <- .omics_palette(unique(node.types));
  vcol <- unname(pal[node.types]);
  vlab <- if(length(all.node.ids) > 150) NA else node.labels;
  verts <- data.frame(name = all.node.ids, stringsAsFactors = FALSE);
  out <- c();
  for(grp.name in names(corr.mat.ls)){
    df <- corr.mat.ls[[grp.name]];
    gg <- igraph::graph_from_data_frame(
            d = data.frame(from = df$source, to = df$target, stringsAsFactors = FALSE),
            directed = FALSE, vertices = verts);
    sig <- as.logical(df$significant); sig[is.na(sig)] <- FALSE;
    ecol <- ifelse(!sig, "#999999", ifelse(df$corr >= 0, "#CC4444", "#4444CC"));
    elty <- ifelse(sig, 1, 2);
    ewid <- ifelse(sig, 0.6 + 2 * abs(df$corr), 0.8);
    dg <- igraph::degree(gg); vsize <- 5 + 10 * (dg / max(dg, 1));
    safe.grp <- gsub("[^A-Za-z0-9_.-]", "_", grp.name);
    img.nm <- paste0("diffnet_", safe.grp, "_dpi", dpi, ".png");
    Cairo::Cairo(file = img.nm, unit = "in", dpi = dpi, width = 8, height = 8,
                 type = "png", bg = "white");
    op <- graphics::par(mar = c(0.5, 0.5, 2.2, 0.5));
    igraph::plot.igraph(gg, layout = layout_mat,
        vertex.color = vcol, vertex.frame.color = "grey30", vertex.size = vsize,
        vertex.label = vlab, vertex.label.cex = 0.45, vertex.label.color = "black",
        edge.color = ecol, edge.lty = elty, edge.width = ewid,
        main = as.character(grp.name));
    if(length(unique(node.types)) > 1){
      graphics::legend("bottomleft", legend = unique(node.types),
                       col = unname(pal[unique(node.types)]), pch = 19,
                       pt.cex = 1.1, cex = 0.6, bty = "n");
    }
    graphics::par(op); grDevices::dev.off();
    out <- c(out, img.nm);
    print(paste0("[NetImg] wrote ", img.nm));
  }
  return(out);
}


GetChordSymbols1 <- function() {
  rdtSet <- .get.rdt.set()
  symbols <- rdtSet$chordGram[,"Var1"]
   return(symbols)
}

GetChordSymbols2 <- function() {
  rdtSet <- .get.rdt.set()
  symbols <- rdtSet$chordGram[,"Var2"]
   return(symbols)
}

GetChordColNames <- function() {
  rdtSet <- .get.rdt.set()
   if (is.null(rdtSet$chordGram)) {
    stop("correlation result table not found.")
  }
 
 chord_colnames <- setdiff(colnames(rdtSet$chordGram),c("Var1","Var2")) # Exclude the symbol column
  
  return(chord_colnames)
}

 
GetChordFileName <- function() {
  rdtSet <- .get.rdt.set()
  
  if (is.null(rdtSet$chordGram)) {
    stop("correlation result table not found.")
  }

  return("chord_diagram.csv")
}

GetChordMat <- function() {
  rdtSet <- .get.rdt.set()

   if (is.null(rdtSet$chordGram)) {
    stop("correlation result table not found.")
  }

  chord_matrix <- as.matrix(subset(rdtSet$chordGram, select = -c(Var1,Var2))) # Removing the symbol column

  # Safe-Handshake: Arrow save with verification
  tryCatch({
    arrow_save(chord_matrix, "chord_mat.arrow");
  }, error = function(e) { warning(paste("Arrow save failed:", e$message)); })

  return(chord_matrix)
}

GetchordIds <- function() {
  rdtSet <- .get.rdt.set()
  
  if (is.null(rdtSet$chordGram)) {
    stop("correlation result table not found.")
  }
  ids <- rownames(rdtSet$chordGram)
  
  return(ids)
}

GetCorrNetSymbols1 <- function() {
  rdtSet <- .get.rdt.set()
  symbols <- rdtSet$corNet[,"source"]
  return(symbols)
}

GetCorrNetSymbols2 <- function() {
  rdtSet <- .get.rdt.set() 

  symbols <- rdtSet$corNet[,"target"]
  return(symbols)
}

GetCorrNetLabel1 <- function() {
  rdtSet <- .get.rdt.set() 
  symbols <- rdtSet$corNet[,"label1"]
  return(symbols)
}

GetCorrNetLabel2 <- function() {
  rdtSet <- .get.rdt.set()
  symbols <- rdtSet$corNet[,"label2"]
  return(symbols)
}


GetCorrNetDts1 <- function() {
  rdtSet <- .get.rdt.set() 
  symbols <- rdtSet$corNet[,"dt1"]
  return(symbols)
}

GetCorrNetDts2 <- function() {
  rdtSet <- .get.rdt.set()
  symbols <- rdtSet$corNet[,"dt2"]
  return(symbols)
}

GetCorrNetColNames <- function() {
  rdtSet <- .get.rdt.set()
  if (is.null(rdtSet$corNet)) {
    stop("correlation result table not found.")
  }
  
  corNet_colnames <- setdiff(colnames(rdtSet$corNet),c("source","target","label1","label2","dt1","dt2")) # Exclude the symbol column
  
  return(corNet_colnames)
}


GetCorrNetFileName <- function() {
  rdtSet <- .get.rdt.set()
  
  if (is.null(rdtSet$corNet)) {
    stop("correlation result table not found.")
  }
  
  return("corNet.csv")
}

GetCorrNetMat <- function() {
  rdtSet <- .get.rdt.set()

  if (is.null(rdtSet$corNet)) {
    stop("correlation result table not found.")
  }

  corNet_matrix <- as.matrix(subset(rdtSet$corNet, select = -c(source,target,label1,label2,dt1,dt2))) # Removing the symbol column

  # Safe-Handshake: Arrow save with verification
  tryCatch({
    arrow_save(corNet_matrix, "corrnet_mat.arrow");
  }, error = function(e) { warning(paste("Arrow save failed:", e$message)); })

  return(corNet_matrix)
}

GetCorrNetIds <- function() {
  rdtSet <- .get.rdt.set()
  
  if (is.null(rdtSet$corNet)) {
    stop("correlation result table not found.")
  }
  ids <- rownames(rdtSet$corNet)
  
  return(ids)
}

 
plotFeatCorr <- function(reductionSet=NA,imgName,feat1="PC.O.18.2.0.16.0.0",feat2="DNMT3A",selMeta,group,dpi=72,format="png"){
  
  reductionSet <- .get.rdt.set();
  
  imgName <- paste(imgName, "dpi", dpi, ".", format, sep = "")
  library(ggplot2)
  sel.inx <- mdata.all==1; 
  sel.nms <- names(mdata.all)[sel.inx];
  dataSetList <- lapply(sel.nms, readDataset);
  id1 = paste0(dataSetList[[1]]$enrich_ids[feat1],"_",dataSetList[[1]]$type)
  id2 = paste0(dataSetList[[2]]$enrich_ids[feat2],"_",dataSetList[[2]]$type)
  selDatsCorr <- reductionSet$selDatsCorr[sel.nms]
  data<-data.frame(x= t(selDatsCorr[[1]])[,id1] ,y=t(selDatsCorr[[2]])[,id2])
  if(group!="NA"){
  meta.info = reductionSet[["dataSet"]][["meta.info"]]
  selSamps = rownames(meta.info[meta.info[[selMeta]]==group,])
   data <- data[rownames(data) %in%selSamps, ]
  }
 
  
    
    p<-ggplot(data, aes(x = x, y = y)) +
      geom_point(size = 3) + # Dots represent the samples
      geom_smooth(method = "lm", se = FALSE) +             
      labs(title = "",
           x = feat1,
           y = feat2 ) +
      theme_minimal()+
      theme(panel.border = element_rect(color = "black", fill = NA, size = 0.5), # Add panel border
            plot.margin = margin(10, 10, 10, 10),
            axis.title = element_text(size = 11, color = "black"),
            axis.text = element_text(size = 10, color = "black")) 
    
  w <- 7.5
  h<-6
  Cairo::Cairo(file = imgName, unit = "in", dpi = dpi, width = w, height = h, type = format, bg = "white")
  print(p)
  dev.off()
  
}



GetDiffNetSymbols1 <- function(group) {
   rdtSet <- .get.rdt.set()
  diffnet <- rdtSet$diffList[[group]]
  return(diffnet$source)
}

GetDiffNetSymbols2 <- function(group) {
  rdtSet <- .get.rdt.set() 
  diffnet <- rdtSet$diffList[[group]]
  return(diffnet$target)
}



GetDiffNetLabel1 <- function(group) {
   rdtSet <- .get.rdt.set()
  diffnet <- rdtSet$diffList[[group]]
  return(diffnet$label1)
}

GetDiffNetLabel2 <- function(group) {
  rdtSet <- .get.rdt.set() 
  diffnet <- rdtSet$diffList[[group]]
  return(diffnet$label2)
}



GetDiffNetColNames <- function(group) {
  rdtSet <- .get.rdt.set() 
  if (is.null(rdtSet$diffList[[group]])) {
    stop("correlation result table not found.")
  }
  diffNet_colnames <- c("corr" , "pval")# Exclude the symbol column
  return(diffNet_colnames)
}


GetDiffNetFileName <- function(group) {
  rdtSet <- .get.rdt.set() 
  if (is.null(rdtSet$diffList[[group]])) {
    stop("correlation result table not found.")
  }
  write.csv(rdtSet$diffList[[group]][,c("source", "target","corr" , "pval")],"diffNet.csv",rownames=F)
  return("diffNet.csv")
}

GetDiffNetMat <- function(group) {
  rdtSet <- .get.rdt.set()
  diffNet <- rdtSet$diffList[[group]]
  if (is.null(diffNet)) {
    stop("correlation result table not found.")
  }
  diffNet_matrix <- as.matrix(diffNet[,c("corr" , "pval")])

  # Safe-Handshake: Arrow save with verification
  tryCatch({
    arrow_save(diffNet_matrix, paste0("diffnet_mat_", group, ".arrow"));
  }, error = function(e) { warning(paste("Arrow save failed:", e$message)); })

  return(diffNet_matrix)
}

GetDiffNetIds <- function(group) {
  rdtSet <- .get.rdt.set()
  diffNet <- rdtSet$diffList[[group]]
  if (is.null(diffNet)) {
    stop("correlation result table not found.")
  }
  ids <- 1:nrow(diffNet)
  
  return(ids)
}

# the correlation page's note on the microbe-metabolite links other studies found too (.cor.link.evidence)
GetCorrSupportMsg <- function(){ r <- .get.rdt.set(); m <- c(r$corrNote, r$corrSupportMsg); paste(m[nzchar(m)], collapse = "<br/>") }
