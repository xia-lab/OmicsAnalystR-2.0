##################################################
## R scripts for OmicsAnalyst
## Description: Data IO functions
## Author: Jeff Xia, jeff.xia@mcgill.ca
###################################################

.get.rdt.set <- function(){
  # return(result.set);
  if(.on.public.web){
    return(qs::qread("rdt.set.qs"));
  }else{
    return(qs::qread("rdt.set.qs"));
  }
}

.set.rdt.set <- function(my.set){
  if(.on.public.web){ 
  qs::qsave(my.set, file="rdt.set.qs");
}else{
  qs::qsave(my.set, file="rdt.set.qs");
}
  return(1);
}

.init.sqlite.path <- function(){ 
if(.oa.standalone() && nzchar(getOption("OmicsAnalystR.data.dir", Sys.getenv("OMICSANALYSTR_DATA", "")))){
    sqlite.path <<- paste0(.oa.data.dir(), "/sqlite/");  # an installed package with its data folder set
  } else if(file.exists("/data/sqlite/")){
    sqlite.path <<- "/data/sqlite/";  #vip server
  } else if(file.exists("/home/glassfish/sqlite/")){
    sqlite.path <<- "/home/glassfish/sqlite/";  #public server
  }else if(file.exists("/Users/xialab/Dropbox/sqlite/")){
    sqlite.path <<- "/Users/xialab/Dropbox/sqlite/";  #xia local
  }else if(file.exists("/Users/jeffxia/Dropbox/sqlite/")){
    sqlite.path <<- "/Users/jeffxia/Dropbox/sqlite/";  #xia local 2
  }else if(file.exists("/home/zgy/sqlite")){
    sqlite.path <<- "/home/zgy/sqlite/";  #zzggyy local
  }else if(file.exists("/media/zzggyy/disk/")){
    sqlite.path <<- "/media/zzggyy/disk/sqlite/";  #zzggyy local
  } else if(file.exists("/Users/lzy/sqlite")){
    sqlite.path <<- "/Users/lzy/sqlite/";  #ly local
  }else if(file.exists("/Users/jessicaewald/sqlite/sqlite/") || !.oa.standalone()){
    sqlite.path <<- "/Users/jessicaewald/sqlite/sqlite/"; #jess local
  }else{
    sqlite.path <<- paste0(.oa.data.dir(), "/sqlite/");  # installed package: downloaded on first use (see .oa.data.dir below)
  }
}

#'Initialize resources for analysis
#'@description call this function before performing any analysis
#'@param onWeb whether the script is running in local or on web
#'@author Guangyan Zhou \email{guangyan.zhou@mail.mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
#'
Init.Data <- function(){ 
  
  if(!exists(".on.public.web")){
    .on.public.web <<- FALSE;
  }
  # to control parallel computing for some packages
  load_ggplot();
  Sys.setenv("OMP_NUM_THREADS" = 2); 
  Sys.setenv("OPENBLAS_NUM_THREADS" = 2);

  reductionSet <- list()
  reductionSet$taxlvl <- "Feature"
  reductionSet$clustVec <- "NA";
  partialToBeSaved <<- c("Rload.RData", "Rhistory.R")
  integOpts <<- c("mcia")
  dataSets <<- list();
  dataSet <- list(annotated=FALSE);
  dataSet$misc <- list();
  dataSet$de.method <- "NA";
  dataSet$idType <- "NA";
  
  anal.type <<- "multiomics";
  dataSet <<- dataSet;
  mdata.all <<- list(); 
  mmeta.all <<- list(); 
  msg.vec <<- vector(mode="character");
  current.msg <<- "";
  lib.path <<- .oa.init.lib.path();  # "../../data/" in the web app; see .oa.init.lib.path
  data.org <<- NULL;
  module.count <<- 0;
  
 .init.sqlite.path();
  paramSet <- list(objName="paramSet", jsonNms=list());
  cmdSet <- list(objName="cmdSet");
  msgSet <- list(objName="msgSet");
  infoSet <- list();
  infoSet$objName <- "infoSet";
  infoSet$paramSet <- paramSet;
  infoSet$cmdSet <- cmdSet;
  infoSet$msgSet <- msgSet;
  globalConfig <- list();
  globalConfig$anal.mode <- "default";
  globalConfig <<- globalConfig;
  saveSet(infoSet, "infoSet");

  .set.rdt.set(reductionSet);
}

# this should be fixed across data sets
SetOrganism <- function(org){
  data.org <<- org;
}

#'Sanity check individual dataset for meta-analysis 
#'@param fileName The filename of dataset in qs format
#'@author Guangyan Zhou \email{guangyan.zhou@mail.mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
#'
SanityCheckData <- function(dataName){
  dataSet <- readDataset(dataName);
  # general sanity check then omics specific

  # use first column by default
  cls <- dataSet$meta[,1]
  
  # check class info
  cls.lbl <- as.factor(as.character(cls));

  min.grp.size <- min(table(cls.lbl));
  cls.num <- length(levels(cls.lbl));
  
  msg <- paste(cls.num, "groups were defined in samples based on the first metadata column.");
  dataSet$cls.num <- cls.num;
  dataSet$min.grp.size <- min.grp.size;
  
  # check numerical matrix  
  int.mat <- dataSet$data.proc;
  rowNms <- rownames(int.mat);
  colNms <- colnames(int.mat);
  naNms <- sum(is.na(int.mat));
  
  num.mat <- apply(int.mat, 2, as.numeric);
  if(sum(is.na(num.mat)) > naNms){
    # try to remove "," in thousand seperator if it is the cause
    num.mat <- apply(int.mat,2,function(x) as.numeric(gsub(",", "", x)));
    if(sum(is.na(num.mat)) > naNms){
      msg<-c(msg,"<font color=\"red\">Non-numeric values were found and replaced by NA.</font>");
    }else{
      msg<-c(msg,"All data values are numeric.");
    }
  }else{
    msg<-c(msg,"All data values are numeric.");
  }
 
  int.mat <- num.mat;
  rownames(int.mat) <- rowNms;
  colnames(int.mat)<- colNms;

  # check for feats with all constant (var =0)
  # OPTIMIZED: Use matrixStats::rowVars() for 60-100x speedup
  if(!is.matrix(int.mat)) int.mat <- as.matrix(int.mat)
  if(requireNamespace("matrixStats", quietly = TRUE)){
    varCol <- matrixStats::rowVars(int.mat, na.rm=T);
  } else {
    varCol <- apply(int.mat, 1, var, na.rm=T);
  }
  constCol <- (varCol == 0 | is.na(varCol));
  constNum <- sum(constCol, na.rm=T);
  
  if(constNum > 0){
    msg<-c(msg, paste("<font color=\"red\">", constNum, "features with a constant or single value across samples were found and deleted.</font>"));
    int.mat <- int.mat[!constCol, , drop=FALSE];
  }
 
  # check zero, NA values
  totalCount <- nrow(int.mat)*ncol(int.mat);
  naCount <- sum(is.na(int.mat));
  naPercent <- round(100*naCount/totalCount,1)
  
  msg <- c(msg, paste("A total of ", naCount, " (", naPercent, "%) missing values were detected.", sep=""));
  
  # obtain original half of minimal positive value (threshold)
  minConc <- min(int.mat[int.mat>0], na.rm=T)/2;

  # remove smpls/exp with over half missing value
  # OPTIMIZED: Use colSums instead of apply for 60-100x speedup
  smpl.num <- ncol(int.mat);
  good.inx<-colSums(is.na(int.mat))/nrow(int.mat)<0.6;
  if(sum(!good.inx)>0){
    msg <- c(msg, paste(sum(!good.inx), "Low quality samples (>60% missing) removed."));
    int.mat <- int.mat[,good.inx, drop=FALSE];
    # meta rows follow the metadata file's order, not the data columns: match by name
    meta.info <- dataSet$meta;
    meta.info <- meta.info[rownames(meta.info) %in% colnames(int.mat), , drop=F];
    dataSet$meta <- meta.info;
    if(ncol(int.mat)/smpl.num < 0.5){
      AddErrMsg("Too many missing values - low quality data rejected!");
      return(0);
    }
  }

  # remove ffeatures/variables with over half missing value
  # OPTIMIZED: Use rowSums instead of apply for 60-100x speedup
  gd.inx <- rowSums(is.na(int.mat))/ncol(int.mat)<0.75;
  gene.num <- nrow(int.mat);
  if(sum(!gd.inx) > 0){
    int.mat <- int.mat[gd.inx,];
    msg <- c(msg, paste(sum(!gd.inx), "low quality genes (>75% missing) removed"));
    if(nrow(int.mat)/gene.num < 0.25){
      AddErrMsg("Too many missing values - low quality data rejected.");
      return(0);
    }
  }
  
  current.msg <<- msg;
  dataSet$minConc <- minConc;
  rownames(dataSet$data.proc) <- gsub("[[:cntrl:]]|[^[:ascii:]]", "_", rownames(dataSet$data.proc), perl = TRUE)
  dataSet$data.proc <- int.mat;
  dataSet$cls <- cls.lbl
  RegisterData(dataSet);
  return(1);
}


# When multiple genelists/datasets/results, record their name and save the data as .RDS file
# a) Current dataSet object
# Note, the memory will only contain one dataSet object. By default, the last one will be the current dataSet object;
# Users can switch this (from the interface) to specify which data is load into memory (dataSet object)
# b) Include for certain analysis
# For chord and heatmap analysis, users can do multiple selection (include)
# All datasets are selected by default (1 for selected, 0 for unselected)
# note, dataSet need to have "name" property
# for now only most current will be selected
# note, dataSet need to have "name" property
RegisterData <- function(dataSet, output=1){
  dataName <- dataSet$name;

  mdata.all[[dataName]] <<- 1;

  # saved to the working directory both on the web server and locally (installed package):
  # later steps read each layer back from this file and its <name>_data/ folder
  qs::qsave(dataSet, file=dataName);
  return(output);
} 


# only for switching single expression data results
SetCurrentData <- function(dataName){
  #if(dataSet$name != dataName){
    dataSet <- readDataset(dataName);
  #}
  return(1);
}

# remove data object, the current dataSet will be the last one by default 
RemoveData <- function(dataName){
  if(!is.null(mdata.all[[dataName]])){
    mdata.all[[dataName]] <<- NULL;
  }
}

# users can select one or more data for analysis
# note, we use 1 to indicate this is selected
# and by default is all selected. 
SelectData <- function(){
  if(!exists('nm.vec')){
    current.msg <<-"No dataset is selected for analysis!";
    return(0);
  }
  
  all.nms <- names(mdata.all);
  for(nm in all.nms){
    if(nm %in% nm.vec){
      mdata.all[[nm]] <<- 1;
    }else{
      mdata.all[[nm]] <<- 0;
    }
  }
 
 mdata.all <<- mdata.all
  rm('nm.vec', envir = .GlobalEnv);
  return(1);
}

GetAllDataNames <- function(){
  names(mdata.all);
}

# given a gene id, plot its expression profile against one metadata variable. Ported from
# ExpressAnalyst (UpdateMultifacPlot): categorical -> violin (or box) with jittered samples and the
# group mean (yellow diamond); continuous -> scatter plot with a linear fit and its 95% band.
# dataName: the omics dataset to read (default: the global dataSet); width/height in px at 72 dpi;
# label: plot title (default: the id); plotType: "violin" or "box".
PlotSelectedGene<-function(filenm, gene.id, meta, selected_meta, dataName="", width=320, height=380, label="",
                           plotType="violin", dpi=72){
  load_cairo();
  load_ggplot();
  require(see);
  selected_meta <- strsplit(selected_meta, "; ")[[1]];
  if(dataName != ""){
    if(!(dataName %in% names(mdata.all))) stop("Unknown dataset: ", dataName);   # only this session's datasets
    dataSet <- readDataset(dataName);
  }
  # samples are columns of data.proc; align the metadata to them
  meta.all <- dataSet$meta[match(colnames(dataSet$data.proc), rownames(dataSet$meta)), , drop=FALSE];
  # the cluster explorer's "Cluster" track (util_layered.R GenerateClusterLayeredJson): the clustering result's labels,
  # numbered as there; they follow the first layer's samples (.ce.input)
  if(identical(meta, "Cluster") && !("Cluster" %in% colnames(meta.all)) && !is.null(.get.rdt.set()$clustVec)){
    cv <- .get.rdt.set()$clustVec;
    smp <- colnames(.int.data(readDataset(names(mdata.all)[mdata.all == 1][1])));
    meta.all$Cluster <- ifelse(is.na(cv), NA, paste("Cluster", as.integer(factor(cv))))[match(colnames(dataSet$data.proc), smp)];
  }
  keep <- !is.na(meta.all[, meta]) & as.character(meta.all[, meta]) != "NA";
  if(selected_meta[1] != "null") keep <- keep & meta.all[, meta] %in% selected_meta;
  vals <- as.numeric(dataSet$data.proc[gene.id, keep]);
  cls <- meta.all[keep, meta];
  main <- if(label != "") label else gene.id;

  meta.type <- tryCatch(.get.rdt.set()$dataSet$meta.types[[meta]], error=function(e) NULL);
  num <- suppressWarnings(as.numeric(as.character(cls)));
  is.cont <- if(!is.null(meta.type)) meta.type == "cont" else (!anyNA(num) && length(unique(num)) > 6);

  dpi <- as.numeric(dpi);
  Cairo(file = filenm, width=width*dpi/72, height=height*dpi/72, type="png", dpi=dpi, bg="white");
  if(is.cont){
    df <- data.frame(value = vals, name = num);
    p <- ggplot2::ggplot(df, aes(x=name, y=value)) +
      geom_point(size=2) + geom_smooth(method=lm, se=TRUE, formula = y ~ x) + theme_bw() +
      xlab(meta) + ylab("Expression");
  }else{
    df <- data.frame(value = vals, name = droplevels(factor(cls)));
    p <- ggplot2::ggplot(df, aes(x = name, y = value, fill = name));
    if(plotType == "box"){
      p <- p + geom_boxplot(outlier.shape = NA, alpha = 0.6, aes(color = name), show.legend = FALSE);
    }else{
      p <- p + geom_violin(trim = FALSE, aes(color = name), show.legend = FALSE);
    }
    p <- p + geom_jitter(height = 0, width = 0.05, show.legend = FALSE) + theme_bw() +
      theme(legend.position = "none") + xlab(meta) + ylab("Expression") +
      stat_summary(fun=mean, colour="yellow", geom="point", shape=18, size=3, show.legend = FALSE) +
      scale_fill_okabeito() + scale_color_okabeito() +
      theme(axis.text.x = element_text(angle = if(nlevels(df$name) > 4) 90 else 0, hjust = if(nlevels(df$name) > 4) 1 else 0.5));
  }
  p <- p + ggtitle(main) +
    theme(plot.title = element_text(size = 11, hjust=0.5, face = "bold"), panel.grid.minor = element_blank(),
          panel.grid.major = element_blank(), plot.margin = margin(t=0.15, r=0.25, b=0.15, l=0.25, "cm"),
          axis.text = element_text(size=10));
  invisible(print(p));
  invisible(dev.off());
}

UpdateSampleBasedOnLoading<-function(filenm, gene.id, omicstype){
  if(omicstype != "NA"){
  sel.nms <- names(mdata.all)[mdata.all==1];
    for(i in 1:length(sel.nms)){
      dat = readDataset(sel.nms[i])
      if(dat$type == omicstype){
        dataSet <- dat;
      }
    }
  }else{
    dataSet <- .get.rdt.set();
  }
  
  inx <- which(dataSet$enrich_ids == gene.id)
  id <- unname(dataSet$enrich_ids[inx])
  vec = as.vector(dataSet$data.proc[rownames(dataSet$data.proc) == gene.id,])
  colors<- ComputeColorGradient(as.numeric(vec), "black", F, F);
  sink(filenm);
  cat(toJSON(colors));
  sink();
}

DoDimensionReductionIntegrative <- function(reductionOpt, diabloMeta, diabloPar, ncomps = 5){
    msg.vec <<- character(0);   # this run's messages only: a failure's reason first (OmicsBean's growl)

    if(!exists("reduce.dimension")){ # public web on same user dir
        source("../../rscripts/OmicsAnalystR/R/util_dimreduction.R");    
    }
    dr.res <- reduce.dimension(reductionOpt, diabloMeta, diabloPar, ncomps);
    return(dr.res)
}

# the correlation network's next run (.dr.corrnet; the Integration Explorer's method card, checked by DimRedBean): features
# per layer, chosen by the significant features test ("sig") or variance ("var"), "pearson" or "spearman", the groups removed
# ("groups") or not ("none"), |r| at least inside a layer (rw) and between layers (rb), links per feature of each kind, "both"
# kinds or "between" layers only
SetCorrNetPars <- function(n = 50, sel = "sig", cor = "pearson", adj = "groups", rw = 0.7, rb = 0.4, k = 2, kind = "between"){
  if(!file.exists("rdt.set.qs")) return(0);
  rdt <- .get.rdt.set();
  rdt$corrnet.pars <- list(n = as.integer(n), sel = sel, cor = cor, adj = adj, rw = as.numeric(rw), rb = as.numeric(rb), k = as.integer(k), kind = kind);
  .set.rdt.set(rdt);
  1;
}

# the knowledge network's next run (.dr.knet; the explorer's method card, checked by DimRedBean): features per layer, chosen
# by the significant features test ("sig") or variance ("var")
SetKnetPars <- function(n = "all", sel = "sig"){
  if(!file.exists("rdt.set.qs")) return(0);
  rdt <- .get.rdt.set();
  rdt$knet.pars <- if(identical(n, "all")) list(n = "all", sel = "sig") else list(n = as.integer(n), sel = sel);
  .set.rdt.set(rdt);
  1;
}

# WGCNA's next run (.dr.wgcna): "" a network per layer, else that layer's type, the other layers its traits
SetWgcnaMain <- function(main = ""){
  if(!file.exists("rdt.set.qs")) return(0);
  rdt <- .get.rdt.set(); rdt$wgcna.main <- main;
  .set.rdt.set(rdt);
}

# WGCNA's other settings (.dr.wgcna; the explorer's method card, checked by DimRedBean): each network's most variable
# features, "pearson" or "bicor" (biweight midcorrelation), "unsigned" or "signed hybrid" (only positive correlations join
# features, as the WGCNA FAQ advises), the smallest module
SetWgcnaPars <- function(n = 2000, cor = "pearson", type = "unsigned", min = 20){
  if(!file.exists("rdt.set.qs")) return(0);
  rdt <- .get.rdt.set();
  rdt$wgcna.pars <- list(n = as.integer(n), cor = cor, type = type, min = as.integer(min));
  .set.rdt.set(rdt);
  1;
}


PerformClustering <- function(init, nclust, type){
  dataSet <- .get.rdt.set();
  if(nrow(dataSet$pos.xyz)<21){
    return(1);
  }
  nclust = as.numeric(nclust)
  library(cluster)
    pos.xyz = dataSet$pos.xyz
  if(type == "density"){
    library(ADPclust)
    if(init == "true"){
      ans = ADPclust::adpclust(pos.xyz);
    }else{
      nclust = as.numeric(nclust);
      ans = ADPclust::adpclust(pos.xyz, nclust=nclust);
    }
    cluster = ans$clusters;
    dataSet$clusterObject = ans;
  }else if (type == "kmeans"){
    ans = kmeans(pos.xyz, nclust);
    cluster = ans$cluster;
  }else{
    distMat = dist(pos.xyz);
    hc = hclust(distMat, "complete");
    cluster <- cutree(hc, k = nclust);
  }
    dataSet$newmeta$cluster=cluster;
    loading.pos.xyz = dataSet$loading.pos.xyz;
    nclust = as.numeric(nclust);
    ans = ADPclust::adpclust(pos.xyz, nclust=nclust);
    cluster = ans$clusters;
    dataSet$loadingCluster=cluster;
  
  .set.rdt.set(dataSet);
  return(1)
}

doScatterJson <- function(filenm){
    if(!exists("my.json.scatter")){ # public web on same user dir
        source("../../rscripts/OmicsAnalystR/R/util_scatter_json.R");    
    }
    return(my.json.scatter(filenm));
}

PlotDataProfile<-function(dataName,type, boxplotName, pcaName){
  if(type=="normalize"){
    dataSet <- readDataset(dataName);
    qc.boxplot2(as.matrix(dataSet$data.proc), boxplotName);
    qc.pcaplot2(as.matrix(dataSet$data.proc), pcaName);
  }else{
    data.raw <- qs::qread(dataSet$data.raw.path);
    qc.boxplot2(as.matrix(data.raw), boxplotName);
    qc.pcaplot2(as.matrix(data.raw), pcaName);
  }
}


qc.boxplot2 <- function(dat, imgNm){
  require('lattice');
  load_cairo();
  imgNm = paste(imgNm, "dpi", "72", ".png", sep="");
  subgene=10000;
  if (nrow(dat)>subgene) {
    set.seed(28051968);
    sg  = sample(nrow(dat), subgene)
    Mss = dat[sg,,drop=FALSE]
  } else {
    Mss = dat
  }
  
  subsmpl=100;
  if (ncol(Mss)>subsmpl) {
    set.seed(28051968);
    ss  = sample(ncol(Mss), subsmpl)
    Mss = Mss[,ss,drop=FALSE]
  } else {
    Mss = Mss
  }
  
  sample_id = rep(seq_len(ncol(Mss)), each = nrow(Mss));
  values  = as.numeric(Mss)
  formula = sample_id ~ values
  
  box = bwplot(formula, groups = sample_id, layout = c(1,1), as.table = TRUE,
               strip = function(..., bg) strip.default(..., bg ="#cce6ff"),
               horizontal = TRUE,
               pch = "|",  col = "black", do.out = FALSE, box.ratio = 2,
               xlab = "", ylab = "Samples",
               fill = "#1c61b6AA",
               panel = panel.superpose,
               scales = list(x=list(relation="free"), y=list(axs="i")),
               ylim = c(ncol(Mss)+0.7,0.3),
               prepanel = function(x, y) {
                 list(xlim = quantile(x, probs = c(0.01, 0.95), na.rm=TRUE))
               },
               panel.groups = function(x, y, ...) {
                 panel.bwplot(x, y, ...)
               })
  
  Cairo(file=imgNm, width=460, height=420, type="png", bg="white");
  print(box);
  dev.off();
}

qc.pcaplot2 <- function(x, imgNm){
  imgNm = paste(imgNm, "dpi", "72", ".png", sep="");
  require('lattice');
  pca <- prcomp(t(na.omit(x)));
  names <- colnames(x);
  pca.res <- as.data.frame(pca$x);
  
  xlim <- GetExtendRange(pca.res$PC1);
  ylim <- GetExtendRange(pca.res$PC2);
  pcafig = xyplot(PC2~PC1, data=pca.res, pch=19, cex=1,aspect = "iso", xlim = xlim, ylim=ylim,
                  panel=function(x, y, ...) {
                    panel.xyplot(x, y, ...);
                    ltext(x=x, y=y, labels=names, pos=1, offset=1, cex=0.8, col="magenta")
                  })
  
  Cairo(file=imgNm, width=480, height=480, type="png", bg="white");
  print(pcafig);
  dev.off();
}

ScalingData <-function (dataName,opt){
  #if(dataSet$name != dataName){
    dataSet <- readDataset(dataName);
  #}
  return(ScalingDataOmics(dataSet, opt))
}

ScalingDataOmics <-function (dataSet, norm.opt){
  return(1) 
}

###
### Data utilities
###

ReadDataForMetaInfo<-function(dataName){
  dataSet <- readDataset(dataName)
  return(colnames(dataSet$meta));
}

GetFeatureNum <-function(dataName){
  #if(dataSet$name != dataName){
    dataSet <- readDataset(dataName);
  #}
  return(nrow(dataSet$data.proc));
}


GetCurrentJson <-function(type){
  infoSet <- readSet(infoSet, "infoSet");
  paramSet <- infoSet$paramSet;
  return(paramSet$jsonNms[[type]]);
}

.set.dataSet <- function(dataSetObj=NA){
  RegisterData(dataSetObj);
  return (1);
}

GetCurrentDatasets <-function(type){
  sel.nms <- names(mdata.all)[mdata.all==1];
  return(sel.nms);
}

SetGroupContrast <- function(dataName, grps, meta="NA"){
    dataSet <- readDataset(dataName);

    if(meta == "NA"){
        meta <- 1;
    }

  if(length(levels(dataSet$meta[,meta]))>2){ 
    cls <- dataSet$meta[,meta]
    print("Updating group contrasts .....");
    grp.nms <- strsplit(grps, " vs. ")[[1]];
    sel.inx <- as.character(cls) %in% grp.nms;
    
    # regenerate factor to drop levels, force the levels order
    group <- factor(cls[sel.inx], levels=grp.nms);  
    data <- dataSet$data.proc[, sel.inx];
    dataSet$cls <- group;
    dataSet$data <- data;
    RegisterData(dataSet);  
  }

}


# here should first try to load the original data
# the data in the memory could be changed
GetGroupNames <- function(dataName, meta="NA"){
    #if(dataSet$name != dataName){
    #    dataSet <- readDataset(dataName);
    #}
    rdtSet <- .get.rdt.set();
    if(meta == "NA"){
        return(levels(factor(rdtSet$dataSet$meta.info[,1])));
    }else{
        return(levels(factor(rdtSet$dataSet$meta.info[,meta])));
    }

}

ReadMetaData <- function(metafilename){
  metadata <- .readDataTable(metafilename);
    metadata[is.na(metadata)] = "NA"
    if(class(metadata) == "try-error"){
      AddErrMsg("Failed to read in the metadata file! Please make sure that the metadata file is in the right format and does not have empty cells or contains NA.");
      return(0);
    }

    # need to add metadata sanity check
    # are sample names identical to data$orig
    # order samples in same way as in abundance table
    smpl.nms <- metadata[,1];
    smpl.var <- colnames(metadata)[-1];  
    sel.nms <- names(mdata.all)

   for(i in 1:length(sel.nms)){
    dataSet <- readDataset(sel.nms[i]);
    data.smpl.nms <- colnames(dataSet$data.proc)
    nm.hits <- data.smpl.nms %in% smpl.nms;
    if(!all(nm.hits)){
      AddErrMsg("Some sample names in your data are not in the metadata file!");
      mis.nms <- data.smpl.nms[!nm.hits];
      AddErrMsg(paste(mis.nms, collapse="; "));
      return(0);
    }

    # now remove extra meta if present, and order them
    # in the order of the data's samples, so each sample keeps its own group
    metadata1 <- metadata[match(data.smpl.nms, smpl.nms),];
    metadata1 <- metadata1[,-1];

    if(!is.data.frame(metadata1)){
      metadata1 <- data.frame(metadata1, stringsAsFactors=T);
      metadata1[[1]] <- factor(metadata1[[1]], levels = .ctrl.first(levels(metadata1[[1]])));
      colnames(metadata1) <- colnames(metadata)[2]
    }else{
      metadata1[] <- lapply(metadata1, function(x){ x <- factor(x); factor(x, levels = .ctrl.first(levels(x))) })   # control-like groups first (metadata_utils.R)
    }
    rownames(metadata1) <- data.smpl.nms;
    dataSet$meta <- metadata1;
    RegisterData(dataSet);
  }
  return(1);
}

CheckDataType <- function(dataName, type){
  dataSet <- readDataset(dataName);
  isOk <- T;
  data <- qs::qread(dataSet$data.raw.path);
  containsNeg <- "TRUE" %in% names(table(data < 0)) 
  msg.vec <- ""
  negativeBool <- F
  logBool <- F
  countBool <- T
  if(containsNeg){
    data <- data + abs(min(data))
    negativeBool <- T
  }
  
  # check percentage of values < 30 to guess if log transformed
  tbl <- table(data < 30)
  if("TRUE" %in% names(tbl)){
    num2 <- tbl[["TRUE"]]
    total <- dim(data)[1]*dim(data)[2]
    pct <- num2/total
    if(pct > 0.85){
      logBool <- T  
    }
  }else{
    logBool <- F  
  }
  
  # check if any decimal values
  if(any(data %% 1 != 0)){
    countBool <- F;
  }
  
  
  if(type == "false"){
    if(!countBool){
      msg.vec <- paste(msg.vec, "Decimal values detected;")
      isOk <-  F;
    }
    if(negativeBool){
      msg.vec <- paste(msg.vec, "Negative values detected;")
      isOk <-  F;
    }
  }

  dataSet$isValueNormalized <- type
  RegisterData(dataSet);

  if(!isOk){
    msg.vec <<- msg.vec
    return(0)
  }else{
    return(1)
  }
}

SetParamsNormalizedData <- function(dataName){
    dataSet <- readDataset(dataName);
    int.mat <- qs::qread(dataSet$data.annotated.path);
    msg.vec <- "";

    # missing values are imputed by Auto normalization on the Harmonization page (NormalizeDataMultiOmics)
    dataSet$data.proc <- int.mat;
    if(anyNA(int.mat)){
      msg.vec <<- c(msg.vec, paste0(dataSet$name, " has ", sum(is.na(int.mat)), " missing values; Auto normalization on the Harmonization page imputes them."));
    }
    res <- 1;

    RegisterData(dataSet);
    return(res)
}

RemoveMissingPercent <- function(dataName="", percent=0.5){

  dataSet <- readDataset(dataName);

  int.mat <-  qs::qread(dataSet$data.annotated.path);
  # OPTIMIZED: Use rowSums instead of apply for 60-100x speedup
  good.inx1 <- rowSums(is.na(int.mat))/ncol(int.mat) < percent; # check less than 50% NA for each feature
  good.inx2 <- rowSums(R.utils:::isZero(int.mat))/ncol(int.mat) < percent; # check less than 50% 0 for each feature
  
  dataSet$data.annotated <- as.data.frame(int.mat[good.inx1, , drop=FALSE]);
  dataSet$data.annotated <- as.data.frame(int.mat[good.inx2, , drop=FALSE]);
  
  good.inx1 <- good.inx1[!is.na(good.inx1)]
  good.inx2 <- good.inx2[!is.na(good.inx2)]
  
  if(sum(!good.inx1) > 0 || sum(!good.inx2) > 0){
    msg.vec <<- paste(sum(!good.inx1) + sum(!good.inx2), " variables were removed for containing missing values over threshold", round(100*percent, 2), "percent.");
  }
  
  RegisterData(dataSet);
  return(1);
}

ImputeMissingVar <- function(dataName="", method="min"){

  # get parameters
  dataSet <- readDataset(dataName);
  int.mat <- qs::qread(dataSet$data.annotated.path);
  new.mat <- NULL;
  msg.vec <- "";
  
  if(sum(is.na(int.mat)) == 0){ # check if any missing values
    new.mat <- int.mat;
    msg.vec <<- msg.vec;
  } else {
    if(method=="exclude"){
      # OPTIMIZED: Use rowSums instead of apply for 60-100x speedup
      good.inx<-rowSums(is.na(int.mat))==0
      new.mat<-int.mat[good.inx,, drop=FALSE];
      msg.vec <<- c(msg.vec ,"Variables with missing values were excluded.");
      
    }else if(method=="min"){
      new.mat<- ReplaceMissingByLoD(int.mat);
      msg.vec <<- c(msg.vec, "Missing variables were replaced by LoDs (1/5 of the min positive value for each variable)");
    }else if(method=="colmin"){
      new.mat<-apply(int.mat, 1, function(x){
        if(sum(is.na(x))>0){
          x[is.na(x)]<-min(x,na.rm=T)/2;
        }
        x;
      });
      msg.vec <<- c(msg.vec,"Missing variables were replaced by 1/2 of min values for each feature column.");
    }else if (method=="mean"){
      new.mat<-apply(int.mat, 1, function(x){
        if(sum(is.na(x))>0){
          x[is.na(x)]<-mean(x,na.rm=T);
        }
        x;
      });
      msg.vec <<- c(msg.vec,"Missing variables were replaced with the mean value for each feature column.");
    }else if (method == "median"){
      new.mat<-apply(int.mat, 1, function(x){
        if(sum(is.na(x))>0){
          x[is.na(x)]<-median(x,na.rm=T);
        }
        x;
      });
      msg.vec <<- c(msg.vec,"Missing variables were replaced with the median for each feature column.");
    }else{
      if(method == "knn_var"){
        new.mat<-t(impute::impute.knn(int.mat)$data);
      }else if(method == "knn_smp"){
        new.mat<-impute::impute.knn(data.matrix(t(int.mat)))$data;
      }else{
        if(method == "bpca"){
          new.mat<-pcaMethods::pca(int.mat, nPcs =5, method="bpca", center=T)@completeObs;
        }else if(method == "ppca"){
          new.mat<-pcaMethods::pca(int.mat, nPcs =5, method="ppca", center=T)@completeObs;
        }else if(method == "svdImpute"){
          new.mat<-pcaMethods::pca(int.mat, nPcs =5, method="svdImpute", center=T)@completeObs;
        }
      }
      msg.vec <<- c(msg.vec, paste("Missing variables were imputated using", toupper(method)));
    }
  }
  
  if(!is.null(new.mat)){
    dataSet$data.missed <- as.data.frame(new.mat);
  }

  RegisterData(dataSet);
  return(1)
}


FilteringData <- function(dataName, countOpt="pct",count="2", var="15"){
  dataSet <- readDataset(dataName);
  
  data = dataSet$data.missed
  msg <- ""
  
  count.thresh = as.numeric(count);
  var.thresh = as.numeric(var);
  if((count.thresh + var.thresh) >0){
    if(countOpt == "cpm"){
    lib.sizes <- colSums(data, na.rm = TRUE)
    cpm <- t(t(data) / lib.sizes) * 1e6
    signal <- rowMeans(cpm, na.rm = TRUE)
    rm.inx <- signal < count.thresh
    data <- data[!rm.inx,];
    rmSum <- sum(rm.inx)
  }else if(countOpt == "pct"){
    sum.counts <- rowSums(data, na.rm=TRUE);
    inx <- order(sum.counts)
    data <- data[inx,]
    rm.inx <- round(count.thresh/100 * nrow(data))
    if(rm.inx > 0) data <- data[-c(1:rm.inx),];   # 0% removes nothing: 1:0 is c(1, 0)
    rmSum <- rm.inx
  }else{
    sum.counts <- rowSums(data, na.rm=TRUE);
    # a cutoff of 0 removes nothing: about half of the features of a centred table have a negative sum
    rm.inx <- if(count.thresh > 0) sum.counts < count.thresh else rep(FALSE, length(sum.counts));
    data <- data[!rm.inx,];
    rmSum <- sum(rm.inx)
  }
    msg <- paste(msg, "Filtered ",rmSum, " genes with low counts.", collapse=" ");
    filter.val <- apply(data, 1, IQR, na.rm=T);
    nm <- "Interquartile range";
    rk <- rank(-filter.val, ties.method = "first");
    kp.pct <- (100 - var.thresh)/100;
    remain <- rk < nrow(data)*kp.pct;
    data <- data[remain,];
    msg <- paste("Filtered ", sum(!remain), " low variance genes based on IQR");

    if((sum(!remain) + rmSum)/nrow(data) > 0.8){
      msg <- paste("Over 80% of features are removed. Please readjust filtering thresholds." );
      msg.vec <<- msg;
      return(0);
    }
}

  dataSet$data.filtered = data
  dataSet$data.proc = data
if(exists("m2m",dataSet)){
  dataSet$data.filt.taxa <- list()
  mic.vec <- dataSet$taxa_table
  for(i in 1:length(colnames(mic.vec))){
    dataSet$data.filt.taxa[[i]]<- as.matrix(dataSet$data.filtered);
    rownames(dataSet$data.filt.taxa[[i]]) <- mic.vec[match(rownames(dataSet$data.filtered),rownames(mic.vec)),i];
    dataSet$data.filt.taxa[[i]] <- RemoveDuplicates(dataSet$data.filt.taxa[[i]], "sum", quiet=T); # remove duplicates
    dataSet$data.filt.taxa[[i]] <- as.data.frame(dataSet$data.filt.taxa[[i]]);
  }
names(dataSet$data.filt.taxa) <- colnames(dataSet$taxa_table);
  
}

dataSet$data.proc.taxa <- dataSet$data.filt.taxa;


  RegisterData(dataSet);
  msg.vec <<- msg

  return(1)
}


# Limit of detection (1/5 of min for each var)
.replace.by.lod <- function(x){
    #print(min(x[x>0], na.rm=T))
    lod <- min(x[x>0], na.rm=T)/5;
    orig.x <- x;
    x[x==0|is.na(x)] <- lod;
    x[is.infinite(x)] <- orig.x[is.infinite(x)] #replace Infinite values with original values
    return(x);
}

ReplaceMissingByLoD <- function(int.mat){
    int.mat <- as.matrix(int.mat);

    rowNms <- rownames(int.mat);
    colNms <- colnames(int.mat);
    int.mat <- t(apply(int.mat, 1, .replace.by.lod));
    rownames(int.mat) <- rowNms;
    colnames(int.mat) <- colNms;
    return (int.mat);
}


SetCustomSig <- function(dataName, ids){
    dataSet <- readDataset(dataName);
    lines <- strsplit(ids, "\r|\n|\r\n")[[1]];
    lines<- sub("^[[:space:]]*(.*?)[[:space:]]*$", "\\1", lines, perl=TRUE);

    orig.nms.vec = names(dataSet$rawToEntrez)
    # need to first convert to correct id used in the graph
    hit.inx <- orig.nms.vec %in% lines;
    id.vec <- dataSet$rawToEntrez
    id.vec <- unname(id.vec[hit.inx])
    id.vec <- id.vec[!is.na(id.vec)]
    hit.inx2 <- rownames(dataSet$comp.res) %in% id.vec;
    dataSet$custom.sig.mat <- dataSet$comp.res[hit.inx2,]
    #dataSet$custom.sig.vec <- id.vec;
    sigNum <- nrow(dataSet$custom.sig.mat)

    if(sigNum > 0){
      RegisterData(dataSet);
    }
    matched.vec <- rownames(dataSet$custom.sig.mat)
    matched.vec  <- dataSet$rawToEntrez[unname(dataSet$rawToEntrez) %in% matched.vec]
    matched.vec <- names(matched.vec)
    return(matched.vec);
}


#'Record R Commands
#'@param mSetObj Input the name of the created mSetObj (see InitDataObjects)
#'@param cmd Commands 
#'@export
RecordRCommand <- function(cmd){

  infoSet <- readSet(infoSet, "infoSet");
  infoSet$cmdSet$cmdVec <- c(infoSet$cmdSet$cmdVec, cmd);
  saveSet(infoSet);
  return(1);
}

SaveRCommands <- function(){
  infoSet <- readSet(infoSet, "infoSet");
  cmdSet <- infoSet$cmdSet; 
  cmds <- paste(cmdSet$cmdVec, collapse="\n");
  pid.info <- paste0("# PID of current job: ", Sys.getpid());
  cmds <- c(pid.info, cmds);
  write(cmds, file = "Rhistory.R", append = FALSE);
}

#'Export R Command History
#'@param mSetObj Input the name of the created mSetObj (see InitDataObjects)
#'@export
GetRCommandHistory <- function(){
  infoSet <- readSet(infoSet, "infoSet");
  cmdSet <- infoSet$cmdSet; 
  if(length(cmdSet$cmdVec) == 0){
    return("No commands found");
  }
  return(cmdSet$cmdVec);
}

process_metadata <- function(df) {
  suppressMessages(library(data.table))

  # Convert to data.table by reference to avoid copying
  dt <- as.data.table(df)

  # Identify categorical and numeric columns
  categorical_cols <- names(which(sapply(dt, function(x) is.factor(x) || is.character(x))))
  numeric_cols <- names(which(sapply(dt, is.numeric)))

  # Process numeric columns first (imputation and scaling)
  if (length(numeric_cols) > 0) {
    # Impute missing values with the mean *by reference*
    for (col in numeric_cols) {
      set(dt, i = which(is.na(dt[[col]])), j = col, value = mean(dt[[col]], na.rm = TRUE))
    }
    
    # Scale numeric columns *by reference*
    dt[, (numeric_cols) := lapply(.SD, scale), .SDcols = numeric_cols]
  }

  # Process categorical columns (one-hot encoding)
  if (length(categorical_cols) > 0) {
    # Add a temporary ID for melting and casting
    dt[, `_id` := .I]

    # Melt the categorical data
    melted_dt <- melt(dt, id.vars = "_id", measure.vars = categorical_cols, 
                      variable.name = "variable", value.name = "value")
    
    # Perform one-hot encoding using dcast
    # The formula `_id ~ variable + value` creates the wide format for one-hot encoding
    # `fun.aggregate = length` counts occurrences (which will be 1 for each present category)
    one_hot_dt <- dcast(melted_dt, `_id` ~ variable + value, fun.aggregate = length, value.var = "value")
    
    # Merge back with numeric data
    # We select only numeric columns and the ID from the original data table
    numeric_dt <- dt[, c("_id", numeric_cols), with = FALSE]
    processed_dt <- merge(numeric_dt, one_hot_dt, by = "_id")
    
    # Clean up and set to a data frame
    processed_dt[, `_id` := NULL]
    setDF(processed_dt)
  } else {
    # If no categorical columns, just return the processed numeric data
    processed_dt <- dt
    setDF(processed_dt)
  }

  return(processed_dt)
}

##################################################
## Reference data for the installed (standalone) package
##
## On the web server the reference files are on local disk: lib.path is the
## app's resources/data folder and sqlite.path the server's sqlite folder.
## A standalone install has neither, so Init.Data() points both at a per-user
## data folder and every read goes through .oa.lib.file() / .oa.sqlite.file(),
## which download a missing file from the public servers on first use.
## DownloadOmicsData() fetches a set of files up front (e.g. before going offline).
##
## Settings (set before Init.Data()):
##   options(OmicsAnalystR.data.dir = "...")  or env OMICSANALYSTR_DATA  - data folder
##   options(OmicsAnalystR.lib.url = "...", OmicsAnalystR.sqlite.url = "...", OmicsAnalystR.kg.url = "...")  - mirrors
###################################################

.oa.lib.url <- function() getOption("OmicsAnalystR.lib.url", "https://omicsanalyst.ca/OmicsAnalyst/resources/data/")
.oa.sqlite.url <- function() getOption("OmicsAnalystR.sqlite.url", "https://www.xialab.ca/resources/sqlite/")
.oa.kg.url <- function() getOption("OmicsAnalystR.kg.url", "https://data.xialab.ai/sqlite/")   # the network databases, kg_*.sqlite.gz

# Root of the standalone data folder; lib/ and sqlite/ sit under it.
.oa.data.dir <- function() {
  d <- getOption("OmicsAnalystR.data.dir", Sys.getenv("OMICSANALYSTR_DATA", ""));
  if (!nzchar(d)) d <- tools::R_user_dir("OmicsAnalystR", which = "data");
  sub("/+$", "", path.expand(d));
}

.oa.standalone <- function() !(exists(".on.public.web") && isTRUE(.on.public.web))

.oa.missing <- new.env();   # reference files that could not be downloaded: their name -> where they belong

# Download base.url/rel to dest (atomic: a partial file never looks complete).
# gz: the server has it as rel.gz; it is unpacked here. Returns FALSE with a warning when the file cannot be fetched.
.oa.download <- function(base.url, rel, dest, gz = FALSE) {
  if (exists(rel, envir = .oa.missing, inherits = FALSE)) return(invisible(FALSE));   # asked for once a session (DownloadOmicsData and ReplayHistory ask again)
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE);
  url <- paste0(base.url, rel, if (gz) ".gz");
  message("OmicsAnalystR: downloading ", rel, " (first use only) ...");
  old <- options(timeout = max(3600, getOption("timeout")));
  on.exit(options(old), add = TRUE);
  tmp <- paste0(dest, ".part");
  ok <- tryCatch(utils::download.file(url, tmp, mode = "wb", quiet = TRUE) == 0,
                 error = function(e) FALSE, warning = function(w) FALSE);
  if (ok && gz) ok <- tryCatch({ .oa.gunzip(tmp); TRUE }, error = function(e) FALSE, warning = function(w) FALSE);
  if (!ok || !file.exists(tmp) || file.size(tmp) == 0) {
    # Warn and carry on: callers already handle a missing file as before. ReplayHistory reports what is in .oa.missing.
    unlink(tmp);
    assign(rel, dest, envir = .oa.missing);
    warning("OmicsAnalystR: could not download ", url,
            ". Check the connection, or copy the file to ", dest, " by hand.", call. = FALSE);
    return(invisible(FALSE));
  }
  file.rename(tmp, dest);
  suppressWarnings(rm(list = rel, envir = .oa.missing));
  invisible(TRUE);
}

# Unpack a gzip file in place, a piece at a time (the human networks are 780 MB unpacked). R reads a file that was cut
# short without a word, so the size is checked: the last 4 bytes of a gzip file hold it (modulo 2^32).
.oa.gunzip <- function(f) {
  z <- file(f, "rb"); seek(z, file.size(f) - 4); size <- sum(as.integer(readBin(z, "raw", 4)) * 256^(0:3)); close(z);
  out <- paste0(f, ".un"); i <- gzfile(f, "rb"); o <- file(out, "wb"); open <- TRUE;
  on.exit({ if (open) { close(i); close(o) }; unlink(out) });
  while (length(b <- readBin(i, "raw", 2^24))) writeBin(b, o);
  close(i); close(o); open <- FALSE;
  if (file.size(out) %% 2^32 != size) stop("The download is not complete.");
  file.rename(out, f);
}

# Local path of a reference file under lib.path (e.g. "hsa/go_bp.rds"),
# downloaded first when the standalone package does not have it yet.
.oa.lib.file <- function(rel) {
  if (!exists("lib.path")) lib.path <<- "../../data/";
  f <- paste0(lib.path, rel);
  if (.oa.standalone() && !file.exists(f) && startsWith(lib.path, paste0(.oa.data.dir(), "/"))) .oa.download(.oa.lib.url(), rel, f);
  f;
}

# Local path of an interaction / annotation database (e.g. "ppi.sqlite").
.oa.sqlite.file <- function(nm) {
  if (!exists("sqlite.path") || is.null(sqlite.path) || !nzchar(sqlite.path)) .init.sqlite.path();
  base <- sqlite.path;
  if (!grepl("/$", base)) base <- paste0(base, "/");
  f <- paste0(base, nm);
  if (.oa.standalone() && !file.exists(f) && startsWith(base, paste0(.oa.data.dir(), "/"))) {
    kg <- startsWith(nm, "kg_"); .oa.download(if (kg) .oa.kg.url() else .oa.sqlite.url(), nm, f, gz = kg);
  }
  f;
}

# Reference-data folder for Init.Data(): the web app's resources/data when the
# commands run inside it (as on the server), else the standalone data folder.
.oa.init.lib.path <- function() {
  if (!.oa.standalone() || file.exists("../../data/compound_db.rds")) return("../../data/");
  paste0(.oa.data.dir(), "/lib/");
}

#'Download OmicsAnalyst reference data for standalone use
#'@description The installed package downloads each reference file the first time
#'an analysis needs it. Call this to fetch a set up front instead, for example before
#'working offline. Files already present are skipped.
#'@param org Organism codes for gene annotation and pathway libraries (e.g. "hsa", "mmu").
#'@param databases Interaction databases (sqlite) for networks and causal analysis;
#'"all" for the full set, character(0) for none. They are large (kg_hsa.sqlite: 200 MB to download, 780 MB on disk).
#'@param metabolites Also fetch the compound name/ID tables used for metabolomics.
#'@return The data folder, invisibly.
#'@export
DownloadOmicsData <- function(org = "hsa", databases = NULL, metabolites = TRUE) {
  .on.public.web <<- FALSE;
  rm(list = ls(.oa.missing), envir = .oa.missing);
  if (!exists("lib.path") || grepl("^\\.\\./", lib.path)) lib.path <<- paste0(.oa.data.dir(), "/lib/");
  if (!exists("sqlite.path") || is.null(sqlite.path) || !startsWith(sqlite.path, .oa.data.dir())) .init.sqlite.path();
  # the interaction networks: each organism's knowledge graph (kg_<org>.sqlite, util_kg.R); "all" adds its coexpression
  # and differential networks (kg_<org>_ctx.sqlite, human and mouse only) and the microbes'
  kg <- paste0("kg_", org, ".sqlite");
  databases <- if (is.null(databases)) kg else if (identical(databases, "all"))
    c(kg, if (org %in% c("hsa", "mmu")) paste0("kg_", org, "_ctx.sqlite"), "kg_microbe.sqlite") else databases;
  lib <- c("mirfamily.rda");
  if (metabolites) lib <- c(lib, "compound_db.rds", "syn_nms.rds", "metInfo.rds");
  per.org <- c("kegg.rds", "reactome.rds", "go_bp.rds", "go_mf.rds", "go_cc.rds", "motif_set.rds",
               "cell_set.rds", "tam_func.rda", "tam_hmdd.rda");
  for (o in org) lib <- c(lib, paste0(o, "/", c(per.org, paste0(o, "_localization.qs"))));
  failed <- character();
  for (rel in lib) if (!file.exists(suppressWarnings(.oa.lib.file(rel)))) failed <- c(failed, rel);
  for (nm in c(paste0(org, "_genes.sqlite"), databases)) if (!file.exists(suppressWarnings(.oa.sqlite.file(nm)))) failed <- c(failed, nm);
  if (length(failed)) warning("Not downloaded (not on the server for this organism, or no connection): ",
                              paste(failed, collapse = ", "), call. = FALSE);
  message("OmicsAnalystR data folder: ", .oa.data.dir());
  invisible(.oa.data.dir());
}
