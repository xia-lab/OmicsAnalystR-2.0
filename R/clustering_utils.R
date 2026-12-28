##################################################
## R scripts for OmicsAnalyst
## Description: Related to clustering analysis
## Author: Guangyan Zhou, guangyan.zhou@mail.mcgill.ca
###################################################

# dataNms: the two layers the heatmap viewer shows (it draws two); default the selected layers. The selection itself
# (mdata.all) stays as clustered, so re-clustering still uses every layer.
ComputeHeatmap <- function(fileNm, type, dataNms = NULL){
  infoSet <- readSet(infoSet, "infoSet");
  reductionSet <- .get.rdt.set();
  if(type == "NA"){
    reductionSet$clustVec <- "NA";
  }
  .set.rdt.set(reductionSet);
  res.list <- list()
  sel.nms <- if(length(dataNms)) dataNms else names(mdata.all)[mdata.all == 1];
  for(i in 1:length(sel.nms)){
    dataSet <- readDataset(sel.nms[i])
    res <- ComputePathHeatmapTable(dataSet);
    res.list[[i]] <- res;
  }
  cleanMem();
  require(rjson);
  res.list
  json.mat <- rjson::toJSON(res.list);
  sink(fileNm);
  cat(json.mat);
  sink();
  current.msg <<- "Data is now ready for heatmap visualization!";
  infoSet$paramSet$jsonNms$heatmap <- fileNm
  saveSet(infoSet);
  return(1)
}

ComputePathHeatmapTable <- function(dataSet){
  library(fastcluster);
  data <- dataSet$data.proc;
  rdtSet <- .get.rdt.set();
  
  sig.ids <- rownames(dataSet$data.proc);
  enrich.nms1 <- dataSet$enrich_ids;
  
  metadf <- rdtSet$dataSet$meta.info;
  
  res <- dataSet$comp.res[rownames(data),c(1:2)];
  colnames(res) <- c("statistic", "p.value");
  stat.pvals <- unname(as.vector(res[,2]));
  
  # scale each gene 
  dat <- t(scale(t(data)));
  
  rankPval <- order(as.vector(stat.pvals));
  stat.pvals <- stat.pvals[rankPval];
  dat <- dat[rankPval,];
  reductionSet <- .get.rdt.set();
  if (length(reductionSet$clustVec) > 1) {
    vec <- reductionSet$clustVec;
    names(vec) <- colnames(dat);
    veco <- sort(vec);   # without the samples left out of the clustering (NA)
    smpl.int.rk <- match(names(veco), colnames(dat));
    dat <- dat[, smpl.int.rk];
  }
  
  # now pearson and euclidean will be the same after scaleing
  dat.dist <- dist(dat); 
  
  orig.smpl.nms <- colnames(dat);
  orig.gene.nms <- rownames(dat);
  
  rest <- t(apply(dat, 1, function(x){as.numeric(cut(x, breaks=30))}));
  # do clustering and save cluster info
  # convert order to rank (score that can used to sort)
  if(nrow(dat)> 1){
    methods <- c("ward.D", "ave", "single", "complete")
    ranks <- list()
    
    t.dat.dist <- dist(t(dat))
    
    for (method in methods) {
      gene.ord <- fastcluster::hclust(dat.dist, method)$order
      ranks[[paste0("gene.", method, ".rk")]] <- match(orig.gene.nms, orig.gene.nms[gene.ord])
      
      smpl.ord <-  fastcluster::hclust(t.dat.dist, method)$order
      ranks[[paste0("smpl.", method, ".rk")]] <- match(orig.smpl.nms, orig.smpl.nms[smpl.ord])
    }
    
    gene.ward.rk <- ranks$gene.ward.D.rk
    gene.ave.rk <- ranks$gene.ave.rk
    gene.single.rk <- ranks$gene.single.rk
    gene.complete.rk <- ranks$gene.complete.rk
    
    smpl.ward.rk <- ranks$smpl.ward.D.rk
    smpl.ave.rk <- ranks$smpl.ave.rk
    smpl.single.rk <- ranks$smpl.single.rk
    smpl.complete.rk <- ranks$smpl.complete.rk
  }else{
    # force not to be single element vector which will be scaler
    #stat.pvals <- matrix(stat.pvals);
    gene.ward.rk <- gene.ave.rk <- gene.single.rk <- gene.complete.rk <- matrix(1);
    smpl.ward.rk <- smpl.ave.rk <- smpl.single.rk <- smpl.complete.rk <- 1:ncol(dat);
  }
  
  gene.cluster <- list(
    ward = gene.ward.rk,
    average = gene.ave.rk,
    single = gene.single.rk,
    complete = gene.complete.rk,
    pval = seq.int(c(1:length(gene.ward.rk)))
  );
  
  sample.cluster <- list(
    ward = smpl.ward.rk,
    average = smpl.ave.rk,
    single = smpl.single.rk,
    complete = smpl.complete.rk
  );
  
  meta.types <- reductionSet$dataSet$meta.types;
  
  # prepare meta info    
  # 1) convert meta.data info numbers
  # 2) match number to string (factor level)
  if(length(reductionSet$clustVec) > 1){
    metadf$Cluster <- reductionSet$clustVec;
    sample.cluster[[reductionSet$clustType]] <- smpl.int.rk;
    metadf <- metadf[smpl.int.rk,];
    meta.types <- c( meta.types,"disc");
    names(meta.types)[length(meta.types)] <- "Cluster";
  }
  meta <- metadf;
  # OPTIMIZED: Logical indexing instead of which()
  meta <- meta[rownames(meta) %in% orig.smpl.nms, , drop=F];
  grps <- colnames(metadf)
  nmeta <- meta.vec <- NULL;
  uniq.num <- 0;
  # OPTIMIZED: Pre-allocate vectors to avoid O(n²) memory growth (100x faster)
  total_size <- ncol(meta) * nrow(meta)
  meta.vec <- character(total_size)
  meta.grps <- character(total_size)
  nmeta <- character(total_size)
  disc.inx <- rep(F, total_size);

  for (i in 1:ncol(meta)){
    cls <- meta[,i];
    grp.nm <- grps[i];

    # OPTIMIZED: Calculate index range once
    idx_start <- nrow(meta) * (i-1) + 1
    idx_end <- nrow(meta) * i
    idx_range <- idx_start:idx_end

    # OPTIMIZED: Direct assignment instead of c() concatenation
    meta.vec[idx_range] <- as.character(cls)

    # make sure each label are unqiue across multiple meta data
    #print(grp.nm);
    if( meta.types[grp.nm] == "disc"){
      ncls <- paste(grp.nm, as.numeric(cls)+99); # note, here to retain ordered factor
      disc.inx[idx_range] <- T;
      sample.cluster[[grps[i]]] <- order(cls)

    }else{
      ncls <- as.numeric(cut(rank(as.numeric(as.character(cls))), breaks=30)); # note, here to retain ordered factor
      ord <- match(orig.smpl.nms, orig.smpl.nms[order(cls)]);
      sample.cluster[[grps[i]]] <- ord

    }
    # OPTIMIZED: Direct assignment
    meta.grps[idx_range] <- paste(grp.nm, rownames(meta));
    nmeta[idx_range] <- ncls;
  }
  
  # convert back to numeric
  nmeta[disc.inx] <- as.numeric(as.factor(nmeta[disc.inx]))+99;
  unik.inx <- !duplicated(nmeta)   
  
  # get corresponding names
  #meta_anot <- meta.vec[unik.inx]; 
  #names(meta_anot) <- nmeta[unik.inx]; # name annotatation by their numbers
  
  meta_anot <- meta.vec; 
  names(meta_anot) <- meta.grps;
  
  nmeta <- matrix(nmeta, ncol=ncol(meta), byrow=F);
  colnames(nmeta) <- grps;
  
  # for each gene/row, first normalize and then tranform real values to 30 breaks 
  
  # note, use {} will lose order; use [[],[]] to retain the order
  
  gene.id = orig.gene.nms; if(length(gene.id) ==1) { gene.id <- matrix(gene.id) };
  hit.inx <- match(gene.id , unname(enrich.nms1));
  lbls <- names(enrich.nms1[hit.inx]);
  
  # gene.id is already in p-value order: it is taken from the rows of dat, sorted above
  rownames(rest) <- NULL;
  list_of_lists <- apply(rest, 1, function(x) unname(as.list(x)))
  
  
  json.res <- list(
    data.name = dataSet$name,
    data.type = dataSet$type,
    gene.id = gene.id,
    gene.name = lbls,
    gene.cluster = gene.cluster,
    sample.cluster = sample.cluster,
    sample.names = orig.smpl.nms,
    meta = data.frame(nmeta),
    meta.anot = meta_anot,
    data = list_of_lists,
    org = data.org,
    pval = stat.pvals
  );

  return(json.res);
}

# Each layer scaled to the same total variance (block scaling), so the layer with the most features does not decide the
# clusters on its own; the weights inside a layer (scaling, platform blocks) are kept.
.equal.layers <- function(data.list){
  lapply(data.list, function(X){
    tv <- sum(apply(X, 1, stats::var, na.rm = TRUE));
    if(is.finite(tv) && tv > 0) X / sqrt(tv) else X;
  });
}

# The data-driven K's runner-up when it scores at least 85% of the chosen K (scores named by K, higher = better; a
# silhouette width or an eigengap): eigengaps are clear only for well-separated clusters (von Luxburg 2007)
.k.close <- function(k, scores){
  best <- scores[[as.character(k)]]; s <- scores[names(scores) != as.character(k)];
  if(!length(s) || !is.finite(best) || best <= 0 || max(s) < 0.85 * best) return("");
  sprintf("; a close call: K = %s scores %d%% as high, see the K plot", names(s)[which.max(s)], round(100 * max(s) / best));
}

# Cluster only the samples whose metadata column col has the value level (the Analysis Overview's "Samples"), to look
# for subtypes inside a group rather than rediscover the group; col "" clusters all samples.
SetClusterSubset <- function(col = "", level = ""){
  rdt <- .get.rdt.set();
  rdt$clustSubset <- if(nzchar(col)) c(col, level) else NULL;
  .set.rdt.set(rdt);
  1
}

# The selected layers on their shared samples, only those of rdt$clustSubset when set. keep: over the shared samples;
# cls: the kept samples' classes (last layer), for the NMI. NULL, with the reason in msg.vec, when too few samples are left.
.clust.input <- function(rdt){
  msg.vec <<- character();
  sel.nms <- names(mdata.all)[mdata.all == 1];
  dsl <- lapply(sel.nms, readDataset); data.list <- lapply(dsl, .int.data);
  smpl <- colnames(data.list[[1]]); keep <- rep(TRUE, length(smpl)); sub <- rdt$clustSubset;
  if(length(sub) == 2){
    m <- rdt$dataSet$meta.info; v <- as.character(m[match(smpl, rownames(m)), sub[1]]); keep <- !is.na(v) & v == sub[2];
    if(sum(keep) < 10){ msg.vec <<- sprintf("Only %d samples have %s = %s; clustering needs at least 10.", sum(keep), sub[1], sub[2]); return(NULL); }
  }
  list(sel.nms = sel.nms, data.list = lapply(data.list, function(x) x[, keep, drop = FALSE]), keep = keep,
       cls = as.numeric(dsl[[length(dsl)]]$cls)[keep]);
}
# the clusters of the kept samples on all shared samples (NA: left out), as the tables and heatmaps expect
.clust.full <- function(cl, keep){ v <- rep(NA_integer_, length(keep)); v[keep] <- cl; v }

ComputeKmeans <- function(clusterNum="-1"){
   
  # print(clusterNum)
 
  reductionSet <- .get.rdt.set();
  inp <- .clust.input(reductionSet);
  if(is.null(inp)) return(0);
  data.list <- inp$data.list;
  reductionSet$omicstype <- inp$sel.nms
  
  clusterNum <- as.numeric(clusterNum)
  combined_data <-  do.call(rbind, .equal.layers(data.list))
  if(clusterNum==-1){
    # from the data alone: the K (2-10) with the largest mean silhouette width; the metadata are not used,
    # so the cluster-metadata tests afterwards stay unbiased
    X <- t(combined_data); d <- stats::dist(X);
    ks <- 2:min(10, nrow(X) - 1);
    sil <- vapply(ks, function(k){ set.seed(1); cl <- kmeans(X, centers = k, nstart = 10)$cluster;
                                   mean(cluster::silhouette(cl, d)[, "sil_width"]) }, 0);
    clusterNum <- ks[which.max(sil)];
    reductionSet$clustK <- list(k = clusterNum, by = paste0("silhouette width", .k.close(clusterNum, setNames(sil, ks))), scores = setNames(round(sil, 4), ks));
  } else {
    reductionSet$clustK <- list(k = clusterNum, by = "user");
  }
    
  set.seed(1);   # the same clusters on every run
  res <- kmeans(t(combined_data), centers = clusterNum, nstart = 25)
   
  clust <- res$cluster
  
  kmNMI = .calNMI(clust, inp$cls);


  global_mean <- colMeans(t(combined_data))
  TSS <- sum( rowSums( (t(combined_data) - global_mean)^2 ) )
  BSS_i <- numeric(clusterNum)
  for (i in 1:clusterNum) {
    cluster_size <- res$size[i]
    cluster_centroid <- res$centers[i, ]
    dist2 <- sum((cluster_centroid - global_mean)^2)  # squared distance
    BSS_i[i] <- cluster_size * dist2
  }
    
  reductionSet$clustType <- "K-means"
  reductionSet$clustVec <- .clust.full(clust, inp$keep)
  reductionSet$clustRes <- res 
  reductionSet$clustNmi <- kmNMI
  reductionSet$clustRes$frac_explained <-  BSS_i / TSS
  
  
  reductionSet$dataSet$clust.meta.types <- c("disc",reductionSet$dataSet$meta.types);
  names(reductionSet$dataSet$clust.meta.types)[1] <- "Cluster";
  #save results
  res.table <- data.frame(Cluster=reductionSet$clustVec,reductionSet$dataSet$meta.info);
   
  reductionSet$clustResTable <- res.table;
  
  write.csv(res.table, "kmeans_clustering_results.csv");
  
  .set.rdt.set(reductionSet);
  return(1)
}

# do k-means++
ComputeKmeansPP <- function(clusterNum="-1"){
   
  clusterNum <- as.numeric(clusterNum)
  if(clusterNum==-1){
    clusterNum <- 3
  }

  sel.inx <- mdata.all==1;
  sel.nms <- names(mdata.all)[sel.inx];
  data.list <- list()
  for(i in 1:length(sel.nms)){
    dat <- readDataset(sel.nms[i])
    data.list[[i]] <- .int.data(dat)
  }
  combined_data <-  do.call(rbind, data.list); 
 
  # use kmeans++
  clust <- maotai::kmeanspp(t(combined_data), k = clusterNum); 

  kmNMI = .calNMI(clust, as.numeric(dat$cls));

  global_mean <- colMeans(t(combined_data))
  TSS <- sum( rowSums( (t(combined_data) - global_mean)^2 ) )
  BSS_i <- numeric(clusterNum)

   
  for (i in 1:clusterNum) {
    my.hits <- clust == i;
    cluster_size <- sum(my.hits);
    cluster_centroid <- colMeans(t(combined_data)[my.hits])
    dist2 <- sum((cluster_centroid - global_mean)^2)  # squared distance
    BSS_i[i] <- cluster_size * dist2
  }
 
  reductionSet <- .get.rdt.set();
  reductionSet$omicstype <- sel.nms;

  reductionSet$clustType <- "K-means++"
  reductionSet$clustVec <- clust
  reductionSet$clustNmi <- kmNMI
  reductionSet$clustRes$frac_explained <-  BSS_i / TSS
  
  
  reductionSet$dataSet$clust.meta.types <- c("disc",reductionSet$dataSet$meta.types);
  names(reductionSet$dataSet$clust.meta.types)[1] <- "Cluster";

   #save results
  res.table <- data.frame( Cluster=clust,reductionSet$dataSet$meta.info);
  
  reductionSet$clustResTable <- res.table;
  
  #write.csv(res.table, "kmeans_clustering_results.csv");
  write.csv(res.table, "kmeanspp_clustering_results.csv");
  .set.rdt.set(reductionSet);
  return(1)
}

 
ComputeSpectrum <- function(method="1", clusterNum="-1"){
  reductionSet <- .get.rdt.set();
  inp <- .clust.input(reductionSet);
  if(is.null(inp)) return(0);
  data.list <- inp$data.list;
  reductionSet$omicstype <- inp$sel.nms
  
  clusterNum <- as.numeric(clusterNum)
  library("Spectrum")
  if(clusterNum == -1){
    clusterNum = NULL;
    if(method == "eigengap"){
      method=1;
    }else if (method == "multimodality"){
      method=2;
    }
  }else{
    method=3;
  }
  
  res <- Spectrum::Spectrum(data.list, method=method, fixk=clusterNum, maxk=10, missing=TRUE, fontsize=8, dotsize=2, showres=F, silent=T)

  clust <- res$assignments
  ev <- res$eigenvector_analysis;
  reductionSet$clustK <- list(k = length(unique(clust)), by = if(!is.null(clusterNum)) "user" else if(method == 1)
    paste0("Spectrum's eigengap", .k.close(length(unique(clust)), setNames(-diff(ev$evals), head(ev$K, -1))[-1])) else "Spectrum's multimodality gap");   # K = 1 is not a choice
  
  SNFNMI = .calNMI(clust, inp$cls);
 
  reductionSet$clustType <- "Spectrum"
  reductionSet$clustVec <- .clust.full(clust, inp$keep)
  reductionSet$clustRes <- res
  reductionSet$clustDistMat <- res$similarity_matrix
  reductionSet$clustNmi <- SNFNMI

 reductionSet$dataSet$clust.meta.types <- c("disc",reductionSet$dataSet$meta.types);
  names(reductionSet$dataSet$clust.meta.types)[1] <- "Cluster";

  #save results
  res.table <- data.frame( Cluster=reductionSet$clustVec,reductionSet$dataSet$meta.info);
  reductionSet$clustResTable <- res.table;

  write.csv(res.table, "spectrum_clustering_results.csv");

  .set.rdt.set(reductionSet);
  return(1)
}

ComputePins <- function(method="kmeans", clusterNum="auto"){
  reductionSet <- .get.rdt.set();
  inp <- .clust.input(reductionSet);
  if(is.null(inp)) return(0);
  data.list <- lapply(inp$data.list, t);
  reductionSet$omicstype <- inp$sel.nms
  clusterNum <- as.numeric(clusterNum)
  if(clusterNum == -1){
    clusterNum = NULL;
  }
  
  library("PINSPlus")
  result <- SubtypingOmicsData(dataList = data.list, clusteringMethod = "hclust", k = clusterNum, verbose=F, agreementCutoff=0.8)
  clust <- result$cluster1
  
  SNFNMI = .calNMI(clust, inp$cls)
  
  reductionSet$clustType <- "Perturbation"
  reductionSet$clustVec <- .clust.full(clust, inp$keep)
  reductionSet$clustRes <- result
  reductionSet$clustNmi <- SNFNMI
  
 reductionSet$dataSet$clust.meta.types <- c("disc",reductionSet$dataSet$meta.types);
  names(reductionSet$dataSet$clust.meta.types)[1] <- "Cluster";


  res.table <- data.frame(Cluster=reductionSet$clustVec,reductionSet$dataSet$meta.info);
  write.csv(res.table, "perturbation_clustering_results.csv");
  reductionSet$clustResTable <- res.table;

  .set.rdt.set(reductionSet);
  return(1)
}

# return gene and compounds highlighted in the pathway
GetClusterMembers<-function(clust){

    reductionSet <- .get.rdt.set();
    clustVec <- reductionSet$clustVec;
    sampleNames <- rownames(reductionSet$dataSet$meta.info);
    #print(sampleNames);
    #print(colnames(dataSet$proc));
    match.inx <- clustVec == clust;
    members <- sampleNames[match.inx];
    #print(members);
    return(cbind(paste0("Cluster ", clust), paste(unique(members), collapse="; ")));
}

GetDiagnosticSummary<- function(type){
  if(type %in% c("perturbation", "spectrum", "snf", "nemo", "kmeans")){
    reductionSet <- .get.rdt.set();
    clustNum <- length(unique(na.omit(reductionSet$clustVec)))
    return(c(clustNum, signif(reductionSet$clustNmi)))
  }else{
    return(c("","") )
  }
}

plotEig <- function(nclust=3, eig.vec){
  nkeig <- as.numeric(nclust)
  eig <- eig.vec
  neig <- length(eig)
  par(mar = c(4, 4.5, 1, 1), las = 1, mgp = c(2.8, 0.7, 0), cex.axis = 0.9);
  barplot(eig, names.arg = 1:neig, col = c(rep("#2b6cb0", nkeig), rep("#cbd5e1", neig - nkeig)), border = NA,
          xlab = "Eigenvector", ylab = "Eigenvalue");
}

widget_file_size <- function(p, filenm) {
  d <- tempdir()
  filenm <- paste0(filenm, ".html")
  withr::with_dir(d, htmlwidgets::saveWidget(p,filenm))
  f <- file.path(d, filenm)
}

# How many clusters a sample network W has: the eigengap rule on its normalised Laplacian I - D^-1/2 W D^-1/2 (von Luxburg 2007).
# For k in NUMC: gaps, the step from the k-th smallest eigenvalue to the next one, and eigs, 1 - the k-th eigenvalue.
estimateClusters <- function(W, NUMC = 2:10){
  W <- (W + t(W)) / 2; diag(W) <- 0;
  d <- pmax(rowSums(W), .Machine$double.eps);
  L <- diag(nrow(W)) - W / sqrt(outer(d, d));
  ev <- sort(eigen(L, symmetric = TRUE, only.values = TRUE)$values);
  gaps <- diff(ev)[NUMC];
  best <- NUMC[order(-gaps)];
  list(`Eigen-gap best` = best[1], `Eigen-gap 2nd best` = best[2], eigs = 1 - ev[NUMC], gaps = gaps)
}

# SNF neighbours: about a tenth of the samples, 5 to 20, fewer than n (SNFtool's 20 is most of a small study)
.snf.k <- function(n) min(20, max(5, round(n / 10)), n - 1);
# a layer's affinity network (X samples x features) on Euclidean distances, as SNFtool's README (dist2 is squared)
.snf.affinity <- function(X, K, alpha = 0.5) SNFtool::affinityMatrix(SNFtool::dist2(X, X)^(1/2), K, alpha);

ComputeSNF <- function(method="1", clusterNum="auto"){
  alpha = 0.5;  	# hyperparameter, usually (0.3~0.8)
  T = 10; 	# Number of Iterations, usually (10~20)
  
  reductionSet <- .get.rdt.set();
  inp <- .clust.input(reductionSet);
  if(is.null(inp)) return(0);
  data.list <- inp$data.list;
  reductionSet$omicstype <- inp$sel.nms
  
  library("SNFtool")
  truelabel = inp$cls
  # one affinity network per layer (every layer, not only the first two), fused
  K <- .snf.k(ncol(data.list[[1]]));
  Wl <- lapply(data.list, function(x) .snf.affinity(t(as.matrix(x)), K, alpha));
  W = SNF(Wl, K, T);
  res <- estimateClusters(W, 2:10);
  clusterNum <- as.numeric(clusterNum)
  if(clusterNum == -1){
    C = res[[1]]
    reductionSet$clustK <- list(k = C, by = paste0("eigengap of the fused network", .k.close(C, setNames(res$gaps, 2:10))));
  }else{
    C = clusterNum
    reductionSet$clustK <- list(k = C, by = "user");
  }
  group = spectralClustering(W, C); 
  SNFNMI = .calNMI(group, truelabel) 
  # Keep only the latest assignments per method for the factor summary, even when clustVec changes.
  reductionSet$clusterAssignments$snf <- setNames(group, colnames(data.list[[1]]));
  reductionSet$clustType <- "SNF"
  reductionSet$clustVec <- .clust.full(group, inp$keep)
  reductionSet$clustRes <- res
  reductionSet$clustDistMat <- W
  reductionSet$clustNmi <- SNFNMI 
   reductionSet$dataSet$clust.meta.types <- c("disc",reductionSet$dataSet$meta.types);
  names(reductionSet$dataSet$clust.meta.types)[1] <- "Cluster";
  res.table <- data.frame(Cluster=reductionSet$clustVec,reductionSet$dataSet$meta.info);
  write.csv(res.table, "snf_clustering_results.csv");
  reductionSet$clustResTable <- res.table;

  .set.rdt.set(reductionSet);
  return(1)
}

# NEMO (Rappoport & Shamir 2019, Bioinformatics 35:3348), as its published code: per layer, the SNF affinity (on squared
# distances) kept for each sample's k = samples / 6 nearest neighbours, rows scaled to sum 1, made symmetric; the layers'
# graphs averaged over the layers two samples are both in; spectral clustering. data.list: features x samples, each
# layer with its own samples. Returns the samples x samples graph over every sample of any layer.
.nemo.graph <- function(data.list){
  smp <- unique(unlist(lapply(data.list, colnames)));
  S <- N <- matrix(0, length(smp), length(smp), dimnames = list(smp, smp));
  for(X in data.list){
    s <- colnames(X); k <- min(max(2, round(length(s) / 6)), length(s) - 1);
    A <- SNFtool::affinityMatrix(SNFtool::dist2(t(X), t(X)), k, 0.5);
    A <- t(apply(A, 1, function(a){ a[a < sort(a, decreasing = TRUE)[k]] <- 0; a / sum(a) }));
    S[s, s] <- S[s, s] + A + t(A); N[s, s] <- N[s, s] + 1;
  }
  W <- S / N;
  W[N == 0] <- mean(W[N > 0 & lower.tri(W)]);   # two samples that share no layer
  W;
}

# The layers (data.list, features x shared samples; sel.nms their datasets) plus, with partial sample overlap, each
# layer's samples outside the shared set (those with metadata column sub[1] = sub[2], when given): NEMO clusters them
# too, from the layers they are in (the clustering page, the Integration Explorer's NEMO factors).
.nemo.input <- function(data.list, sel.nms, rdt, sub = NULL){
  if(!.partial.overlap(rdt)) return(data.list);
  ma <- .meta.all(rdt);
  key <- function(x) gsub("[[:cntrl:]]|[^[:ascii:]]", "_", x, perl = TRUE);   # reduce.dimension's feature names
  Map(function(X, nm){
    ds <- readDataset(nm); ex <- setdiff(ds$extra.samples, colnames(X));
    if(length(sub) == 2) ex <- ex[ex %in% rownames(ma) & as.character(ma[match(ex, rownames(ma)), sub[1]]) %in% sub[2]];
    if(!length(ex)) return(X);
    L <- as.matrix(.block.weighted(.layer.data(ds, rdt), ds));
    r <- match(key(rownames(X)), key(rownames(L)));
    if(anyNA(r)) return(X);
    L <- L[r, intersect(ex, colnames(L)), drop = FALSE];
    # shortcut: removal of technical effects (.int.data) covers the shared samples only; extend it if a study needs both
    cbind(as.matrix(X), L[, colSums(!is.finite(L)) == 0, drop = FALSE]);
  }, data.list, sel.nms);
}

ComputeNEMO <- function(clusterNum = "-1"){
  reductionSet <- .get.rdt.set();
  inp <- .clust.input(reductionSet);
  if(is.null(inp)) return(0);
  reductionSet$omicstype <- inp$sel.nms;
  W <- .nemo.graph(lapply(.nemo.input(inp$data.list, inp$sel.nms, reductionSet, reductionSet$clustSubset), as.matrix));
  res <- estimateClusters(W, 2:10);
  sc <- setNames(res$gaps * (2:10), 2:10);   # NEMO's rule: each eigengap times its number of clusters
  clusterNum <- as.numeric(clusterNum);
  if(clusterNum == -1){
    C <- as.integer(names(sc)[which.max(sc)]);
    reductionSet$clustK <- list(k = C, by = paste0("NEMO's eigengap", .k.close(C, sc)));
  }else{
    C <- clusterNum;
    reductionSet$clustK <- list(k = C, by = "user");
  }
  group <- setNames(SNFtool::spectralClustering(W, C), rownames(W));
  shared <- colnames(inp$data.list[[1]]);
  reductionSet$clusterAssignments$nemo <- group;
  reductionSet$clustType <- "NEMO";
  reductionSet$clustVec <- .clust.full(unname(group[shared]), inp$keep);
  reductionSet$clustRes <- res;
  reductionSet$clustDistMat <- W;
  reductionSet$clustNmi <- .calNMI(group[shared], inp$cls);
  reductionSet$clustExtra <- group[setdiff(names(group), shared)];   # samples in only some layers: the downloaded table
  reductionSet$dataSet$clust.meta.types <- c("disc", reductionSet$dataSet$meta.types);
  names(reductionSet$dataSet$clust.meta.types)[1] <- "Cluster";
  res.table <- data.frame(Cluster = reductionSet$clustVec, reductionSet$dataSet$meta.info);
  ex <- reductionSet$clustExtra;
  if(length(ex)){
    ma <- .meta.all(reductionSet);
    res.table <- rbind(res.table, data.frame(Cluster = unname(ex), ma[match(names(ex), rownames(ma)), , drop = FALSE], row.names = names(ex)));
  }
  write.csv(res.table, "nemo_clustering_results.csv");
  reductionSet$clustResTable <- res.table;
  .set.rdt.set(reductionSet);
  return(1)
}

# Normalised mutual information of two groupings: I(x, y) / sqrt(H(x) H(y)), 0 when one of them has a single group
.calNMI <- function(x, y){
  p <- prop.table(table(as.character(x), as.character(y)));
  H <- function(q){ q <- q[q > 0]; -sum(q * log2(q)) };
  hx <- H(rowSums(p)); hy <- H(colSums(p));
  if(!is.finite(hx * hy) || hx * hy <= 0) return(0);
  max(0, (hx + hy - H(p)) / sqrt(hx * hy))
}

ComputeSilhouette <-function(type){
  
  sel.inx <- mdata.all==1;
  sel.nms <- names(mdata.all)[sel.inx];
  
  data.list <- list()
  for(i in 1:length(sel.nms)){
    dat = readDataset(sel.nms[i])
    data.list[[i]] <- .int.data(dat)
  }
  
  library(cluster)
  reductionSet <- .get.rdt.set();
  clusterVec <- reductionSet$clustVec
  # function to compute average silhouette for k clusters
  if(type == "spectrum"){
    clustMatrix <- reductionSet$clustRes$similarity_matrix
  }else if(type == "snf"){
    clustMatrix <- reductionSet$clustDistMat
  }
  
  ss1 <- cluster::silhouette(clusterVec, daisy(t(data.list[[1]])))
  ss2 <- cluster::silhouette(clusterVec, daisy(t(data.list[[2]])))
  
  return(list(ss1,ss2))
}


PlotDiagnostic <- function(alg, imgName, dpi=72, format="png"){
  dpi <- as.numeric(dpi);
  imgNm <- paste(imgName, "dpi", dpi, ".", format, sep="");
  res <- if(dpi == 72) 144 else dpi;   # shortcut: the 72-dpi screen image has twice the pixels, shown at half size (sharp text); a real dpi option would replace it
  load_cairo();
  sel.inx <- mdata.all==1;
  sel.nms <- names(mdata.all)[sel.inx];
  reductionSet<-.get.rdt.set();
  
  Cairo(file=imgNm, width=7, height=4.5, type=format, unit="in", bg="white", dpi=res);
  if(alg == "spectrum"){
    if(!is.null(reductionSet$clustRes$eigenvector_analysis)){
      plotEig(length(unique(na.omit(reductionSet$clustVec))), reductionSet$clustRes$eigenvector_analysis[,2]);
    }else{
      plotEig(length(unique(na.omit(reductionSet$clustVec))), reductionSet$clustRes$eigensystem$values[1:10]);
    }
  }else if(alg == "perturbation"){
    
    res <- reductionSet$clustRes
    library(ggpubr)
    load_ggplot();
    xlabel="Number of clusters"
    ylabel="AUC"
    auc1 <- res$dataTypeResult[[1]]$Discrepancy$AUC[-1]
    auc.df1 <- data.frame(K=seq.int(length(auc1))+1, evals=auc1)
    auc2 <- res$dataTypeResult[[2]]$Discrepancy$AUC[-1]
    auc.df2 <- data.frame(K=seq.int(length(auc2))+1, evals=auc2)
    auc.df1$evals2 = auc.df2$evals
    colnames(auc.df1) = c("K", sel.nms[[1]], sel.nms[[2]])
    library("tidyverse")
    df <- auc.df1 %>%
      select(K,  sel.nms[[1]], sel.nms[[2]]) %>%
      gather(key = "variable", value = "value", -K)
    p1 <- ggplot(df, aes(x = K, y = value)) + 
      geom_point(aes(color = variable), size=2) + 
      geom_line(aes(color = variable)) + 
      geom_vline(xintercept = length(unique(res$cluster1)),linetype="dashed")+ xlab(xlabel) + 
      ylab(ylabel) +
      theme_bw()
    print(p1)
  }else if(alg %in% c("snf", "nemo")){
    #res <- ComputeSilhouette("snf");
    
    #sp2 <- fviz_silhouette(res[[2]], titlenm=sel.nms[[2]])+
    #theme(axis.title.y=element_blank())
    #lims <- layer_scales(sp2)$y$get_limits()
    
    #sp1 <- fviz_silhouette(res[[1]], titlenm=sel.nms[[1]])+ ylim(lims)+
    #theme(legend.position="none")
    
    #fig.list.sub<-list();
    #fig.list.sub[[1]] <- sp1
    #fig.list.sub[[2]] <- sp2
    
    #p11 <- ggarrange(plotlist=fig.list.sub, ncol = 2, nrow = 1)
    #fig.list[[1]] <- p11
    #fig.list[[1]] <-  function(){plotEig(length(unique(na.omit(reductionSet$clustVec))), reductionSet$clustRes$eigs)}
    #p1 <- ggarrange(plotlist=fig.list, ncol = 1, nrow = 1)
    plotEig(length(unique(na.omit(reductionSet$clustVec))), reductionSet$clustRes$eigs)
  }else if(alg == "kmeans"){
    # each cluster's between-cluster sum of squares over the total: together, the share of variance the K clusters explain
    fr <- 100 * reductionSet$clustRes$frac_explained;
    par(mar = c(4, 4.5, 2, 1));
    barplot(fr, names.arg = seq_along(fr), col = "#2b6cb0", border = NA, las = 1, xlab = "Cluster", ylab = "% of the total variance",
            main = sprintf("The %d clusters explain %.0f%% of the variance", length(fr), sum(fr)), cex.main = 0.9, font.main = 1);

 }
  dev.off();
  
  infoSet <- readSet(infoSet, "infoSet");
  infoSet$imgSet$diagnostic_components <- imgNm;
  saveSet(infoSet);
  return(1);
}


PlotHeatmapDiagnosticPca <- function(imgNm, dpi=72, format="png",type="spectrum"){
  load_cairo();
  load_ggplot();
  dpi<-as.numeric(dpi)
  imgNm <- paste(imgNm, "dpi", dpi, ".", format, sep="");
  
  sel.nms <- names(mdata.all)
  data.list <- list()
  for(i in 1:length(sel.nms)){
    dat = readDataset(sel.nms[i])
    data.list[[i]] <- .int.data(dat)
  }
  reductionSet <- .get.rdt.set();
  
  fig.list <- list();
  result <- reductionSet$clustRes
  clust <- reductionSet$clustVec
  
  fig.list <- list()
  for(i in 1:length(sel.nms)){
   # print(sel.nms[i])
    dataSet = readDataset(sel.nms[i])
    x <- .int.data(dataSet)
    pca <- prcomp(t(na.omit(x)));
    imp.pca<-summary(pca)$importance;
    xlabel <- paste0("PC1"," (", 100*round(imp.pca[2,][1], 3), "%)")
    ylabel <- paste0("PC2"," (", 100*round(imp.pca[2,][2], 3), "%)")
    names <- colnames(x);
    pca.res <- as.data.frame(pca$x);
    pca.res <- pca.res[,c(1,2)]
    
    xlim <- GetExtendRange(pca.res$PC1);
    ylim <- GetExtendRange(pca.res$PC2);
    
    Factor <- as.factor(clust)
    pca.rest <- pca.res
    pca.rest$Cluster <- Factor
    pca.rest$names <- rownames(pca.res)
    Conditions = as.factor(dataSet$cls)
    pca.rest$Conditions <- Conditions
    
    pcafig <- ggplot(pca.rest, aes(x=PC1, y=PC2,  color=Cluster, shape=Conditions)) +
      geom_point(size=3, alpha=0.5) + 
      xlim(xlim) + ylim(ylim) + xlab(xlabel) + ylab(ylabel) +
      theme_bw()
    fig.list[[i]] <- pcafig
    
    pcafigcls <- ggplot(pca.rest, aes(x=PC1, y=PC2,  color=Conditions)) +
      geom_point(size=3, alpha=0.5) + 
      xlim(xlim) + ylim(ylim) + xlab(xlabel) + ylab(ylabel) +
      theme_bw()
    if(i == 1){
      
      #fig.list[[3]] <- pcafigcls
    }else if( i == 2){
      #fig.list[[4]] <- pcafigcls
    }
  }
  h <- 6*round(length(fig.list)/2)
  Cairo(file=imgNm, width=14, height=h, type=format, bg="white", unit="in", dpi=dpi);
  library("ggpubr")
  p1 <- ggarrange(plotlist=fig.list, ncol = 2, nrow = round(length(fig.list)/2), labels=sel.nms)
  print(p1)
  dev.off();
}


# number of clusters of the last clustering, how it was chosen ("user", or the data-driven rule), its method and layers, for the pages
GetClusterK <- function(){
  rdt <- .get.rdt.set(); ck <- rdt$clustK;
  if(is.null(ck)) return(c("0", "user"));
  sub <- rdt$clustSubset; cv <- rdt$clustVec;
  ex <- if(identical(rdt$clustType, "NEMO")) length(rdt$clustExtra) else 0;
  c(as.character(ck$k), ck$by, if(is.null(rdt$clustType)) "" else rdt$clustType, paste(rdt$omicstype, collapse = ", "),
    paste0(if(length(sub) == 2) sprintf("samples with %s = %s (%d of %d)", sub[1], sub[2], sum(!is.na(cv)), length(cv)) else "all samples",
           if(ex > 0) sprintf(", and %d more that are in only some layers (their clusters are in the downloaded table)", ex) else ""));
}
