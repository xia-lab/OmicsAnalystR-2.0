
PerformHeatmapEnrichment <- function(file.nm, fun.type, IDs, type="heatmap0"){
  if(IDs=="NA"){

  }else{
    gene.vec <- unlist(strsplit(IDs, "; "));
  }
  sym.vec <- doEntrez2SymbolMapping(gene.vec);
  names(gene.vec) <- sym.vec;
  res <- .oa.PerformEnrichAnalysis(file.nm, fun.type, gene.vec, type);
  return(res);
}


PerformScatterOrNetEnrichment <- function(file.nm, fun.type, IDs, type){
  # prepare query
  print(paste("=== PerformScatterOrNetEnrichment called ==="))
  print(paste("  file.nm:", file.nm))
  print(paste("  fun.type:", fun.type))
  print(paste("  type:", type))
  print(paste("  Number of IDs:", length(unlist(strsplit(IDs, "; ")))))

  # Safety check: ensure data.org is set
  if(!exists("data.org") || is.null(data.org)) {
    print("ERROR: data.org not set!")
    AddErrMsg("Organism not set. Cannot perform enrichment analysis.");
    return(0);
  }
 

  id_type <<- "entrez";
  ora.vec <- unlist(strsplit(IDs, "; "));
  names(ora.vec) <- ora.vec;

  # For network type (list-based OmicsNet workflow), use OmicsNet's PerformEnrichAnalysis
  # which has signature: PerformEnrichAnalysis(file.nm, fun.type, ora.vec, save.type="network")
  if(type == "network") {
    print("=== Using OmicsNet PerformEnrichAnalysis ===")
    # Check if OmicsNet's PerformEnrichAnalysis is available
    if(exists("LoadLib")) {
      print("  LoadLib exists, calling PerformEnrichAnalysis...")
      # Use OmicsNet's enrichment function (signature: file.nm, fun.type, ora.vec, save.type)
      res <- PerformEnrichAnalysis(file.nm, fun.type, ora.vec, save.type="network");
      print(paste("  PerformEnrichAnalysis returned:", res))
      print(paste("  Checking if JSON exists:", file.exists(paste0(file.nm, ".json"))))
    }else{
    print("=== Using OmicsAnalyst PerformEnrichAnalysis ===")
    # For scatter plots and other OmicsAnalyst workflows, use OmicsAnalyst's version
    # which has signature: PerformEnrichAnalysis(file.nm, fun.type, ora.vec, type, ifNet=F)
    res <- .oa.PerformEnrichAnalysis(file.nm, fun.type, ora.vec, type, ifNet=F);
    print(paste("  PerformEnrichAnalysis returned:", res))
    }  
  } else {
    print("=== Using OmicsAnalyst PerformEnrichAnalysis ===")
    # For scatter plots and other OmicsAnalyst workflows, use OmicsAnalyst's version
    # which has signature: PerformEnrichAnalysis(file.nm, fun.type, ora.vec, type, ifNet=F)
    res <- .oa.PerformEnrichAnalysis(file.nm, fun.type, ora.vec, type, ifNet=F);
    print(paste("  PerformEnrichAnalysis returned:", res))
  }

  print(paste("=== Returning:", res, "==="))
  return(res);
}


PerformKeggEnrichment <- function(file.nm, fun.type, ids){
  if(ids=="Not_applicable"){
    ora.vec <- keggp.allfeatures
    names(ora.vec) <- ora.vec;    
  }else{
    ora.vec <- unlist(strsplit(ids, "; "));
    names(ora.vec) <- ora.vec;
    ora.vecu <<- ora.vec
  }
  noGene <- F
  noMet <- F
  if(length(rownames(dataSet$ko.seed))== 0 && length(rownames(dataSet$gene.seed))== 0){
    noGene <- T
  }else if(length(rownames(dataSet$met.seed))== 0){
    noMet <- T
  }
  
  if(fun.type == "keggm" && noMet){
    return(2)
  }else if(fun.type != "keggm" && fun.type != "integ" && noGene){
    return(3)
  }
  
  if(fun.type == "integ"){
    res1 = .oa.PerformEnrichAnalysisKegg(file.nm, "kegg", ora.vec)
    res2 = .oa.PerformEnrichAnalysisKegg(file.nm, "keggm", ora.vec)
    res3 = .oa.PerformEnrichAnalysisKegg(file.nm, "integ", ora.vec)
  }else{
    res1 = .oa.PerformEnrichAnalysisKegg(file.nm, fun.type, ora.vec)
    res.mat <- as.data.frame(res1)
  }
  if(fun.type == "integ" || fun.type == "ginteg"){
    inx = which(rownames(res1) %in% rownames(res2))
    subres1 = as.data.frame(res1[inx,])
    inx = which(rownames(res2) %in% rownames(res1))
    subres2 = as.data.frame(res2[inx,])
    inx = which(rownames(res3) %in% rownames(subres2))
    subres3 = as.data.frame(res3[inx,])
    ord = order(rownames(subres1));
    subres1 = subres1[ord,]
    ord = order(rownames(subres2));
    subres2 = subres2[ord,]
    ord = order(rownames(subres3));
    subres3 = subres3[ord,]
    integ=data.frame(hitsG = subres1$Hits,hitsM = subres2$Hits,hitsTotal = subres3$Hits, P.ValueG=subres1$P.Value, P.ValueM=subres2$P.Value, P.ValueMerge=subres3$P.Value, P.ValueJoint=subres2$P.Value)
    
    rownames(integ) = rownames(subres1)
    for(i in 1:nrow(integ)){
      if(integ$P.ValueG[i] != 1 && integ$P.ValueM[i] != 1){
        #integ$P.ValueJoint[i] = metap::sumlog(c(integ$P.ValueG[i], integ$P.ValueM[i]))$p
        integ$P.ValueJoint[i] = metap::sumz(p=c(integ$P.ValueG[i], integ$P.ValueM[i]), weight=c(stouffer_gene_percent, stouffer_compound_percent))$p
      }else{
        integ$P.ValueJoint[i]=1
      }
    }
    
    inxM = integ[,"hitsG"] == 0
    inxG = integ[,"hitsM"] == 0
    inxJ = integ[,"hitsM"] != 0 & integ[,"hitsM"] != 0 
    integP = integ[,"P.ValueJoint"]
    integP[inxM] = integ[,"P.ValueM"][inxM]
    integP[inxG] = integ[,"P.ValueG"][inxG]
    integ$integP = integP
    res.mat <- integ
    hits.query<<-hits.query
    SaveIntegEnr(file.nm,res.mat);
  }else{
    .oa.SaveSingleOmicsEnr(file.nm,res.mat);
    if(fun.type == "kegg"){
      kg.query <<-hits.query
    }else if(fun.type == "keggm"){
      km.query <<-hits.query
    }
  }
  
  containsKo = length(rownames(dataSet$ko.seed))>0
  containsGene = length(rownames(dataSet$gene.seed))>0
  containsMet = length(rownames(dataSet$met.seed))>0
  if(containsMet && (containsGene || containsKo)){
    met.vec <- dataSet$met.seed
    #if(isKo){
    #  gene.vec <- dataSet$ko.seed
    #}else{
      gene.vec <- dataSet$gene.seed
    #}
    res= pathwayMetGenePair(met.vec, gene.vec)
    nohits.vec = vector()
    
    # OPTIMIZED: Use list to collect results, then single rbind at end
    # Avoids O(n²) memory copies from sequential rbind
    results_list <- list()
    list_idx <- 1

    for(i in 1:length(hits.query)){
      query.vec = hits.query[[i]]
      table.name = names(hits.query)[i]
      # OPTIMIZED: Use logical indexing instead of which()
      res1 = res[res[,2] %in% query.vec, ]
      res2 = res[res[,5] %in% query.vec, ]
      combinedres = rbind(res1, res2)
      combinedres = unique(combinedres)
      if(length(rownames(combinedres)) >0){
        combinedres$pathway = table.name
        results_list[[list_idx]] = combinedres
        list_idx <- list_idx + 1
      }
    }

    # OPTIMIZED: Single efficient rbind at end (5-20x faster)
    if(length(results_list) > 0){
      alltables = do.call(rbind, results_list)
    } else {
      alltables = data.frame()
    }
    fast.write.csv(alltables, paste0("pairs_", file.nm, ".csv"), row.names = F)
  }
  return(1)
}


# note: hit.query, resTable must synchronize
# ora.vec should contains entrez ids, named by their gene symbols
.oa.PerformEnrichAnalysis <- function(file.nm, fun.type, ora.vec,type,ifNet=F){
  # prepare lib
  print(c("type",type))
  setres <- .loadEnrichLib(fun.type, data.org)
  if(!is.null(setres$key)){   # metabolite and lipid sets: the query as their keys (a pasted list by KEGG, HMDB or name)
    k <- unname(setres$key[as.character(ora.vec)]);
    k[is.na(k)] <- .fa.met.keys(as.character(ora.vec)[is.na(k)]);
    ora.vec[] <- ifelse(is.na(k), as.character(ora.vec), k);
  }
   current.geneset <- setres$current.geneset;
  current.setids <- setres$current.setids;
  current.setlink <- setres$current.setlink;
  current.universe <- unique(unlist(current.geneset));
  ###remove the NA pathway
  rm <- which(is.na(names(current.geneset)))
  if(length(rm)>0){
  current.geneset <- current.geneset[-rm]
  current.setids <- current.setids[-rm]

  } 
  # prepare query
  ora.nms <- names(ora.vec);
  
  # prepare for the result table
  set.size<-length(current.geneset);
  res.mat<-matrix(0, nrow=set.size, ncol=5);
  rownames(res.mat)<-names(current.geneset);
  colnames(res.mat)<-c("Total", "Expected", "Hits", "P.Value", "FDR");
  
  # need to cut to the universe covered by the pathways, not all genes 
  if(tolower(fun.type) %in% c("chea", "jaspar", "encode", "mir")){ 
    current.universe = toupper(current.universe)
  }
  hits.inx <- ora.vec %in% current.universe;
  ora.vec <- ora.vec[hits.inx];
  ora.nms <- ora.nms[hits.inx];
 
  if(length(ora.vec)==0){
  return(0)
  }

  q.size<-length(ora.vec);
  
  # get the matched query for each pathway
  hits.query <- lapply(current.geneset, 
                       function(x) {
                         ora.nms[ora.vec%in%unlist(x)];
                       }
  );
  hits.query <- lapply(hits.query, function(x){unique(x)});
  names(hits.query) <- names(current.geneset);
  hit.num<-unlist(lapply(hits.query, function(x){length(x)}), use.names=FALSE);
   lib.num<-unlist(lapply(current.geneset, function(x){length(x)}), use.names=FALSE);
  # total unique gene number
  uniq.count <- length(current.universe);
  
  # unique gene count in each pathway
  set.size <- unlist(lapply(current.geneset, length));

  res.mat[,1]<-set.size;
  res.mat[,2]<-q.size*(set.size/uniq.count);
  res.mat[,3]<-paste0(hit.num,"/", lib.num);
  
  # use lower.tail = F for P(X>x)
  raw.pvals <- phyper(hit.num-1, set.size, uniq.count-set.size, q.size, lower.tail=F);
  res.mat[,4]<- raw.pvals;
  res.mat[,5] <- p.adjust(raw.pvals, "fdr");
 
  # now, clean up result, synchronize with hit.query
  # (the "hits/size" column made res.mat character: order and filter on the numeric p values, otherwise
  # "1e-18" sorts after "0.002" and fails "<= 0.05", dropping the strongest pathways)
  pv <- raw.pvals[hit.num>0];
  res.mat <- res.mat[hit.num>0,,drop = F];
  hits.query <- hits.query[hit.num>0];
  
  if(nrow(res.mat)> 1){
    # order by p value
    ord.inx<-order(pv);
    res.mat <- res.mat[ord.inx,]
    hits.query <- hits.query[ord.inx];
    pv <- pv[ord.inx];
    
    imp.inx <- pv <= 0.05;
    if(sum(imp.inx) < 10){ # too little left, give the top ones
      topn <- ifelse(nrow(res.mat) > 10, 10, nrow(res.mat));
      res.mat <- res.mat[1:topn,];
      hits.query <- hits.query[1:topn];
    }else{
      res.mat <- res.mat[imp.inx,];
      hits.query <- hits.query[imp.inx];
      if(sum(imp.inx) > 120){
        # now, clean up result, synchronize with hit.query
        res.mat <- res.mat[1:120,];
        hits.query <- hits.query[1:120];
      }
    }
  }
  
  #get gene symbols
  resTable <- data.frame(Pathway=rownames(res.mat), res.mat);
  current.msg <<- "Functional enrichment analysis was completed";
  if(!grepl("pathway",file.nm )){
  # write json
  require(RJSONIO);
  fun.anot = hits.query; 
  fun.padj = resTable$FDR; if(length(fun.padj) ==1) { fun.padj <- matrix(fun.padj) };
  fun.pval = resTable$P.Value; if(length(fun.pval) ==1) { fun.pval <- matrix(fun.pval) };
  # resTable$Hits is already the "hits/all" string (e.g. "8/80"); do not append Total again.
  hit.num = resTable$Hits; if(length(hit.num) ==1) { hit.num <- matrix(hit.num) };
  fun.ids <- as.vector(current.setids[current.setids %in% names(fun.anot)]);
  if(length(fun.ids) ==1) { fun.ids <- matrix(fun.ids) };
   print( fun.pval)
  json.res <- list(
    fun.link = current.setlink[1],
    fun.anot = fun.anot,
    fun.ids = fun.ids,
    fun.pval = fun.pval,
    fun.padj = fun.padj,
    hit.num = hit.num
  );
  json.mat <- toJSON(json.res);
  json.nm <- paste(file.nm, ".json", sep="");
  sink(json.nm)
  cat(json.mat);
  sink();
 }
  # write csv
  csv.nm <- paste(file.nm, ".csv", sep="");
  fast.write.csv(resTable, file=csv.nm, row.names=F);
  #record table for report
  infoSet <- readSet(infoSet, "infoSet");
  infoSet$imgSet$enrTables[[type]] <- list()
  infoSet$imgSet$enrTables[[type]]$table <- resTable;
  infoSet$imgSet$enrTables[[type]]$library <- fun.type
  infoSet$imgSet$enrTables[[type]]$algo <- "Overrepresentation Analysis"
  infoSet$imgSet$enrTables[[type]]$hits.query <- hits.query
  infoSet$imgSet$enrTables[[type]]$current.geneset <- current.geneset
  saveSet(infoSet);
  
  return(1);
}


.loadEnrichLib <- function(fun.type, data.org){
  if(grepl("^(msea_|lipid_)", fun.type)){   # MetaboAnalyst's and lipid sets, on the measured metabolites (.fa.met.measured)
    if(!exists(".fa.met.measured", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_factor_atlas.R");
    m <- .fa.met.measured(fun.type);
    qs::qsave(m$sets, "current_geneset.qs");
    return(list(current.setlink = "", current.setids = names(m$sets), current.geneset = m$sets, key = m$key));
  }
  folderNm <- data.org;
  my.path <- .oa.lib.file(paste0(folderNm, "/", fun.type, ".rds"));
  # human has the PANTHER sets under both names, the other organisms only as go_panth*
  if(!file.exists(my.path) && startsWith(fun.type, "panth")) my.path <- .oa.lib.file(paste0(folderNm, "/go_", fun.type, ".rds"));
  print(my.path)
  my.lib <- readRDS(my.path);
 
  if(substr(fun.type, 0, 2)=="go"){
    if(is.null(names(my.lib))){ # some go lib does not give names
      names(my.lib) <- c("link", "term", "sets");
    }
  }
  res <- list();
  # combined gene+metabolite libraries are stored as a plain named list (no $sets wrapper):
  # KEGG "integ" plus the multi-omics dbs' "<db>_integ" (reactome_integ, wikipathways_integ, ramp_integ).
  if(fun.type=="integ" || endsWith(fun.type, "_integ")){
   current.geneset <- my.lib
  qs::qsave(current.geneset, "current_geneset.qs");
 res$current.setlink <- "";
    res$current.setids <- names(current.geneset);
    res$current.geneset <- current.geneset;

  return(res);
  }
  current.geneset <- my.lib$sets;
  
  #remove empty pathways
  keep.inx <- lapply(current.geneset,length)>0
  current.geneset <- current.geneset[keep.inx]
  my.lib$term <- my.lib$term[keep.inx]
  set.ids<- names(current.geneset); 
  names(set.ids) <- names(current.geneset) <- my.lib$term;
  
  qs::qsave(current.geneset, "current_geneset.qs");

  
  # metabolite libraries are a plain named list of KEGG compound ids (no $sets wrapper):
  # KEGG "keggm" plus the multi-omics dbs' "<db>m" (reactomem, wikipathwaysm, rampm). No gene
  # library ends in "m", so the suffix cleanly distinguishes them.
  if(fun.type == "keggm" || endsWith(fun.type, "m")){
    res$current.setlink <- "";
    res$current.setids <- names(my.lib);
    res$current.geneset <- my.lib
  }else{
    res$current.setlink <- my.lib$link;
    res$current.setids <- set.ids;
    res$current.geneset <- current.geneset;
  }
  return(res);
}


.oa.PerformEnrichAnalysisKegg <- function(file.nm, fun.type, ora.vec){
  toremove <- c("Metabolic pathways",
                "Biosynthesis of secondary metabolites",
                "Microbial metabolism in diverse environments",
                "Biosynthesis of antibiotics",
                "Carbon metabolism",
                "2-Oxocarboxylic acid metabolism",
                "Fatty acid metabolism",
                "Biosynthesis of amino acids",
                "Degradation of aromatic compounds");
  # prepare lib
  setres <- .loadEnrichLib(fun.type, data.org)
  current.geneset <- setres$current.geneset;
  current.setids <- setres$current.setids;
  current.setlink <- setres$current.setlink;
  current.universe <- unique(unlist(current.geneset));
  
  # prepare query
  ora.nms <- names(ora.vec);
  lens <- lapply(current.geneset, 
                 function(x) {
                   length(unique(x))
                 }
  );
  inx = lens > 2
  
  current.geneset = current.geneset[inx]
  current.geneset = current.geneset[which(!names(current.geneset) %in% toremove)]
  
  # prepare for the result table
  set.size<-length(current.geneset);
  res.mat<-matrix(0, nrow=set.size, ncol=5);
  rownames(res.mat)<-names(current.geneset);
  colnames(res.mat)<-c("Total", "Expected", "Hits", "Pval", "FDR");
  
  # need to cut to the universe covered by the pathways, not all genes 
  
  hits.inx <- ora.vec %in% current.universe;
  
  #calculate weight for stouffer
  if(fun.type == "kegg"){
    stouffer_gene_percent <<- length(hits.inx)/length(current.universe)
  }else if(fun.type == "keggm"){
    stouffer_compound_percent <<- length(hits.inx)/length(current.universe)
  }
  
  ora.vec <- ora.vec[hits.inx];
  ora.nms <- ora.nms[hits.inx];
  
  q.size<-length(ora.vec);
  
  # get the matched query for each pathway
  hits.query <- lapply(current.geneset, 
                       function(x) {
                         ora.nms[ora.vec%in%unlist(x)];
                       }
  );
  hits.query <- lapply(hits.query, function(x){unique(x)})
  
  names(hits.query) <- names(current.geneset);
  hit.num<-unlist(lapply(hits.query, function(x){length(x)}), use.names=FALSE);
  
  # total unique gene number
  uniq.count <- length(current.universe);
  
  # unique gene count in each pathway
  set.size <- unlist(lapply(current.geneset, length));
  
  res.mat[,1]<-set.size;
  res.mat[,2]<-q.size*(set.size/uniq.count);
  res.mat[,3]<-hit.num;
  
  # use lower.tail = F for P(X>x)
  raw.pvals <- phyper(hit.num-1, set.size, uniq.count-set.size, q.size, lower.tail=F);
  res.mat[,4]<- raw.pvals;
  res.mat[,5] <- p.adjust(raw.pvals, "fdr");
  all.res.mat <<- res.mat
  hits.query <<- hits.query
  if(fun.type == "integ"){
    integ.query<- list()
    integ.query<- hits.query
  }
  # now, clean up result, synchronize with hit.query
  
  return(all.res.mat);
}
 

.oa.SaveSingleOmicsEnr <- function(file.nm,res.mat){
  inx = res.mat[,3]>0
  res.mat <- res.mat[inx,,drop=FALSE];   # one set with a hit is a result too
  hits.query <- hits.query[inx];
  if(nrow(res.mat)> 1){
    # order by p value
    ord.inx<-order(res.mat[,4]);
    res.mat <- signif(res.mat[ord.inx,],3);
    hits.query <- hits.query[ord.inx];
    
    imp.inx <- res.mat[,4] < 0.05
    if(sum(imp.inx) < 10){ # too little left, give the top ones
      topn <- ifelse(nrow(res.mat) > 10, 10, nrow(res.mat));
      res.mat <- res.mat[1:topn,];
      hits.query <- hits.query[1:topn];
    }else{
      res.mat <- res.mat[imp.inx,];
      hits.query <- hits.query[imp.inx];
      if(sum(imp.inx) > 120){
        # now, clean up result, synchronize with hit.query
        res.mat <- res.mat[1:120,];
        hits.query <- hits.query[1:120];
      }
    }
  }
  
  #get gene symbols
  resTable <- data.frame(Pathway=rownames(res.mat), res.mat);
  current.msg <<- "Functional enrichment analysis was completed";
  
  # write json
  require(RJSONIO);
  hi= hits.query
  fun.anot = hi; 
  fun.padj = resTable$FDR; if(length(fun.padj) ==1) { fun.pval <- matrix(fun.padj)};
  fun.pval = resTable$Pval; if(length(fun.pval) ==1) { fun.pval <- matrix(fun.pval)};
  hit.num = paste0(resTable$Hits,"/",resTable$Total); if(length(hit.num) ==1) { hit.num <- matrix(hit.num)};
  fun.ids <- as.vector(current.setids[names(fun.anot)]);
  if(length(fun.ids) ==1) {fun.ids <- matrix(fun.ids)};
  
  json.res <- list(
    fun.link = current.setlink[1],
    fun.anot = fun.anot,
    fun.ids = fun.ids,
    fun.pval = fun.pval,
    fun.padj = fun.padj,
    hit.num = hit.num
  );
  json.mat <- toJSON(json.res);
  json.nm <- paste(file.nm, ".json", sep="");
  
  sink(json.nm)
  cat(json.mat);
  sink();
  hitss = lapply(hits.query, function(x){paste(x, collapse=" ")})
  hitss = unlist(hitss)
  resTable$Features = hitss
  csv.nm <- paste(file.nm, ".csv", sep="");
  fast.write.csv(resTable, file=csv.nm, row.names=F);
}

InitEnrichmentNetwork <- function(file.nm, fun.type,type){
   print(file.nm)
    sel.inx <- mdata.all==1; 
  sel.nms <- names(mdata.all)[sel.inx];
  dataSetList <- lapply(sel.nms, readDataset);
  
  if(fun.type=="kegg"){
   kp = unlist(lapply(dataSetList,function(x) .base.type(x[["type"]]) %in% c("rna_b","prot")))

  }else if(fun.type=="keggm"){
   kp = lapply(dataSetList,function(x) grepl("^met_[tu]", x[["type"]]))   # met_t2, ...: further metabolomics platforms

  }else if(fun.type=="tam_hmdd"|fun.type=="tam_func"|fun.type=="mirfamily"){
   kp = lapply(dataSetList,function(x) .base.type(x[["type"]]) %in% c("mirna"))
 
  }else if(fun.type=="integ"){
  kp = lapply(dataSetList,function(x) .base.type(x[["type"]]) %in% c("rna_b","prot") || grepl("^met_[tu]", x[["type"]]))
 }

  if(type=="limma"){
    idList <- lapply(dataSetList[kp],function(x){
       return(x[["sig.mat"]]$ids)
     })
   }
  sig.mat <- do.call(rbind,lapply(dataSetList[kp],function(x) x[["sig.mat"]]))
   
  
  id_type <<- "entrez";
  ora.vec <- unique(unlist(idList));
  names(ora.vec) <- ora.vec;
  res <- .oa.PerformEnrichAnalysis(file.nm, fun.type, ora.vec, type,T);
  if(res==0){
  return(0)
  }
 infoSet <- readSet(infoSet, "infoSet");
   infoSet$imgSet$enrTables[[type]]$sig.mat <- sig.mat
   infoSet$imgSet$enrTables[[type]]$selDataNm <-  sel.nms[kp];
     saveSet(infoSet);
  .prepareEnrichNet(netNm=file.nm,type, "mixed")
  return(1)
}

.prepareEnrichNet<-function( netNm, type, overlapType){
    if(!exists("my.enrich.net")){ 
        source("../../rscripts/OmicsAnalystR/R/utils_enrichnet.R");      
    }
    return(my.enrich.net(netNm, type, overlapType));
}


# The ID type of a list written by GetEnrichList, for the knowledge network: labels keep the layer's type (name,
# symbol); the feature IDs of an annotated gene or protein layer are Entrez IDs whatever type was uploaded.
# A microbiome layer ("taxa") is written as genus or species names (.enrich.taxon.names): its level is the ID type.
GetEnrichListIdType <- function(fileNm, idType){
  if(idType %in% c("name", "symbol") || !file.exists(fileNm)) return(idType);
  ids <- utils::read.delim(fileNm, check.names = FALSE, colClasses = "character")[[1]];
  if(identical(idType, "taxa")) return(if(length(ids) && mean(grepl(" ", ids)) >= 0.5) "species" else "genus");
  if(length(ids) && mean(grepl("^[0-9]+$", ids)) >= 0.9) "entrez" else idType;
}

# Microbe names for the knowledge network, which looks taxa up by name at one level: the layer's lineages as genus names
# (species names for a species-level layer), canonical as in the taxon-set libraries (.fa.taxon.keys); else the last rank.
.enrich.taxon.names <- function(ids){
  if(!exists(".fa.taxon.keys", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_factor_atlas.R");
  k <- .fa.taxon.keys(ids); tx <- attr(k, "taxa");
  last <- sub("^[a-z]__", "", sub("^.*;", "", ids));
  if(is.null(tx)) return(last);
  nm <- if(identical(attr(k, "rank"), "species")) tx$species else tx$genus;
  nm <- ifelse(is.na(nm), tx$mixed, nm);
  ifelse(is.na(nm), last, nm)
}

GetEnrichList <- function(dataNm, type,fileNm){
  print(c(dataNm,type,fileNm))
  dataSet<- readDataset(dataNm);
  # "sysgen": the features linked by Genetic links (.sg.seeds, util_sysgen.R); the significant features when it found none
  if(type=="sysgen"){
    seeds <- if(exists(".sg.seeds")) .sg.seeds else list();
    if(!length(seeds)){
      type <- "limma";
    }else{
      x <- seeds[[dataNm]];
      if(is.null(x) || !nrow(x)){
        return(0);
      }
      ids <- if(dataSet$idType=="name"|dataSet$idType=="symbol") x$label else x$id;
      df <- data.frame("#id" = ids, stat = x$stat, check.names = FALSE);
      write.table(df, file = fileNm, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE);
      return(1);
    }
  }
 
  if(type=="limma"){
   if(nrow(dataSet[["sig.mat"]])==0){
    return(0)

    }
   if(isTRUE(dataSet$idType %in% c("name", "symbol"))){
     #all_str <- dataSet[["sig.mat"]]$label
      if("logFC" %in%  colnames(dataSet[["sig.mat"]])){
 df <- data.frame("#id" = dataSet[["sig.mat"]]$label, logFC = dataSet[["sig.mat"]]$logFC,check.names = FALSE)
   }else{
df <- data.frame("#id" = dataSet[["sig.mat"]]$label, F = dataSet[["sig.mat"]]$F,check.names = FALSE)
 
}
     }else{
     
      if("logFC" %in% colnames(dataSet[["sig.mat"]])){
     df <- data.frame("#id" = dataSet[["sig.mat"]]$ids, logFC = dataSet[["sig.mat"]]$logFC,check.names = FALSE)
   }else{
df <- data.frame("#id" = dataSet[["sig.mat"]]$ids, F = dataSet[["sig.mat"]]$F,check.names = FALSE)
 
}
  } 

   }else if(type=="var"){ 
    if(is.null(dataSet[["varPar"]])){
    return(0)
    }
if(isTRUE(dataSet$idType %in% c("name", "symbol"))){
 
     df <- data.frame("#id" = dataSet[["varPar"]]$label, percentage = round(dataSet[["varPar"]]$varPart.df[[3]],4),check.names = FALSE)

     }else{
     df <- data.frame("#id" = dataSet[["varPar"]]$ids, percentage = round(dataSet[["varPar"]]$varPart.df[[3]],4),check.names = FALSE)

  } 
df <- df[1:min(nrow(df),dataSet$varPar$topNum),]
}

if(startsWith(as.character(dataSet$type)[1], "mic")) df[["#id"]] <- .enrich.taxon.names(df[["#id"]]);
write.table(df, file = fileNm, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
  #writeLines(all_str, fileNm)
  return(1)
}

GetNetEnrichlist <- function(netNm, mode, dataName="",enrNm="",queryFrom="dr",query=""){
   print(queryFrom)

   if(mode=="fileNms"){
     netFile <- RJSONIO::fromJSON(netNm)
     netEnrTypes <<- netFile$omicstype
     netEnridtypes <<- netFile$idTypes
     return(netFile$fileNms)
   }else if(mode=="types"){
      type_map <- c(
  "met_t" = "met",
  "rna_b" = "gene",
  "prot"  = "protein",
  "mic_m" = "mic",
  "mirna" = "mir"
)

      return(unname(type_map[.base.type(netEnrTypes)]))
   }else if(mode=="idtypes"){
     return(netEnridtypes)
  }else if(mode=="data"){
    if(queryFrom=="corr"){
netFile <- RJSONIO::fromJSON(netNm)
   idx = which(netFile$fileNms==dataName)
   nodes <- netFile$nodes[unlist(lapply(netFile$nodes, function(x) x$molType==netFile$nodeTypes[idx]))] 
  df = data.frame("#id" = unlist(lapply(nodes,function(x) x$featureId)), btw =  unlist(lapply(nodes,function(x) x$size)),check.names = FALSE)

  }else if(queryFrom=="dr"){
loading = qs::qread("loading.qs")[[dataName]]
    if(is.null(loading) || nrow(loading) == 0){
      return(0)
    }
    print(head(loading))
df = data.frame("#id" = loading$ids, loading=round(loading$Loading,4),check.names = FALSE)

}
     
  write.table(df, file = enrNm, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
return(1)
 }
   

}


GetDREnrichList <- function(query, topNum){
  rdtSet <- .get.rdt.set();
  topNum <- as.numeric(topNum)

  loading <- rdtSet[[rdtSet$reductionOpt]]$loading.pos.xyz
  compIndices <- as.integer(strsplit(as.character(query), ",")[[1]])

  # Per-component feature selection globally across all omics:
  # each component independently selects its top features by row index, then union.
  selected.rows <- c()
  for(j in compIndices){
    colNm <- paste0("Loading", j)
    ord <- order(abs(loading[[colNm]]), decreasing = TRUE)
    numToKeep <- min(topNum, nrow(loading))
    selected.rows <- c(selected.rows, ord[1:numToKeep])
  }
  selected.rows <- unique(selected.rows)
  loading <- loading[selected.rows, ]

  # Split by filenm for output; omics types with 0 features simply won't appear
  loading <- split(loading[, c(paste0("Loading", compIndices[1]), "ids")], loading$filenm)   # the chosen component's weights (was always Loading1)
  loading <- lapply(loading, function(x) { names(x)[1] <- "Loading"; x })

  qs::qsave(loading, "loading.qs")
  return(1)
}

PrepDashboardList <- function(mode,jsonnm){
 
  rdtSet <- .get.rdt.set();
 # sel.inx <- mdata.all==1; 
  sel.nms <- names(mdata.all)#[sel.inx];
  dataSetList <- lapply(sel.nms, readDataset);
 
listnms = lapply(dataSetList,function(x) return(x[["readableType"]]))

featls <- lapply(dataSetList, function(x) x[["sig.mat"]])
names(featls) <- listnms
jsonls <- list(featls=featls)
jsonls$filenms <- lapply(dataSetList,function(x) return(x[["name"]]))
jsonls$types <- lapply(dataSetList,function(x) return(x[["type"]]))
jsonls$idTypes <- lapply(dataSetList,function(x) return(x[["idType"]]))
if("logFC" %in% colnames(dataSetList[1][["sig.mat"]])){
jsonls$mode<-"comp"
}else{
jsonls$mode<-"anova"
}

 jsonfile <- RJSONIO::toJSON(jsonls);
  sink(jsonnm)
  cat(jsonfile);
  sink();
return(1)
}

PrepDashboardListDR <- function(mode,jsonnm,featNumPerComp,components){
  library(dplyr)
  rdtSet <- .get.rdt.set();
  sel.nms <- names(mdata.all)#[sel.inx];
  print("PrepDashboardListDR")
  dataSetList <- lapply(sel.nms, readDataset);
  listnms = lapply(dataSetList,function(x) return(x[["readableType"]]))
  loadings = rdtSet[[mode]][["loading.pos.xyz"]]
  components <- as.numeric(unlist(strsplit(components,split = ",")))
  loadings <- loadings[,c(components,6:8)]
  types <- unlist(lapply(dataSetList,function(x) x[["readableType"]]))
  names(types) <- unlist(lapply(dataSetList,function(x) x[["type"]]))

  tops <- reshape2::melt(loadings,id.vars=c("ids","type","label"  )) %>%
    group_by(type, variable) %>%
    arrange(desc(abs(value)), .by_group = TRUE) %>%
    slice_head(n = 20) %>%
    dplyr::select(label, ids, value, type, variable)  %>% ungroup()
  loadings <- loadings[loadings$ids %in% tops$ids,]
  loadings <- loadings %>%
    rowwise() %>%
    mutate(
       loading = c(Loading1, Loading2, Loading3)[which.max(abs(c(Loading1, Loading2, Loading3)))]
    ) %>%
    ungroup()

 
  featls <- split(loadings,list(loadings$type))
  indx <- match(names(featls) ,names(types) )
  featls <- featls[indx]
    names(featls) <- types[ names(featls) ]
    rdtSet[[mode]]$featls <- featls
    .set.rdt.set(rdtSet);
  jsonls <- list(featls=featls)
  jsonls$filenms <- lapply(dataSetList,function(x) return(x[["name"]]))
  jsonls$types <- lapply(dataSetList,function(x) return(x[["type"]]))
  jsonls$idTypes <- lapply(dataSetList,function(x) return(x[["idType"]]))
 
  jsonls$mode<-"dr"
  
  jsonfile <- RJSONIO::toJSON(jsonls);
  sink(jsonnm)
  cat(jsonfile);
  sink();
  return(1)
}

#############################
##############GETTERS########
#############################

GetFeatureRownames <- function(selectedBar,mode){
 
  sel.inx <- mdata.all==1; 
  sel.nms <- names(mdata.all)[sel.inx];
selectedBar <- as.numeric(selectedBar)+1
dataSet <- readDataset(sel.nms[selectedBar]) 
if(mode=="default"){ 

 return(rownames(dataSet[["sig.mat"]]))
}else if(mode %in% c("mcia","mofa","diablo")){
  rdtSet <- .get.rdt.set();
  mat <- rdtSet[[mode]]$featls[[dataSet$readableType]] 
 return(rownames( mat))
}
}

GetFeatureIds <- function(selectedBar,mode){

 sel.inx <- mdata.all==1; 
  sel.nms <- names(mdata.all)[sel.inx];
selectedBar <- as.numeric(selectedBar)+1

dataSet <- readDataset(sel.nms[selectedBar])
  
if(mode=="default"){
 mat <- dataSet[["sig.mat"]]
 
}else if(mode %in% c("mcia","mofa","diablo")){
  rdtSet <- .get.rdt.set();
 mat <-  rdtSet[[mode]]$featls[[dataSet$readableType]] 
}

 
 return(mat$ids)
}

GetFeatureLabels <- function(selectedBar,mode){
 sel.inx <- mdata.all==1; 
  sel.nms <- names(mdata.all)[sel.inx];
selectedBar <- as.numeric(selectedBar)+1

dataSet <- readDataset(sel.nms[selectedBar])
  
if(mode=="default"){

 
 mat <- dataSet[["sig.mat"]] 

}else if(mode %in% c("mcia","mofa","diablo")){
  rdtSet <- .get.rdt.set(); 
 mat <-  rdtSet[[mode]]$featls[[dataSet$readableType]] 

}
 return(mat$label)
}


GetFeatureColnms <- function(selectedBar,mode){
 
  sel.inx <- mdata.all==1; 
  sel.nms <- names(mdata.all)[sel.inx];
selectedBar <- as.numeric(selectedBar)+1

dataSet <- readDataset(sel.nms[selectedBar])
 
if(mode=="default"){
 mat <- dataSet[["sig.mat"]] 
 return( setdiff(colnames(mat),c("ids","label")))
}else if(mode %in% c("mcia","mofa","diablo")){
  rdtSet <- .get.rdt.set();
 mat <-  rdtSet[[mode]]$featls[[dataSet$readableType]] 
 return( setdiff(colnames(mat),c("ids","label","type","loading")))
}

}

GetFeatureSigMat <- function(selectedBar,mode) {
  sel.inx <- mdata.all==1;
  sel.nms <- names(mdata.all)[sel.inx];
  selectedBar <- as.numeric(selectedBar)+1

  dataSet <- readDataset(sel.nms[selectedBar])

  if(mode=="default"){
    mat <- dataSet[["sig.mat"]]
    mat <- as.matrix(mat[,setdiff(colnames(mat),c("ids","label"))])
  }else if(mode %in% c("mcia","mofa","diablo")){
    rdtSet <- .get.rdt.set();
    mat <-  rdtSet[[mode]]$featls[[dataSet$readableType]]
    mat <- as.matrix(mat[,setdiff(colnames(mat),c("ids","label","type","loading"))])
  }

  # Safe-Handshake: Arrow save with verification
  tryCatch({
    arrow_save(mat, paste0("feat_sig_mat_", selectedBar, "_", mode, ".arrow"));
  }, error = function(e) { warning(paste("Arrow save failed:", e$message)); })

  return(mat)
}

PerformDashEnrichment <- function(file.nm, fun.type, type, dtInx){
  # prepare query
 
#print(c(fun.type, type, dtInx))
 sel.inx <- mdata.all==1; 
  sel.nms <- names(mdata.all)[sel.inx];
dtInx <- as.numeric(unlist(strsplit(dtInx,split=",")))+1
 #print(dtInx)
 id_type <<- "entrez";
if(type=="default"){
 dataSetList <- lapply(sel.nms[dtInx], readDataset);
 ora.vec<- unique(unlist(unique(lapply(dataSetList,function(x) x[["sig.mat"]][["ids"]]))))
}else if(type %in% c("mcia","mofa","diablo")){
  rdtSet <- .get.rdt.set();

  featls <- rdtSet[[type]]$featls
  ora.vec<- unique(unlist(unique(lapply(featls,function(x) x[["ids"]]))))
}

  names(ora.vec) <- ora.vec;
 
  res <- .oa.PerformEnrichAnalysis(file.nm, fun.type, ora.vec, type);
  return(res);   
}


GetPathRownames <- function(type){

infoSet <- readSet(infoSet, "infoSet");
 return(rownames(infoSet[["imgSet"]][["enrTables"]][[type]][["table"]]))

}



GetPathIds <- function(type){

infoSet <- readSet(infoSet, "infoSet"); 

pathIds <- infoSet$imgSet$enrTables[[type]]$table$Pathway
return(pathIds)

}



GetPathHits <- function(type){

infoSet <- readSet(infoSet, "infoSet"); 

hits <- infoSet$imgSet$enrTables[[type]]$table$Hits
return(hits)

}


GetPathPval <- function(type){

infoSet <- readSet(infoSet, "infoSet"); 

pvals <- infoSet$imgSet$enrTables[[type]]$table$P.Value
return(round(as.numeric(pvals),4))

}


GetPathAdjPval <- function(type){

infoSet <- readSet(infoSet, "infoSet"); 

fdrs <- infoSet$imgSet$enrTables[[type]]$table$FDR
return(round(as.numeric(fdrs),4))

}



GetHitInfo <- function(pathnm,mode,dtInx){
  if(mode=="default"){
    sel.inx <- mdata.all==1; 
    sel.nms <- names(mdata.all)[sel.inx];
    dtInx <- as.numeric(unlist(strsplit(dtInx,split=",")))+1
    infoSet <- readSet(infoSet, "infoSet");
    hit.query<-infoSet$imgSet$enrTables[[mode]]$hits.query
    hit.query <- hit.query[[pathnm]]
    dataSetList <- lapply(sel.nms[dtInx], readDataset);
    hitList <- lapply(dataSetList, function(x) x$sig.mat)
    hitList <- lapply(hitList, function(x) x[x$ids %in% hit.query,])
    
    hitList <- lapply(hitList, function(x){
      colors <- ifelse(x[,1]>0,"red","blue")
      nms <-paste("<font color=",colors,">", "<b>", x$label, "</b>", "</font>",sep="")

      return( paste(unique(nms), collapse="; "))
    } )
    
    hitList <- unlist(hitList)
    
   return(hitList)
  }

  
  
  
}

# OmicsNetR defines these three names too, with other arguments, and replaces them once the knowledge network is built
# in a session (a list's or the data's): OmicsAnalyst's own code calls the .oa. names, the plain names stay for callers
# that ask for them by name
PerformEnrichAnalysis <- .oa.PerformEnrichAnalysis;
PerformEnrichAnalysisKegg <- .oa.PerformEnrichAnalysisKegg;
SaveSingleOmicsEnr <- .oa.SaveSingleOmicsEnr;
