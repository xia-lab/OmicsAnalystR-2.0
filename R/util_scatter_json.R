##################################################
## R script for OmicsAnalyst
## Description: Compute 3D scatter plot from dimension reduction results
## Authors: 
## G. Zhou (guangyan.zhou@mail.mcgill.ca) 
## J. Ewald (jessica.ewald@mail.mcgill.ca) 
## J. Xia, jeff.xia@mcgill.ca
###################################################

my.json.scatter <- function(filenm){
 
  #save.image("scatter.RData");
  infoSet <- readSet(infoSet, "infoSet");  
  reductionSet <- .get.rdt.set();
  
  omicstype.vec <- list();
  sig.mats <- list();
  seeds <- vector()
  sel.nms <- names(mdata.all)[mdata.all==1];
  
  for(i in 1:length(sel.nms)){
    dataSet = readDataset(sel.nms[i])
    sig.mats[[dataSet$type]] <- dataSet$sig.mat
    omicstype.vec <- c(omicstype.vec, dataSet$type)
    if(i == 1){
      seeds <- rownames(dataSet$sig.mat) 
      idTypes <- dataSet$idType;
    }else{
      seeds <- c(seeds, rownames(dataSet$sig.mat))
      idTypes <- c(idTypes, dataSet$idType);
    }
    meta <- dataSet$meta;
    sel.meta <-dataSet$sel.meta;
  }
  
  reductionOpt <- reductionSet$reductionOpt;
  Sys.setenv(RGL_USE_NULL = TRUE)
  library(rgl)
  load_igraph();
  pos.xyz = reductionSet[[reductionOpt]]$pos.xyz;
  pos.xyz <- unitAutoScale(pos.xyz);
  # number of components to expose for 2D PC-pair selection (up to 5)
  nComp <- min(5, ncol(pos.xyz));
  nodes <- vector(mode="list");
  names <- c(rownames(pos.xyz))
  metadf = reductionSet$dataSet$meta.info
  # partial sample overlap: MOFA scores cover every sample of any layer, not only the shared ones
  if(reductionOpt == "mofa" && !is.null(reductionSet$mofa.all.samples) && .partial.overlap(reductionSet)){
    ma <- .meta.all(reductionSet);
    if(all(rownames(pos.xyz) %in% rownames(ma))) metadf <- ma[rownames(pos.xyz), , drop = FALSE];
  }
  
  a=list();
  a$objects = "NA";
  meshes="NA"
  
  col = vector();
  if("omics" %in% colnames(metadf)){
    sel.meta = "omics"
  }
  
  # can be selected meta as well if = reductionSet$sel.meta
  meta.vec = as.vector(metadf[,1])
  meta.vec.num = as.integer(as.factor(metadf[,1]))
  col.s <- generate_colors(length(unique(meta.vec)), "default")
  for(i in 1:length(meta.vec.num)){
    col[i] = col.s[meta.vec.num[i]];
  }
  color = col
  nodeSize = 18;
  
  if(length(names)>200){
    nodeSize = 16;
  }
  
  for(i in 1:length(names)){
    nodes[[i]] <- list(
      id=names[i],
      label=names[i],
      size=nodeSize,
      meta=meta.vec[i],
      cluster=meta.vec.num[i],
      fx = unname(pos.xyz[i,1])*1000,
      fy = unname(pos.xyz[i,2])*1000,
      fz = unname(pos.xyz[i,3])*1000,
      pc = as.numeric(unname(pos.xyz[i, 1:nComp]))*1000,
      colorb=color[i],
      colorw=color[i],
      topocolb=color[i],
      topocolw=color[i],
      expcolb=color[i],
      expcolw=color[i],
      attributes=list(
        expr = 1,
        degree=1,
        between=1
      )
    );
  }
  modules = "NA"
  
  # save node table
  ellipse ="NA"
  
  library(rjson)
  
  loading.data.orig = reductionSet[[reductionOpt]]$loading.pos.xyz
  loading.data <- unitAutoScale(loading.data.orig[,c(1,2,3)]);
  # separate scaling over up to 5 loading components for 2D PC-pair selection
  # (kept distinct so fx/fy/fz above are byte-for-byte unchanged)
  loading.data5 <- unitAutoScale(loading.data.orig[, 1:nComp]);
  cluster = reductionSet$loadingCluster
  aLoading=list();
  aLoading$objects = "NA";
  names = reductionSet[[reductionOpt]]$loading.pos.xyz$label
  ids = reductionSet[[reductionOpt]]$loading.pos.xyz$ids
  rownames(loading.data) = names

  # NOTE: loading.pos.xyz is re-ordered (by Loading1) in reduce.dimension(), so its
  # rows are NOT in the original comp.res / omics-block order. Every per-node vector
  # below MUST be aligned to the loading.pos.xyz row order, otherwise a node's omics
  # type / color gets taken from a different feature than its label & loadings (e.g.
  # metabolomics features showing up with gene names). Use the aligned $type column
  # and match comp.res stats onto the loading rows by feature id + omics type.
  type.vec <- as.character(loading.data.orig$type);
  if(!is.null(reductionSet$comp.res.inx) && reductionSet$comp.res.inx[1] != "NA"){
    comp.type <- unlist(omicstype.vec)[as.integer(reductionSet$comp.res.inx)];
    comp.key  <- paste0(reductionSet$comp.res[,"ids"], "_", comp.type);
    load.key  <- paste0(ids, "_", type.vec);
    ord <- match(load.key, comp.key);
  } else {
    ord <- match(ids, reductionSet$comp.res[,"ids"]);
  }
  de = reductionSet$comp.res[ord,]
  de[de == "NaN"] = 1
  pv = as.numeric(de[,"P.Value"])
  pv[is.na(pv)] <- 1;
  pv_no_zero = pv[pv != 0]
  minval = min(pv_no_zero)
  pv[pv == 0] = minval/2
  pvals <<- -log10(pv);
  ids_and_omicstype = paste0(ids, "_", type.vec);
 

  colors<- ComputeColorGradient.Anal(pvals, "black", F, F);
  colorb <- colors;
  sizes <- as.numeric(rescale2NewRange(-log10(pv), 15, 25));
  loading.nodes <- vector(mode="list"); #is node2 loading?
   
  seed.inx <- names %in% unique(seeds);
  seed_arr <- rep("notSeed",length(names));
  seed_arr[seed.inx] <- "seed";
  
  for(i in 1:length(pvals)){
    loading.nodes[[i]] <- list(
      id=ids_and_omicstype[i],
      featureId=ids[i],
      label=names[i],
      size=sizes[i],
      cluster=1,
      omicstype=type.vec[i],
      fx = unname(loading.data[i,1])*1000,
      fy = unname(loading.data[i,2])*1000,
      fz = unname(loading.data[i,3])*1000,
      pc = as.numeric(unname(loading.data5[i, 1:nComp]))*1000,
      origX = loading.data.orig[i,1],
      origY = loading.data.orig[i,2],
      origZ = loading.data.orig[i,3],
      seedArr = seed_arr[i],
      colorb=colorb[i],
      colorw=colorb[i],
      topocolb="#ffa500",
      topocolw="#ffa500",
      expcolb="#ffa500",
      expcolw="#ffa500",
      attributes=list(
        expr = 1,
        degree=1,
        between=1
      )
    );
  }
  
  netData <- list(omicstype=omicstype.vec, fileNms=sel.nms,idTypes=idTypes,nodes=nodes, edges="", modules=modules, objects=a$objects, ellipse=meshes, meta=metadf,metatypes=reductionSet$dataSet$meta.types, loading=loading.nodes, reductionOpt=reductionSet$reductionOpt , objectsLoading=aLoading$objects, sigMat=sig.mats);
  
  # user can compare dimred results to single-omics PCA
  # do not include PCA
  if( 1 == 2){
    pca.scatter <- qs::qread("pca.scatter.qs");
    for(i in 1:length(omicstype.vec)){
      pos<-pca.scatter[[paste0("pca_", omicstype.vec[i])]]$score
      
      pca_nodes <- nodes[c(1:nrow(pos))]
      for(j in 1:nrow(pos)){
        pca_nodes[[j]][["id"]] <-rownames(pos)[j]
        pca_nodes[[j]][["label"]] <-rownames(pos)[j]
        pca_nodes[[j]][["fx"]] <-pos[j,1]
        pca_nodes[[j]][["fy"]] <-pos[j,2]
        pca_nodes[[j]][["fz"]] <-pos[j,3]
      }
      nm <- paste0("pca_", omicstype.vec[[i]])
      netData[[nm]] <- pca_nodes;
      
      loading.data<-pca.scatter[[paste0("pca_", omicstype.vec[i])]]$loading
      loadingNames <- rownames(loading.data);
      loading.enrich = reductionSet$enrich_ids[order(match(reductionSet$enrich_ids, loadingNames))]
      ids = loadingNames
      names = names(loading.enrich)
      
      pca_loading <- loading.nodes[c(1:nrow(loading.data))];
      count = 1
      for(k in 1:length(loading.nodes)){
        if(loading.nodes[[k]][["id"]] %in% rownames(loading.data) || loading.nodes[[k]][["label"]] %in% rownames(loading.data)){
          pca_loading[[count]] <- loading.nodes[[k]]
          pca_loading[[count]][["id"]]=ids[k]
          pca_loading[[count]][["label"]]=names[k]
          pca_loading[[count]][["omicstype"]]=type.vec[k]
          inx = which(rownames(loading.data) == loading.nodes[[k]][["id"]]);
          if(length(inx) == 0){
            inx = which(rownames(loading.data) == loading.nodes[[k]][["label"]]);
          }
          pca_loading[[count]][["fx"]] = loading.data[inx,1]
          pca_loading[[count]][["fx"]] = loading.data[inx,2]
          pca_loading[[count]][["fx"]] = loading.data[inx,3]
          count = count +1;
          
        }
      }
      nm <- paste0("pca_", omicstype.vec[[i]], "_loading")
      netData[[nm]] <- pca_loading;
    }
    reductionSet$misc$pct2 <- c(reductionSet$misc$pct2, pca.scatter$pct2);
  }
  
  # axis %: the factor summary's measure for every method (GetLayerFactorR2, mean over layers); var.exp differs by method
  r2 <- tryCatch(GetLayerFactorR2(), error = function(e) NULL);
  # unnamed: a named vector is a JSON object, which the viewers read by position
  pctAll <- if(is.null(r2)) NULL else unname(round(100 * rowMeans(r2, na.rm = TRUE), 1)[seq_len(min(nrow(r2), nComp))]);
  reductionSet$misc$pctAll <- pctAll;   # NULL (no percentages on the axes) without it
  reductionSet$misc$pct <- pctAll[seq_len(min(3, length(pctAll)))];

  # ---- PERMANOVA: group-separation significance per discrete metadata column ----
  permanova <- list();
  coordsP <- as.matrix(pos.xyz);
  # align metadata rows to the coordinate rows when both are named
  metaP <- metadf;
  if(!is.null(rownames(coordsP)) && !is.null(rownames(metadf))){
    mm <- match(rownames(coordsP), rownames(metadf));
    if(!any(is.na(mm))){ metaP <- metadf[mm, , drop = FALSE]; }
  }
  mtypes <- reductionSet$dataSet$meta.types;
  if(requireNamespace("vegan", quietly = TRUE) && nrow(coordsP) >= 4){
    dMat <- dist(coordsP);
    for(cn in colnames(metaP)){
      isCont <- (!is.null(mtypes) && !is.na(mtypes[cn]) && mtypes[cn] == "cont");
      if(isCont) next;
      grp <- as.character(metaP[[cn]]);
      ug <- unique(grp[!is.na(grp) & grp != "NA"]);
      if(length(ug) >= 2 && length(grp) == nrow(coordsP)){
        res <- tryCatch({
          keep <- !is.na(grp) & !(grp %in% c("NA", ""));   # missing values are not a group
          gk <- factor(grp[keep]);
          ad <- vegan::adonis2(as.dist(as.matrix(dMat)[keep, keep]) ~ gk);
          list(p = signif(ad[["Pr(>F)"]][1], 3),
               R2 = round(ad[["R2"]][1], 3),
               F = round(ad[["F"]][1], 2));
        }, error = function(e) NULL);
        if(!is.null(res)) permanova[[cn]] <- res;
      }
    }
  }
  reductionSet$misc$permanova <- permanova;

  netData[["misc"]] <- reductionSet$misc
  
  sink(filenm);
  cat(rjson::toJSON(netData));
  sink();
  
  reductionSet[[reductionSet$reductionOpt]]$pos.xyz <- pos.xyz;
  loading.data.orig <- as.data.frame(loading.data.orig)
  reductionSet[[reductionSet$reductionOpt]]$loading.pos.xyz.orig <- loading.data.orig;
  fileName <- paste0("loading_",reductionSet$reductionOpt, ".csv")
  fast.write.csv(loading.data.orig,file=fileName);
  
  .set.rdt.set(reductionSet);
  
  return(1);
}


# axes: the three components shown ("1,2,3"; the 3D viewer's X, Y and Z menus)
ComputeEncasing <- function(filenm, type, names.vec, level=0.95, omics="NA", axes="1,2,3"){
  infoSet <- readSet(infoSet, "infoSet");
  level <- as.numeric(level)
  names = strsplit(names.vec, "; ")[[1]]
  reductionSet <- .get.rdt.set();
  reductionOpt <- reductionSet$reductionOpt;
  if(reductionSet$reductionOpt %in% c("diablo") || omics != "NA"){
    if(grepl("pca_", omics, fixed=TRUE)){
      pca.scatter <- qs::qread("pca.scatter.qs");
      pos.xyz<-pca.scatter[[ omics ]]$score/1000
    }else{
      omics.inx = 1;
      sel.nms <- names(mdata.all)[mdata.all==1];
      for(i in 1:length(sel.nms)){
        dataSet <- readDataset(sel.nms[i]);
        if(omics == dataSet$type){
          omics.inx = i;
        }
      }
      if(omics.inx == 1){
        pos.xyz = reductionSet[[reductionOpt]]$pos.xyz
      }else{
        pos.xyz = reductionSet[[reductionOpt]]$pos.xyz2
      }
    }
    
  }else{
    pos.xyz = reductionSet[[reductionOpt]]$pos.xyz
  }
  
  inx = rownames(pos.xyz) %in% names;
  ax <- suppressWarnings(as.integer(strsplit(axes, ",")[[1]]));
  if(length(ax) != 3 || anyNA(ax) || any(ax < 1 | ax > ncol(pos.xyz))) ax <- 1:3;
  coords = as.matrix(pos.xyz[inx, ax])
  mesh = list()
  if(type == "alpha"){
    library(alphashape3d)
    library(rgl)
    sh=ashape3d(coords, 1.0, pert = FALSE, eps = 1e-09);
    mesh[[1]] = as.mesh3d(sh, triangles=T);
  }else if(type == "ellipse"){
    library(rgl);
    pos=cov(coords, y = NULL, use = "everything");
    mesh[[1]] = ellipse3d(x=as.matrix(pos), level=level);
  }else{
    library(ks);
    res=kde(coords);
    r = plot(res, cont=level*100, display="rgl");
    sc = scene3d();
    mesh = sc$objects;
  }
  #unnamed list not supported in rjson
  library(RJSONIO);
  sink(filenm);
  cat(RJSONIO::toJSON(mesh));
  sink();
  return(filenm);
}