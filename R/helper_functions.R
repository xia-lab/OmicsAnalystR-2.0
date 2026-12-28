
##############################################
##############################################
########## Utilities for web-server ##########
##############################################
##############################################


GetNodeMat <- function(){
  #reductionSet <- .get.rdt.set();

  #if(is.null(reductionSet$imgSet$node_table)){
    df <- .readDataTable('node_table.csv')
    df[,-c(1:2)] <- lapply(df[,-c(1:2)], function(col) as.numeric(as.character(col)))
    #reductionSet$imgSet$node_table <<- df;
  #}
  return(as.matrix(df[,-c(1:2)]))  # ensure matrix of numerics
}

GetNodeRowNames <- function(){
  #reductionSet <- .get.rdt.set();

  #if(is.null(reductionSet$imgSet$node_table)){
  df <- .readDataTable('node_table.csv')
    #reductionSet$imgSet$node_table <<- df;

  #}
  df$Id;
}

GetNodeGeneSymbols <- function(){
  #reductionSet <- .get.rdt.set();

  #if(is.null(reductionSet$imgSet$node_table)){
  df <- .readDataTable('node_table.csv')
    #reductionSet$imgSet$node_table <<- df;

  #}
  df$Label;
}

GetNodeColNames <- function(){
  #reductionSet <- .get.rdt.set();

  #if(is.null(reductionSet$imgSet$node_table)){
  df <- .readDataTable('node_table.csv')
    #reductionSet$imgSet$node_table <<- df;

  #}
  return(colnames(df[,-c(1:2)]));

}

GetCovSigFileName <-function(dataName){
  dataSet <- readDataset(dataName);
  dataSet$analSet$cov$sig.nm;
}

GetCovSigMat<-function(dataName){
  dataSet <- readDataset(dataName);
  drops <- c("ids","label")
  mat <- CleanNumber(as.matrix(dataSet$analSet$cov$sig.mat[, !(names(dataSet$analSet$cov$sig.mat) %in% drops)]));

  # Safe-Handshake: Arrow save with verification for Java zero-copy access
  tryCatch({
    arrow_save(mat, "cov_sig_mat.arrow");
  }, error = function(e) {
    warning(paste("Arrow save failed for cov_sig_mat:", e$message));
  })

  return(mat);
}

GetCovSigRowNames<-function(dataName){
  dataSet <- readDataset(dataName);
  rownames(dataSet$analSet$cov$sig.mat);
}

GetCovSigSymbols<-function(dataName){
  dataSet <- readDataset(dataName);
  dataSet$analSet$cov$sig.mat$label
}


GetCovSigIDs<-function(dataName){
  dataSet <- readDataset(dataName);
  dataSet$analSet$cov$sig.mat$ids
}


GetCovSigColNames<-function(dataName){
  dataSet <- readDataset(dataName);
  drops <- c("ids","label");
  colnames(dataSet$analSet$cov$sig.mat[,!(names(dataSet$analSet$cov$sig.mat) %in% drops)]);
}

GetCovSigForNetwork<-function(dataName){
  if(!exists(dataName, where = .GlobalEnv)){
    return(c(NA, NA, ""));
  }
  dataSet <- readDataset(dataName);
  sig.mat <- NULL;
  if(!is.null(dataSet$analSet$cov) && !is.null(dataSet$analSet$cov$sig.mat)){
    sig.mat <- dataSet$analSet$cov$sig.mat;
  }else if(exists("linearSet", where = .GlobalEnv)){
    if(!is.null(linearSet[[dataName]]) && !is.null(linearSet[[dataName]]$sig.mat)){
      sig.mat <- linearSet[[dataName]]$sig.mat;
    }
  }

  if(is.null(sig.mat) || nrow(sig.mat) == 0){
    return(c(NA, NA, ""));
  }

  ids <- sig.mat$ids;
  if(is.null(ids)){
    ids <- rownames(sig.mat);
  }
  ids <- ids[!is.na(ids) & ids != ""];
  if(length(ids) == 0){
    return(c(NA, NA, ""));
  }

  vals <- NULL;
  if("logFC" %in% colnames(sig.mat)){
    vals <- sig.mat[,"logFC"];
  }else if("coefficient" %in% colnames(sig.mat)){
    vals <- sig.mat[,"coefficient"];
  }else if("t" %in% colnames(sig.mat)){
    vals <- sig.mat[,"t"];
  }

  if(!is.null(vals)){
    vals <- suppressWarnings(as.numeric(vals));
    vals <- signif(vals, 4);
    list.txt <- paste(ids, vals, sep="\t", collapse="\n");
  }else{
    list.txt <- paste(ids, collapse="\n");
  }

  omics.type <- "gene";
  if(!is.null(dataSet$type)){
    tp <- tolower(dataSet$type);
    if(grepl("prot", tp)){
      omics.type <- "protein";
    }else if(grepl("met", tp)){
      omics.type <- "met";
    }else if(grepl("mir", tp)){
      omics.type <- "mir";
    }else if(grepl("mic", tp) || grepl("micro", tp)){
      omics.type <- "mic";
    }
  }

  id.type <- "entrez";
  if(!is.null(dataSet$id.type)){
    id.type <- dataSet$id.type;
  }else if(!is.null(dataSet$idType)){
    id.type <- dataSet$idType;
  }

  return(c(omics.type, id.type, list.txt));
}

GetCovDENums <- function(dataName){
    deNum <- nrow(dataSet$analSet$cov$sig.mat);
    nonDeNum <- nrow(dataSet$comp.res) - deNum;
    return(c(deNum, nonDeNum));
}



# users can manually update sample names
UpdateFeatureName <-function(dataName, old.nm, new.nm){
  dataSet <- readDataset(dataName);
  inx <- names(dataSet$enrich_ids) == old.nm;
  names(dataSet$enrich_ids)[inx] <- new.nm;
  return(RegisterData(dataSet));
}

SetDimMethod <- function(method){
  reductionSet<-.get.rdt.set();
  reductionSet$reductionOpt <- method;
  .set.rdt.set(reductionSet);
}


GetLoadingFileName <-function(dataName,method){
  reductionSet<-.get.rdt.set();
  dataSet <- readDataset(dataName);
  reductionSet[[method]]$loading.file.nm;
}

GetLoadingMat<-function(dataName,method){
  reductionSet<-.get.rdt.set();
  dataSet <- readDataset(dataName);
  omicstype <- dataSet$type
  loading.pos.xyz <- reductionSet[[method]]$loading.pos.xyz
  inx <- loading.pos.xyz$type %in% omicstype;
  drops <- c("ids","label", "type","filenm")
  mat <- CleanNumber(as.matrix(loading.pos.xyz[inx,!(names(loading.pos.xyz) %in% drops)]));

  # Safe-Handshake: Arrow save with verification for Java zero-copy access
  tryCatch({
    arrow_path <- paste0("loading_mat_", dataName, "_", method, ".arrow");
    arrow_save(mat, arrow_path);
  }, error = function(e) {
    warning(paste("Arrow save failed for loading_mat:", e$message));
  })

  return(mat);
}

GetLoadingIds<-function(dataName,method){
  reductionSet<-.get.rdt.set();
  dataSet <- readDataset(dataName);
  omicstype <- dataSet$type;
  loading.pos.xyz <- reductionSet[[method]]$loading.pos.xyz
  inx <- loading.pos.xyz$type %in% omicstype;
  loading.pos.xyz$ids[inx];
}

GetLoadingSymbols<-function(dataName,method){
print(c("method====dr",method))
  reductionSet<-.get.rdt.set();
  dataSet <- readDataset(dataName);
  omicstype <- dataSet$type
  loading.pos.xyz <- reductionSet[[method]]$loading.pos.xyz
  inx <- loading.pos.xyz$type %in% omicstype;
  loading.pos.xyz$label[inx];
}

GetLoadingColNames<-function(dataName,method){
  reductionSet<-.get.rdt.set();
  dataSet <- readDataset(dataName);
  drops <- c("ids","label", "type","filenm")
  loading.pos.xyz <- reductionSet[[method]]$loading.pos.xyz
  colnames(loading.pos.xyz[!(names(loading.pos.xyz) %in% drops)]);
}

# Percent of the layer's variance explained by factors 1-3 (GetLayerFactorR2, as the factor summary shows).
GetVarianceArr<-function(dataName,method){
  R2 <- GetLayerFactorR2();
  v <- if(!is.null(R2) && dataName %in% colnames(R2)) R2[, dataName] else numeric();
  v <- c(v, rep(0, 3))[1:3];
  return(round(100 * v, 2));
}

# Share of each layer's variance explained by each factor score on its own: every feature is regressed on the
# score and the R2s are summed, weighted by the features' variances. One measure for every method (the methods'
# own var.exp figures measure different things), shared by the factor summary, the loadings table and the
# variance figure. Uses the features in the method's loadings and the data the method ran on (.int.data).
# factors (at most 10) x layers (file names); NULL without a result. Cached per stored result.
GetLayerFactorR2 <- function(){
  if(!file.exists("rdt.set.qs")) return(NULL);
  rdt <- .get.rdt.set();
  opt <- rdt$reductionOpt;
  res <- if(is.null(opt)) NULL else rdt[[opt]];
  if(is.null(res) || is.null(res$pos.xyz) || is.null(res$loading.pos.xyz)) return(NULL);
  key <- paste(opt, as.numeric(file.info("rdt.set.qs")$mtime));
  if(exists(".lf.r2.cache") && identical(.lf.r2.cache$key, key)) return(.lf.r2.cache$r2);
  scores <- as.matrix(res$pos.xyz);
  scores <- scores[stats::complete.cases(scores), , drop = FALSE];
  K <- min(ncol(scores), 10);
  scores <- scores[, seq_len(K), drop = FALSE];
  load <- res$loading.pos.xyz;
  out <- list();
  for(nm in names(mdata.all)[mdata.all == 1]){
    ds <- readDataset(nm);
    X <- as.matrix(.int.data(ds));
    rownames(X) <- gsub("[[:cntrl:]]|[^[:ascii:]]", "_", rownames(X), perl = TRUE);
    hit <- intersect(rownames(scores), colnames(X));
    if(length(hit) < 5) next;
    sub <- load[load$type == ds$type, , drop = FALSE];
    if(!is.null(sub$filenm)) sub <- sub[sub$filenm == nm | is.na(sub$filenm), , drop = FALSE];
    ids <- as.character(sub$ids)[as.character(sub$ids) %in% rownames(X)];
    if(length(ids) == 0) next;
    out[[nm]] <- .fa.layer.r2(X[ids, hit, drop = FALSE], scores[hit, , drop = FALSE]);
  }
  r2 <- if(length(out)) matrix(unlist(out), nrow = K, dimnames = list(paste0("Factor", seq_len(K)), names(out))) else NULL;
  .lf.r2.cache <<- list(key = key, r2 = r2);
  r2;
}

# Share of a layer's total variance explained by each factor score on its own.
.fa.layer.r2 <- function(X, S){
  X <- X - rowMeans(X, na.rm = TRUE);
  v <- rowSums(X^2, na.rm = TRUE);
  keep <- v > 0;
  X <- X[keep, , drop = FALSE]; v <- v[keep];
  vapply(seq_len(ncol(S)), function(k){
    r <- suppressWarnings(stats::cor(t(X), S[, k], use = "pairwise.complete.obs"));
    r[is.na(r)] <- 0;
    sum(v * r^2) / sum(v);
  }, 0);
}

GetOmicsDataDims <- function(dataName,method){
  dataSet <- readDataset(dataName);
  dm <- dim(dataSet$data.proc);
  naNum <- sum(is.na(dataSet$data.proc));
  return(c(dm, naNum));
}

# Classification upload page: samples present in every uploaded layer, and how many of those
# also have a metadata row. Returns c(in all layers, in all layers + metadata).
GetSharedSampleCounts <- function(dataNames){
  smpls <- Reduce(intersect, lapply(dataNames, function(nm) colnames(readDataset(nm)$data.proc)));
  meta <- .get.rdt.set()$dataSet$meta.info;
  n.meta <- if (is.null(meta)) 0 else length(intersect(smpls, rownames(meta)));
  return(c(length(smpls), n.meta));
}

# Upload pages: the checks SanityCheckMeta reports on Proceed, computed without changing any data
# (SanityCheckMeta cuts every layer to the shared samples, so it cannot run while layers are still added).
# JSON: overlap = .sample.overlap(); meta = factor summary on the samples the joint methods will use.
GetUploadCheckJson <- function(dataNames){
  meta <- .get.rdt.set()$dataSet$meta.info;
  if (is.null(meta) || length(dataNames) == 0) return("");
  rdt <- .get.rdt.set()$dataSet;
  per.layer <- lapply(dataNames, function(nm) intersect(colnames(readDataset(nm)$data.proc), rownames(meta)));
  shared <- Reduce(intersect, per.layer);
  overlap <- .sample.overlap(dataNames, meta, shared);
  m <- droplevels(meta[shared, , drop = FALSE]);
  disc <- names(rdt$disc.inx)[which(rdt$disc.inx)];
  cont <- names(rdt$cont.inx)[which(rdt$cont.inx)];
  grp <- if (ncol(m) > 0 && nrow(m) > 0) table(as.character(m[, 1])) else integer(0);
  # what Auto normalization will do on Harmonization, cached on the dataset (.norm.preview)
  values <- lapply(dataNames, function(nm){
    d <- readDataset(nm); pv <- d$norm.preview <- .norm.preview(d); RegisterData(d);
    plan <- .norm.labs[[pv$tag]];
    if(pv$na) plan <- paste0(plan, ", missing values imputed");
    list(label = if(is.null(d$readableType)) nm else d$readableType, file = nm, state = pv$state, plan = plan);
  });
  # samples in rows instead of columns: the feature names match the metadata better than the column names do
  transposed <- Filter(function(nm) {
    d <- readDataset(nm); f <- unname(d$orig.var.nms);
    sum(f %in% rownames(meta)) > max(2, length(intersect(colnames(d$data.proc), rownames(meta))));
  }, dataNames);
  # what reading each table changed (ReadOmicsDataFile)
  notes <- unlist(lapply(dataNames, function(nm){ r <- readDataset(nm)$read.notes;
    if(length(r)) paste0(nm, ": ", paste(r, collapse = ", ")) }));
  # samples with an empty cell in the primary factor: a group of their own (make.names calls it "X")
  raw <- rdt$meta.raw;
  no.grp <- if(ncol(meta) > 0 && !is.null(raw) && colnames(meta)[1] %in% colnames(raw))
    sum(trimws(as.character(raw[rownames(raw) %in% shared, colnames(meta)[1]])) %in% c("", "NA", NA)) else 0;
  every <- unique(unlist(lapply(dataNames, function(nm) intersect(colnames(readDataset(nm)$data.proc), rownames(meta)))));
  # phenome layers: what the reader made of each column (util_sheet_layer.R)
  pheno <- Filter(Negate(is.null), lapply(dataNames, function(nm){ d <- readDataset(nm);
    if(!is.null(d$pheno.report)) c(list(file = nm, label = d$readableType), d$pheno.report) }));
  res <- list(overlap = overlap, values = values, transposed = I(as.character(unlist(transposed))), pheno = pheno, notes = I(as.character(notes)), fit = .method.fit(meta, rdt$meta.types, shared, every),
              meta = list(nFactors = ncol(meta), disc = I(as.character(disc)), cont = I(as.character(cont)),
                          primary = if (ncol(meta) > 0) colnames(meta)[1] else "",
                          groups = I(as.character(names(grp))), groupN = I(as.integer(grp)), noGroup = no.grp,
                          na = if (nrow(m) > 0) na.check(m) else "None", sheet = .meta.sheet(rdt)));
  as.character(jsonlite::toJSON(res, auto_unbox = TRUE));
}

GetMultiSummary <- function(){
     print(sprintf(">>> MEMORY START: %.1f MB", as.numeric(pryr::mem_used())/ (1024^2))) 
  sel.nms <- names(mdata.all);
  featureNumAnn <- "";
  featureNumFilter <- "";
  dat.nms <- "";
  for(i in 1:length(sel.nms)){
    dataSet = readDataset(sel.nms[i]);
    datAnn <- qs::qread(dataSet$data.annotated.path);
    datProc <- dataSet$data.proc;
    if(i == 1){
      cls.lbls <- dataSet$meta[,1]
      featureNumAnn <- nrow(datAnn);
      featureNumFilter <- nrow(datProc);
      sampleNum <- ncol(datProc);
      dat.nms <- sel.nms[i];
    }else{
      featureNumAnn <- c(featureNumAnn, nrow(datAnn));
      featureNumFilter <- c(featureNumFilter, nrow(datProc));
      dat.nms <- c(dat.nms, sel.nms[i]);
    }
  }
  featureNumAnn <- paste(featureNumAnn, collapse="; ");
  featureNumFilter <- paste(featureNumFilter, collapse="; ");
  dat.nms <- paste(dat.nms, collapse="; ");
  cls.lbls <- unique(cls.lbls);
  cls.lbls <- paste(cls.lbls, collapse="; ");
  res <- list(
    sampleNum = sampleNum,
    featureNumAnn = featureNumAnn,
    dat.nms = dat.nms,
    cls.lbls = cls.lbls,   
    featureNumFilter = featureNumFilter
  )
  infoSet <- readSet(infoSet, "infoSet");
  infoSet$paramSet$summaryUploadedData <- res;
  saveSet(infoSet);
     print(sprintf(">>> MEMORY END: %.1f MB", as.numeric(pryr::mem_used())/ (1024^2))) 
  return(unlist(res))
}

SetReductionOpt <- function(opt){
  reductionSet<-.get.rdt.set();
  reductionSet$reductionOpt <- opt;
}


CheckDetailsTablePerformed <-function(type, dataName){
  reductionSet<-.get.rdt.set();
  dataSet <- readDataset(dataName);
  omicstype <- dataSet$type;

  performed <- T;
  if(grepl("loading", type)){
    reductOpt <- gsub("loading_","", type);
    performed <- !is.null(reductionSet[[reductOpt]]$loading.pos.xyz);
  }else if(startsWith(type, "OmicsData #")){
    performed <- !is.null(dataSet$analSet$cov$sig.mat);
  }else if(type == "node"){
    performed <- file.exists("node_table.csv");
  }

  print(paste("checkPerformed=", type, "====",performed));

  return(performed)
}

# Which methods of the Integration Explorer fit the data: the one place for the limits (its Method menu, the upload page's data
# check and Proceed read them). meta: every sample's metadata, the primary column first; shared, all: the samples in every
# layer and in any. Returns cmp, the column to compare ("" none: only the sample clusters and the feature modules are
# offered), and off, method = why not.
# A column to compare: categories with two groups of 3 samples or more (not a batch or the individuals), the primary column
# first; or a primary column of numbers. nlay: how many layers; one has nothing to be joined with. Samples: WGCNA's FAQ asks for 15, the MOFA FAQ for at least 15; 10 for the others.
.method.fit <- function(meta, types, shared, all, nlay = 2L){
  person <- tryCatch({ if(!exists(".study.design.facts", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_study_design.R");
    .study.design.facts(meta[rownames(meta) %in% all, , drop = FALSE], types)$person }, error = function(e) NULL);
  usable <- function(cn, smp){
    v <- as.character(meta[rownames(meta) %in% smp, cn]); v <- v[!is.na(v) & !v %in% c("NA", "", "X")];   # "X": an empty cell (make.names)
    if(identical(unname(types[cn]), "cont")) return(cn == colnames(meta)[1] && length(v) >= 6 && length(unique(v)) >= 3);
    sum(table(v) >= 3) >= 2;
  }
  cols <- if(is.null(meta)) character(0) else setdiff(colnames(meta), person);
  cols <- cols[!grepl("batch|^run$|plate|lane|chip|center|centre|^site$|array|slide|extraction", cols, ignore.case = TRUE)];   # as util_study_design.R
  first <- function(smp){ k <- Filter(function(cn) usable(cn, smp), cols); if(length(k)) k[[1]] else "" };
  cmp <- first(all); cmpS <- first(shared); n <- length(shared); N <- length(all);
  few <- function(have, need, what) if(have < need) sprintf("Needs %d samples %s; there %s %d", need, what, if(have == 1) "is" else "are", have);
  in.all <- "in every layer"; total <- "in total";
  two <- "Needs two groups of at least 3 samples each";
  fac <- if(!nzchar(cmp)) two;
  why <- list(de = fac,
              mcia = fac %||% few(n, 10, in.all), mofa = fac %||% few(N, 15, total), consensus_pca = fac %||% few(n, 10, in.all),
              diablo = fac %||% (if(!nzchar(cmpS)) paste(two, in.all)),
              wgcna = few(n, 15, in.all), corrnet = few(n, 10, in.all), knet = few(n, 10, in.all),
              snf = few(n, 10, in.all), nemo = few(N, 10, total));
  if(nlay < 2) for(m in setdiff(names(why), c("de", "wgcna", "knet"))) why[[m]] <- "Needs two layers; there is one";
  off <- Filter(Negate(is.null), why);
  list(n = length(why), cmp = cmp, cmpShared = cmpS, shared = n, total = N, off = if(length(off)) off else structure(list(), names = character(0)));
}

# .method.fit for the layers in use, after Harmonization (JSON); sig: whether a layer has significant features (the
# knowledge network starts from them, else from the most variable)
GetMethodFit <- function(){
  rdt <- .get.rdt.set(); meta <- .meta.all(rdt);
  smp <- lapply(names(mdata.all)[mdata.all == 1], function(nm){ d <- readDataset(nm); list(s = colnames(d$data.proc), x = d$extra.samples, sig = NROW(d$sig.mat)) });
  if(!length(smp)) return("");
  res <- .method.fit(meta, rdt$dataSet$meta.types, Reduce(intersect, lapply(smp, `[[`, "s")), unique(unlist(lapply(smp, function(l) c(l$s, l$x)))), length(smp));
  res$sig <- any(vapply(smp, function(l) l$sig > 0, TRUE));
  as.character(jsonlite::toJSON(res, auto_unbox = TRUE));
}

# No metadata: a table for it with every sample of the files in one group (OmicsUploadBean.noGroups). Returns the number of samples.
MakeNoGroupMeta <- function(files, out){
  s <- unique(unlist(lapply(files, function(f) colnames(data.table::fread(f, header = TRUE, nrows = 1, data.table = FALSE, check.names = FALSE))[-1])));
  data.table::fwrite(data.frame(Sample = s, Group = rep("All", length(s))), out);
  length(s);
}
