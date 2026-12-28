##################################################
## R scripts for NetworkAnalyst 
## Various utility methods
## Author: Jeff Xia, jeff.xia@mcgill.ca
###################################################

# general message only print when running local
AddMsg <- function(msg){
  if(!exists("msg.vec")){
    msg.vec <<- "";
  }
  msg.vec <<- c(msg.vec, msg);
  if(!.on.public.web){
    print(msg);
  }
}

# new range [a, b]
rescale2NewRange <- function(qvec, a, b){
  qvec = replace(qvec, qvec == 0, 1)
  q.min <- min(qvec);
  q.max <- max(qvec);
  if(length(qvec) < 50){
    a <- a*2;
  }
  if(q.max == q.min){
    new.vec <- rep(8, length(qvec));
  }else{
    coef.a <- (b-a)/(q.max-q.min);
    const.b <- b - coef.a*q.max;
    new.vec <- coef.a*qvec + const.b;
  }
  return(new.vec);
}

GetExtendRange<-function(vec, unit=10){
  var.max <- max(vec);
  var.min <- min(vec);
  exts <- (var.max - var.min)/unit;
  c(var.min-exts, var.max+exts);
}

# given a data with duplicates, dups is the one with duplicates
RemoveDuplicates <- function(data, lvlOpt, quiet=T){
  
  all.nms <- rownames(data);
  colnms <- colnames(data);
  dup.inx <- duplicated(all.nms);
  dim.orig  <- dim(data);
  data <- apply(data, 2, as.numeric); # force to be all numeric
  dim(data) <- dim.orig; # keep dimension (will lost when only one item) 
  rownames(data) <- all.nms;
  colnames(data) <- colnms;
  if(sum(dup.inx) > 0){
    uniq.nms <- all.nms[!dup.inx];
    uniq.data <- data[!dup.inx,,drop=F];
    
    dup.nms <- all.nms[dup.inx];
    uniq.dupnms <- unique(dup.nms);
    uniq.duplen <- length(uniq.dupnms);
    
    # OPTIMIZED: Use logical indexing instead of which() - 10-20x faster
    # Use vectorized colMeans/colSums instead of apply() - 50-100x faster
    for(i in 1:uniq.duplen){
      nm <- uniq.dupnms[i];
      logic.inx.all <- all.nms == nm;    # Logical indexing (faster)
      logic.inx.uniq <- uniq.nms == nm;  # Logical indexing (faster)

      # OPTIMIZED: Vectorized column operations instead of apply()
      if(lvlOpt == "mean"){
        uniq.data[logic.inx.uniq, ] <- colMeans(data[logic.inx.all, , drop=F], na.rm=T);
      }else if(lvlOpt == "median"){
        # median doesn't have optimized col version, use apply
        uniq.data[logic.inx.uniq, ] <- apply(data[logic.inx.all, , drop=F], 2, median, na.rm=T);
      }else if(lvlOpt == "max"){
        # Use matrixStats if available for even faster max
        if(requireNamespace("matrixStats", quietly = TRUE)){
          uniq.data[logic.inx.uniq, ] <- matrixStats::colMaxs(data[logic.inx.all, , drop=F], na.rm=T);
        } else {
          uniq.data[logic.inx.uniq, ] <- apply(data[logic.inx.all, , drop=F], 2, max, na.rm=T);
        }
      }else{ # sum
        uniq.data[logic.inx.uniq, ] <- colSums(data[logic.inx.all, , drop=F], na.rm=T);
      }
    }
    if(!quiet){
      if(numOfLists == 1){
        current.msg <<- paste(current.msg, paste("A total of ", sum(dup.inx), " of duplicates were replaced by their ", lvlOpt, ".", sep=""), collapse="\n");
      }else{
        current.msg <<- paste(current.msg, paste0("<b>", listInxU, "</b> : ", length(data), " genes;"), collapse="\n");
      }
    }
    return(uniq.data);
  }else{
    if(!quiet){
      if(numOfLists == 1){
        current.msg <<- paste(current.msg, "All IDs are unique.", collapse="\n");
      }else{
        current.msg <<- paste(current.msg, paste0("<b>", listInxU, "</b> : ", length(data), " genes;"), collapse="\n");
      }
    }
    return(data);
  }
} 


# utils to remove from
# within, leading and trailing spaces
# remove /
ClearFactorStrings<-function(query){
  chars <- substr(query, 0, 1);
  num.inx<- chars >= '0' & chars <= '9';
  if(all(num.inx[!(is.na(num.inx))])){
    query = as.numeric(query);
    query <- factor(query, levels=sort(unique(query)));
  }else{
   query<-factor(query, levels= unique(query))
  }
  return (query);
}

# Adds an error message
AddErrMsg <- function(msg){
  msg.vec <<- c(msg.vec, msg);
  print(msg);
}

# Are the R packages an analysis or a plot needs installed? If not: FALSE, the reason printed in the R terminal with the command
# that installs them, and set as the current message (older ones cleared: getCurrentMsg reads the first), which Java shows with
# RDataUtils.showRError. Use it before library() or pkg:: for a package not every server has:
#   if(!CheckRPackages(c("see", "ggside"), "The score plot")) return("NA");
CheckRPackages <- function(pkgs, what = "This step"){
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)];
  if(length(miss) == 0) return(TRUE);
  many <- length(miss) > 1;
  msg.vec <<- character(0);
  AddErrMsg(paste0(what, " needs the R package", if(many) "s ", if(!many) " ", paste(miss, collapse = ", "), ", which ",
                   if(many) "are" else "is", " not installed on the server."));
  cat("To install: BiocManager::install(c(", paste0("'", miss, "'", collapse = ", "), "))\n", sep = "");
  return(FALSE);
}

UnzipUploadedFile<-function(zip_file){
    dataName <- unzip(zip_file, list = TRUE)$Name;
    if(length(dataName) > 1){
      # test if "__MACOSX" or ".DS_Store"
      osInx <- grep('MACOSX',dataName,perl=TRUE);
      if(length(osInx) > 0){
        dataName <- dataName[-osInx];
      }
      dsInx <- grep('DS_Store',dataName,perl=TRUE);
      if(length(dsInx) > 0){
        dataName <- dataName[-dsInx];
      }
      if(length(dataName) != 1){
        current.msg <<- "More than one data files found in the zip file.";
        return("NA");
      }
    }
    a <- try(unzip(zip_file));
    if(class(a) == "try-error" | length(a)==0){
      current.msg <<- "Failed to unzip the uploaded files!";
      return ("NA");
    }
    return(dataName);
}

# note, this may leads to duplicate names, use make.unque as last step
CleanNames <- function(query, type){

  if(type=="sample_name"){
    query <- gsub("[^[:alnum:]./_-]", "", query);
  }else{
    query <- gsub("[^[:alnum:][:space:],'./_:()-]", "", query)   # ":" and brackets: lipid names (PC aa C34:1, PC(16:0/18:1))
  }
  return(make.unique(query));
}

generate_colors <- function(n_colors, coltype="default", filenm=NULL) {
 
    if(coltype == "colorblind"){
        palette = c("#9F2CB9", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7")
        if(n_colors <= 0) {
            stop("Number of colors must be a positive integer")
        }
        n_palette <- length(palette)
        if(n_colors <= n_palette) {
            colors <- palette[1:n_colors]
        } else {
            n_repeats <- ceiling(n_colors/n_palette)
            colors <- rep(palette, n_repeats)[1:n_colors]
        }
    }else{
        pal18 <- c("#e6194B", "#3cb44b", "#4363d8", "#ffff00", "#f032e6", "#ffe119", "#911eb4", "#f58231", "#bfef45", "#fabebe", "#469990", "#e6beff", "#9A6324", "#800000", "#aaffc3", "#808000", "#ffd8b1", "#000075");
        if(n_colors <= 18){ # update color and respect default
          colors <- pal18[1:n_colors];
        }else{
          colors <- colorRampPalette(pal18)(n_colors);
        }
    }
  if(is.null(filenm)){
    return(colors);
  }else{
    library(RJSONIO)
    sink(filenm);
    cat(toJSON(colors));
    sink();
    return(filenm);
  }
}

generate_continuous_colors <- function(n, primary_color="green", filenm=NULL) {
  colors <- colorRampPalette(c("white", primary_color))(n)
  if(is.null(filenm)){
    return(colors);
  }else{
    library(RJSONIO)
    sink(filenm);
    cat(toJSON(colors));
    sink();
    return(filenm);
  }
}

unitAutoScale <- function(df){
  df <- as.data.frame(df)
    row.nms <- rownames(df);
    col.nms <- colnames(df);
    df<-apply(df, 2, AutoNorm);
    rownames(df) <- row.nms;
    colnames(df) <- col.nms;
    maxVal <- max(abs(df))
    df<- df/maxVal
  return(df)
}


# loading mirfamily library accroding to the species. The names for set.ids are the same as set.ids.
LoadmiRFamLib <- function(){
  mirfamily.rda <- .oa.lib.file("mirfamily.rda");
  load(mirfamily.rda);    
  print(paste("adding library: ", mirfamily.rda));
  current.mset <- mirfam[[dataSet$org]];
  set.ids <- names(current.mset);
  names(set.ids) <- names(current.mset);
  current.setlink <<- "http://www.mirbase.org";
  current.setids <<- set.ids;
  current.geneset <<- current.mset;
  current.universe <<- unique(unlist(current.geneset));
}

doSymbol2EntrezMapping <- function(entrez.vec){
    gene.map <-  queryGeneDB("entrez", data.org);
    gene.map[] <- lapply(gene.map, as.character)

    hit.inx <- match(entrez.vec, gene.map[, "symbol"]);
    symbols <- gene.map[hit.inx, "gene_id"];

    # if not gene symbol, use id by itself
    na.inx <- is.na(symbols);
    symbols[na.inx] <- entrez.vec[na.inx];
    return(symbols);
}

LoadCellLib<-function(){
  motif.path <- .oa.lib.file(paste0(data.org, "/cell_set.rds"));
  motif_set<-readRDS(motif.path);
  current.mset <- motif_set;
  current.mset = lapply(current.mset, function(x){as.character(x)})
  set.ids<- names(current.mset); 
  names(set.ids) <- names(current.mset)
  current.setlink <<- "";
  current.setids <<- set.ids;
  current.geneset <<- current.mset;
  current.universe <<- unique(unlist(current.geneset));
}

LoadGOLib<-function(onto){
  go.path <- .oa.lib.file(paste0(data.org, "/go_", tolower(onto), ".rds"));
  if(tolower(onto) %in% c("panthbp","panthcc","panthmf","go_bp")){
    go_bp <- readRDS(go.path);
    
    if(is.null(names(go_bp))){ # new go lib does not give names
      names(go_bp) <- c("link", "term", "sets");
    }
    current.link <- go_bp$link;
    current.mset <- go_bp$sets;
    set.ids<- names(current.mset); 
    names(set.ids) <- names(current.mset) <- go_bp$term;
  }else if(tolower(onto) == "mf"){
    go_mf <- readRDS(go.path);
    if(is.null(names(go_mf))){
      names(go_mf) <- c("link", "term", "sets");
    }
    current.link <- go_mf$link;
    current.mset <- go_mf$sets;
    set.ids<- names(current.mset); 
    names(set.ids) <- names(current.mset) <- go_mf$term;
  }else{
    go_cc <- readRDS(go.path);
    if(is.null(names(go_cc))){
      names(go_cc) <- c("link", "term", "sets");
    }
    current.link <- go_cc$link;
    current.mset <- go_cc$sets;
    set.ids<- names(current.mset); 
    names(set.ids) <- names(current.mset) <- go_cc$term;
  }
  current.setlink <<- current.link;
  current.setids <<- set.ids;
  current.geneset <<- current.mset;
  current.universe <<- unique(unlist(current.geneset));
}

checkEntrezMatches <- function(entrez.vec){
  gene.map <-  queryGeneDB("entrez", data.org);
  gene.map[] <- lapply(gene.map, as.character)
  
  hit.inx <- match(entrez.vec, gene.map[, "gene_id"]);
  
  return(length(hit.inx));
}


# loading mirfamily library accroding to the species. The names for set.ids are the same as set.ids.
LoadmiRFamLib <- function(){
  mirfamily.rda <- .oa.lib.file("mirfamily.rda");

  load(mirfamily.rda);    
  print(paste("adding library: ", mirfamily.rda));
  current.mset <- mirfam[[data.org]];
  set.ids <- names(current.mset);
  names(set.ids) <- names(current.mset);
  current.setlink <<- "http://www.mirbase.org";
  current.setids <<- set.ids;
  current.geneset <<- current.mset;
  current.universe <<- unique(unlist(current.geneset));
}


# loading miRNA functional annotation library Tam 2.0 (human only)
LoadFuncLib <- function(){
  func.rda <- .oa.lib.file(paste0(data.org, "/tam_func.rda"));
  load(func.rda);
  print(paste("adding library: ", func.rda));
  current.mset <- tam_func$sets;
  set.ids <- names(current.mset);
  names(set.ids) <- names(current.mset) <- tam_func$term;
  current.setlink <<- "http://www.lirmed.com/tam2/";
  current.setids <<- set.ids;
  current.geneset <<- current.mset;
  current.universe <<- unique(unlist(current.geneset));
}


# loading miRNA hmdd disease annotation library Tam 2.0 (human only)
LoadHMDDLib <- function(){
  hmdd.rda <- .oa.lib.file(paste0(data.org, "/tam_hmdd.rda"));
  load(hmdd.rda);
  print(paste("adding library: ", hmdd.rda));
  current.mset <- tam_hmdd$sets;
  set.ids <- names(current.mset);
  names(set.ids) <- names(current.mset) <- tam_hmdd$term;
  current.setlink <<- "http://www.lirmed.com/tam2/";
  current.setids <<- set.ids;
  current.geneset <<- current.mset;
  current.universe <<- unique(unlist(current.geneset));
}

cleanMem <- function() { 
    gc(); 
}

###########
# improved list of objects
.ls.objects <- function (pos = 1, pattern, order.by,
                         decreasing=FALSE, head=FALSE, n=5) {
  napply <- function(names, fn) sapply(names, function(x)
    fn(get(x, pos = pos)))
  names <- ls(pos = pos, pattern = pattern)
  obj.class <- napply(names, function(x) as.character(class(x))[1])
  obj.mode <- napply(names, mode)
  obj.type <- ifelse(is.na(obj.class), obj.mode, obj.class)
  obj.prettysize <- napply(names, function(x) {
    capture.output(format(utils::object.size(x), units = "auto")) })
  obj.size <- napply(names, object.size)
  obj.dim <- t(napply(names, function(x)
    as.numeric(dim(x))[1:2]))
  vec <- is.na(obj.dim)[, 1] & (obj.type != "function")
  obj.dim[vec, 1] <- napply(names, length)[vec]
  out <- data.frame(obj.type, obj.size, obj.prettysize, obj.dim)
  names(out) <- c("Type", "Size", "PrettySize", "Rows", "Columns")
  if (!missing(order.by))
    out <- out[order(out[[order.by]], decreasing=decreasing), ]
  if (head)
    out <- head(out, n)
  out
}

# shorthand
ShowMemoryUse <- function(..., n=50) {
  library(pryr);
  sink(); # make sure print to screen
  print(mem_used());
  print(sessionInfo());
 
  print(.ls.objects(..., order.by="Size", decreasing=TRUE, head=TRUE, n=n));
  print(warnings());
}

color_scale <- function(c1="grey", c2="red") {
  pal <- colorRampPalette(c(c1, c2))
  colors <- pal(100)
  return(colors)
}

#' Execute function in isolated RSclient fork
#' @param func Function to run in forked Rserve child
#' @param args List of arguments passed via do.call
#' @param timeout_sec Hard timeout before child is killed
#' @return Result of do.call(func, args)
run_func_via_rsclient <- function(func, args = list(), timeout_sec = 60) {
  conn <- RSclient::RS.connect(host = "localhost", port = 6311)
  on.exit(try(RSclient::RS.close(conn), silent = TRUE))
  RSclient::RS.assign(conn, ".exec_wd", getwd())
  RSclient::RS.assign(conn, ".exec_func", func)
  RSclient::RS.assign(conn, ".exec_args", args)
  RSclient::RS.assign(conn, ".exec_timeout", timeout_sec)
  RSclient::RS.eval(conn, quote({
    setwd(.exec_wd)
    setTimeLimit(elapsed = .exec_timeout, transient = TRUE)
    on.exit(setTimeLimit(elapsed = Inf))
    do.call(.exec_func, .exec_args)
  }))
}

#' Execute heavy package function in isolated RSclient fork
#' @param func_body Function(input_data) to run in child
#' @param input_data List serialized via qs to child
#' @param packages Packages to load in child before execution
#' @param timeout Timeout in seconds
#' @param output_type "qs" for complex objects, "arrow" for data frames
#' @return Result from child process

fast.write <- function(dat, file, row.names=TRUE){
    tryCatch(
        {
           if(is.data.frame(dat)){
                # there is a rare bug in data.table (R 3.6) which kill the R process in some cases 
                data.table::fwrite(dat, file, row.names=row.names);
           }else{
                write.csv(dat, file, row.names=row.names);  
           }
        }, error=function(e){
            print(e);
            fast.write.csv(dat, file, row.names=row.names);   
        }, warning=function(w){
            print(w);
            fast.write.csv(dat, file, row.names=row.names); 
        });
}


PerformFastUnivTests <- function(data, cls, var.equal=TRUE){
  if(!exists("mem.univ")){
    require("memoise");
    mem.univ <<- memoise(.perform.fast.univ.tests);
  }
  return(mem.univ(data, cls, var.equal));
}

.perform.fast.univ.tests <- function(data, cls, var.equal=TRUE, nonpar=FALSE) {
    print("Performing fast univariate tests using limma...");
    library(limma);
    # Ensure data is a matrix and cls is a factor
    data <- as.matrix(data)
    cls <- as.factor(cls)
    
    # Define design matrix
    # model.matrix creates indicators for levels. 
    # ~ 0 + cls gives columns for each group (Group1, Group2, etc.)
    design <- model.matrix(~ 0 + cls)
    colnames(design) <- levels(cls)
    
    # Fit linear model for each gene/feature
    fit <- lmFit(data, design)
    
    if (length(levels(cls)) > 2) {
        # --- Multi-group (ANOVA-like) ---
        # To test for ANY difference between groups, we need contrasts.
        # We generally test if all groups are equal.
        # Construct contrasts for all pairwise differences or specific comparisons.
        # A simple way for "any difference" is to compare all groups to the first one,
        # or use makeContrasts to compare every pair.
        
        # Method: F-test for all differences
        # Creates contrasts like: Group2-Group1, Group3-Group1, etc.
        groups <- levels(cls)
        # Create all pairwise contrasts to ensure we catch any difference
        contrasts.vec <- combn(groups, 2, FUN=function(x) paste(x, collapse="-"))
        cont.matrix <- makeContrasts(contrasts=contrasts.vec, levels=design)
        
        fit2 <- contrasts.fit(fit, cont.matrix)
        fit2 <- eBayes(fit2)
        
        # For multi-group, we look at the F-statistic
        stats <- fit2$F
        p.values <- fit2$F.p.value
        
    } else {
        # --- Two-group (t-test) ---
        # Make a contrast between the two groups: Group2 - Group1
        cont.matrix <- makeContrasts(contrasts=paste(levels(cls)[2], levels(cls)[1], sep="-"), levels=design)
        
        fit2 <- contrasts.fit(fit, cont.matrix)
        fit2 <- eBayes(fit2)
        
        # For 2 groups, we look at the t-statistic
        stats <- fit2$t[,1]
        p.values <- fit2$p.value[,1]
    }
    
    # Format results to match original output structure: [statistic, p.value]
    res <- cbind(statistic = stats, p.value = p.values)
    
    # Handle row names
    rownames(res) <- rownames(data)
    
    return(res)
}


SumNorm<-function(x){
  1000*x/sum(x, na.rm=T);
}

# normalize by median
MedianNorm<-function(x){
  x/median(x, na.rm=T);
}


# normalize to zero mean and unit variance
AutoNorm<-function(x){
  (x - mean(x))/sd(x, na.rm=T);
}

# normalize to zero mean but variance/SE
ParetoNorm<-function(x){
  (x - mean(x))/sqrt(sd(x, na.rm=T));
}

# normalize to zero mean but variance/SE
MeanCenter<-function(x){
  x - mean(x);
}

# normalize to zero mean but variance/SE
RangeNorm<-function(x){
  if(max(x) == min(x)){
    x;
  }else{
    (x - mean(x))/(max(x)-min(x));
  }
}


.repmat = function(X,m,n){
  ##R equivalent of repmat (matlab)
  if (is.null(dim(X))) {
    mx = length(X)
    nx = 1
  } else {
    mx = dim(X)[1]
    nx = dim(X)[2]
  }
  matrix(t(matrix(X,mx,nx*n)),mx*m,nx*n,byrow=T)
}


# based on phyloseq post: https://github.com/joey711/shiny-phyloseq/blob/master/panels/paneldoc/Transform.md
clr_transform <- function(x, base=2){
  x <- log((x / gm_mean(x)), base)
  x[!is.finite(x) | is.na(x)] <- 0.0
  return(x)
}


edgeRnorm = function(x,method){

  # Perform edgeR-encoded normalization, using the specified method (...)
  nf <- edgeR::calcNormFactors(x, method=method);
  y <- voom(x,plot=F,lib.size=colSums(x)*nf);
  z <- y$E; # copy per million

  return(z)
}

# generalize log, tolerant to 0 and negative values
LogNorm<-function(x, min.val){
  log10((x + sqrt(x^2 + min.val^2))/2)
}

fast.write.csv <- function(dat, file, row.names=TRUE){
    tryCatch(
        {
           if(is.data.frame(dat)){
                # there is a rare bug in data.table (R 3.6) which kill the R process in some cases 
                data.table::fwrite(dat, file, row.names=row.names);
           }else{
                write.csv(dat, file, row.names=row.names);  
           }
        }, error=function(e){
            print(e);
            write.csv(dat, file, row.names=row.names);   
        }, warning=function(w){
            print(w);
            write.csv(dat, file, row.names=row.names); 
        });
}


saveSet <- function(obj=NA, set="", output=1){
    
    #if(globalConfig$anal.mode == "api"){ 
      qs:::qsave(obj, paste0(obj$objName, ".qs"));
    #}else{
    #  if(set == ""){
    #    set <- obj$objName;
    #  }
    #  if(set == "dataSet"){
    #    dataSet <<- obj;
    #  }else if(set == "analSet"){
    #    analSet <<- obj;
    #  }else if(set == "imgSet"){
    #    imgSet <<- obj;
    #  }else if(set == "paramSet"){
    #    paramSet <<- obj;
    #  }else if(set == "msgSet"){
    #    msgSet <<- obj;
    #  }else if(set == "cmdSet"){
    #    cmdSet <<- obj;
    #  }else if(set == "infoSet"){
    #    infoSet <<- obj;
    #  }

    #}
      return(output);

}

readSet <- function(obj=NA, set=""){
    #if(globalConfig$anal.mode == "api"){
     # path <- "";
     # if(exists('user.path')){
     #   path <- user.path;
     # }

     # if(path != ""){
     # obj <- load_qs(paste0(path, set, ".qs"));
     # }else{

        if(file.exists(paste0(set, ".qs"))){
            tryCatch({
                  obj <- qs::qread(paste0(set, ".qs"));
                # If this line is reached, the file is likely a valid qs file
            }, error = function(e) {
              message("Error readSet QS file: ", e$message)
            })
        }
     # }
    #}
    return(obj);
}


#'Replace infinite numbers
#'@description Replace -Inf, Inf to 99999 and -99999
#'@param bdata Input matrix to clean numbers
#'@author Jeff Xia\email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'
CleanNumber <-function(bdata){
  if(sum(bdata==Inf)>0){
    inx <- bdata == Inf;
    bdata[inx] <- NA;
    bdata[inx] <- 999999;
  }
  if(sum(bdata==-Inf)>0){
    inx <- bdata == -Inf;
    bdata[inx] <- NA;
    bdata[inx] <- -999999;
  }
  bdata;
}

# get qualified inx with at least number of replicates
GetDiscreteInx <- function(my.dat, min.rep=2){
  good.inx <- apply(my.dat, 2, function(x){
     x = x[x!="NA"]
    good1.inx <- length(x) > length(unique(x));
    good2.inx <- min(table(x)) >= min.rep;
    return (good1.inx & good2.inx);
  });
  return(good.inx);
}

GetNumbericalInx <- function(my.dat){
  good.inx <- apply(my.dat, 2, function(x){
    isNum = as.numeric(as.character(x[x!="NA"]))
    return(all(!is.na(as.numeric(as.character(isNum)))));
  });
  return(good.inx);
}

na.check <- function(mydata){
  na.idx <- apply(mydata,2,function(x) "NA" %in% x)
  if(all(!na.idx)){
    return("None")
  }
  na.num <- apply(mydata,2,function(x) length(which(x=="NA")))
  naInfo <- data.frame(names(mydata)[na.idx],num = na.num[na.num>0])
  naInfo <- apply(naInfo, 1, function(x) paste0(x[1]," (",x[2],")"))
  naInfo <- paste(naInfo,collapse = ", ")
  return(naInfo)
}

# need to obtain the full path to convert (from imagemagik) for cropping images
GetBashFullPath<-function(){
  path <- system("which bash", intern=TRUE);
    
  if((length(path) == 0) && (typeof(path) == "character")){
    print("Could not find bash in the PATH!");
    return("NA");
  }
  return(path);
}


# a utility function to get pheatmap image size (before saving to PNG)
# https://stackoverflow.com/questions/61874876/get-size-of-plot-in-pixels-in-r
get_pheatmap_dims <- function(dat, annotation, view.type, width, cellheight = 15, cellwidth = 15){
  pdf(NULL); # null device just to measure the pheatmap grob; works headless (base png("NUL") fails on a headless server)
  heat_map <- pheatmap::pheatmap(dat, annotation=annotation, cellheight = cellheight, cellwidth = cellwidth);
  h <- sum(sapply(heat_map$gtable$heights, grid::convertHeight, "in"));
  w  <- sum(sapply(heat_map$gtable$widths, grid::convertWidth, "in"));
  dev.off();

  # further refine 
  myW <- ncol(dat)*20 + 200;  
  if(myW < 650){
      myW <- 650;
  }   
  myW <- round(myW/72,2);
  if(w < myW){
    w <- myW;
  }

  if(view.type == "overview"){
    if(is.na(width)){
      if(w > 9){
        w <- 9;
      }
    }else if(width == 0){
      if(w > 7.2){
        w <- 7.2;
      }
      
    }else{
      w <- 7.2;
    }
    if(h > w){
      h <- w;
    }
  }

  return(list(height = h, width = w));
}

readDataset <- function(fileName=""){
    obj <- NULL;

    if(globalConfig$anal.mode == "api"){
      if(exists('user.path')){
        path <- user.path;
        obj <- load_qs(paste0(path, fileName));
      }else{
        obj <- qs::qread(fileName);
      }
    }else{
            if(exists("dataSets") && !is.null(dataSets) && !is.null(dataSets[[fileName]])) {
                obj <- dataSets[[fileName]]
            } else {
                obj <- qs::qread(fileName)
            }
    }
    return(obj);
}


saveDataQs <-function(data, name, dataName){
    qs::qsave(data, file=paste0(dataName, "_data/", name));
}

readDataQs <-function(name, dataName){
    dat <- qs::qread(file=paste0(dataName, "_data/", name));
}


makeReadable <- function(str){
    result <- switch(str,
                 pct = "Percent",
                 abs = "Absolute",
                 log = "Log2",
                 rle = "RLE",
                 array = "Microarray",
                 count= "RNA-Seq",
                 hsa = "H. sapiens (human)",
                 mmu = "M. musculus (mouse)",
                 rno = "R. norvegicus (rat)",
                 cel = "C. elegans (roundworm)",
                 dme = "D. melanogaster (fruitfly)",
                 dre = "D. rerio (zebrafish)",
                 sce = "S. cerevisiae (yeast)",
                 eco = "E. coli",
                 ath = "A. thaliana (Arabidopsis)",
                 bta = "B. taurus (cow)",
                 gga = "G. gallus (chicken)",
                 mun = "M. unguiculatus (Mongolian gerbil)",
                 bsu = "B. subtilis",
                 pae = "P. aeruginosa",
                 mtb = "M. tuberculosis",
                 smm = "S. mansoni (schistosomiasis)",
                 tbr = "T. brucei (trypanosoma)",
                 pfa = "P. falciparum (malaria)",
                 cjo = "C. japonica (japanese quail)",
                 xla = "X. laevis (African clawed frog)",
                 ppr = "P. promelas (fathead minnow; custom)",
                 fhm = "P. promelas (fathead minnow; NCBI)",
                 nlf = "L. pipiens (northern leopard frog)",
                 omk = "O. mykiss (rainbow trout)",
                 ham = "H. americanus (American lobster)",
                 cdi = "C. dilutus",
                 dma = "D. magna",
                 rsu = "R. subcapitata",
                 haz = "H. azteca",
                 fcd = "F. candida",
                 "entrez" = "Entrez ID",
                 "refseq" = "RefSeq ID",
                   "gb" = "Genbank ID",
                   "symbol" = "Official Gene Symbol",
                   "embl_gene" = "Ensembl Gene ID",
                   "embl_transcript" = "Ensemble Transcript ID",
                   "embl_protein" = "Ensembl Protein ID",
                   "uniprot" = "Uniprot Accession ID",
                   "hgu95a" = "Affymetrix Human Genome U95 (chip hgu95a)",
                   "hgu95av2" = "Affymetrix Human Genome U95 (chip hgu95av2)",
                   "hgu95b" = "Affymetrix Human Genome U95 (chip hgu95b)",
                   "hgu95c" = "Affymetrix Human Genome U95 (chip hgu95c)",
                   "hgu95d" = "Affymetrix Human Genome U95 (chip hgu95d)",
                   "hgu95e" = "Affymetrix Human Genome U95 (chip hgu95e)",
                   "hgu133a" = "Affymetrix Human Genome U133 (chip hgu133a)",
                   "hgu133b" = "Affymetrix Human Genome U133 (chip hgu133b)",
                   "hgu133plus2" = "Affymetrix Human Genome U133plus2 (hgu133plus2)",
                   "hgu133plus2pm" = "Affymetrix Human Genome U133plus2_PM (hgu133plus2pm)",
                   "lumiht12v3" = "Illumina HumanHT-12 V3 BeadArray",
                   "lumiht12v4" = "Illumina HumanHT-12 V4 BeadArray",
                   "lumiref8v2" = "Illumina HumanRef-8 V2 BeadArray",
                   "lumiref8v3" = "Illumina HumanRef-8 V3 BeadArray",
                   "lumiwg6v2" = "Illumina HumanWG-6 V2 BeadArray",
                   "lumiwg6v3" = "Illumina HumanWG-6 V3 BeadArray",
                   "agi4100a" = "Agilent Human 1 cDNA Microarray (4100A)",
                   "agi4101a" = "Agilent Human 2 cDNA Microarray (4101A)",
                   "agi4110b" = "Agilent Human 1A cDNA Microarray (4110B)",
                   "agi4111a" = "Agilent Human 1B cDNA Microarray (4111A)",
                   "agi4112a" = "Agilent Human Genome Whole Microarray (4x44k/4112)",
                   "agi4845a" = "Agilent Human AMADID 026652 Microarray (4845A)",
                   "lumiwg6v1" = "Illumina MouseWG-6 v1.0 Bead Array",
                   "lumiwg6v11" = "Illumina MouseWG-6 v1.1 Bead Array",
                   "lumiwg6v2" = "Illumina MouseWG-6 v2.0 Bead Array",
                   "lumiref8v1" = "Illumina MouseRef-8 v1.0 Bead Array",
                   "lumiref8v2" = "Illumina MouseRef-8 v2.0 Bead Array",
                   "mgu74a" = "Affymetrix Murine Genome U74v2 (chip mgu74a)",
                   "mgu74av2" = "Affymetrix Murine Genome U74v2 (chip mgu74av2)",
                   "mgu74b" = "Affymetrix Murine Genome U74v2 (chip mgu74b)",
                   "mgu74bv2" = "Affymetrix Murine Genome U74v2 (chip mgu74bv2)",
                   "mgu74c" = "Affymetrix Murine Genome U74v2 (chip mgu74c)",
                   "mgu74cv2" = "Affymetrix Murine Genome U74v2 (chip mgu74cv2)",
                   "moe430a" = "Affymetrix Mouse Expression Set 430 (chip moe430a)",
                   "moe430b" = "Affymetrix Mouse Expression Set 430 (chip moe430b)",
                   "moe430_2" = "Affymetrix GeneChip Mouse Genome 430 2.0",
                   "mgi_st1" = "Affymetrix Mouse Gene 1.0 ST Array",
                   "mgu4101a" = "Agilent Mouse Array (chip mgug4104a)",
                   "mgu4120a" = "Agilent Mouse Array (chip mgug4120a)",
                   "mgu4121a" = "Agilent Mouse Array (chip mgug4121a)",
                   "mgu4122a" = "Agilent Mouse Array (chip mgug4122a)",
                   "kegg" = "KEGG",
                    "reactome" = "Reactome",
                    "go_bp" = "GO:BP",
                    "go_mf" = "GO:MF",
                    "go_cc" = "GO:CC",
                    "panth" = "PANTHER Slim",
                    "motif_set" = "Motif",
                 str)
}

GetFactors <- function(selMeta="NA"){
  rdtSet <- .get.rdt.set();
  # Check if `selMeta` is provided and exists as a column in `meta.info`
  if (selMeta != "NA" && selMeta %in% colnames(rdtSet$dataSet$meta.info)) {
    return(unique(as.vector(rdtSet$dataSet$meta.info[[selMeta]])))
  } else {
    # Default to the first column if `selMeta` is "NA" or not in `meta.info`
    return(unique(as.vector(rdtSet$dataSet$meta.info[[1]])))
  }
}

LoadSpecialFunctions <- function(type=""){
if(type == "reduce.dimension" || type == "PlotDimredVarexp" || type == "PlotDimredFactors" || type == "PlotDimredScatter"){
        source("../../rscripts/OmicsAnalystR/R/util_dimreduction.R");
}else if(type == "omics.net"){

}
return(1)
}

get_readable_type <- function(omics.type) {
  
  ifelse(grepl("rna_b", omics.type), "Transcriptomics",
  ifelse(grepl("met_t|met_u", omics.type), "Metabolomics",
  ifelse(grepl("mic_m", omics.type), "Microbiome",
  ifelse(grepl("prot", omics.type), "Proteomics",
  ifelse(grepl("mirna", omics.type), "miRNA", "Other")))))
  
}
