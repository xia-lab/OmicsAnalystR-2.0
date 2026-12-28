##################################################
## R script for OmicsAnalyst
## Description: Compute dimension reduction
## Authors: 
## G. Zhou (guangyan.zhou@mail.mcgill.ca) 
## J. Ewald (jessica.ewald@mail.mcgill.ca) 
## J. Xia, jeff.xia@mcgill.ca
###################################################


# Except for the knowledge network's All sig. mode, joint methods see each layer's .dr.max.feats most variable features (in their order); the others get no loadings.
# On a 13,290 + 6,134 feature example MOFA with 10 factors took 37 s on all, 27 s on these, MCIA 17.5 s and 6.7 s; the
# scaled methods (DIABLO, consensus PCA) would otherwise weigh thousands of nearly flat features like informative ones.
# Per layer before the cap: reductionSet$feat.cap (NULL when no layer was cut).
.dr.max.feats <- 5000L;
# a layer's cap: Harmonization's Feature selection (dataSet$max.feat, FilterDataMultiOmicsHarmonization), else .dr.max.feats
.dr.cap <- function(ds) as.integer(ds$max.feat %||% .dr.max.feats);
# feat.var: per layer, each row's variance before scaling (.feature.var), in the rows' order; caps: per layer, .dr.cap
.dr.top.var <- function(data.list, feat.var, caps = list()){
  Map(function(m, v, k){
    if(nrow(m) <= k) return(m);
    m[sort(head(order(-v), k)), , drop = FALSE]
  }, data.list, feat.var[names(data.list)], lapply(names(data.list), function(ty) caps[[ty]] %||% .dr.max.feats))
}

# Per layer: the share of its variance a component fitted to its own noise reaches, i.e. the largest first-component
# share over 10 shuffles of each feature on its own (parallel analysis: Horn 1965; Buja & Eyuboglu 1992). It grows as a
# layer gets smaller, about (1 + sqrt(p/n))^2 / p with equal variances: at n = 120, 5% of 50 features is noise, 1.1% of
# 5,000 is not. Used by the MOFA keep rule (.mofa.keep.factors) and the factor summary's grid. data.list: features x samples.
.layer.noise.floor <- function(data.list, nperm = 10L){
  withr::with_seed(1L, vapply(data.list, function(X){
    X <- as.matrix(X);
    X <- X[, colSums(!is.na(X)) > 0, drop = FALSE];   # the samples this layer has (MOFA's input pads the others)
    X <- X - rowMeans(X, na.rm = TRUE);
    X[is.na(X)] <- 0;
    tot <- sum(X^2);
    if(tot <= 0 || min(dim(X)) < 3) return(NA_real_);
    # shortcut: ~1.5 s a shuffle at 1,000 samples x 5,000 features (0.1 s at 120); fewer shuffles if that bites
    max(replicate(nperm, {
      P <- apply(X, 1, sample);                       # samples x features, each feature shuffled on its own
      RSpectra::svds(P, k = 1, nu = 0, nv = 0)$d^2;
    })) / tot;
  }, 0));
}

# What the noise floor was computed on: each layer's feature and sample names, row and column sums and gaps (a change of the data
# changes them)
.layer.floor.key <- function(data.list) lapply(data.list, function(X){ X <- as.matrix(X);
  list(dimnames(X), signif(rowSums(X, na.rm = TRUE), 10), signif(colSums(X, na.rm = TRUE), 10), sum(is.na(X))) });

# Results pages of the joint methods: the layers they saw only the most variable features of and, for MOFA, layers
# of very different sizes; or ""
GetFeatureCapNote <- function(){
  rdt <- .get.rdt.set();
  n0 <- rdt$feat.cap;
  # MOFA gives every feature the same say (its FAQ: keep the views within the same order of magnitude)
  opt <- rdt$reductionOpt;   # MOFA weighs each feature equally, MCIA each layer: either way layers of very different sizes are worth a note
  nfit <- if(opt %in% c("mofa", "mcia")) table(rdt[[opt]]$loading.pos.xyz$type) else NULL;   # features it saw per layer
  unbal <- length(nfit) > 1 && max(nfit) > 10 * min(nfit);
  if(is.null(n0) && !unbal) return("");
  ds <- lapply(names(mdata.all)[mdata.all == 1], readDataset);
  readable <- stats::setNames(vapply(ds, function(d) if(is.null(d$readableType)) d$type else d$readableType, ""), vapply(ds, `[[`, "", "type"));
  nm <- function(ty) ifelse(is.na(readable[ty]), ty, readable[ty]);
  out <- character();
  if(!is.null(n0)){
    k <- rdt$feat.max %||% stats::setNames(rep(.dr.max.feats, length(n0)), names(n0));
    big <- n0[n0 > k[names(n0)]];
    lay <- paste0(format(k[names(big)], big.mark = ","), " of ", nm(names(big)), " (of ", format(big, big.mark = ","), ")");
    out <- paste0("Factors computed from the most variable features: ", paste(lay, collapse = " and "),
                  ", as set under Feature selection on the Harmonization page; the other features have no loadings.");
  }
  if(unbal){
    hi <- names(nfit)[which.max(nfit)]; lo <- names(nfit)[which.min(nfit)];
    out <- c(out, if(identical(opt, "mofa"))
      sprintf("MOFA gives every feature the same say, so its factors are fitted mostly to %s (%s features) rather than %s (%s). MCIA gives each layer an equal say.",
              nm(hi), format(max(nfit), big.mark = ","), nm(lo), format(min(nfit), big.mark = ","))
    else sprintf("MCIA gives each layer an equal say, so %s (%s features) counts as much as %s (%s): a factor can follow the small layer almost alone (its share in the heatmap shows it). MOFA gives every feature the same say.",
              nm(lo), format(min(nfit), big.mark = ","), nm(hi), format(max(nfit), big.mark = ",")));
  }
  paste(out, collapse = " ");
}

reduce.dimension <- function(reductionOpt, diabloMeta="", diabloPar=0.2, ncomps=5){
print("reduce.dimension========")
  infoSet <- readSet(infoSet, "infoSet");
  ncomps <- max(3L, min(10L, as.integer(ncomps)));   # the 3D views need 3; the factor summary shows up to 10
  sel.nms <- names(mdata.all)[mdata.all==1];

  reductionSet <- .get.rdt.set();
  knN <- reductionSet$knet.pars$n %||% "all";
  allSig <- reductionOpt == "knet" && identical(knN, "all");
  sigIds <- list();
  data.list = list();
  feat.var <- list();
  caps <- list();
  omics.type = vector();
  featureNms <- vector();
  uniqFeats <- vector();
 #print(sel.nms)
  for(i in 1:length(sel.nms)){
  
    dataSet = readDataset(sel.nms[i])
    omics.type <- c(omics.type, dataSet$type)
    # Use the saved test decisions, including each layer's cutoff. sig.mat row names may have been changed by make.names.
    if(allSig) sigIds[[dataSet$type]] <- as.character(dataSet$sig.mat$ids);
    caps[[dataSet$type]] <- .dr.cap(dataSet);
    feat.var[[dataSet$type]] <- .int.feature.var(dataSet);   # before the renaming below: matched to data.filt by name; after batch removal when on
    sanitized_names <- gsub("[[:cntrl:]]|[^[:ascii:]]", "_", rownames(dataSet$data.proc), perl = TRUE)
    rownames(dataSet$data.proc) <- sanitized_names;
    data.list[[dataSet$type]] <- .int.data(dataSet)   # technical effects removed when the user asked (harmonization page)
    rownames(data.list[[dataSet$type]]) <- sanitized_names;
 
    if(i == 1){       
      comp.res1 = dataSet$comp.res
      enrich.nms1 = dataSet$enrich_ids
      comp.res.inx1 = rep(1, NROW(comp.res1));   # NROW: a layer not tested yet has no comp.res (the Other features layer, rebuilt on each Harmonization Submit)
      featureNms <- rownames(dataSet$data.proc);
      omics.vec <- rep(dataSet$type, nrow(dataSet$data.proc));
      uniqFeats <- paste0(rownames(dataSet$data.proc),"_", dataSet$type)
      filenms <- sel.nms[i]
 
    } else {
      comp.res1 = rbind(comp.res1, dataSet$comp.res)
      enrich.nms1 = c(enrich.nms1, dataSet$enrich_ids);
      comp.res.inx1 = c(comp.res.inx1, rep(i, NROW(dataSet$comp.res)));
      featureNms <- c(featureNms, rownames(dataSet$data.proc));
      omics.vec <- c(omics.vec,rep(dataSet$type, nrow(dataSet$data.proc)));
      uniqFeats <- c(uniqFeats, paste0(rownames(dataSet$data.proc),"_", dataSet$type))
      filenms <- c(filenms,sel.nms[i])
 
    }
  }

  n0 <- vapply(data.list, nrow, 0L);
  if(!allSig) data.list <- .dr.top.var(data.list, feat.var, caps);
  fit.vec <- rep(names(data.list), vapply(data.list, nrow, 0L));   # each fitted feature's layer

  k <- unlist(caps)[names(n0)];
  reductionSet$feat.cap <- if(!allSig && any(n0 > k)) n0 else NULL;
  reductionSet$feat.max <- k;
  # per layer: what a factor fitted to its noise explains; it depends on the data only, so it is kept while the layers are unchanged
  # (every method run computed it again: 3 s on the server)
  key <- .layer.floor.key(data.list);
  if(is.null(reductionSet$layer.floor) || !identical(reductionSet$layer.floor.key, key)){
    reductionSet$layer.floor <- .layer.noise.floor(data.list);
    reductionSet$layer.floor.key <- key;
  }
  reductionSet$comp.res <- comp.res1;
  reductionSet$enrich_ids <- enrich.nms1;
  reductionSet$comp.res.inx <- comp.res.inx1;
  reductionSet$meta <- dataSet$meta;
  reductionSet$uniqFeats <- uniqFeats;
  reductionSet$reductionOpt <- reductionOpt;
  reductionSet$ncomps <- ncomps;   # _perform_mofa.R and the stability refits (.fa.refit) read it
  reductionSet$featureNms <- featureNms;
  reductionSet$omics.vec <- omics.vec;
  reductionSet$filenms <- filenms;
  names(reductionSet$filenms) <- omics.type;
  net.mods <- NULL;   # WGCNA: each feature's module and the network's facts (.dr.wgcna)

  if(reductionOpt == "mcia") {
    
    mcoin <- run.mcia(data.list, cia.nf=ncomps)
 
     pos.xyz = mcoin$mcoa$SynVar;

    #setting rownames because mcia may modify the names (i.e "-")
    rownames(pos.xyz) <- rownames(reductionSet$meta);
    colnames(pos.xyz) <- c(paste0("Factor", 1:ncomps));
 
    loading.pos.xyz = mcoin$mcoa$Tco;
    loading.pos.xyz$ids = unlist(lapply(data.list, rownames), use.names = FALSE);
    loading.pos.xyz$type <- fit.vec;
    # get sample and weight names
    names = rownames(pos.xyz)
 
    var.exp <- t(mcoin$mcoa$cov2);
    var.exp <- round(var.exp, digits = 3);
    rownames(var.exp) <- colnames(pos.xyz);
  } else if (reductionOpt == "mofa") {
    if (.partial.overlap(reductionSet)) {
      # partial sample overlap: MOFA models missing views, so it uses every sample of any layer,
      # with NA where a layer did not measure the sample (joint methods use the shared samples)
      meta.all <- .meta.all(reductionSet);
      lay <- lapply(sel.nms, function(n) .layer.data(readDataset(n), reductionSet));
      idx <- lapply(seq_along(lay), function(i) match(rownames(data.list[[i]]),   # the rows kept (.dr.top.var)
        gsub("[[:cntrl:]]|[^[:ascii:]]", "_", rownames(lay[[i]]), perl = TRUE)));
      same <- !anyNA(unlist(idx));
      if (same) {
        smpl <- rownames(meta.all)[rownames(meta.all) %in% unique(unlist(lapply(lay, colnames)))];
        data.list <- setNames(lapply(seq_along(lay), function(i) {
          m <- as.matrix(lay[[i]])[idx[[i]], , drop = FALSE];
          out <- matrix(NA_real_, nrow(m), length(smpl), dimnames = list(rownames(data.list[[i]]), smpl));
          hit <- intersect(colnames(m), smpl);
          out[, hit] <- m[, hit, drop = FALSE];
          out
        }), names(data.list));
        reductionSet$meta <- meta.all[smpl, , drop = FALSE];
        reductionSet$mofa.all.samples <- length(smpl);
      }
    } else {
      reductionSet$mofa.all.samples <- NULL;
    }
    for(n in sel.nms){   # the clinical layers' gaps were filled for the other methods (.sheet.write); MOFA models them
      d <- readDataset(n); f <- paste0(n, ".na.qs");
      if(!.is.clin(d$type) || is.null(data.list[[d$type]]) || !file.exists(f)) next;
      x <- as.matrix(data.list[[d$type]]); m <- qs::qread(f); r <- intersect(rownames(x), rownames(m)); s <- intersect(colnames(x), colnames(m));
      x[r, s][m[r, s]] <- NA;
      data.list[[d$type]] <- x;
    }
    if(.on.public.web){
        saveSet(infoSet);
        reductionSet$enrich.nms1 <- enrich.nms1;
        qs::qsave(reductionSet, "rdt.set.qs");
        saveRDS(data.list, file = "mofaInput.rds");
        return(2);
    } else {
        if(!exists(".mofa.fit")) source("../../rscripts/OmicsAnalystR/R/util_mofa.R");
        # set up model
        # Sanitize the row names of each matrix to remove non-ASCII characters and append the omics type.
        data.list <- Map(function(matrix, omics) {
            # Replace non-ASCII characters with an underscore or another ASCII character
            sanitized_names <- gsub("[[:cntrl:]]|[^[:ascii:]]", "_", rownames(matrix), perl = TRUE)
            # Append the omics type to the sanitized row names
            rownames(matrix) <- paste0(sanitized_names, "_", omics)
            return(as.matrix(matrix))  # Ensure the sanitized data is still in matrix form
        }, data.list, omics.type);  # each matrix with its own omics.type

        model <- .mofa.fit(data.list);
        model <- .mofa.keep.factors(model, ncomps, reductionSet$layer.floor);
        ncomps <- reductionSet$ncomps <- model@dimensions$K;

        factors <- MOFA2::get_factors(model, as.data.frame = T);
        pos.xyz <- reshape2::dcast(factors, sample ~ factor, value.var = "value")
        rownames(pos.xyz) <- pos.xyz$sample
        pos.xyz <- pos.xyz[,-1]

        weights <- MOFA2::get_weights(model, as.data.frame = T);
        loading.pos.xyz <- reshape2::dcast(weights, feature ~ factor, value.var = "value")
        loading.pos.xyz$ids <- as.character(loading.pos.xyz$feature)
        loading.pos.xyz <- loading.pos.xyz[,-1]
        # MOFA adds "_<view>" (the layer type) only to names that several views share; ids keep their own "_"
        # (Firmicutes_A;...;Blautia_A): gsub("_.*") cut them, and every such taxon fell out of the loadings
        sfx <- paste0("_", fit.vec);
        loading.pos.xyz$ids <- ifelse(endsWith(loading.pos.xyz$ids, sfx), substr(loading.pos.xyz$ids, 1, nchar(loading.pos.xyz$ids) - nchar(sfx)), loading.pos.xyz$ids)
        loading.pos.xyz$type <- fit.vec;
        var.exp <- model@cache[["variance_explained"]][["r2_per_factor"]][[1]]/100;
        var.exp <- round(var.exp, digits = 3);

        # flag to be consistent with public
        reductionSet[["mofa.complete"]] <- TRUE;
    }

  } else if (reductionOpt == "diablo"){ # pos pars to tune: value from 0-1 inside matrix, which metadata to predict
    library(mixOmics)
    diablo.meta.type <- reductionSet$dataSet$meta.types[diabloMeta];
    reductionSet$diabloMeta <- diabloMeta;
    reductionSet$diabloPar <- diabloPar;
    # mixOmics gives a layer with fewer features than K (3 clinical variables) fewer components, then fails in get.weights
    # shortcut: a layer under 3 features leaves the 3D views fewer than 3 factors; raise its K floor if that comes up
    ncomps <- reductionSet$ncomps <- min(ncomps, vapply(data.list, nrow, 0L));
    if(diablo.meta.type == "disc"){
      Y <- reductionSet$meta[,diabloMeta];
      design = matrix(diabloPar, ncol = length(data.list), nrow = length(data.list), # default diabloPar was 0.2
                      dimnames = list(names(data.list), names(data.list)))
      diag(design) = 0;
      data.list <- lapply(data.list, t)
      model = block.splsda(X = data.list, Y = Y, ncomp = ncomps, design = design)
    } else {
      meta.var <- reductionSet$meta[,diabloMeta];
      Y <- matrix(c(as.numeric(as.character(meta.var))));
      rownames(Y) <- rownames(reductionSet$meta);      
      design = matrix(diabloPar, ncol = length(data.list), nrow = length(data.list), # default diabloPar was 0.2
                      dimnames = list(names(data.list), names(data.list)));
      diag(design) = 0;
      data.list <- lapply(data.list, t)
      model = block.spls(X = data.list, Y = Y, ncomp = ncomps, design = design, mode = "regression")
    }

    # must calculate centroid factor scores
    variates <- model$variates
    variates$Y <- NULL
    variates <- lapply(variates, function(df){
      for(j in seq_len(ncomps)) df[,j] <- (df[,j] - min(df[,j]))/ (max(df[,j]) - min(df[,j])) - 0.5   # each component to [-0.5, 0.5]
      df
    })
    pos.xyz <- lapply(stats::setNames(paste0("comp", seq_len(ncomps)), paste0("Factor", seq_len(ncomps))), function(w){
      xORy <- lapply(variates, function(v) v[,w, drop=FALSE])
      xORy <- Reduce(x = xORy, f = cbind)
      xORy <- rowMeans(xORy)
    })
    pos.xyz <- as.data.frame(pos.xyz)
    
    # concatenate feature weights (memory-optimized: pre-allocate list)
    loading.list <- vector("list", length(omics.type))
    for(i in c(1:length(omics.type))){
      temp.mat <- as.data.frame(model[["loadings"]][[i]])
      rnms <- rownames(temp.mat);
      temp.mat <-as.data.frame(unitAutoScale(temp.mat));
      rownames(temp.mat) <- rnms;
      temp.mat$ids <- rownames(temp.mat);
      temp.mat$type <- omics.type[i]
      loading.list[[i]] <- temp.mat
    }
    loading.pos.xyz <- do.call(rbind, loading.list)
    colnames(loading.pos.xyz) <- c(paste0("Factor", 1:ncomps), "ids", "type");
    var.exp <- model$prop_expl_var;
    var.exp$Y <- NULL;
    var.exp <- as.matrix(as.data.frame(var.exp));
    var.exp <- round(var.exp, digits = 3);
    rownames(var.exp) <- colnames(pos.xyz);
  } else if (reductionOpt == "consensus_pca") {
    # Fast Consensus PCA integration
    if(!exists("PerformConsensusPCA")){
        source("../../rscripts/OmicsAnalystR/R/util_consensus_pca.R");
    }
    # Transpose data to have samples in rows (like DIABLO)
    data.list <- lapply(data.list, t)

    result <- PerformConsensusPCA(
      omics_list = data.list,
      n_components = ncomps,
      scale = TRUE,
      center = TRUE
    )
     # Extract results
    pos.xyz <- result$consensus_scores
    # Match sample order to metadata
    pos.xyz <- pos.xyz[match(rownames(reductionSet$meta), rownames(pos.xyz)), , drop = FALSE]
    colnames(pos.xyz) <- paste0("Factor", 1:ncomps)

    # Create loading matrix from individual omics loadings
    loading.list <- vector("list", length(data.list))
    for(i in 1:length(data.list)) {
      omics_name <- names(data.list)[i]
      temp.mat <- as.data.frame(result$loadings[[omics_name]])
      temp.mat$ids <- rownames(temp.mat)
      temp.mat$type <- omics_name
      loading.list[[i]] <- temp.mat
    }
    loading.pos.xyz <- do.call(rbind, loading.list)
    colnames(loading.pos.xyz)[1:ncomps] <- paste0("Factor", 1:ncomps)

    ve <-  result[["variance_explained"]]
 
var.exp <- data.frame(t(result[["omics_contribution"]]))

var.exp <- apply(var.exp,2,function(x) round((x* ve)/100,3))
rownames(var.exp) <-paste0("Factor",1:nrow(var.exp))



  } else if (reductionOpt %in% c("snf", "nemo", "wgcna", "corrnet", "knet")) {
    # the network methods as factors: SNF's fused sample network and NEMO's (their spectral embeddings), WGCNA's modules, the
    # correlation network's and the knowledge network's (their eigengenes); a feature's loading is its correlation with each score
    dsm <- reductionSet$dataSet; dsm$meta.info <- .meta.all(reductionSet);   # the correlation network's adjustment: every sample's metadata
    cp <- reductionSet$corrnet.pars %||% list();   # the correlation network's settings (SetCorrNetPars), its defaults else
    r <- if(reductionOpt == "snf") .dr.snf(data.list, ncomps) else if(reductionOpt == "nemo") .dr.nemo(data.list, ncomps, reductionSet, sel.nms)
         else if(reductionOpt == "corrnet") .dr.corrnet(data.list, stats::setNames(lapply(sel.nms, function(nm) readDataset(nm)$comp.res), omics.type), dsm,
                                                        if(identical(cp$adj, "none")) character(0) else c(colnames(dsm$meta.info)[1], attr(.person.of(colnames(data.list[[1]]), reductionSet), "column")),
                                                        nPer = cp$n %||% 50, rMinW = cp$rw %||% 0.7, rMinB = cp$rb %||% 0.4, kTop = cp$k %||% 2, sel = cp$sel %||% "sig", method = cp$cor %||% "pearson",
                                                        between = !identical(cp$kind, "both"))   # between layers only unless picked
         else if(reductionOpt == "knet") .dr.knet(data.list, stats::setNames(lapply(sel.nms, function(nm) readDataset(nm)$comp.res), omics.type), invert_named_vector(enrich.nms1),
                                                  if(exists("data.org") && !is.null(data.org)) data.org else "hsa", nPer = knN, sel = reductionSet$knet.pars$sel %||% "sig", sigIds = sigIds)
         else .dr.wgcna(data.list, ncomps, reductionSet$wgcna.main %||% "", reductionSet$wgcna.pars %||% list());
    if(is.character(r)){ AddErrMsg(r); return(0); }
    net.mods <- attr(r, "modules");
    if(!is.null(attr(r, "data"))){   # NEMO with partial overlap: the samples in only some layers too, as MOFA
      data.list <- attr(r, "data");
      ma <- .meta.all(reductionSet);
      reductionSet$meta <- ma[rownames(ma) %in% rownames(r), , drop = FALSE];
    }
    pos.xyz <- r;
    ncomps <- ncol(pos.xyz);   # WGCNA: as many modules as it kept (up to ncomps a network, 3 at least)
    reductionSet$ncomps <- ncomps;
    loading.pos.xyz <- .dr.cor.loadings(data.list, pos.xyz);
    var.exp <- NULL;   # the factor summary's share of each layer (GetLayerFactorR2) is computed from the scores
  } else if (reductionOpt == "fast_nmf") {
  # Fast NMF integration
  if(!exists("PerformFastNMF")){
  source("../../rscripts/OmicsAnalystR/R/util_fast_nmf.R");    
  }
  # Transpose data to have samples in rows (like DIABLO)
  data.list <- lapply(data.list, t)
  result <- PerformFastNMF(
  omics_list = data.list,
  k = ncomps,
  method = "concatenate",
  scale_to_nonnegative = TRUE
  )
  
  # Extract results
  pos.xyz <- result$H
  # Match sample order to metadata
  pos.xyz <- pos.xyz[match(rownames(reductionSet$meta), rownames(pos.xyz)), , drop = FALSE]
  colnames(pos.xyz) <- paste0("Factor", 1:ncomps)

  # Create loading matrix from feature weights
  loading.list <- vector("list", length(data.list))
  for(i in 1:length(data.list)) {
  omics_name <- names(data.list)[i]
  temp.mat <- as.data.frame(result$W[[omics_name]])
  temp.mat$ids <- rownames(temp.mat)
  temp.mat$type <- omics_name
  loading.list[[i]] <- temp.mat
  }
  loading.pos.xyz <- do.call(rbind, loading.list)
  colnames(loading.pos.xyz)[1:ncomps] <- paste0("Factor", 1:ncomps)

  # Variance explained - create matrix with one column per omics
ve <-  result[["variance_explained"]]/100
  
var.exp <- data.frame(t(result[["omics_contributions"]])) 

var.exp <- apply(var.exp,2,function(x) round((x* ve)/100,3))
  
rownames(var.exp) <-paste0("Factor",1:nrow(var.exp))

  } else if (reductionOpt == "semi_nmf") {
    # Semi-NMF integration (handles negative values)
    if(!exists("PerformSemiNMF")){
        source("../../rscripts/OmicsAnalystR/R/util_semi_nmf.R");    
    }
    # Transpose data to have samples in rows (like DIABLO)
    data.list <- lapply(data.list, t)
    result <- PerformSemiNMF(
      omics_list = data.list,
      k = ncomps,
      method = "concatenate",
      normalize = F
    )
 
    # Extract results
    pos.xyz <- result$H
    # Match sample order to metadata
    pos.xyz <- pos.xyz[match(rownames(reductionSet$meta), rownames(pos.xyz)), , drop = FALSE]
    colnames(pos.xyz) <- paste0("Factor", 1:ncomps)

    # Create loading matrix from feature weights
    loading.list <- vector("list", length(data.list))
    for(i in 1:length(data.list)) {
      omics_name <- names(data.list)[i]
      temp.mat <- as.data.frame(result$W[[omics_name]])
      temp.mat$ids <- rownames(temp.mat)
      temp.mat$type <- omics_name
      loading.list[[i]] <- temp.mat
    }
    loading.pos.xyz <- do.call(rbind, loading.list)
    colnames(loading.pos.xyz)[1:ncomps] <- paste0("Factor", 1:ncomps)

    # Variance explained - create matrix with one column per omics
ve <-  result[["variance_explained"]]/100
 
var.exp <- data.frame(t(result[["omics_contributions"]])) 

var.exp <- apply(var.exp,2,function(x) round((x* ve)/100,3))
 
rownames(var.exp) <-paste0("Factor",1:nrow(var.exp))

  }
 

  # preserve original order
   loading.pos.xyz <- loading.pos.xyz[match(uniqFeats, paste0(loading.pos.xyz$ids, "_", loading.pos.xyz$type)), ]
   loading.pos.xyz <- loading.pos.xyz[!is.na(loading.pos.xyz$ids), , drop = FALSE];   # features left out (.dr.top.var)
  loading.pos.xyz$label <-  invert_named_vector(enrich.nms1)[as.character(loading.pos.xyz$ids)];
  pos.xyz <- pos.xyz[match(rownames(reductionSet$meta), rownames(pos.xyz)), ];
  loading.pos.xyz$filenm <-  reductionSet$filenms[loading.pos.xyz$type]
 
  #update colnames to "Loading"
  colnames(loading.pos.xyz)[c(1:ncomps)] <- c(paste0("Loading", 1:ncomps))
 if(reductionOpt != "mofa") loading.pos.xyz <- loading.pos.xyz[order(loading.pos.xyz$Loading1,decreasing = T),]   # MOFA: in the order the website keeps them (_perform_mofa.R)
  # Initialize the list element before assigning properties
  reductionSet[[reductionOpt]] <- list()
  reductionSet[[reductionOpt]]$pos.xyz <- pos.xyz;
  reductionSet[[reductionOpt]]$loading.pos.xyz <- loading.pos.xyz;
  reductionSet[[reductionOpt]]$var.exp <- var.exp;
  reductionSet[[reductionOpt]]$modules <- net.mods;
  fileNm <- paste0("loading_result_", reductionOpt);
  reductionSet[[reductionOpt]]$loading.file.nm <- fileNm;
  infoSet$imgSet[[reductionOpt]]$loading.pos.xyz <- loading.pos.xyz;
  fast.write.csv(loading.pos.xyz,file=fileNm);
  
  hit.inx <- match(featureNms, unname(enrich.nms1));
  loadingSymbols <- names(enrich.nms1[hit.inx]);
  reductionSet[[reductionOpt]]$loading.enrich <- loadingSymbols
  reductionSet[[reductionOpt]]$loading.names <- featureNms
  reductionSet$omicstype <- names(data.list)
 
  reductionSet$reductionOpt <- reductionOpt;
  saveSet(infoSet);
  .set.rdt.set(reductionSet);

  return(1)
}


#used to get MOFA results
GetRdtQs <- function(){
    res <- qs::qread("rdt.set.qs");     
#    rdt.set <<- res;
    return(1);
}

run.mcia <- function(df.list, cia.nf = 2, svd = TRUE){
    if(!exists("perform_mcia")){ # public web on same user dir
        source("../../rscripts/OmicsAnalystR/R/util_mcia.R");    
    }
    return(perform_mcia(df.list, cia.nf, svd));
}

PlotDimredVarexp <- function(imgNm, dpi=72, format="png"){
  infoSet <- readSet(infoSet, "infoSet");
  load_cairo();
  library(see)
  load_ggplot();
  sel.inx <- mdata.all==1;
 
  sel.nms <- names(mdata.all)[sel.inx]
  dpi<-as.numeric(dpi)
  imgNm <- paste(imgNm, "dpi", dpi, ".", format, sep="");
 
  reductionSet <- .get.rdt.set();
  # percent of each layer's variance per factor, the measure the factor summary and the loadings table use
  R2 <- GetLayerFactorR2();
  df <- do.call(rbind, lapply(colnames(R2), function(nm){
    ds <- readDataset(nm);
    data.frame(Component = factor(seq_len(nrow(R2))), Dataset = ds$readableType %||% ds$type,
               value = 100 * R2[, nm], stringsAsFactors = FALSE);
  }));
  min_r2 = 0
  max_r2 = max(df$value)
   p1 <- ggplot(df, aes_string(y="value", x="Component", group="Dataset")) + 
    geom_line(aes(color=Dataset),linewidth=2) +
    scale_fill_okabeito() +
    scale_color_okabeito() +
    labs(x="Factor", y="Variance explained (%)", title="") + theme_minimal(base_size=15) +
    theme(legend.text=element_text(size=16), legend.position = c(0.9, 0.95), legend.title=element_text(size=0));

  
  Cairo(file=imgNm, width=10, height=10, type=format, bg="white", unit="in", dpi=dpi);
  print(p1)
  dev.off();

  infoSet$imgSet[[paste0("dimred_varexp_", reductionSet$reductionOpt)]]<- imgNm;
  saveSet(infoSet);
}

PlotDimredFactors <- function(meta, pc.num = 5, imgNm, dpi=72, format="png"){
  #save.image("factorsDimRed.RData");
  infoSet <- readSet(infoSet, "infoSet");
  load_cairo();
  load_ggplot();
  library(GGally)
  library(see)
  library(grid)
  
  dpi<-as.numeric(dpi)
  imgNm <- paste(imgNm, "dpi", dpi, ".", format, sep="");
  
  sel.nms <- names(mdata.all)
  data.list <- list()
  for(i in 1:length(sel.nms)){
    dat = readDataset(sel.nms[i])
    data.list[[i]] <- .int.data(dat)
  }
  reductionSet <- .get.rdt.set();
  pc.num <- min(as.integer(pc.num), ncol(reductionSet[[reductionSet$reductionOpt]]$pos.xyz));   # MOFA may keep fewer than asked

  pclabels <- paste0("Factor ", 1:pc.num);   # the page calls them factors
  
  # draw plot
  Cairo::Cairo(file = imgNm, unit="in", dpi=dpi, width=10, height=10, type=format, bg="white");
  
  data <- as.data.frame(reductionSet[[reductionSet$reductionOpt]]$pos.xyz[,1:pc.num]);
  meta.info <- reductionSet$meta;
  meta.info <- meta.info[match(rownames(data), rownames(meta.info)),,drop=F]
  
  
  inx <- which(colnames(meta.info) == meta)
  cls <- meta.info[, inx];
  cls.type <- reductionSet$dataSet$meta.types[inx] ##### UPDATE THIS AFTER SUPPORT COMPLEX META
  base_size=15;
  
  if(is.null(cls.type)){
    cls.type <- "disc";
  }
  if (cls.type == "disc"){ ## code to execute if metadata class is discrete
    
    # make plot
    p <- ggpairs(data, 
                 lower = list(continuous = wrap("points")), 
                 upper = list(continuous = wrap("density", bins = 5)),   # where each group's samples concentrate (5 contours: the default ~10 per group tangled); the grid tests each factor
                 diag = list(continuous = wrap("densityDiag", alpha = 0.5, color = NA)),
                 columnLabels = pclabels, mapping = aes(color = cls))
    
    auxplot <- ggplot(data.frame(cls = cls),aes(x=cls,y=cls,color=cls)) + 
      theme_bw(base_size=base_size) + geom_point(size = 6) + theme(legend.position = "bottom", legend.title = element_blank(), legend.text=element_text(size=15)) + 
      scale_fill_okabeito() + 
      scale_color_okabeito() +
      guides(col = guide_legend(nrow = 1))
    p <- p + theme_bw(base_size=base_size) + 
      scale_fill_okabeito() + 
      scale_color_okabeito() +
      theme(plot.margin = unit(c(0.25, 0.25, 0.6, 0.25), "in"));

    mylegend <- grab_legend(auxplot)
    
  } else { ## code to excute if metadata class is continuous
    
    colors <- rev(colorRampPalette(RColorBrewer::brewer.pal(9, "Blues"))(20));
    num.cls <- as.numeric(as.character(cls));
    cols <- colors[as.numeric(cut(num.cls,breaks = 20))];
    
    # make plot
    p <- ggpairs(data, lower = list(continuous = wrap("points", color = cols)), 
                 upper = list(continuous = wrap("density", bins = 5, color = "#505050")),
                 diag = list(continuous = wrap("densityDiag", fill = "#505050", color = NA)),
                 columnLabels = pclabels)
    
    auxplot <- ggplot(data.frame(cls = num.cls), aes(x=cls, y=cls, color=cls)) + 
      theme_bw(base_size=base_size) + geom_point(size = 6) + 
      theme(legend.position = "bottom", legend.title = element_blank(), legend.text=element_text(size=15)) + 
      guides(col = guide_legend(nrow = 1))
    
    p <- p + theme_bw(base_size=base_size) + theme(plot.margin = unit(c(0.25, 0.25, 0.8, 0.25), "in"))
    mylegend <- grab_legend(auxplot)
    
  }
  
  grid.newpage()
  grid.draw(p)
  vp = viewport(x=5, y=0.3, width=.35, height=.3, default.units = "in") ## control legend position
  pushViewport(vp)
  grid.draw(mylegend)
  upViewport()
  dev.off()
  
  infoSet$imgSet[[paste0("dimred_factors_", reductionSet$reductionOpt)]]<- imgNm;
  saveSet(infoSet);
}

# The factor page's score plot (its Score plot tab), as MetaboAnalyst's 2D scores plot: two factors, the samples coloured
# by a metadata column, each group's density along both axes (a numeric column: a rug coloured by its value). One test,
# shown as text under the plot: PERMANOVA of the column on the two factors' scores (Euclidean, 999 permutations; with
# several samples per individual, permutations that keep each individual's samples together: .var.permanova).
# ellipse: each group's 95% normal-theory ellipse; names: sample names; side: the densities (rugs) along the axes;
# outline: the densities outlined in the group's colour.
# Returns c(number of factors (the page's menus), the test as text); "0" when the column is missing.
PlotDimredScatter <- function(meta, fx = 1, fy = 2, imgNm, dpi = 72, format = "png", ellipse = TRUE, names = FALSE, side = TRUE, outline = FALSE){
  if(!CheckRPackages(c("see", "ggside", if(isTRUE(as.logical(names))) "ggrepel"), "The score plot")) return("NA");   # DimRedBean shows the message
  infoSet <- readSet(infoSet, "infoSet");
  load_cairo();
  load_ggplot();
  library(see)
  library(ggside)

  dpi <- as.numeric(dpi); fx <- as.integer(fx); fy <- as.integer(fy);
  ellipse <- isTRUE(as.logical(ellipse)); names <- isTRUE(as.logical(names)); side <- isTRUE(as.logical(side)); outline <- isTRUE(as.logical(outline));
  imgNm <- paste(imgNm, "dpi", dpi, ".", format, sep="");

  reductionSet <- .get.rdt.set();
  pos <- as.matrix(reductionSet[[reductionSet$reductionOpt]]$pos.xyz);
  K <- ncol(pos);
  if(fx < 1 || fx > K) fx <- 1L;
  if(fy < 1 || fy > K) fy <- min(2L, K);
  meta.info <- reductionSet$meta;
  if(!(meta %in% colnames(meta.info))) return("0");
  meta.info <- meta.info[match(rownames(pos), rownames(meta.info)), , drop=FALSE];
  types <- reductionSet$dataSet$meta.types;
  cls.type <- if(!is.null(names(types)) && meta %in% names(types)) types[[meta]] else types[match(meta, colnames(reductionSet$meta))];
  disc <- !identical(as.character(cls.type), "cont");
  cls <- if(disc) factor(as.character(meta.info[[meta]]), exclude = c(NA, "", "NA")) else suppressWarnings(as.numeric(as.character(meta.info[[meta]])));

  # the test (its R file is sourced on demand)
  if(!exists(".var.permanova", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_variation.R");
  smpl <- rownames(pos);
  pm <- tryCatch(.var.permanova(stats::dist(pos[, c(fx, fy)]), meta.info, smpl, meta, if(disc) "group" else "number",
                                character(0), 999, .person.of(smpl, reductionSet)), error = function(e) NULL);
  test <- if(is.null(pm)) paste0("PERMANOVA: too few samples with a value of ", meta, ".") else
    sprintf("PERMANOVA of %s on Factor %d and Factor %d: R\u00b2 = %.3f, F = %.2f, p = %s (%d samples, 999 permutations%s)",
            meta, fx, fy, pm$r2, pm$f, format(pm$p), pm$n, if(is.null(pm$shuffle)) "" else ", each individual's samples kept together");

  df <- data.frame(x = pos[, fx], y = pos[, fy], cls = cls, name = rownames(pos));
  p <- ggplot(df, aes(x = x, y = y, color = cls)) +
    geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85");
  if(disc){
    if(ellipse) p <- p + stat_ellipse(aes(fill = cls), geom = "polygon", level = 0.95, alpha = 0.12, show.legend = FALSE);
    dens <- function(g, a) if(outline) g(a, alpha = 0.45, linewidth = 0.7, show.legend = FALSE) else g(a, alpha = 0.45, colour = NA, show.legend = FALSE);
    if(side) p <- p + dens(geom_xsidedensity, aes(y = after_stat(density), fill = cls)) + dens(geom_ysidedensity, aes(x = after_stat(density), fill = cls));
    p <- p + scale_color_okabeito(na.value = "grey60") + scale_fill_okabeito(na.value = "grey60") +
      guides(color = guide_legend(nrow = 1, override.aes = list(size = 4)));
  }else{
    if(side) p <- p + geom_rug(sides = "bl", length = grid::unit(0.03, "npc"), linewidth = 0.8);
    p <- p + scale_color_viridis_c(option = "plasma", end = 0.9, na.value = "grey70");
  }
  p <- p + geom_point(size = 3.2, alpha = 0.85);
  if(names) p <- p + ggrepel::geom_text_repel(aes(label = name), size = 3, max.overlaps = 30, show.legend = FALSE);
  p <- p + labs(x = paste("Factor", fx), y = paste("Factor", fy), color = meta) +
    theme_bw(base_size = 16) +
    theme(legend.position = "top", panel.grid.minor = element_blank(),
          ggside.panel.scale = 0.18, ggside.axis.text = element_blank(), ggside.axis.ticks = element_blank(),
          ggside.panel.border = element_blank(), ggside.panel.grid = element_blank(), ggside.panel.background = element_blank());

  Cairo::Cairo(file = imgNm, unit="in", dpi=dpi, width=10.5, height=9.5, type=format, bg="white");
  suppressWarnings(print(p));   # stat_ellipse warns on a group of fewer than 3 samples (no ellipse)
  dev.off();

  infoSet$imgSet[[paste0("dimred_scatter_", reductionSet$reductionOpt)]] <- imgNm;
  saveSet(infoSet);
  return(c(K, test));
}

# SNF (Wang et al. 2014, Nat Methods) as factors: a sample network per layer (.snf.affinity and .snf.k, as on the clustering
# page), fused; the scores are the fused network's spectral embedding, its normalized affinity's leading eigenvectors after the
# trivial one (as spectral clustering uses them), each scaled to unit variance. samples x K
.dr.snf <- function(data.list, K){
  smp <- Reduce(intersect, lapply(data.list, colnames));
  if(length(smp) < K + 5) return("SNF needs more samples shared by every layer.");
  k <- .snf.k(length(smp));
  Ws <- lapply(data.list, function(M) .snf.affinity(t(M[, smp, drop = FALSE]), k));   # the layers as Harmonization scaled them (no z-scoring of its own), as the clustering page's ComputeSNF
  W <- if(length(Ws) > 1) SNFtool::SNF(Ws, k, 20) else Ws[[1]];
  d <- rowSums(W);
  e <- eigen(W / sqrt(outer(d, d)), symmetric = TRUE);
  S <- e$vectors[, 1 + seq_len(K), drop = FALSE] / sqrt(d);   # the random-walk form: one value per sample, not weighted by its degree
  .dr.unit.scores(S, smp);
}

# NEMO (Rappoport & Shamir 2019, Bioinformatics) as factors: its sample network (.nemo.graph, as on the clustering page), over
# every sample of any layer when the layers share only some (.nemo.input); the scores are the network's spectral embedding,
# as SNF's. Attribute "data": the layers on their samples, for the loadings. samples x K, or a message
.dr.nemo <- function(data.list, K, rdt, sel.nms){
  ext <- .nemo.input(data.list, sel.nms, rdt);
  W <- .nemo.graph(lapply(ext, as.matrix));
  if(nrow(W) < K + 5) return("NEMO needs more samples.");
  d <- rowSums(W);
  e <- eigen(W / sqrt(outer(d, d)), symmetric = TRUE);
  S <- .dr.unit.scores(e$vectors[, 1 + seq_len(K), drop = FALSE] / sqrt(d), rownames(W));
  if(nrow(W) > ncol(data.list[[1]])) attr(S, "data") <- ext;
  S;
}

# WGCNA (Langfelder & Horvath 2008, BMC Bioinformatics) as factors. Default: a network per layer, as most multi-omics uses
# keep the data types apart (MiBiOmics; WGCNA's own eigengene networks): one network over all layers splits by layer, its
# largest driver of variation. main (a layer's type): that layer's network only, the other layers' features its traits.
# Each network: the layer's z-scored features (the 2000 most variable, as the tutorials keep a few thousand), unsigned, its
# power the lowest reaching a scale-free fit of 0.8, else the WGCNA FAQ's power for that many samples. No network for a
# clinical or phenome layer, or one under 30 features: their features are traits only. The scores: each network's K largest
# modules' eigengenes, layer by layer, 3 at least in all. samples x modules, or a message
.dr.wgcna <- function(data.list, K, main = "", pars = list()){   # pars: SetWgcnaPars' settings, its defaults else
  smp <- Reduce(intersect, lapply(data.list, colnames));
  if(length(smp) < 15) return("WGCNA needs at least 15 samples shared by every layer.");
  if(!main %in% names(data.list)) main <- "";   # a layer no longer selected: a network per layer
  cor <- WGCNA::cor; bicor <- WGCNA::bicor;   # blockwiseModules takes "cor" or "bicor" by name from its caller (match.fun): stats::cor would be found
  nPer <- pars$n %||% 2000L; corType <- pars$cor %||% "pearson"; type <- pars$type %||% "unsigned"; minSize <- pars$min %||% 20L;
  corOpt <- if(corType == "bicor") list(maxPOutliers = 0.05) else list();   # bicor: at most 5% of samples treated as outliers (WGCNA FAQ)
  # blockwiseModules calls collectGarbage (gc() until memory settles) many times a fit: 32 of 44 s on the server, the modules
  # the same without it; R collects on its own when it needs to
  cg <- get("collectGarbage", envir = asNamespace("WGCNA"));
  utils::assignInNamespace("collectGarbage", function() invisible(NULL), "WGCNA");
  on.exit(utils::assignInNamespace("collectGarbage", cg, "WGCNA"), add = TRUE);
  nets <- list();
  for(ly in if(nzchar(main)) main else names(data.list)){
    if(grepl("^clin", ly)) next;
    M <- data.list[[ly]][, smp, drop = FALSE];
    v <- apply(M, 1, stats::var, na.rm = TRUE);
    X <- scale(t(M[order(-v)[seq_len(min(nPer, nrow(M)))], , drop = FALSE]));
    X <- X[, colSums(is.finite(X)) == nrow(X), drop = FALSE];   # constant features (NaN once scaled) and gaps left out
    if(ncol(X) < 30){ if(nzchar(main)) return("That layer has too few features for a co-expression network (30 at least)."); next }
    utils::capture.output(sft <- suppressWarnings(WGCNA::pickSoftThreshold(X, powerVector = c(1:10, seq(12, 20, 2)), networkType = type, corFnc = if(corType == "bicor") bicor else cor, corOptions = c(list(use = "p"), corOpt), verbose = 0)));   # it prints its table
    fit <- -sign(sft$fitIndices$slope) * sft$fitIndices$SFT.R.sq;
    pw <- sft$fitIndices$Power[which(fit >= 0.8)[1]];
    if(is.na(pw)) pw <- if(nrow(X) < 20) 9 else if(nrow(X) < 30) 8 else if(nrow(X) < 40) 7 else 6;
    mods <- function(minSize, deep) WGCNA::blockwiseModules(X, power = pw, networkType = type, TOMType = if(type == "unsigned") "unsigned" else "signed", corType = corType, maxPOutliers = if(corType == "bicor") 0.05 else 1,
      minModuleSize = minSize, deepSplit = deep,
      mergeCutHeight = 0.25, numericLabels = TRUE, maxBlockSize = ncol(X) + 1, verbose = 0);
    net <- mods(minSize, 2);
    if(length(setdiff(unique(net$colors), 0)) < 2) net <- mods(max(10L, minSize %/% 2L), 3);   # one large module: smaller ones allowed
    ME <- net$MEs[, setdiff(colnames(net$MEs), "ME0"), drop = FALSE];   # ME0: features in no module
    if(!ncol(ME)) next;
    ME <- ME[, order(as.integer(sub("^ME", "", colnames(ME))))[seq_len(min(K, ncol(ME)))], drop = FALSE];   # numeric labels: 1 is the largest
    kp <- as.integer(sub("^ME", "", colnames(ME)));
    coh <- vapply(seq_along(kp), function(i) mean(stats::cor(X[, net$colors == kp[i], drop = FALSE], ME[, i], use = "p")^2, na.rm = TRUE), 0);   # WGCNA's propVarExplained: its members' variance its eigengene explains (X scaled)
    nets[[ly]] <- list(ME = ME, keep = kp, coh = coh, ids = colnames(X), labels = net$colors, power = pw,
                       fit = round(fit[match(pw, sft$fitIndices$Power)], 2), scaleFree = any(fit >= 0.8, na.rm = TRUE),
                       found = length(setdiff(unique(net$colors), 0)));
  }
  nm <- vapply(nets, function(z) ncol(z$ME), 0L);
  # 10 in all, as many as the explorer shows (GenerateLayeredJson): the layers' largest modules in turn
  nm <- tabulate(rep(seq_along(nm), nm)[order(sequence(nm), rep(seq_along(nm), nm))][seq_len(min(10, sum(nm)))], length(nm));
  nets <- Map(function(z, n){ z$ME <- z$ME[, seq_len(n), drop = FALSE]; z$keep <- z$keep[seq_len(n)]; z$coh <- z$coh[seq_len(n)]; z }, nets, nm);
  if(sum(nm) < 3) return(paste0("WGCNA found ", sum(nm), " module", if(sum(nm) == 1) "" else "s", if(nzchar(main)) " in that layer" else " in these layers",
                                "; at least 3 are needed."));
  # WGCNA's own sign (its eigengenes point along their members' average), not .dr.unit.scores' most extreme sample
  S <- scale(as.matrix(do.call(cbind, unname(lapply(nets, `[[`, "ME")))));
  dimnames(S) <- list(smp, paste0("Factor", seq_len(ncol(S))));
  # each feature's module among those shown, numbered across the layers (0: none, or a smaller one), a colour each, each
  # module's layer and each network's facts (by layer)
  off <- c(0L, cumsum(nm))[seq_along(nm)];
  feats <- do.call(rbind, lapply(seq_along(nets), function(i){
    m <- match(nets[[i]]$labels, nets[[i]]$keep, nomatch = 0L);
    data.frame(ids = nets[[i]]$ids, type = names(nets)[i], module = ifelse(m > 0L, m + off[i], 0L), stringsAsFactors = FALSE);
  }));
  attr(S, "modules") <- list(features = feats, colors = WGCNA::labels2colors(seq_len(ncol(S))), layer = rep(names(nets), nm), main = main,
                             coherence = unname(unlist(lapply(nets, `[[`, "coh"))),
                             power = vapply(nets, `[[`, 0, "power"), fit = vapply(nets, `[[`, 0, "fit"), scaleFree = vapply(nets, `[[`, TRUE, "scaleFree"),
                             found = vapply(nets, `[[`, 0L, "found"), nFeat = vapply(nets, function(z) length(z$ids), 0L),
                             pars = list(n = nPer, cor = corType, type = type, min = minSize));   # pars: as run (the method card)
  S;
}

# The Analysis Overview's correlation network as a method of the Integration Explorer (simpler than WGCNA: no soft power or
# topological overlap). Each layer's nPer features first in its significant features test (comp: each layer's comp.res; else
# its most variable); Pearson r with the adjust columns' effects removed (the correlation network's default: the first
# metadata column and the individual, so a group difference alone makes no link); each feature keeps its kTop strongest links
# with |r| >= rMinW inside its layer (unless between) and its kTop strongest with |r| >= rMinB to the other layers, nMax at most
# of each kind (the
# strongest), so the network stays readable whatever the data. sel "var": the most variable features, not the test's first;
# method "spearman": on each feature's ranks (before the adjustment, as the explorer's observed links). The settings the
# explorer's method card sets (SetCorrNetPars). No network for a clinical or phenome layer: their features are traits only.
# The modules: the network's communities (walktrap, as the knowledge networks' FindCommunities) of 5 or more members (3 when
# that leaves fewer than 3), the largest first, 10 at most; a module's score its eigengene, the first principal component of
# its members' z-scores (before the adjustment, so a module's group difference shows), signed with their average.
# samples x modules, or a message
# Two cuts, as the Analysis Overview's network: with the groups removed, links between layers are fewer and weaker (COVID:
# 18 pairs of 3340 reach 0.5, 170 reach 0.4, against 1350 of 1913 inside a layer at 0.5), so one cut leaves almost none of them.
.dr.corrnet <- function(data.list, comp, ds, adjust, nPer = 50, rMinW = 0.7, rMinB = 0.4, kTop = 2, nMax = 150, sel = "sig", method = "pearson", between = FALSE){
  data.list <- data.list[!.is.clin(names(data.list))];
  if(!length(data.list)) return("The correlation network needs a molecular layer.");
  smp <- Reduce(intersect, lapply(data.list, colnames));
  if(length(smp) < 10) return("The correlation network needs at least 10 samples shared by every layer.");
  X <- .dr.net.feats(data.list, comp, smp, nPer, sel);
  if(!length(X)) return("The correlation network found too few features with values in every sample.");
  type <- rep(names(X), vapply(X, nrow, 0L)); ids <- unlist(lapply(X, rownames), use.names = FALSE); key <- paste(type, ids, sep = "\t");
  if(!exists(".cor.residualize", mode = "function")) source("../../rscripts/OmicsAnalystR/R/correlation_utils.R");
  Xc <- if(method == "spearman") lapply(X, function(m) t(apply(m, 1, rank))) else X;
  adj <- .cor.residualize(Xc, ds, paste(adjust, collapse = ","));   # NULL: nothing to remove, or too few samples left (as they are then)
  R <- suppressWarnings(stats::cor(t(do.call(rbind, if(is.null(adj)) Xc else adj$dats))));
  R[!is.finite(R)] <- 0; diag(R) <- 0;
  same <- outer(type, type, "==");
  pick <- function(within){   # each feature's kTop strongest of one kind (rows i < j), the nMax strongest of those
    A <- abs(R) * (if(within) same else !same); A[A < (if(within) rMinW else rMinB)] <- 0;
    el <- do.call(rbind, lapply(seq_len(nrow(A)), function(i){ j <- order(-A[i, ])[seq_len(kTop)]; j <- j[A[i, j] > 0]; if(length(j)) cbind(pmin(i, j), pmax(i, j)) }));
    if(is.null(el)) return(NULL);
    el <- unique(el);
    el[order(-abs(R[el]))[seq_len(min(nMax, nrow(el)))], , drop = FALSE];
  }
  el <- rbind(if(!between) pick(TRUE), pick(FALSE));
  if(is.null(el) || nrow(el) < 3) return(paste0("The correlation network found fewer than 3 edges (|r| of at least ", if(!between) paste0(rMinW, " inside a layer and "), rMinB,
                                               " between layers) among these layers' features."));
  g <- igraph::graph_from_data_frame(data.frame(a = key[el[, 1]], b = key[el[, 2]], weight = abs(R[el])), directed = FALSE);
  S <- .dr.net.modules(g, X, "The correlation network");
  if(is.character(S)) return(S);
  M <- attr(S, "modules");
  M$edges <- data.frame(ta = type[el[, 1]], a = ids[el[, 1]], tb = type[el[, 2]], b = ids[el[, 2]], r = round(R[el], 3), stringsAsFactors = FALSE);
  M$adjusted <- if(is.null(adj)) character(0) else adj$cols;
  M$pars <- list(n = nPer, sel = sel, cor = method, adj = if(length(adjust)) "groups" else "none", rw = rMinW, rb = rMinB, k = kTop, kind = if(between) "between" else "both");
  attr(S, "modules") <- M;
  S;
}

# The network methods' features: each molecular layer's nPer features first in its significant features test (comp: each
# layer's comp.res; else, or sel "var", its most variable), over the samples smp, gaps and constant features left out. A
# list of matrices by layer. All sig. keeps even a single passing feature that can link to another layer.
.dr.net.feats <- function(data.list, comp, smp, nPer, sel, sigIds = NULL){
  X <- list();
  allSig <- identical(nPer, "all");
  for(ly in names(data.list)){
    M <- as.matrix(data.list[[ly]][, smp, drop = FALSE]);
    if(allSig){
      ids <- gsub("[[:cntrl:]]|[^[:ascii:]]", "_", sigIds[[ly]], perl = TRUE);
      M <- M[rownames(M) %in% ids, , drop = FALSE];
      if(!nrow(M)) next;
    }
    M <- M[apply(M, 1, function(v) all(is.finite(v)) && stats::sd(v) > 0), , drop = FALSE];   # gaps and constant features left out
    if(allSig){
      if(nrow(M)) X[[ly]] <- M;
      next;
    }
    if(nrow(M) < 3) next;
    p <- comp[[ly]];
    pv <- if(!is.null(p) && "P.Value" %in% colnames(p)) suppressWarnings(as.numeric(p[match(rownames(M), gsub("[[:cntrl:]]|[^[:ascii:]]", "_", rownames(p), perl = TRUE)), "P.Value"])) else NULL;
    v <- apply(M, 1, stats::var);
    o <- if(sel == "sig" && sum(is.finite(pv)) >= 3) order(pv, -v, na.last = TRUE) else order(-v);
    X[[ly]] <- M[o[seq_len(min(nPer, nrow(M)))], , drop = FALSE];
  }
  X;
}

# The network methods' modules: the communities of g (walktrap, as the knowledge networks' FindCommunities; its vertices
# "type\tid") of 5 or more members (3 when that leaves fewer than 3), the largest first, 10 at most; a module's score its
# eigengene, the first principal component of its members' z-scores in X (the layers' matrices, as measured), signed with
# their average. samples x modules with attr "modules" (features: module 0 a smaller community; colors; layer: the one
# holding most of a module's members; nFeat), or a message naming what ("The correlation network")
.dr.net.modules <- function(g, X, what){
  type <- rep(names(X), vapply(X, nrow, 0L)); ids <- unlist(lapply(X, rownames), use.names = FALSE); key <- paste(type, ids, sep = "\t");
  cm <- igraph::membership(igraph::cluster_walktrap(g));
  sz <- sort(table(cm), decreasing = TRUE);
  big <- names(sz)[sz >= 5]; if(length(big) < 3) big <- names(sz)[sz >= 3];
  if(length(big) < 3) return(paste0(what, " has ", length(big), " module", if(length(big) == 1) "" else "s", " of 3 or more features; at least 3 are needed."));
  keep <- as.integer(big[seq_len(min(10, length(big)))]);
  node <- match(names(cm), key); mod <- match(as.integer(cm), keep, nomatch = 0L);
  Zr <- scale(t(do.call(rbind, X)));   # samples x the features (key's order), as measured
  S <- scale(vapply(seq_along(keep), function(k){
    Y <- Zr[, node[mod == k], drop = FALSE];
    s <- stats::prcomp(Y)$x[, 1];
    if(stats::cor(s, rowMeans(Y)) < 0) -s else s;
  }, numeric(nrow(Zr))));
  dimnames(S) <- list(rownames(Zr), paste0("Factor", seq_len(ncol(S))));
  attr(S, "modules") <- list(features = data.frame(ids = ids[node], type = type[node], module = mod, stringsAsFactors = FALSE),
                             colors = WGCNA::labels2colors(seq_len(ncol(S))), main = "",
                             layer = vapply(seq_along(keep), function(k) names(which.max(table(type[node[mod == k]]))), ""),
                             nFeat = vapply(X, nrow, 0L));
  S;
}

# The knowledge network uses all significant features by default, or a fixed number ranked by significance or variance.
# Selected features are joined where the interaction databases know a link between two
# of them (.layered.links, the explorer's knowledge-driven edges: the same gene in two layers, protein interactions, TF and
# miRNA targets, enzymes and their metabolites, microbes and metabolites), inside a layer and between layers; a feature with
# no link is left out. The modules and their scores as the correlation network's (.dr.net.modules). labels: the features'
# names by ID (the metabolite and microbe matchers read them); org: the databases' organism. No network for a clinical or
# phenome layer. samples x modules, or a message
.dr.knet <- function(data.list, comp, labels, org = "hsa", nPer = "all", sel = "sig", sigIds = NULL){
  data.list <- data.list[!.is.clin(names(data.list))];
  if(!length(data.list)) return("The knowledge network needs a molecular layer.");
  smp <- Reduce(intersect, lapply(data.list, colnames));
  if(length(smp) < 10) return("The knowledge network needs at least 10 samples shared by every layer.");
  allSig <- identical(nPer, "all");
  if(allSig) sel <- "sig";
  X <- .dr.net.feats(data.list, comp, smp, nPer, sel, sigIds);
  if(!length(X) && allSig) return("No significant features have complete, varying values across the shared samples. Run the significance test or choose a fixed feature count.");
  if(!length(X)) return("The knowledge network found too few features with values in every sample.");
  if(!exists(".layered.links", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_layered.R");
  om <- lapply(names(X), function(ly) list(type = ly, features = lapply(rownames(X[[ly]]), function(i) list(id = i, label = if(is.na(labels[i])) i else unname(labels[i])))));
  K <- .layered.links(om, org, within = TRUE);
  # protein interactions as the 3D Knowledge Explorer's (.lt.pairs): STRING at score >= 900 with experimental evidence; the
  # explorer's knowledge-driven edges take 400, which joined 71% of the pairs of COVID's top 100 transcripts (one module)
  if(!is.null(K)){
    if(!exists(".kgdb.edges", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_kg.R");
    ge <- unique(c(K$a, K$b)); ge <- ge[grepl("^[0-9]+$", ge)];
    s9 <- if(length(ge) > 1) tryCatch(.kgdb.edges(org, "string", ge, "both", where = "e.score >= 900 AND e.flag = 1"), error = function(e) NULL);
    hi <- if(is.null(s9) || !nrow(s9)) character(0) else c(paste(s9$sid, s9$did), paste(s9$did, s9$sid));
    dbs <- strsplit(K$db, ", ", fixed = TRUE);
    lo <- vapply(dbs, function(d) "STRING" %in% d, TRUE) & !paste(K$a, K$b) %in% hi;
    K$db[lo] <- vapply(dbs[lo], function(d) paste(setdiff(d, "STRING"), collapse = ", "), "");
    K <- K[nzchar(K$db), , drop = FALSE];
  }
  if(is.null(K) || nrow(K) < 3) return(paste0("The interaction databases know fewer than 3 edges among ",
    if(allSig) "the significant features. Try a fixed feature count." else paste0("these layers' first ", nPer, " features.")));
  ta <- names(X)[K$la + 1L]; tb <- names(X)[K$lb + 1L];
  g <- igraph::graph_from_data_frame(data.frame(a = paste(ta, K$a, sep = "\t"), b = paste(tb, K$b, sep = "\t")), directed = FALSE);
  S <- .dr.net.modules(g, X, "The knowledge network");
  if(is.character(S)) return(S);
  # its edges, each with the two features' Pearson r here (the 2D network's widths) and the databases that know it
  Z <- do.call(rbind, X); rk <- paste(rep(names(X), vapply(X, nrow, 0L)), rownames(Z), sep = "\t");
  ia <- match(paste(ta, K$a, sep = "\t"), rk); ib <- match(paste(tb, K$b, sep = "\t"), rk);
  r <- vapply(seq_len(nrow(K)), function(i) stats::cor(Z[ia[i], ], Z[ib[i], ]), 0);
  M <- attr(S, "modules");
  M$edges <- data.frame(ta = ta, a = K$a, tb = tb, b = K$b, r = round(r, 3), db = K$db, stringsAsFactors = FALSE);
  M$pars <- list(n = nPer, sel = sel);
  attr(S, "modules") <- M;
  S;
}

# scores scaled to unit variance, each oriented with its most extreme sample positive (the methods' own signs are arbitrary)
.dr.unit.scores <- function(S, smp){
  S <- scale(S);
  S <- sweep(S, 2, sign(S[cbind(apply(abs(S), 2, which.max), seq_len(ncol(S)))]), `*`);
  dimnames(S) <- list(smp, paste0("Factor", seq_len(ncol(S))));
  S;
}

# each feature's correlation with each score over the shared samples: the loadings table (Factor1..K, ids, type)
.dr.cor.loadings <- function(data.list, S){
  do.call(rbind, lapply(names(data.list), function(nm){
    s <- intersect(rownames(S), colnames(data.list[[nm]]));   # the layer's samples (NEMO's scores may cover more)
    M <- data.list[[nm]][, s, drop = FALSE];
    L <- as.data.frame(suppressWarnings(stats::cor(t(M), S[s, , drop = FALSE], use = "pairwise.complete.obs")));
    L[is.na(L)] <- 0;
    L$ids <- rownames(M); L$type <- nm;
    L;
  }));
}
