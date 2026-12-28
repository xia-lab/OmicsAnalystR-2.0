##################################################
## R script for OmicsAnalyst
## Description: GSEA functions
## Author: G. Zhou, guangyan.zhou@mail.mcgill.ca
###################################################

#'Perform Gene Set Enrichment Analysis test on single or multiple gene expression matrices
#'@param dataSetObj file name of the data, .txt format
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
#'
PerformGSEA<- function(dataName, file.nm, fun.type,omics.type="", input.type="loading",loading.comp=1, mode = "multi"){
  rdtSet <- .get.rdt.set();
  setres <- .loadEnrichLib(fun.type, data.org);
  current.geneset <- setres$current.geneset;
  require("fgsea");
  
  if(input.type == "loading"){
    loading.pos.xyz <- rdtSet[[reductionSet$reductionOpt]]$loading.pos.xyz.orig;
    loading.pos.xyz <- loading.pos.xyz[loading.pos.xyz$omicstype == omics.type,]
    rankedVec <- loading.pos.xyz[,loading.comp];
    names(rankedVec) <- loading.pos.xyz$ids;
  }else{
    dataSet <- readDataset(dataName);
    rankedVec <- dataSet$comp.res[,"coefficient"];
    names(rankedVec) <- dataSet$comp.res$ids;
  }

  if(mode == "simple"){
    fgseaRes <- fgsea(pathways = current.geneset, 
                      stats = rankedVec,
                      minSize=15,
                      maxSize=500,
                      nperm=10000);
  } else {
    fgseaRes <- fgsea(pathways = current.geneset, 
                      stats = rankedVec,
                      minSize=15,
                      maxSize=500);
  }
  
  fgseaRes <- fgseaRes[!duplicated(fgseaRes$pathway),];
  rownames(fgseaRes) <- make.names(fgseaRes$pathway, unique=TRUE)
  fgseaRes <- fgseaRes[,c("size","ES", "pval", "pathway", "padj")]
  fgseaRes <- fgseaRes[order(fgseaRes$pval),]
  if(nrow(fgseaRes[which(fgseaRes$pval < 0.05),])<20 ){
    if(nrow(fgseaRes)>20){
      fgseaRes <- fgseaRes[c(1:20),]
    }
  }else{
    fgseaRes <- fgseaRes[which(fgseaRes$pval < 0.05),]
  } 
  
  current.mset <- current.geneset[fgseaRes$pathway]
  current.mset <- current.mset[!duplicated(names(current.mset))]
  
  ora.vec <- names(rankedVec)
  ora.nms <- ora.vec #doEntrez2SymbolMapping(ora.vec)
  hits.query <- lapply(current.mset, 
                       function(x) {
                         unique(ora.nms[ora.vec%in%unlist(x)]);
                       });
  
  set.num <- unlist(lapply(current.mset, function(x){length(unique(x))}), use.names=TRUE);
  names(hits.query) <- names(current.mset);
  hit.num<-unlist(lapply(hits.query, function(x){length(x)}), use.names=TRUE);
  
  qs::qsave(hits.query, "hits_query.qs");
  fgseaRes$hits <- hit.num[which(fgseaRes$pathway %in% names(hit.num))] 
  fgseaRes$total <- set.num[which(fgseaRes$pathway %in% names(set.num))]
  
  fgseaRes <- fgseaRes[which(fgseaRes$hits>1),];
  fgseaRes <- fgseaRes[which(fgseaRes$hits<500),];
  fgseaRes <- fgseaRes[which(fgseaRes$total<2000),];
  
  fgseaRes=fgseaRes[order(fgseaRes$pval),];
  if(nrow(fgseaRes[which(fgseaRes$pval < 0.05),])<20 ){
    if(nrow(fgseaRes)>20){
      fgseaRes <- fgseaRes[c(1:20),];
    }
  }else{
    fgseaRes <- fgseaRes[which(fgseaRes$pval < 0.05),];
  } 
  
  fgseaRes <- data.frame(fgseaRes, stringsAsFactors=FALSE);
  
  #get gene symbols
  current.msg <<- "Functional analysis was completed";
  
  # write json
  fun.anot <- hits.query; 
  fun.pval <- fgseaRes[,3]; if(length(fun.pval) ==1) { fun.pval <- matrix(fun.pval) };
  fun.padj <- fgseaRes[,5]; if(length(fun.padj) ==1) { fun.padj <- matrix(fun.padj) };
  es.num <- fgseaRes[,2]; if(length(es.num) ==1) { es.num <- matrix(es.num) };
  fun.ids <- as.vector(setres$current.setids[names(fun.anot)]); 
  if(length(fun.ids) ==1) { fun.ids <- matrix(fun.ids) };
  
  json.res <- list(
    fun.link = setres$current.setlink[1],
    fun.anot = fun.anot,
    fun.ids = fun.ids,
    fun.pval = fun.pval,
    fun.padj = fun.padj,
    pathname = fgseaRes[,"pathway"],
    es.num = es.num,
    hit.num = fgseaRes[,"hits"],
    total = fgseaRes[,"total"]
  );
  

  json.res$org <- data.org
  json.res$analType <- anal.type
  json.res$naviString <- "GSEA";
  
  json.mat <- RJSONIO::toJSON(json.res);
  json.nm <- paste(file.nm, ".json", sep="");
  partialToBeSaved <- c(partialToBeSaved, c(json.nm, "current_geneset.qs"))
  sink(json.nm)
  cat(json.mat);
  sink();
  
  # write csv
  
  ftype <- fun.type
  if(fun.type %in% c("bp", "mf", "cc")){
    ftype <- paste0("go_", fun.type);
  }
  
  csvDf <- data.frame(Name=fgseaRes$pathway, Total=fgseaRes$total, Hits=fgseaRes$hits, EnrichmentScore=fgseaRes$ES, Pval=fgseaRes$pval, Padj=fgseaRes$padj);
  fast.write(csvDf, file=paste0(file.nm, ".csv"));

  return(1);
}


# ======================================================================
# FULL per-layer differential stats (ALL features, no significance filter)
# ======================================================================
# Ranked-list methods (GSEA) need the whole feature distribution per layer.
# Uses reductionSet$comp.res + comp.res.inx (per-layer index), returns
# enrichment ids (entrez / KEGG) so ids match the pathway libraries. Returns
# list(layerName -> data.frame(id, coef, pval, type)).
.PathwayFullLayers <- function() {
  if (!exists("mdata.all")) return(list())
  active <- names(mdata.all)[unlist(mdata.all) == 1]
  out <- list()
  for (nm in active) {
    ds <- tryCatch(readDataset(nm), error = function(e) NULL)
    if (is.null(ds)) next
    cr <- ds$comp.res                                   # per-layer differential (limma), as PerformGSEA uses
    if (is.null(cr) || nrow(cr) == 0L) next
    ids <- as.character(cr$ids)
    eids <- ds$enrich_ids                               # map raw label -> enrichment id (entrez / KEGG) where needed
    if (!is.null(eids)) { hit <- ids %in% names(eids); ids[hit] <- as.character(eids[ids[hit]]) }
    signed <- any(c("coefficient", "logFC") %in% colnames(cr))
    coef <- if ("coefficient" %in% colnames(cr)) suppressWarnings(as.numeric(cr$coefficient))
            else if ("logFC" %in% colnames(cr)) suppressWarnings(as.numeric(cr$logFC))
            else {
              # Discrete multi-group (>2) design: limma runs an F-test, so there is no
              # single logFC -- comp.res holds one group-vs-reference contrast column per
              # non-reference level (e.g. "Second_tri.First_tri"). Use the strongest
              # contrast per feature (largest |value|, sign preserved) as a representative
              # fold change so member nodes still colour by direction of change (colour only:
              # signed = FALSE tells multiGSEA to rank such layers by p alone).
              statcols <- c("AveExpr", "F", "t", "P.Value", "adj.P.Val", "B", "ids", "label")
              cc <- setdiff(colnames(cr), statcols)
              cc <- cc[vapply(cc, function(k) is.numeric(cr[[k]]), logical(1))]
              if (length(cc)) {
                m <- suppressWarnings(as.matrix(cr[, cc, drop = FALSE])); m[!is.finite(m)] <- 0
                vapply(seq_len(nrow(m)), function(i) { r <- m[i, ]; r[which.max(abs(r))] }, numeric(1))
              } else rep(0, nrow(cr))
            }
    p <- if ("P.Value" %in% colnames(cr)) suppressWarnings(as.numeric(cr$P.Value))
         else if ("pval" %in% colnames(cr)) suppressWarnings(as.numeric(cr$pval))
         else rep(NA_real_, nrow(cr))
    ok <- !is.na(ids) & nzchar(ids) & !is.na(p)
    if (any(ok)) out[[nm]] <- data.frame(id = ids[ok], coef = coef[ok], pval = p[ok],
                                         type = if (!is.null(ds$type)) ds$type else "",
                                         signed = signed, stringsAsFactors = FALSE)
  }
  out
}

# Per-layer pathway z (pathways x layers, NA = not tested): signed from a two-sided GSEA p and its NES,
# else one-sided (scoreType "pos" p).
.mgsea.z <- function(pmat, nes = NULL) {
  p <- pmin(pmax(pmat, 1e-300), 1)
  if (is.null(nes)) qnorm(pmin(p, 1 - 1e-16), lower.tail = FALSE) else sign(nes) * qnorm(p / 2, lower.tail = FALSE)
}

# Stouffer's sum over the layers each pathway is tested in, divided by its sd when the layers' z are correlated
# (r over the pathways both test, 10 or more; a negative r is set to 0, so never below the independent case).
.mgsea.combine <- function(z) {
  R <- diag(ncol(z))
  for (i in seq_len(ncol(z))) for (j in seq_len(i - 1L)) {
    ok <- !is.na(z[, i]) & !is.na(z[, j])
    r <- if (sum(ok) >= 10L) suppressWarnings(stats::cor(z[ok, i], z[ok, j])) else NA
    if (is.finite(r)) R[i, j] <- R[j, i] <- max(r, 0)
  }
  pres <- 1 * !is.na(z)
  rowSums(z, na.rm = TRUE) / sqrt(rowSums((pres %*% R) * pres))
}

#'Multi-omics Gene Set Enrichment Analysis (our own implementation)
#'Ranked-list GSEA per omics layer against the app's OWN curated KEGG libraries
#'(genes/proteins -> "kegg", metabolites -> "keggm") via fgsea, then combines the
#'per-layer pathway results across layers with an NA-aware Stouffer Z. No
#'external pathway source (no multiGSEA/graphite) -- reuses .loadEnrichLib so it
#'covers the app's full organism set. Two groups or a numeric trait: features ranked
#'by sign(logFC) * -log10(p) (multiGSEA::rankFeatures), each layer's pathway turned
#'into a signed z, so a pathway up in one layer and down in another cancels, and the
#'combined direction is reported. Three or more groups: the F test has no direction,
#'so features are ranked by -log10(p), tested one-sided (fgsea scoreType "pos") and
#'combined unsigned. Layers share samples, so the Stouffer sum is scaled by the
#'correlation of the layers' z over the pathways both test.
#'Writes <file.nm>.json (viewer) + <file.nm>.csv. With one layer it is plain GSEA on that layer.
#'@export
PerformMultiGSEA <- function(file.nm = "multigsea", combine.method = "stouffer", database = "kegg") {
  require("fgsea")
  full <- .PathwayFullLayers()
  # gene/protein layers use the "<db>" gene library; metabolite layers the "<db>m" library.
  # KEGG keeps its historical names (kegg/keggm); every other db follows the <db>/<db>m pattern
  # (ramp/rampm, reactome/reactomem, wikipathways/wikipathwaysm, ...).
  gene.lib <- if (database == "kegg") "kegg" else database
  met.lib  <- if (database == "kegg") "keggm" else paste0(database, "m")
  libmap <- function(t) if (.base.type(t) %in% c("rna_b", "prot")) gene.lib
                        else if (grepl("^met_[tu]", t)) met.lib else NA_character_
  taxa <- startsWith(database, "tsea_")   # a taxon set library: the microbiome layers only
  signed <- all(vapply(full, function(d) isTRUE(d$signed[1L]), logical(1)))
  perLayer <- list(); disp.map <- character(0); memb.acc <- list()
  cover <- list()   # per layer: features ranked, in the library's sets, sets tested (or why it is not tested), for the page
  for (nm in names(full)) {
    fr <- full[[nm]]
    if (taxa) {
      if (!grepl("^mic", fr$type[1L])) next
      sets <- .pw.taxon.sets(fr$id)
      geneset <- sets[[.fa.taxon.dbs[[database]]]]
    } else {
      lib <- libmap(fr$type[1L]); if (is.na(lib)) { cover[[nm]] <- list(why = "no pathway library for this kind of feature"); next }
      geneset <- tryCatch(.loadEnrichLib(lib, data.org), error = function(e) NULL)$current.geneset
    }
    if (length(geneset) == 0L) { cover[[nm]] <- list(why = "no sets in this library"); next }
    d <- fr[order(fr$pval), ]; d <- d[!duplicated(d$id), ]
    p <- pmax(suppressWarnings(as.numeric(d$pval)), 1e-300)
    lfc <- suppressWarnings(as.numeric(d$coef)); lfc[is.na(lfc)] <- 0
    score <- if (signed) sign(lfc) * -log10(p) else -log10(p)   # signed == multiGSEA::rankFeatures(lfc, p)
    names(score) <- d$id; score <- score[is.finite(score)]
    score <- score[!duplicated(names(score))]
    cover[[nm]] <- list(n = length(score), inLib = sum(names(score) %in% unique(unlist(geneset, use.names = FALSE))), sets = 0L)
    if (length(score) < 3L) next
    # a fixed seed: fgsea's p-values come from random sampling, so a re-run gave other pathways at FDR < 0.05
    fg <- tryCatch(withr::with_seed(1, fgsea::fgsea(pathways = geneset, stats = score, minSize = 5, maxSize = 500,
                                                    scoreType = if (signed) "std" else "pos")),
                   error = function(e) NULL)
    if (is.null(fg) || nrow(fg) == 0L) next
    cover[[nm]]$sets <- nrow(fg)
    pw <- as.character(fg$pathway); np <- tolower(trimws(pw))
    disp.map[np] <- pw
    perLayer[[nm]] <- data.frame(np = np, pval = as.numeric(fg$pval), nes = as.numeric(fg$NES), size = as.integer(fg$size), stringsAsFactors = FALSE)
    perLayer[[nm]]$lead <- lapply(fg$leadingEdge, as.character)
    hit.feats <- names(score)                              # accumulate hit members per pathway (overlap edges)
    for (k in seq_along(pw)) {
      gm <- intersect(as.character(geneset[[pw[k]]]), hit.feats)
      if (length(gm)) memb.acc[[np[k]]] <- union(memb.acc[[np[k]]], gm)
    }
  }
  present <- names(perLayer)
  if (length(present) < 1L) {
    current.msg <<- if (taxa) "No set of this taxon library has 5 or more of the measured taxa." else
      "GSEA needs an omics layer whose features map to the pathway library (genes, proteins or metabolites).";
    return(0);
  }
  # one layer: Stouffer's combination of a single p is that p, so this is plain GSEA on the layer

  all.np <- unique(unlist(lapply(perLayer, function(d) d$np)))
  all.np <- all.np[!is.na(all.np) & nzchar(all.np)]
  pmat <- nmat <- matrix(NA_real_, nrow = length(all.np), ncol = length(present),
                         dimnames = list(all.np, present))
  for (nm in present) {
    d <- perLayer[[nm]]; d <- d[!duplicated(d$np), ]
    ri <- match(d$np, all.np); keep <- !is.na(ri)
    pmat[cbind(ri[keep], match(nm, present))] <- d$pval[keep]
    nmat[cbind(ri[keep], match(nm, present))] <- d$nes[keep]
  }
  z <- .mgsea.z(pmat, if (signed) nmat)
  keep <- rowSums(!is.na(z)) > 0L
  pmat <- pmat[keep, , drop = FALSE]; z <- z[keep, , drop = FALSE]; all.np <- all.np[keep]
  n.layers <- rowSums(!is.na(pmat))
  zc <- .mgsea.combine(z)
  combined <- if (signed) 2 * pnorm(-abs(zc)) else pnorm(zc, lower.tail = FALSE)
  padj <- stats::p.adjust(combined, method = "BH")
  direction <- if (signed) ifelse(zc > 0, "up", ifelse(zc < 0, "down", "")) else rep("", length(zc))

  disp <- unname(disp.map[all.np])
  res <- data.frame(Name = disp, pmat, Combined_P = combined, FDR = padj,
                    N_Layers = n.layers, check.names = FALSE, stringsAsFactors = FALSE)
  if (signed) res$Direction <- direction
  ord <- order(res$Combined_P); res <- res[ord, , drop = FALSE]
  pcols <- present

  json.res <- list(
    pathname   = res$Name,
    fun.pval   = res$Combined_P,
    fun.padj   = res$FDR,
    layer.pval = as.list(res[, pcols, drop = FALSE]),
    n.layers   = res$N_Layers,
    direction  = direction[ord],
    signed     = signed,
    layers     = present,
    org        = data.org,
    naviString = "MultiGSEA"
  )
  sink(paste0(file.nm, ".json")); cat(RJSONIO::toJSON(json.res)); sink();
  fast.write(res, file = paste0(file.nm, ".csv"));
  # Id carries the combined direction (multiGSEA has no pathway ids to show); empty with 3+ groups
  pathway.res.mat <<- data.frame(Name = res$Name, Id = direction[ord], Hits = res$N_Layers,
                                 Pval = res$Combined_P, Padj = res$FDR, stringsAsFactors = FALSE);
  # the page's table (pathway_gsea.js, written with the map ids by PerformPathwayAnalysis): each layer's own NES, p and
  # set size, the layers' coverage, the comparison, and a pathway folded under a stronger one whose leading features
  # hold half or more of its own (3 or more), as Cell cycle and Oocyte meiosis share their CDKs and cyclins
  lead <- lapply(all.np[ord], function(np) unique(unlist(lapply(present, function(nm) { d <- perLayer[[nm]]; j <- match(np, d$np); if (is.na(j)) NULL else d$lead[[j]] }))))
  fold <- rep(NA_integer_, length(lead)); reps <- integer()
  for (i in seq_along(lead)) {
    for (k in reps) { s <- length(intersect(lead[[i]], lead[[k]])); if (s >= 3 && s >= 0.5 * min(length(lead[[i]]), length(lead[[k]]))) { fold[i] <- k; break } }
    if (is.na(fold[i])) reps <- c(reps, i)
  }
  lay.nm <- function(nm) { rt <- tryCatch(readDataset(nm)$readableType, error = function(e) NULL); if (is.null(rt)) nm else rt }
  ds1 <- tryCatch(readDataset(present[1]), error = function(e) NULL)
  pathway.gsea.table <<- list(signed = signed, lib = database,
    contrast = tryCatch(gsub("-", " vs ", paste(colnames(ds1$fit.obj$contrasts), collapse = ", ")), error = function(e) ""),
    var = if (is.null(ds1$analysis.var)) "" else as.character(ds1$analysis.var)[1],
    layers = lapply(names(full), function(nm) c(list(file = nm, name = lay.nm(nm), tested = nm %in% present), cover[[nm]])),
    present = I(present),
    rows = lapply(seq_along(ord), function(i) {
      np <- all.np[ord[i]]
      list(name = res$Name[i], p = signif(res$Combined_P[i], 3), fdr = signif(res$FDR[i], 3), dir = if (signed) direction[ord[i]] else "",
           L = lapply(present, function(nm) { d <- perLayer[[nm]]; j <- match(np, d$np)
             if (is.na(j)) NULL else list(nes = round(d$nes[j], 3), p = signif(d$pval[j], 3), size = d$size[j]) }),
           fold = if (is.na(fold[i])) NULL else fold[i] - 1L)
    }))
  # ---- shared enrichment-map contract (per-omics layer_scores + hit members) ----
  ls.mat <- -log10(pmat); ls.mat[!is.finite(ls.mat)] <- 0            # rows = all.np, cols = present
  layer_scores <- setNames(lapply(seq_len(nrow(ls.mat)),
                    function(i) as.list(setNames(ls.mat[i, ], present))), all.np)
  # per-feature fold change (largest |coef| across layers) for colouring member nodes
  allc <- do.call(rbind, lapply(full, function(d) data.frame(id = d$id, coef = d$coef, stringsAsFactors = FALSE)))
  allc <- allc[order(-abs(allc$coef)), , drop = FALSE]; allc <- allc[!duplicated(allc$id), , drop = FALSE]
  feat.coef <- setNames(allc$coef, allc$id)
  pathway.emap.data <<- list(
    layers   = present,
    pathways = data.frame(id = all.np, name = unname(disp.map[all.np]),
                          fdr = padj, pval = combined, stringsAsFactors = FALSE),
    layer_scores = layer_scores,
    score.type = "neglogp",   # pie slices = per-layer -log10(enrichment p)
    members  = memb.acc[all.np],
    feat.coef = feat.coef
  );
  current.msg <<- if (length(present) == 1L) "GSEA was completed on the one omics layer (nothing to combine)." else "Multi-omics GSEA was completed";
  return(1);
}

# p of each pathway's link to metadata column x against random sets of its size from the same layers. A MOGSA score is the
# sum of its members' contributions (rows of Rf, features x samples); the first components follow the strongest effect,
# so even a set of unchanged genes gets a score that follows it (in tools/test_mogsa.R an unchanged set reached R2 0.86).
# The share of the sum's variation x explains (its squared projection on x's directions) is compared with that of random
# sets: a normal approximation of a sum of features drawn without replacement from each layer, as mogsa's own per-sample p
# values, simulated B times (one-sided: random sets already follow a broad effect, a set of unchanged genes less so).
.mg.comp.p <- function(Rf, inc, lay, x, B = 20000L){
  ok <- !is.na(x)
  D <- if (is.numeric(x)) cbind(x[ok]) else stats::model.matrix(~ g, data.frame(g = droplevels(factor(x[ok]))))[, -1, drop = FALSE]
  q <- qr(scale(D, scale = FALSE))
  if (q$rank == 0L) return(rep(NA_real_, ncol(inc)))
  RW <- Rf[, ok, drop = FALSE] %*% qr.Q(q)[, seq_len(q$rank), drop = FALSE]
  uni <- which(rowSums(inc) > 0)
  st <- lapply(split(uni, lay[uni]), function(i) list(N = length(i), mu = colMeans(RW[i, , drop = FALSE]), S = stats::cov(RW[i, , drop = FALSE])))
  old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  set.seed(1); Z <- matrix(stats::rnorm(B * q$rank), B)
  if (!is.null(old)) assign(".Random.seed", old, envir = globalenv())
  vapply(seq_len(ncol(inc)), function(k){
    j <- which(inc[, k]); m <- 0; S <- 0
    for (l in names(st)) {
      n <- sum(lay[j] == l); if (!n) next
      m <- m + n * st[[l]]$mu; S <- S + n * (st[[l]]$N - n) / max(st[[l]]$N - 1, 1) * st[[l]]$S
    }
    Lc <- tryCatch(chol(S), error = function(e) NULL)   # a set holding a whole layer: nothing random to compare with
    if (is.null(Lc)) return(NA_real_)
    sim <- rowSums(sweep(Z %*% Lc, 2, m, "+")^2)
    (1 + sum(sim >= sum(colSums(RW[j, , drop = FALSE])^2))) / (B + 1)
  }, numeric(1))
}

#'Multi-omics gene set analysis (MOGSA, Meng et al. 2019): a score per pathway and sample, combining the layers.
#'The layers are put together by multiple factor analysis (mogsa::moa, each layer weighted by its inertia) and every
#'layer's pathway members are projected on the first components; a score splits exactly into the parts each layer
#'gives. Genes and compounds share the pathways when the organism has the combined library (integ), so metabolomics
#'layers take part. Each score is tested against every metadata column with the factor summary's tests
#'(.fa.meta.assoc, util_factor_atlas.R: a mixed model when individuals repeat) and against random sets of its size
#'(.mg.comp.p); a link counts when both pass (the larger p; BH over all tests).
#'Writes <file.nm>_mogsa.json (the page's heatmap), <file.nm>_mogsa_scores.csv and <file.nm>.csv; fills
#'pathway.emap.data (the page's pathway map: FDR of the link, each layer's share of the score, measured members).
#'@export
PerformMogsa <- function(file.nm = "mogsa", database = "kegg") {
  if (!requireNamespace("mogsa", quietly = TRUE)) {
    current.msg <<- "The mogsa R package is not installed on this server."; return(0);
  }
  if (!exists(".fa.meta.assoc", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_factor_atlas.R")
  lib <- tryCatch(.loadEnrichLib(if (database == "kegg") "integ" else paste0(database, "_integ"), data.org), error = function(e) NULL)
  if (is.null(lib)) lib <- tryCatch(.loadEnrichLib(database, data.org), error = function(e) NULL)   # genes only
  if (is.null(lib) || length(lib$current.geneset) == 0L) {
    current.msg <<- paste0("Could not load the '", database, "' pathway library for organism '", data.org, "'."); return(0);
  }
  gs <- lib$current.geneset; gs <- gs[!is.na(names(gs))]
  X <- list(); labs <- character()
  for (nm in names(mdata.all)[unlist(mdata.all) == 1]) {
    ds <- tryCatch(readDataset(nm), error = function(e) NULL)
    if (is.null(ds) || !(.base.type(ds$type) %in% c("rna_b", "prot") || grepl("^met_", ds$type))) next
    m <- .int.data(ds); m <- m[stats::complete.cases(m), , drop = FALSE]
    ids <- rownames(m); e <- ds$enrich_ids                  # raw label -> entrez / KEGG compound
    if (!is.null(e)) { hit <- ids %in% names(e); ids[hit] <- as.character(e[ids[hit]]) }
    rownames(m) <- ids
    if (sum(ids %in% unlist(gs)) < 5L) next
    X[[nm]] <- m; labs[nm] <- if (is.null(ds$readableType)) nm else ds$readableType
  }
  smpl <- if (length(X)) Reduce(intersect, lapply(X, colnames)) else character()
  if (length(X) < 2L || length(smpl) < 6L) {
    current.msg <<- "MOGSA needs two or more transcriptomics, proteomics or metabolomics layers whose features map to the pathways, on 6 or more shared samples."; return(0);
  }
  X <- lapply(X, function(m) m[, smpl, drop = FALSE])
  sup <- tryCatch(mogsa::prepSupMoa(X, geneSets = gs, minMatch = 5, maxMatch = 500), error = function(e) NULL)
  if (is.null(sup) || ncol(sup[[1]]) == 0L) { current.msg <<- "No pathway has 5 or more measured members."; return(0); }
  # shortcut: 5 components (fewer with few samples), as the method paper's examples; upgrade to mogsa::moGap if scores look unstable
  nf <- min(5L, length(smpl) - 1L)
  res <- tryCatch(mogsa::mogsa(x = X, sup = sup, nf = nf, proc.row = "center_ssq1", w.data = "inertia", statis = TRUE),
                  error = function(e) { current.msg <<- paste("MOGSA failed:", conditionMessage(e)); NULL })
  if (is.null(res)) return(0);
  S <- mogsa::getmgsa(res, "score")                        # pathways x samples
  part <- mogsa::getmgsa(res, "score.data")                # per layer, summing to S
  ss <- vapply(part, function(p) rowSums(p^2), numeric(nrow(S)))
  ss <- matrix(ss, nrow = nrow(S), dimnames = list(rownames(S), names(part)))
  share <- ss / pmax(rowSums(ss), 1e-300)
  shareTxt <- apply(share, 1, function(r) paste0(labs[colnames(share)], " ", round(100 * r), "%", collapse = ", "))

  rdt <- .get.rdt.set()
  meta <- rdt$dataSet$meta.info
  meta <- meta[match(smpl, rownames(meta)), setdiff(colnames(meta), .id.columns(rdt)), drop = FALSE]
  types <- rdt$dataSet$meta.types[colnames(meta)]; types[is.na(types)] <- "disc"
  a <- if (ncol(meta)) .fa.meta.assoc(t(S), meta, types, character(), .person.of(smpl, rdt)) else NULL
  if (!is.null(a) && nrow(a)) {
    mo <- res@moa
    Rf <- (as.matrix(mo@loading[, seq_len(nf), drop = FALSE]) %*% t(mo@fac.scr[, seq_len(nf), drop = FALSE])) * mo@w.data
    inc <- do.call(rbind, sup) != 0                       # features (layers in order) x pathways, as S's rows
    lay <- rep(names(X), vapply(X, nrow, 1L))
    for (cn in unique(a$meta)) {
      x <- if (types[[cn]] == "cont") suppressWarnings(as.numeric(as.character(meta[[cn]]))) else {
        v <- as.character(meta[[cn]]); v[v %in% c("", "NA")] <- NA; factor(v) }
      pc <- .mg.comp.p(Rf, inc, lay, x)
      i <- a$meta == cn
      a$p[i] <- pmax(a$p[i], ifelse(is.na(pc[a$factor[i]]), 1, pc[a$factor[i]]))
    }
    a$fdr <- stats::p.adjust(a$p, "BH")
  }
  best <- data.frame(set = seq_len(nrow(S)), p = NA_real_, fdr = NA_real_, link = "", meta = "")
  if (!is.null(a) && nrow(a)) {
    a <- a[order(a$p), , drop = FALSE]; a <- a[!duplicated(a$factor), , drop = FALSE]   # each pathway's strongest link
    i <- a$factor
    best$p[i] <- a$p; best$fdr[i] <- a$fdr; best$meta[i] <- a$meta
    best$link[i] <- sprintf("%s: %s (R² %.2f)", a$meta, a$detail, a$r2)
  }
  o <- order(best$p, -rowSums(S^2), na.last = TRUE)       # no metadata: the most variable scores first
  out <- data.frame(Name = rownames(S)[o], Link = best$link[o], Layers = shareTxt[o], Pval = best$p[o], Padj = best$fdr[o],
                    stringsAsFactors = FALSE)
  fast.write(out, file = paste0(file.nm, ".csv"))
  fast.write(S, file = paste0(file.nm, "_mogsa_scores.csv"))
  pathway.res.mat <<- data.frame(Name = out$Name, Id = out$Link, Hits = out$Layers, Pval = out$Pval, Padj = out$Padj,
                                 stringsAsFactors = FALSE)
  memb <- lapply(seq_len(nrow(S)), function(k) unique(unlist(lapply(names(X), function(l) rownames(X[[l]])[sup[[l]][, k] != 0]))))
  pathway.emap.data <<- list(
    layers = names(X),
    pathways = data.frame(id = rownames(S), name = rownames(S), fdr = ifelse(is.na(best$fdr), 1, best$fdr),
                          pval = ifelse(is.na(best$p), 1, best$p), stringsAsFactors = FALSE),
    layer_scores = stats::setNames(lapply(seq_len(nrow(S)), function(k) as.list(share[k, ])), rownames(S)),
    score.type = "share",   # pie slices / map colours = each layer's share of the score
    members = stats::setNames(memb, rownames(S)))
  top <- head(o, 30L)
  mcols <- colnames(meta)
  json <- list(samples = smpl, sets = rownames(S)[top], link = best$link[top], layers = unname(shareTxt[top]),
               score = lapply(top, function(k) unname(signif(S[k, ], 4))),   # unnamed: an array, not an object
               meta = lapply(stats::setNames(mcols, mcols), function(cn) as.character(meta[[cn]])),
               types = as.list(types), first = if (length(top) && nzchar(best$meta[top[1]])) best$meta[top[1]] else if (length(mcols)) mcols[1] else "")
  sink(paste0(file.nm, "_mogsa.json")); cat(RJSONIO::toJSON(json)); sink();
  current.msg <<- paste0("MOGSA scored ", nrow(S), " pathways in ", length(smpl), " samples from ", length(X), " layers.")
  return(1);
}

#'Shared multi-omics enrichment map (pie-node pathway network)
#'Builds a pathway-to-pathway network from the last method's `pathway.emap.data`:
#'nodes = pathways (size by -log10 FDR, pie slices by per-omics layer_scores),
#'edges = Jaccard overlap of hit members. Emits <file.nm>.json for the Cytoscape
#'pie-node viewer. Works for any method that fills pathway.emap.data.
#'@export
PerformPathwayEnrichMap <- function(file.nm = "pathway_emap", topN = 75, min.overlap = 0.15, database = "") {
  e <- if (exists("pathway.emap.data")) pathway.emap.data else NULL
  if (is.null(e) || is.null(e$pathways) || nrow(e$pathways) == 0L) {
    current.msg <<- "No pathway result available for the enrichment map."; return(0);
  }
  pw <- e$pathways; pw <- pw[order(pw$fdr), , drop = FALSE]
  if (nrow(pw) > topN) pw <- pw[seq_len(topN), , drop = FALSE]
  ids <- as.character(pw$id); memb <- e$members
  jac <- function(a, b) { a <- unique(a); b <- unique(b)
    if (!length(a) || !length(b)) return(0); length(intersect(a, b)) / length(union(a, b)) }
  edges <- list(); eid <- 0L
  if (length(ids) > 1L) for (i in 2:length(ids)) for (j in 1:(i - 1L)) {
    o <- jac(memb[[ids[i]]], memb[[ids[j]]])
    if (o >= min.overlap) { eid <- eid + 1L
      edges[[eid]] <- list(id = eid, source = ids[i], target = ids[j], overlap = round(o, 3)) }
  }
  require("igraph")
  el <- if (length(edges)) do.call(rbind, lapply(edges, function(x) c(x$source, x$target))) else matrix(character(0), ncol = 2)
  g <- igraph::graph_from_data_frame(
         if (nrow(el)) data.frame(from = el[, 1], to = el[, 2], stringsAsFactors = FALSE)
         else data.frame(from = character(0), to = character(0)),
         directed = FALSE, vertices = data.frame(name = ids, stringsAsFactors = FALSE))
  pos <- igraph::layout_with_fr(g); rownames(pos) <- igraph::V(g)$name; pos <- pos[ids, , drop = FALSE]
  # the pathway map's regions: the pathways at FDR < 0.05 by the classes of their library they share (.fa.set.groups)
  cats <- vector("list", length(ids)); lib <- c(kegg = "KEGG", reactome = "Reactome", go_bp = "GO BP")[database]
  sig <- which(pw$fdr < 0.05)
  if (!is.na(lib) && length(sig)) {
    if (!exists(".fa.set.groups", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_factor_atlas.R")
    cats[sig] <- .fa.set.groups(as.character(pw$name[sig]), lib)
  }
  nodes <- lapply(seq_along(ids), function(i) {
    ls <- e$layer_scores[[ids[i]]]
    if (is.null(ls)) ls <- as.list(setNames(rep(0, length(e$layers)), e$layers))
    gm <- unique(as.character(memb[[ids[i]]]))
    list(id = ids[i], label = pw$name[i], fdr = signif(pw$fdr[i], 4),
         nhits = length(gm),
         # hit member genes for the bipartite (pathway-feature) view; capped to bound graph size
         members = as.list(head(gm, 60L)),
         allmembers = as.list(gm),   # uncapped, for the pathway map's areas and overlaps (pathway_sets.js)
         layer_scores = ls, x = round(pos[i, 1], 3), y = round(pos[i, 2], 3),
         cat = if (length(cats[[i]])) as.list(cats[[i]]) else NULL)   # its regions, outermost first
  })
  netData <- list(nodes = nodes, edges = edges, layers = e$layers,
                  layer_labels = lapply(setNames(e$layers, e$layers), function(nm) {
                    rt <- tryCatch(readDataset(nm)$readableType, error = function(err) NULL)
                    if (is.null(rt)) nm else rt }),
                  org = data.org, naviString = "PathwayEnrichMap",
                  # tells the viewer how to label the per-layer pie values:
                  # neglogp (multiGSEA) | share (MOGSA)
                  score_type = if (!is.null(e$score.type)) e$score.type else "neglogp")
  # per-feature fold change for the shown member features (colours the double-click member nodes)
  if (!is.null(e$feat.coef)) {
    all.memb <- unique(unlist(lapply(nodes, function(n) unlist(n$members))))
    mfc <- e$feat.coef[intersect(all.memb, names(e$feat.coef))]
    if (length(mfc)) { fcl <- as.list(round(as.numeric(mfc), 3)); names(fcl) <- names(mfc); netData$feat_fc <- fcl }
  }
  sink(paste0(file.nm, ".json")); cat(RJSONIO::toJSON(netData)); sink();
  current.msg <<- "Pathway enrichment map generated"; return(1);
}

# ======================================================================
# Dispatcher + table getters for the standalone Pathway Analysis view
# ======================================================================
# Routes to a cross-omics pathway method, stashes a unified result table in the
# global `pathway.res.mat` (Name, Id, Hits, Pval, Padj), and writes a uniform
# <file.nm>_chart.json for the bubble chart. Returns 1 on success, 0 otherwise
# (with current.msg set). Joint gene+metabolite KEGG is available through the
# existing Functional Exploration flow and will be merged here in a later pass.
# The libraries a pathway page offers ("<code>|<label>"): those with sets for the omics types the method uses on this
# data, as the factor summary offers each layer only what its features match. Genes and proteins: the <db> library;
# metabolites: <db>m for multiGSEA, the combined <db>_integ (KEGG: integ) for MOGSA.
# The labels are the library names the rest of the app uses (the factor summary's picker, the 3D explorers' Library menu).
PathwayLibraries <- function(method = "multigsea") {
  types <- if (exists("mdata.all")) vapply(names(mdata.all)[unlist(mdata.all) == 1], function(nm)
    tryCatch(as.character(readDataset(nm)$type)[1], error = function(e) ""), "") else character()
  gene <- any(.base.type(types) %in% c("rna_b", "prot")); met <- any(grepl("^met_", types))
  has <- function(f) file.exists(.oa.lib.file(paste0(data.org, "/", f, ".rds")))
  libs <- c(kegg = "KEGG", reactome = "Reactome", wikipathways = "WikiPathways", go_bp = "GO BP", go_cc = "GO CC", go_mf = "GO MF")
  out <- character()
  for (l in names(libs)) {
    g <- gene && has(l)
    m <- met && has(if (method == "mogsa") { if (l == "kegg") "integ" else paste0(l, "_integ") } else if (l == "kegg") "keggm" else paste0(l, "m"))
    if (g || m) out <- c(out, paste0(l, "|", libs[[l]]))
  }
  mic <- names(types)[grepl("^mic", types)]
  if (method == "multigsea" && length(mic)) {   # taxon sets, for the microbiome layers only (tsea_* as on the 2D scatter)
    full <- .PathwayFullLayers()
    tl <- unique(unlist(lapply(full[intersect(mic, names(full))], function(d) names(.pw.taxon.sets(d$id)))))
    tl <- .fa.taxon.dbs[.fa.taxon.dbs %in% tl]
    out <- c(out, if (length(tl)) paste0(names(tl), "|", tl))
  }
  out
}

# MicrobiomeAnalyst's taxon set libraries for a microbiome layer, each set as the layer's own taxa (util_factor_atlas.R)
.pw.taxon.sets <- function(ids) {
  if (!exists(".fa.taxon.libs", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_factor_atlas.R")
  .fa.taxon.libs(.fa.taxon.keys(ids))$libs
}

PerformPathwayAnalysis <- function(method = "multigsea", file.nm = "pathway_res", database = "kegg") {
  current.msg <<- ""; pathway.res.mat <<- NULL; pathway.res.db <<- database;   # the library: its maps (util_pathway_maps.R)
  pathway.gsea.table <<- NULL;
  rc <- tryCatch({
    if (method == "multigsea")           PerformMultiGSEA(file.nm, database = database)
    else if (method == "mogsa")          PerformMogsa(file.nm, database = database)
    else { current.msg <<- paste("Unknown pathway method:", method); 0 }
  }, error = function(e) { current.msg <<- paste("Pathway analysis failed:", conditionMessage(e)); 0 })
  if (identical(as.integer(rc), 1L) && !is.null(pathway.res.mat) && nrow(pathway.res.mat) > 0L) {
    d <- pathway.res.mat
    chart <- list(name = as.character(d$Name), pval = as.numeric(d$Pval),
                  padj = as.numeric(d$Padj), hits = suppressWarnings(as.numeric(d$Hits)))
    sink(paste0(file.nm, "_chart.json")); cat(RJSONIO::toJSON(chart)); sink();
    if (method == "multigsea" && !is.null(pathway.gsea.table)) {   # the page's table, each pathway with its map when it has one
      tb <- pathway.gsea.table
      mp <- tryCatch({ if (!exists("PathwayMapIds", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_pathway_maps.R"); PathwayMapIds() },
                     error = function(e) character(0))
      if (length(mp) == length(tb$rows)) for (i in which(nzchar(mp))) tb$rows[[i]]$map <- mp[i]
      writeLines(as.character(jsonlite::toJSON(tb, auto_unbox = TRUE, null = "null", na = "null", digits = NA)), paste0(file.nm, "_table.json"))
    }
    tryCatch(PerformPathwayEnrichMap(paste0(file.nm, "_emap"), database = database), error = function(e) NULL);  # shared enrichment map
  }
  return(rc);
}

GetPathwayNames <- function() { if (is.null(pathway.res.mat)) return(character(0)); as.character(pathway.res.mat$Name) }
GetPathwayIds   <- function() { if (is.null(pathway.res.mat)) return(character(0)); as.character(pathway.res.mat$Id) }
GetPathwayHits  <- function() { if (is.null(pathway.res.mat)) return(character(0)); as.character(pathway.res.mat$Hits) }
GetPathwayPval  <- function() { if (is.null(pathway.res.mat)) return(numeric(0));  as.numeric(pathway.res.mat$Pval) }
GetPathwayPadj  <- function() { if (is.null(pathway.res.mat)) return(numeric(0));  as.numeric(pathway.res.mat$Padj) }
