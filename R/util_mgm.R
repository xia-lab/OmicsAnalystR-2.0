##################################################
## R scripts for OmicsAnalyst
## Description: Mixed Graphical Model (MGM) network — a joint conditional-dependence
##              network over significant omics features AND clinical/metadata columns.
##              Continuous (Gaussian) and categorical variables are handled jointly via
##              the CRAN 'mgm' package (Haslbeck & Waldorp, 2020, JSS). Edges are
##              undirected, signed (for continuous-continuous pairs) and weighted, with
##              bootstrapped edge stability.
##
## This mirrors the causal-discovery pipeline (util_causal_discovery.R): it reuses the
## same feature selection (DoFeatSelectionForCorr -> reductionSet$selDatsCorr) as the
## sibling Correlation method, builds the same feat.info lookup and node/edge sigma.js
## JSON, and adds a clinical block plus the mgm fit.
## Author: Guangyan Zhou, guangyan.zhou@mail.mcgill.ca
###################################################

# ---- main entry: fit MGM over sig features + clinical metadata, emit sigma.js JSON ----
# featSelType  : feature-selection mode passed to DoFeatSelectionForCorr ("default"/"var"/"custom")
# topNum       : features per component (loadings-based selection)
# compSpec     : components to use, e.g. "1,2,3"
# clinicalVars : "auto" = all metadata columns but the person/ID columns and the features of a clinical/phenotype
#                layer (already nodes), or comma-separated column names, or "none"
# lambdaSel    : mgm regularization selection, "EBIC" (sparser, default) or "CV"
# nBoot        : bootstrap resamples for edge stability (0 disables)
# minCatN      : drop/flag categorical columns whose rarest level has fewer than this many samples
# nodeCap      : hard cap on total nodes (features + clinical) for performance
# orient       : "none" = undirected MGM; "pc" = orient the MGM links with PC-stable (MGM-PC, Sedgewick
#                et al. 2019): PC tests only the pairs MGM linked, with a mixed-data CI test
# pcAlpha      : significance level of PC's conditional-independence tests
# outcomeVar   : clinical column treated as the outcome (nothing points out of it); "auto" = the first
#                categorical clinical node; "none" = no outcome. Age and sex are always sources.
# tierPrior    : with orient = "pc", the layer-order prior on omics links (.build.tier.blacklist, from causal
#                discovery): "off", "safe" (miRNA before mRNA) or "full" (central dogma order)
# knowledgeDBs : interaction databases a link is looked up in (QueryKnowledgeDatabases: "auto", "ppi", "tf",
#                "mir", "met", "all", "none"); a link found there is "also in a database", not a direction
RunMGM <- function(featSelType = "default", topNum = 20, compSpec = "1,2,3",
                   clinicalVars = "auto", lambdaSel = "EBIC", nBoot = 50,
                   minCatN = 3, nodeCap = 200, jsonNm = "mgm_network.json",
                   orient = "none", pcAlpha = 0.05, outcomeVar = "auto",
                   tierPrior = "off", knowledgeDBs = "auto") {

  print(sprintf(">>> MGM START: featSel=%s, topNum=%d, compSpec=%s, clinical=%s, lambdaSel=%s, nBoot=%d",
                featSelType, topNum, compSpec, clinicalVars, lambdaSel, nBoot))

  if (!CheckRPackages("mgm", "The mixed graphical model network")) {
    return("NA")
  }
  load_igraph()
  # the layer-order prior and the database lookup come from causal discovery; .person.of from the study design
  if (!exists(".build.tier.blacklist", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_causal_discovery.R")
  if (!exists(".study.design.facts", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_study_design.R")

  reductionSet <- .get.rdt.set()

  # ---- Step 1: Feature selection (same selector as the Correlation network) ----
  fs <- tryCatch(DoFeatSelectionForCorr(type = featSelType, retainedNumber = topNum, retainedComp = compSpec),
                 error = function(e) { print(sprintf("Feature selection error: %s", e$message)); 0 })
  reductionSet <- .get.rdt.set()
  sel.dats <- reductionSet$selDatsCorr

  if (!identical(fs, 1) || is.null(sel.dats) || length(sel.dats) == 0 || sum(vapply(sel.dats, nrow, 1L)) == 0) {   # fs 0: an error, selDatsCorr is stale
    msg.vec <<- "No significant features were selected. Run a differential/covariate analysis first, or relax the selection."
    return("NA")
  }

  # ---- Step 2: Build the omics matrix (samples x features) over common samples ----
  common.samples <- Reduce(intersect, lapply(sel.dats, colnames))
  for (nm in names(sel.dats)) {
    print(sprintf("  Dataset '%s': %d samples, %d features", nm, ncol(sel.dats[[nm]]), nrow(sel.dats[[nm]])))
  }
  print(sprintf("  Common samples across omics datasets: %d", length(common.samples)))
  if (length(common.samples) < 8) {
    msg.vec <<- paste0("Only ", length(common.samples), " shared samples across omics datasets. MGM requires at least 8.")
    return("NA")
  }

  omics.mat <- do.call(cbind, lapply(sel.dats, function(d) t(d[, common.samples, drop = FALSE])))
  omics.mat <- as.data.frame(omics.mat, check.names = FALSE)

  # ---- Step 3: Build feat.info lookup (feat_id, raw_id, label, omics_type, readable_type) ----
  dataSetList <- lapply(names(sel.dats), readDataset)
  all.feat.ids <- c(); all.feat.raw <- c(); all.feat.labels <- c()
  all.feat.types <- c(); all.feat.readable <- c()
  for (k in seq_along(sel.dats)) {
    feat.ids <- rownames(sel.dats[[k]])
    all.feat.ids <- c(all.feat.ids, feat.ids)
    ds.type <- dataSetList[[k]]$type
    ds.readable <- dataSetList[[k]]$readableType
    if (is.null(ds.readable) || is.na(ds.readable)) ds.readable <- tools::toTitleCase(ds.type)
    all.feat.types <- c(all.feat.types, rep(ds.type, length(feat.ids)))
    all.feat.readable <- c(all.feat.readable, rep(ds.readable, length(feat.ids)))
    raw.ids <- sub(paste0("_", ds.type, "$"), "", feat.ids)
    all.feat.raw <- c(all.feat.raw, raw.ids)
    enrich <- dataSetList[[k]]$enrich_ids
    if (!is.null(enrich)) {
      labels <- names(enrich)[match(raw.ids, unname(enrich))]
      labels[is.na(labels)] <- raw.ids[is.na(labels)]
    } else {
      labels <- raw.ids
    }
    all.feat.labels <- c(all.feat.labels, labels)
  }
  feat.info <- data.frame(feat_id = all.feat.ids, raw_id = all.feat.raw, label = all.feat.labels,
                          omics_type = all.feat.types, readable_type = all.feat.readable,
                          is_clinical = FALSE, meta_type = NA_character_, stringsAsFactors = FALSE)
  feat.info <- feat.info[!duplicated(feat.info$feat_id), ]
  # Keep only omics columns that survived (match matrix)
  omics.mat <- omics.mat[, colnames(omics.mat) %in% feat.info$feat_id, drop = FALSE]

  # Cap omics features to fit the node budget (headroom kept for clinical nodes): the selection lists each layer's
  # most significant features first (most variable before scaling without a comparison); keep the top of every
  # layer in proportion to its size
  omics.budget <- max(2L, nodeCap - 20L)
  if (ncol(omics.mat) > omics.budget) {
    rk <- setNames(unlist(lapply(sel.dats, function(d) seq_len(nrow(d)) / nrow(d)), use.names = FALSE),
                   unlist(lapply(sel.dats, rownames), use.names = FALSE))
    keep.feats <- colnames(omics.mat)[order(rk[colnames(omics.mat)])][seq_len(omics.budget)]
    print(sprintf("  Capped omics features to the top %d of %d (each layer's most significant, in proportion; node budget).",
                  omics.budget, ncol(omics.mat)))
    omics.mat <- omics.mat[, keep.feats, drop = FALSE]
    feat.info <- feat.info[feat.info$feat_id %in% keep.feats | feat.info$is_clinical, ]
  }

  # ---- Step 4: Clinical / metadata block ----
  meta.info <- reductionSet$dataSet$meta.info
  meta.types <- reductionSet$dataSet$meta.types
  clin.cols <- character(0)
  clin.gated <- list()   # column -> reason gated out
  if (!is.null(meta.info) && ncol(meta.info) > 0 && tolower(clinicalVars) != "none") {
    if (tolower(clinicalVars) == "auto") {
      # a person column (50 levels for 50 people) slows the fit >10x and links to everything
      in.layer <- unlist(lapply(dataSetList, function(d) if (.is.clin(d$type)) rownames(d$data.proc)))
      want <- setdiff(colnames(meta.info), c(.id.columns(reductionSet), in.layer))
    } else {
      want <- trimws(strsplit(clinicalVars, ",")[[1]])
      want <- want[want %in% colnames(meta.info)]
    }
    # align metadata rows (samples) to the omics common samples
    meta.samples <- rownames(meta.info)
    shared <- intersect(common.samples, meta.samples)
    if (length(shared) < 8) {
      print(sprintf("  Metadata shares only %d samples with omics; skipping clinical nodes.", length(shared)))
    } else {
      # restrict everything to the shared sample set
      common.samples <- shared
      omics.mat <- omics.mat[common.samples, , drop = FALSE]
      for (cn in want) {
        col <- meta.info[common.samples, cn]
        mt <- unname(meta.types[cn]); if (is.null(mt) || is.na(mt)) mt <- "disc"
        if (mt == "cont") {
          v <- suppressWarnings(as.numeric(as.character(col)))
          if (sum(!is.na(v)) < 8) { clin.gated[[cn]] <- "too few numeric values"; next }
          omics.mat[[cn]] <- v
          clin.cols <- c(clin.cols, cn)
          feat.info <- rbind(feat.info, data.frame(feat_id = cn, raw_id = cn, label = cn,
                             omics_type = "clinical", readable_type = "Clinical (cont)",
                             is_clinical = TRUE, meta_type = "cont", stringsAsFactors = FALSE))
        } else {
          f <- factor(as.character(col))
          tab <- table(f)
          if (nlevels(f) < 2) { clin.gated[[cn]] <- "only one level"; next }
          if (min(tab) < minCatN) { clin.gated[[cn]] <- sprintf("sparse level (min n=%d < %d)", min(tab), minCatN); next }
          # mgm needs categoricals coded as integers 1..K
          omics.mat[[cn]] <- as.integer(f)
          clin.cols <- c(clin.cols, cn)
          feat.info <- rbind(feat.info, data.frame(feat_id = cn, raw_id = cn, label = cn,
                             omics_type = "clinical", readable_type = "Clinical (cat)",
                             is_clinical = TRUE, meta_type = "cat", stringsAsFactors = FALSE))
        }
      }
      if (length(clin.gated) > 0) {
        for (cn in names(clin.gated)) print(sprintf("  Clinical column '%s' gated out: %s", cn, clin.gated[[cn]]))
      }
      print(sprintf("  Clinical nodes included: %d (%s)", length(clin.cols),
                    if (length(clin.cols) > 0) paste(clin.cols, collapse = ", ") else "none"))
    }
  }

  # ---- Step 5: Assemble the mgm design matrix (complete cases) ----
  full.mat <- omics.mat[common.samples, , drop = FALSE]
  cc <- stats::complete.cases(full.mat)
  full.mat <- full.mat[cc, , drop = FALSE]
  print(sprintf("  MGM input: %d features x %d samples (complete cases)", ncol(full.mat), nrow(full.mat)))

  n.nodes <- ncol(full.mat)
  if (n.nodes > nodeCap) {
    msg.vec <<- paste0("MGM is limited to ", nodeCap, " nodes for performance; current selection has ",
                       n.nodes, " (features + clinical). Reduce features per component or clinical columns.")
    return("NA")
  }
  if (n.nodes < 2 || nrow(full.mat) < 8) {
    msg.vec <<- "Not enough nodes/samples for MGM after filtering. Relax feature selection or check metadata alignment."
    return("NA")
  }

  # Build mgm type/level vectors aligned to columns of full.mat
  col.nms <- colnames(full.mat)
  mt.map <- setNames(feat.info$meta_type, feat.info$feat_id)
  is.cat <- vapply(col.nms, function(cn) identical(mt.map[[cn]], "cat"), logical(1))
  type.vec <- ifelse(is.cat, "c", "g")
  # Re-code categoricals to contiguous integer codes 1..K after complete-case filtering
  # (a level may have dropped out; mgm requires categoricals coded 1..K with no gaps).
  for (i in seq_along(col.nms)) {
    if (type.vec[i] == "c") full.mat[[i]] <- as.integer(factor(full.mat[[i]]))
  }
  level.vec <- vapply(seq_along(col.nms), function(i) {
    if (type.vec[i] == "c") length(unique(full.mat[[i]])) else 1L
  }, integer(1))

  # Standardize continuous columns (helps the nodewise glmnet regressions); leave categoricals as codes
  for (i in seq_along(col.nms)) {
    if (type.vec[i] == "g") {
      x <- full.mat[[i]]; s <- stats::sd(x)
      full.mat[[i]] <- if (is.finite(s) && s > 0) (x - mean(x)) / s else x - mean(x)
    }
  }
  data.mat <- as.matrix(full.mat)

  # ---- Step 6: Fit MGM ----
  fit <- tryCatch(
    mgm::mgm(data = data.mat, type = type.vec, level = level.vec,
             lambdaSel = lambdaSel, k = 2, ruleReg = "OR",
             pbar = FALSE, warnings = FALSE, signInfo = FALSE),
    error = function(e) { msg.vec <<- paste0("MGM fit failed: ", e$message); NULL })
  if (is.null(fit)) return("NA")

  wadj  <- fit$pairwise$wadj
  signs <- fit$pairwise$signs   # 1 / -1 / NA (NA when a categorical variable is involved)
  if (is.null(signs)) signs <- matrix(NA_real_, nrow = nrow(wadj), ncol = ncol(wadj))

  # ---- Step 7: Bootstrap edge stability (optional) ----
  # refits on resampled data (as mgm::resample); an individual with several samples is resampled whole
  stab.mat <- matrix(NA_real_, nrow = nrow(wadj), ncol = ncol(wadj))
  boot.by <- NULL
  if (nBoot > 0) {
    person <- .person.of(rownames(full.mat), reductionSet)
    boot.by <- attr(person, "column")
    units <- split(seq_len(nrow(data.mat)), if (is.null(person)) seq_len(nrow(data.mat)) else person)
    set.seed(1)
    hits <- lapply(seq_len(nBoot), function(b) {
      idx <- unlist(units[sample.int(length(units), replace = TRUE)], use.names = FALSE)
      f <- tryCatch(mgm::mgm(data = data.mat[idx, , drop = FALSE], type = type.vec, level = level.vec,
                             lambdaSel = lambdaSel, k = 2, ruleReg = "OR", pbar = FALSE, warnings = FALSE, signInfo = FALSE),
                    error = function(e) NULL)
      if (is.null(f)) NULL else f$pairwise$wadj != 0
    })
    hits <- Filter(Negate(is.null), hits)
    if (length(hits) > 0) stab.mat <- Reduce(`+`, hits) / length(hits)
    print(sprintf("  Edge stability over %d of %d bootstraps%s.", length(hits), nBoot,
                  if (is.null(boot.by)) "" else paste0(", resampling whole individuals (", boot.by, ")")))
  }

  # ---- Step 8: Extract undirected edges from the upper triangle ----
  p <- ncol(wadj)
  ut <- which(upper.tri(wadj) & wadj != 0, arr.ind = TRUE)
  if (nrow(ut) == 0) {
    msg.vec <<- "MGM found no edges. Try lambdaSel='CV' for a denser network, or add more informative features."
    return("NA")
  }
  edge.df <- data.frame(
    from_feat = col.nms[ut[, 1]],
    to_feat   = col.nms[ut[, 2]],
    weight    = wadj[ut],
    sign      = signs[ut],
    stability = stab.mat[ut],
    directed  = FALSE,
    stringsAsFactors = FALSE
  )

  # ---- Step 8b (optional): orient the MGM links with PC-stable ----
  pc.info <- NULL
  if (identical(orient, "pc")) {
    clin.ids <- feat.info$feat_id[feat.info$is_clinical]
    tier <- vapply(col.nms, function(cn) {   # clinical columns keep their own roles (sources, outcome)
      i <- match(cn, feat.info$feat_id)
      if (is.na(i) || feat.info$is_clinical[i]) NA_integer_ else .omics.type.to.tier(feat.info$omics_type[i])
    }, integer(1))
    pc.info <- .mgm.orient.pc(data.mat, type.vec, wadj, col.nms, clin.ids, outcomeVar, pcAlpha, tier, tierPrior)
    if (is.null(pc.info)) return("NA")
    A <- pc.info$adj
    keep <- A[cbind(edge.df$from_feat, edge.df$to_feat)] == 1 | A[cbind(edge.df$to_feat, edge.df$from_feat)] == 1
    pc.info$nRemoved <- sum(!keep)
    edge.df <- edge.df[keep, , drop = FALSE]
    if (nrow(edge.df) == 0) {
      msg.vec <<- "PC removed every MGM link at this significance level. Raise the PC significance level or turn direction off."
      return("NA")
    }
    fwd <- A[cbind(edge.df$from_feat, edge.df$to_feat)] == 1
    bwd <- A[cbind(edge.df$to_feat, edge.df$from_feat)] == 1
    edge.df$directed <- xor(fwd, bwd)
    flip <- bwd & !fwd
    tmp <- edge.df$from_feat[flip]; edge.df$from_feat[flip] <- edge.df$to_feat[flip]; edge.df$to_feat[flip] <- tmp
    # a test that could not be fitted keeps its link (p = 0 to PC): such links are marked, not dropped
    edge.df$untested <- mapply(function(a, b) paste(sort(c(a, b)), collapse = "\t"), edge.df$from_feat, edge.df$to_feat) %in% pc.info$untested
  }
  if (is.null(edge.df$untested)) edge.df$untested <- FALSE

  # ---- Step 8c: links also in an interaction database (known to interact; says nothing about direction) ----
  org <- if (exists("data.org") && !is.null(data.org)) data.org else "hsa"
  edge.df$in_db <- ""
  if (!identical(knowledgeDBs, "none")) {
    raw <- setNames(feat.info$raw_id, feat.info$feat_id)
    ids <- unique(raw[!feat.info$is_clinical & feat.info$feat_id %in% c(edge.df$from_feat, edge.df$to_feat)])
    kb <- tryCatch(QueryKnowledgeDatabases(ids[grepl("^[0-9]+$", ids)], ids[grepl("^C[0-9]+$", ids)],
                                           ids[grepl("^(hsa|mmu|rno)-", ids, ignore.case = TRUE)], org, knowledgeDBs),
                   error = function(e) { print(sprintf("  Database lookup skipped: %s", conditionMessage(e))); NULL })
    if (!is.null(kb) && nrow(kb) > 0) {
      dbs <- tapply(kb$db, kb$key, function(v) paste(unique(v), collapse = ", "))
      key <- apply(cbind(raw[edge.df$from_feat], raw[edge.df$to_feat]), 1, function(x) paste(sort(x), collapse = "|"))
      edge.df$in_db <- ifelse(key %in% names(dbs), unname(dbs[key]), "")
    }
  }

  # ---- Step 9: Build igraph + node/edge attributes (mirrors util_causal_discovery.R) ----
  node.ids <- unique(c(edge.df$from_feat, edge.df$to_feat))
  feat.info.g <- feat.info[feat.info$feat_id %in% node.ids, ]
  g <- igraph::graph_from_data_frame(edge.df[, c("from_feat", "to_feat")], directed = FALSE,
                                     vertices = node.ids)

  E(g)$weight    <- edge.df$weight
  E(g)$sign      <- edge.df$sign
  E(g)$stability <- edge.df$stability

  # Edge color: positive = red, negative = blue, undefined (categorical-incident) = neutral grey
  edge.colors <- rep("#9aa0a6", length(E(g)))
  edge.colors[!is.na(E(g)$sign) & E(g)$sign > 0] <- "#d73027"
  edge.colors[!is.na(E(g)$sign) & E(g)$sign < 0] <- "#4575b4"
  E(g)$color <- edge.colors

  # Edge width proportional to |weight|
  aw <- abs(E(g)$weight); aw[!is.finite(aw)] <- 0
  E(g)$size <- as.numeric(rescale2NewRange(aw, 1, 5))

  # Stability -> confidence category (reused by the viewer's edge filter/legend)
  conf <- rep("na", length(E(g)))
  st <- E(g)$stability
  conf[!is.na(st) & st >= 0.8] <- "high"
  conf[!is.na(st) & st >= 0.5 & st < 0.8] <- "medium"
  conf[!is.na(st) & st < 0.5] <- "low"
  E(g)$confidence <- conf

  # Node labels / types
  node.labels <- feat.info.g$label[match(V(g)$name, feat.info.g$feat_id)]
  node.labels[is.na(node.labels)] <- V(g)$name[is.na(node.labels)]
  V(g)$label <- node.labels
  node.types <- feat.info.g$readable_type[match(V(g)$name, feat.info.g$feat_id)]
  node.types[is.na(node.types)] <- "Unknown"
  V(g)$moltype <- node.types

  # Node colors by type (omics palette + distinct clinical colors)
  unique.types <- unique(node.types)
  base.colors <- c("#E69F00", "#56B4E9", "#009E73", "#CC79A7", "#D55E00", "#0072B2")
  clin.color.map <- c("Clinical (cont)" = "#111111", "Clinical (cat)" = "#7F00FF")
  type.colors <- setNames(rep(NA_character_, length(unique.types)), unique.types)
  omics.types.u <- unique.types[!unique.types %in% names(clin.color.map)]
  if (length(omics.types.u) > 0) {
    pal <- rep(base.colors, ceiling(length(omics.types.u) / length(base.colors)))
    type.colors[omics.types.u] <- pal[seq_along(omics.types.u)]
  }
  for (cn in names(clin.color.map)) if (cn %in% unique.types) type.colors[cn] <- clin.color.map[cn]
  V(g)$color <- unname(type.colors[node.types])

  # Node size by degree; clinical nodes drawn as squares/others via shape hint
  node.dgr <- igraph::degree(g)
  V(g)$size <- as.numeric(rescale2NewRange(log(node.dgr + 1), 4, 14))

  # Layout
  set.seed(42)
  lay <- igraph::layout_with_fr(g)
  lay <- as.matrix(lay)

  # ---- Step 10: Assemble sigma.js JSON ----
  vnames <- V(g)$name
  nodes <- lapply(seq_along(vnames), function(i) {
    list(id = vnames[i], label = V(g)$label[i], molType = V(g)$moltype[i],
         color = V(g)$color[i], size = V(g)$size[i],
         isClinical = vnames[i] %in% feat.info$feat_id[feat.info$is_clinical],
         x = lay[i, 1], y = lay[i, 2])
  })
  # endpoints from edge.df (same order as E(g)): an undirected igraph may swap them, and an
  # oriented link must keep from -> to
  edges.list <- lapply(seq_len(nrow(edge.df)), function(i) {
    list(id = as.character(i), source = edge.df$from_feat[i], target = edge.df$to_feat[i],
         size = E(g)$size[i], color = E(g)$color[i], type = if (edge.df$directed[i]) "arrow" else "undirected",
         pc_directed = edge.df$directed[i],
         weight = round(E(g)$weight[i], 4),
         sign = if (is.na(E(g)$sign[i]) || E(g)$sign[i] == 0) "undefined" else if (E(g)$sign[i] > 0) "positive" else "negative",
         stability = if (is.na(E(g)$stability[i])) NA else round(E(g)$stability[i], 3),
         confidence = E(g)$confidence[i], inDb = edge.df$in_db[i], untested = edge.df$untested[i])
  })

  n.pos <- sum(!is.na(edge.df$sign) & edge.df$sign > 0)
  n.neg <- sum(!is.na(edge.df$sign) & edge.df$sign < 0)
  n.undef <- sum(is.na(edge.df$sign) | edge.df$sign == 0)
  type.colors.list <- as.list(unname(type.colors[unique.types]))
  names(type.colors.list) <- NULL

  summary.stats <- list(
    totalNodes = igraph::vcount(g),
    totalEdges = igraph::ecount(g),
    omicsNodes = sum(!feat.info.g$is_clinical),
    clinicalNodes = sum(feat.info.g$is_clinical),
    positiveEdges = n.pos, negativeEdges = n.neg, undefinedEdges = n.undef,
    highStability = sum(E(g)$confidence == "high"),
    medStability  = sum(E(g)$confidence == "medium"),
    lowStability  = sum(E(g)$confidence == "low"),
    lambdaSel = lambdaSel, nBoot = nBoot, samples = nrow(full.mat),
    method = reductionSet$reductionOpt,
    nodeTypes = as.list(unique.types),
    nodeColors = type.colors.list,
    gatedClinical = as.list(names(clin.gated)),
    minCatN = minCatN,
    bootUnit = if (is.null(boot.by)) "" else boot.by,
    dbEdges = sum(nzchar(edge.df$in_db)), knowledgeDBs = knowledgeDBs
  )
  if (!is.null(pc.info)) {
    lab <- function(ids) { l <- feat.info$label[match(ids, feat.info$feat_id)]; ifelse(is.na(l), ids, l) }
    into <- edge.df$directed & edge.df$to_feat %in% pc.info$outcome
    summary.stats <- c(summary.stats, list(
      orient = "pc", pcAlpha = pcAlpha, maxSx = pc.info$maxSx,
      directedEdges = sum(edge.df$directed), undirectedEdges = sum(!edge.df$directed),
      removedEdges = pc.info$nRemoved, untestedEdges = sum(edge.df$untested),
      tierPrior = tierPrior, tierArcs = pc.info$nTier,
      outcome = if (length(pc.info$outcome)) lab(pc.info$outcome) else "",
      sources = as.list(lab(pc.info$sources)),
      drivers = as.list(lab(edge.df$from_feat[into]))))
  }

  # Edge table for the results panel (row-oriented for the JS frontend)
  edge.table <- data.frame(
    from = V(g)$label[match(edge.df$from_feat, V(g)$name)],
    to   = V(g)$label[match(edge.df$to_feat, V(g)$name)],
    weight = round(edge.df$weight, 4),
    sign = ifelse(is.na(edge.df$sign) | edge.df$sign == 0, "undefined", ifelse(edge.df$sign > 0, "positive", "negative")),
    stability = ifelse(is.na(edge.df$stability), NA, round(edge.df$stability, 3)),
    directed = edge.df$directed,
    in_db = edge.df$in_db,
    untested = edge.df$untested,
    stringsAsFactors = FALSE
  )
  edge.table <- edge.table[!is.na(edge.table$from) & !is.na(edge.table$to), ]
  csvNm <- sub("\\.json$", "_edges.csv", jsonNm)
  utils::write.csv(edge.table, file = csvNm, row.names = FALSE)

  netData <- list(nodes = nodes, edges = edges.list, summary = summary.stats,
                  naviString = "mgm", org = org,
                  edgeTable = lapply(seq_len(nrow(edge.table)), function(i) as.list(edge.table[i, ])))

  sink(jsonNm)
  cat(rjson::toJSON(netData))
  sink()

  print(sprintf(">>> MGM END: wrote %s (%d nodes: %d omics + %d clinical, %d edges: %d+/%d-/%d undef)",
                jsonNm, igraph::vcount(g), summary.stats$omicsNodes, summary.stats$clinicalNodes,
                igraph::ecount(g), n.pos, n.neg, n.undef))
  return(jsonNm)
}

# ---- MGM -> PC orientation (MGM-PC, Sedgewick et al. 2019, Bioinformatics 35:1204) ----
# PC-stable runs on the MGM skeleton: every pair MGM left unlinked is blacklisted, so PC only tests
# and orients MGM's links. bnlearn's own mixed test (mi-cg) forbids continuous -> categorical arcs,
# which would make a disease group a parent of every feature; the test below allows both directions.
# Clinical roles: age and sex are sources (no arc into them), the outcome is a sink (no arc out of it).
# tier, tierPrior: each column's layer tier (.omics.type.to.tier, NA = free) and the prior that forbids arcs against it.
.mgm.orient.pc <- function(data.mat, type.vec, wadj, col.nms, clin.ids, outcomeVar = "auto", alpha = 0.05,
                           tier = NULL, tierPrior = "off") {
  if (!CheckRPackages("bnlearn", "Orienting the links of the mixed graphical model")) {
    return(NULL)
  }
  safe <- make.names(col.nms, unique = TRUE)
  d <- as.data.frame(data.mat, stringsAsFactors = FALSE)
  names(d) <- safe
  for (i in which(type.vec == "c")) d[[i]] <- factor(d[[i]])
  for (i in which(type.vec != "c")) d[[i]] <- as.numeric(d[[i]])

  # roles
  is.clin <- col.nms %in% clin.ids
  sources <- col.nms[is.clin & grepl("^(age|sex|gender)([._ ]|$)", col.nms, ignore.case = TRUE)]
  outcome <- character(0)
  if (!identical(tolower(outcomeVar), "none")) {
    if (identical(tolower(outcomeVar), "auto")) {
      cand <- col.nms[is.clin & type.vec == "c" & !col.nms %in% sources]
      if (length(cand)) outcome <- cand[1]
    } else if (outcomeVar %in% col.nms[is.clin]) {
      outcome <- outcomeVar
    }
  }
  sources <- setdiff(sources, outcome)

  # blacklist: MGM non-edges (both directions), arcs into sources, arcs out of the outcome
  nolink <- which(upper.tri(wadj) & wadj == 0, arr.ind = TRUE)
  bl <- rbind(cbind(safe[nolink[, 1]], safe[nolink[, 2]]), cbind(safe[nolink[, 2]], safe[nolink[, 1]]))
  for (s in safe[col.nms %in% sources]) bl <- rbind(bl, cbind(setdiff(safe, s), s))
  for (o in safe[col.nms %in% outcome]) bl <- rbind(bl, cbind(o, setdiff(safe, o)))
  tb <- if (is.null(tier)) NULL else .build.tier.blacklist(setNames(tier, safe), tierPrior)
  if (!is.null(tb)) bl <- rbind(bl, as.matrix(tb))
  bl <- unique(bl); colnames(bl) <- c("from", "to")

  n <- nrow(d)
  max.sx <- min(3, max(1, floor(n / 4) - 1))
  print(sprintf("  MGM->PC: %d nodes, %d MGM links, alpha=%.3f, max.sx=%d, outcome=%s, sources=%s",
                ncol(d), sum(upper.tri(wadj) & wadj != 0), alpha, max.sx,
                if (length(outcome)) outcome else "none", if (length(sources)) paste(sources, collapse = ",") else "none"))
  untested <- new.env()   # pairs whose test could not be fitted (.mgm.ci.test)
  dag <- tryCatch(bnlearn::pc.stable(d, test = "custom-test", fun = .mgm.ci.test, args = list(untested = untested),
                                     alpha = alpha, max.sx = max.sx, blacklist = bl, undirected = FALSE),
                  error = function(e) { msg.vec <<- paste0("Orienting the MGM links failed: ", conditionMessage(e)); NULL })
  if (is.null(dag)) return(NULL)
  A <- bnlearn::amat(dag)[safe, safe]
  dimnames(A) <- list(col.nms, col.nms)
  nm <- setNames(col.nms, safe); ut <- strsplit(ls(untested), "\t")
  list(adj = A, outcome = outcome, sources = sources, maxSx = max.sx, nTier = if (is.null(tb)) 0L else nrow(tb),
       untested = vapply(ut, function(p) paste(sort(nm[p]), collapse = "\t"), ""))
}

# Conditional-independence test of x and y given z for mixed data (bnlearn custom-test).
# All continuous: Fisher z on the partial correlation (as bnlearn's "zf").
# Otherwise: likelihood-ratio test of y in a regression of x on z, with the categorical variable as the
# response when there is one (logistic, or multinomial for 3+ levels).
# A test that cannot be fitted returns p = 0, so PC keeps the link, and records the pair in args$untested.
.mgm.ci.test <- function(x, y, z, data, args) {
  vars <- c(x, y, z)
  untested <- function() { if (is.environment(args$untested)) assign(paste(sort(c(x, y)), collapse = "\t"), TRUE, envir = args$untested); c(statistic = 0, p.value = 0) }
  if (!any(vapply(data[vars], is.factor, logical(1)))) {
    P <- tryCatch(solve(stats::cor(data[vars])), error = function(e) NULL)
    if (is.null(P)) return(untested())
    r <- -P[1, 2] / sqrt(P[1, 1] * P[2, 2])
    r <- max(min(r, 1 - 1e-10), -1 + 1e-10)
    s <- sqrt(max(nrow(data) - length(z) - 3, 1)) * atanh(r)
    return(c(statistic = s, p.value = 2 * stats::pnorm(-abs(s))))
  }
  if (is.factor(data[[y]]) && !is.factor(data[[x]])) { t <- x; x <- y; y <- t }
  df <- data[, vars, drop = FALSE]
  names(df) <- c("r", "v", if (length(z)) paste0("z", seq_along(z)))
  rhs0 <- if (length(z)) paste(names(df)[-(1:2)], collapse = "+") else "1"
  f0 <- stats::as.formula(paste("r ~", rhs0)); f1 <- stats::as.formula(paste("r ~ v +", rhs0))
  fit <- function(f) {
    if (!is.factor(df$r)) return(stats::lm(f, data = df))
    if (nlevels(df$r) > 2) return(nnet::multinom(f, data = df, trace = FALSE))
    suppressWarnings(stats::glm(f, family = stats::binomial, data = df))
  }
  m0 <- tryCatch(fit(f0), error = function(e) NULL); m1 <- tryCatch(fit(f1), error = function(e) NULL)
  if (is.null(m0) || is.null(m1)) return(untested())
  l0 <- stats::logLik(m0); l1 <- stats::logLik(m1)
  s <- max(0, 2 * (as.numeric(l1) - as.numeric(l0))); k <- max(1, attr(l1, "df") - attr(l0, "df"))
  c(statistic = s, p.value = stats::pchisq(s, k, lower.tail = FALSE))
}
