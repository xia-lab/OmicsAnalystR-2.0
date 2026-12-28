##################################################
## R scripts for OmicsAnalyst
## Description: cell-level scRNA-seq -- study ingestion and QC preview (runs in Rserve).
##
## Each uploaded study is converted to sc/studies/<name>.qs = list(counts = genes x cells dgCMatrix,
## meta = data.frame(row names = barcodes; donor, condition, label)). The heavy steps (QC, Harmony
## integration, clustering, annotation) run outside Rserve in the Nextflow pipeline
## resources/pipeline/scrna, launched by ScJobService.
##
## Sourced on demand (RDataUtils), not part of the compiled LoadScripts set.
###################################################

.sc.dir <- "sc"
.sc.studies <- file.path(.sc.dir, "studies")

.sc.msg <- function(m) { msg.vec <<- m; invisible(0L) }

# Per-study technology ("droplet" | "plate"): ambient-RNA correction applies to droplet studies only.
.sc.tech.file <- file.path(.sc.studies, "technology.json")
.sc.tech.get <- function() if (file.exists(.sc.tech.file)) jsonlite::read_json(.sc.tech.file) else list()
.sc.tech.set <- function(name, tech) {
  t <- .sc.tech.get(); t[[name]] <- if (is.null(tech)) NULL else match.arg(tech, c("droplet", "plate"))
  jsonlite::write_json(t, .sc.tech.file, auto_unbox = TRUE)
}

# Collapse duplicated gene symbols by summing counts.
.sc.collapse <- function(X, genes) {
  keep <- !is.na(genes) & nzchar(genes)
  X <- X[keep, , drop = FALSE]; genes <- genes[keep]; cn <- colnames(X)
  if (anyDuplicated(genes)) {
    f <- factor(genes, levels = unique(genes))
    X <- Matrix::t(Matrix::sparse.model.matrix(~ 0 + f)) %*% X
    rownames(X) <- levels(f)
  } else rownames(X) <- genes
  colnames(X) <- cn
  methods::as(X, "CsparseMatrix")
}

# 10x HDF5 (Cell Ranger v3+ "matrix" group, or v2 genome group) via rhdf5 -- no hdf5r needed.
.sc.read.h5 <- function(f) {
  ls <- rhdf5::h5ls(f)
  grp <- if (any(ls$group == "/matrix")) "/matrix" else paste0("/", ls$name[ls$group == "/" & ls$otype == "H5I_GROUP"][1])
  rd <- function(n) as.vector(rhdf5::h5read(f, paste0(grp, "/", n)))
  shape <- rd("shape")
  X <- Matrix::sparseMatrix(i = rd("indices") + 1L, p = rd("indptr"), x = as.numeric(rd("data")),
                            dims = shape, repr = "C")
  genes <- tryCatch(rd("features/name"), error = function(e) rd("gene_names"))
  colnames(X) <- rd("barcodes")
  rhdf5::h5closeAll()
  .sc.collapse(X, genes)
}

# Zipped 10x MTX folder (matrix.mtx[.gz], features.tsv[.gz] or genes.tsv, barcodes.tsv[.gz]).
.sc.read.mtx.zip <- function(f) {
  td <- tempfile("mtx"); dir.create(td); on.exit(unlink(td, recursive = TRUE))
  utils::unzip(f, exdir = td)
  all <- list.files(td, recursive = TRUE, full.names = TRUE)
  pick <- function(re) { h <- all[grepl(re, basename(all))]; if (!length(h)) stop("missing ", re, " in the zip"); h[1] }
  X <- methods::as(Matrix::readMM(pick("^matrix\\.mtx(\\.gz)?$")), "CsparseMatrix")
  feat <- utils::read.delim(pick("^(features|genes)\\.tsv(\\.gz)?$"), header = FALSE, stringsAsFactors = FALSE)
  bc <- utils::read.delim(pick("^barcodes\\.tsv(\\.gz)?$"), header = FALSE, stringsAsFactors = FALSE)[[1]]
  colnames(X) <- bc
  .sc.collapse(X, if (ncol(feat) >= 2) feat[[2]] else feat[[1]])
}

# Seurat / SingleCellExperiment / matrix in an .rds; returns list(counts, meta).
.sc.read.rds <- function(f) {
  o <- readRDS(f)
  if (inherits(o, "Seurat")) {
    X <- SeuratObject::LayerData(SeuratObject::JoinLayers(o[[SeuratObject::DefaultAssay(o)]]), layer = "counts")
    return(list(counts = methods::as(X, "CsparseMatrix"), meta = o@meta.data))
  }
  if (inherits(o, "SingleCellExperiment") || inherits(o, "SummarizedExperiment")) {
    X <- SummarizedExperiment::assay(o, "counts")
    return(list(counts = methods::as(X, "CsparseMatrix"), meta = as.data.frame(SummarizedExperiment::colData(o))))
  }
  if (inherits(o, "Matrix") || is.matrix(o)) return(list(counts = methods::as(o, "CsparseMatrix"), meta = NULL))
  stop("unsupported .rds content: ", paste(class(o), collapse = "/"))
}

# Map common column names to donor / condition / label.
.sc.standard.meta <- function(meta, cells, donor, condition) {
  out <- data.frame(row.names = cells, donor = rep(if (nzchar(donor)) donor else NA_character_, length(cells)),
                    condition = rep(if (nzchar(condition)) condition else NA_character_, length(cells)),
                    label = NA_character_, stringsAsFactors = FALSE)
  if (is.null(meta) || !nrow(meta)) return(out)
  meta <- meta[intersect(cells, rownames(meta)), , drop = FALSE]
  find <- function(re) { h <- grep(re, colnames(meta), ignore.case = TRUE, value = TRUE); if (length(h)) h[1] else NULL }
  map <- list(donor = find("^(donor|donor[._]?id|individual|patient|subject|sample)$"),
              condition = find("^(condition|disease|status|group|diagnosis)$"),
              label = find("^(label|cell[._ ]?type|celltype|annotation|cluster[._]?label)$"))
  for (k in names(map)) if (!is.null(map[[k]])) out[rownames(meta), k] <- as.character(meta[[map[[k]]]])
  out
}

#' Add one study from an uploaded file (.h5, .zip of 10x MTX, .rds, .qs) plus optional cell
#' metadata CSV (first column = barcode). donor/condition are study-level fallbacks.
ScAddStudy <- function(name, dataFile, metaFile = "", donor = "", condition = "", technology = "droplet") {
  res <- tryCatch({
    ext <- tolower(sub(".*\\.", "", dataFile))
    s <- switch(ext,
      h5 = list(counts = .sc.read.h5(dataFile), meta = NULL),
      zip = list(counts = .sc.read.mtx.zip(dataFile), meta = NULL),
      rds = .sc.read.rds(dataFile),
      qs = qs::qread(dataFile),
      stop("unsupported file type .", ext, " (use 10x .h5, a zipped 10x folder, .rds or .qs)"))
    X <- s$counts
    if (is.null(colnames(X)) || anyDuplicated(colnames(X))) stop("cell barcodes are missing or duplicated")
    if (ncol(X) < 50) stop(sprintf("only %d cells", ncol(X)))
    if (any(X@x != round(X@x))) stop("values are not raw counts (non-integers found)")
    meta <- s$meta
    if (nzchar(metaFile)) {
      m <- utils::read.csv(metaFile, check.names = FALSE, stringsAsFactors = FALSE)
      rownames(m) <- as.character(m[[1]]); meta <- m[, -1, drop = FALSE]
    }
    meta <- .sc.standard.meta(meta, colnames(X), donor, condition)
    name <- gsub("[^A-Za-z0-9_.-]", "_", if (nzchar(name)) name else sub("\\.[^.]*$", "", basename(dataFile)))
    dir.create(.sc.studies, recursive = TRUE, showWarnings = FALSE)
    qs::qsave(list(counts = X, meta = meta), file.path(.sc.studies, paste0(name, ".qs")))
    .sc.tech.set(name, technology)
    1L
  }, error = function(e) .sc.msg(conditionMessage(e)))
  res
}

ScRemoveStudy <- function(name) {
  f <- file.path(.sc.studies, paste0(name, ".qs")); if (file.exists(f)) file.remove(f)
  .sc.tech.set(name, NULL); 1L
}

ScSetTechnology <- function(name, technology) {
  if (!file.exists(file.path(.sc.studies, paste0(name, ".qs")))) return(.sc.msg(sprintf("No study %s.", name)))
  .sc.tech.set(name, technology); 1L
}

ScReset <- function() { unlink(.sc.dir, recursive = TRUE); 1L }

#' Link the bundled demo studies (four human pancreas studies) into sc/studies.
ScLoadExample <- function(demoDir) {
  ScReset(); dir.create(.sc.studies, recursive = TRUE)
  ok <- file.symlink(list.files(demoDir, pattern = "\\.qs$", full.names = TRUE), .sc.studies)
  if (!all(ok)) return(.sc.msg("Could not link the example studies."))
  # Baron: inDrop (droplet); Muraro: CEL-seq2, Segerstolpe: Smart-seq2, Lawlor: Fluidigm C1 (plate-based)
  for (st in c("Baron", "Muraro", "Segerstolpe", "Lawlor")) .sc.tech.set(st, if (st == "Baron") "droplet" else "plate")
  1L
}

#' JSON summary of all studies plus per-study QC metric distributions (for the upload page).
ScGetStudiesJson <- function() {
  files <- sort(list.files(.sc.studies, pattern = "\\.qs$", full.names = TRUE))
  tech <- .sc.tech.get()
  studies <- lapply(files, function(f) {
    s <- qs::qread(f); X <- s$counts; m <- s$meta
    ng <- Matrix::colSums(X > 0); nc <- Matrix::colSums(X)
    mt <- grepl("^(MT|mt)-", rownames(X))
    pm <- if (any(mt)) 100 * Matrix::colSums(X[mt, , drop = FALSE]) / pmax(nc, 1) else rep(0, ncol(X))
    q <- function(v) round(stats::quantile(v, c(0.025, 0.25, 0.5, 0.75, 0.975), names = FALSE), 1)
    tab <- function(v) { v <- v[!is.na(v)]; if (!length(v)) list() else as.list(table(v)) }
    list(name = sub("\\.qs$", "", basename(f)), technology = tech[[sub("\\.qs$", "", basename(f))]] %||% "droplet",
         cells = ncol(X), genes = nrow(X),
         donors = length(unique(stats::na.omit(m$donor))), conditions = tab(m$condition),
         labelled = sum(!is.na(m$label) & nzchar(m$label)), nLabels = length(unique(stats::na.omit(m$label))),
         qGenes = q(ng), qCounts = q(nc), qMt = q(pm), hasMt = any(mt))
  })
  jsonlite::toJSON(list(studies = studies, totalCells = sum(vapply(studies, function(s) s$cells, numeric(1)))),
                   auto_unbox = TRUE, null = "null", na = "null")
}

########################## Downstream: composition, pseudobulk DE, meta-analysis bridge ##########################
# All read sc/pseudobulk.qs (written by the pipeline's PSEUDOBULK step): counts per donor x cell type.

.sc.pb <- function() {
  suppressPackageStartupMessages(library(Matrix))   # sparse-matrix subsetting methods
  f <- file.path(.sc.dir, "pseudobulk.qs")
  if (!file.exists(f)) stop("Run the single-cell analysis first.")
  qs::qread(f)
}

# Donor-level table for the chosen comparison (donors with condition ref or case).
.sc.donors <- function(pb, ref, case) {
  d <- unique(pb$samples[, c("donor", "study", "condition")])
  d <- d[!is.na(d$condition) & d$condition %in% c(ref, case), , drop = FALSE]
  d$cond <- factor(ifelse(d$condition == case, "Case", "Reference"), levels = c("Reference", "Case"))
  d
}

# Include study as a covariate only when it is estimable (>1 study with both groups); otherwise a
# design with study would be rank-deficient or confounded with condition.
.sc.design <- function(d) {
  both <- names(which(tapply(d$cond, d$study, function(x) length(unique(x)) == 2)))
  useStudy <- length(unique(d$study)) > 1 && length(both) >= 1
  X <- if (useStudy) stats::model.matrix(~ study + cond, data = d) else stats::model.matrix(~ cond, data = d)
  if (qr(X)$rank < ncol(X)) { X <- stats::model.matrix(~ cond, data = d); useStudy <- FALSE }
  list(X = X, useStudy = useStudy)
}

#' Conditions and where they occur (for the comparison menus).
ScDownstreamOptionsJson <- function() {
  pb <- tryCatch(.sc.pb(), error = function(e) NULL)
  if (is.null(pb)) return(jsonlite::toJSON(list(ready = FALSE), auto_unbox = TRUE))
  d <- unique(pb$samples[, c("donor", "study", "condition")])
  conds <- sort(unique(stats::na.omit(d$condition)))
  byStudy <- lapply(split(d, d$study), function(x) as.list(table(factor(x$condition, levels = conds))))
  jsonlite::toJSON(list(ready = TRUE, conditions = I(conds), groups = I(sort(unique(pb$samples$group))),
                        donorsByStudy = byStudy), auto_unbox = TRUE)
}

#' The run's results as tables in the session folder, for the downloads page (DownloadBean calls it when the page opens):
#' QC per study, clusters, markers, every cell (UMAP, cluster, cell type) and the last composition and pseudobulk tests.
ScExportTables <- function() {
  rd <- function(f) { f <- file.path(.sc.dir, f); if (file.exists(f)) jsonlite::fromJSON(f) else NULL }
  w <- function(x, f) if (NROW(x)) utils::write.csv(x, f, row.names = FALSE)
  latest <- function(pat) { f <- list.files(.sc.dir, pattern = pat, full.names = TRUE); if (length(f)) f[which.max(file.mtime(f))] else NULL }
  q <- rd("qc_summary.json")
  if (!is.null(q)) w(cbind(q$studies[, c("study", "technology", "donors", "cellsIn", "cellsPass", "doublets", "cellsOut", "medianGenes", "medianCounts")],
                           q$studies$thresholds), "sc_qc_per_study.csv")
  cl <- rd("cluster_summary.json"); an <- rd("annotation.json")
  if (!is.null(cl)) {
    d <- cl$clusters[, c("cluster", "cells", "studyMixing")]
    if (!is.null(an)) d$cellType <- unlist(an$clusterTypes)[d$cluster]
    w(cbind(d, cl$clusters$studies), "sc_clusters.csv")
  }
  m <- rd("markers.json")
  if (length(m)) w(do.call(rbind, lapply(names(m), function(k) data.frame(cluster = k, m[[k]]))), "sc_markers.csv")
  ce <- rd("cells.json")
  if (!is.null(ce)) w(data.frame(umap1 = ce$x, umap2 = ce$y, cluster = ce$cluster, cellType = ce$label, study = ce$study, donor = ce$donor,
                                 condition = ce$condition, ambientFraction = ce$contam), "sc_cells.csv")
  f <- latest("^sc_composition_[0-9]+\\.json$")
  if (!is.null(f)) { co <- jsonlite::fromJSON(f); w(data.frame(cellType = co$table$group, reference = co$ref, case = co$case, co$table[, -1]), "sc_composition.csv") }
  f <- latest("^sc_pseudobulk_[0-9]+\\.csv$")
  if (!is.null(f)) file.copy(f, "sc_pseudobulk_de.csv", overwrite = TRUE)
  1L
}

#' Cell-type composition: proportion of each cell type per donor, Reference vs Case, propeller-style
#' (arcsine-square-root proportions + limma, study as covariate when estimable).
ScComposition <- function(ref, case, jsonName) {
  res <- tryCatch({
    pb <- .sc.pb(); d <- .sc.donors(pb, ref, case)
    if (any(table(d$cond) < 2)) stop("Each condition needs at least 2 donors.")
    s <- pb$samples[pb$samples$donor %in% d$donor, ]
    tab <- tapply(s$nCells, list(s$donor, s$group), sum); tab[is.na(tab)] <- 0
    tab <- tab[d$donor, , drop = FALSE]
    prop <- tab / rowSums(tab)
    des <- .sc.design(d)
    fit <- limma::eBayes(limma::lmFit(t(asin(sqrt(prop))), des$X))
    tt <- limma::topTable(fit, coef = "condCase", number = Inf, sort.by = "none")
    out <- data.frame(group = colnames(prop),
                      meanRef = colMeans(prop[d$cond == "Reference", , drop = FALSE]),
                      meanCase = colMeans(prop[d$cond == "Case", , drop = FALSE]),
                      p = tt$P.Value, fdr = tt$adj.P.Val, stringsAsFactors = FALSE)
    out$ratio <- (out$meanCase + 1e-4) / (out$meanRef + 1e-4)
    out <- out[order(out$p), ]
    jsonlite::write_json(list(ref = ref, case = case, useStudy = des$useStudy, nRef = sum(d$cond == "Reference"), nCase = sum(d$cond == "Case"),
                              table = out, donors = lapply(seq_len(nrow(d)), function(i) list(
                                donor = d$donor[i], study = d$study[i], condition = d$condition[i],
                                props = as.list(round(prop[i, ], 4)), cells = sum(tab[i, ])))),
                         jsonName, auto_unbox = TRUE, digits = NA, na = "null")
    1L
  }, error = function(e) .sc.msg(conditionMessage(e)))
  res
}

#' Pseudobulk differential expression per cell type: edgeR quasi-likelihood on donor-level sums,
#' Case vs Reference, study as covariate when estimable. Pseudobulk samples with fewer than
#' minCells cells are dropped; a cell type needs >= 2 donors per condition.
ScPseudobulkDE <- function(ref, case, minCells = 10, jsonName) {
  res <- tryCatch({
    pb <- .sc.pb(); d <- .sc.donors(pb, ref, case)
    if (any(table(d$cond) < 2)) stop("Each condition needs at least 2 donors.")
    all <- list(); summ <- list()
    for (g in sort(unique(pb$samples$group))) {
      s <- pb$samples[pb$samples$group == g & pb$samples$donor %in% d$donor & pb$samples$nCells >= minCells, ]
      dd <- d[match(s$donor, d$donor), ]
      n <- table(factor(dd$cond, levels = c("Reference", "Case")))
      if (any(n < 2)) {
        summ[[g]] <- list(group = g, nRef = n[[1]], nCase = n[[2]], tested = FALSE, nUp = 0L, nDown = 0L,
                          note = "fewer than 2 donors in a condition"); next
      }
      y <- edgeR::DGEList(pb$counts[, s$sample, drop = FALSE])
      des <- .sc.design(dd)
      keep <- edgeR::filterByExpr(y, design = des$X)
      y <- edgeR::normLibSizes(y[keep, , keep.lib.sizes = FALSE])
      fit <- edgeR::glmQLFit(y, des$X)
      tt <- edgeR::topTags(edgeR::glmQLFTest(fit, coef = "condCase"), n = Inf)$table
      tt$gene <- rownames(tt)
      all[[g]] <- tt
      sig <- tt$FDR < 0.05
      summ[[g]] <- list(group = g, nRef = n[[1]], nCase = n[[2]], tested = TRUE, useStudy = des$useStudy, genes = nrow(tt),
                        nUp = sum(sig & tt$logFC > 0), nDown = sum(sig & tt$logFC < 0),
                        top = lapply(seq_len(min(15, nrow(tt))), function(i) list(gene = tt$gene[i], logFC = round(tt$logFC[i], 3),
                                                                                 fdr = signif(tt$FDR[i], 3))))
    }
    if (!length(all)) stop("No cell type has at least 2 donors per condition with enough cells.")
    qs::qsave(all, file.path(.sc.dir, "pseudobulk_de.qs"))
    csv <- sub("\\.json$", ".csv", jsonName)
    utils::write.csv(do.call(rbind, lapply(names(all), function(g) data.frame(cellType = g, all[[g]][, c("gene", "logFC", "logCPM", "PValue", "FDR")]))),
                     csv, row.names = FALSE)
    jsonlite::write_json(list(ref = ref, case = case, minCells = minCells, csv = csv, groups = unname(summ)),
                         jsonName, auto_unbox = TRUE, digits = NA, na = "null")
    1L
  }, error = function(e) .sc.msg(conditionMessage(e)))
  res
}

#' Volcano data (all genes) for one cell type from the last pseudobulk DE.
ScPseudobulkVolcano <- function(group, jsonName) {
  f <- file.path(.sc.dir, "pseudobulk_de.qs")
  if (!file.exists(f)) return(.sc.msg("Run the differential expression first."))
  tt <- qs::qread(f)[[group]]
  if (is.null(tt)) return(.sc.msg(sprintf("No results for %s.", group)))
  jsonlite::write_json(list(group = group, gene = tt$gene, logFC = round(tt$logFC, 3),
                            nlp = round(-log10(pmax(tt$PValue, 1e-300)), 3), fdr = signif(tt$FDR, 3)),
                       jsonName, auto_unbox = TRUE, digits = NA)
  1L
}

#' Send one cell type to the meta-analysis module: each study's pseudobulk (donors as samples,
#' Reference/Case from the condition) becomes a study there. Needs >= 2 studies that each have
#' >= 2 donors per condition.
ScSendToMeta <- function(group, ref, case, minCells = 10, metaSrc) {
  res <- tryCatch({
    pb <- .sc.pb(); d <- .sc.donors(pb, ref, case)
    s <- pb$samples[pb$samples$group == group & pb$samples$donor %in% d$donor & pb$samples$nCells >= minCells, ]
    ok <- names(which(vapply(split(s, s$study), function(x) {
      n <- table(factor(x$condition, levels = c(ref, case))); all(n >= 2) }, logical(1))))
    if (length(ok) < 2) stop(sprintf("A meta-analysis of %s needs at least 2 studies with 2 or more donors in each of %s and %s (found %d).",
                                     group, ref, case, length(ok)))
    source(metaSrc)
    MetaReset(); ms <- .meta.get()
    for (st in ok) {
      x <- s[s$study == st, ]
      X <- as.matrix(pb$counts[, x$sample, drop = FALSE]); colnames(X) <- sub("\\|\\|.*$", "", x$sample)
      meta <- data.frame(condition = x$condition, row.names = colnames(X), stringsAsFactors = FALSE)
      ms <- .meta.add(ms, paste0(st, "_", gsub("[^A-Za-z0-9]+", "_", group)), X, meta, paste("pseudobulk", group))
      nm <- names(ms$studies)[length(ms$studies)]
      ms$studies[[nm]]$factor <- "condition"; ms$studies[[nm]]$ref <- ref; ms$studies[[nm]]$case <- case
    }
    ms$settings <- list(omics = "rna_b", org = "NA", idType = "NA")
    .meta.put(ms)
    MetaAnnotate("rna_b", "NA", "NA")
    length(ok)
  }, error = function(e) .sc.msg(conditionMessage(e)))
  res
}
