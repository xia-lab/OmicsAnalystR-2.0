##################################################
## R script for OmicsAnalyst
## Description: signature of a sample selection (lasso in the 2D scatter, scatter2d.js): what sets the
##   selected samples apart from the rest, per omics layer (limma), which GO BP sets lean their way and which
##   metadata they share. Gene sets as for the clusters (util_cluster_eval.R .ce.sets): the factor summary's set
##   test on each feature's correlation with the selection, against random sets of the same size and shuffled
##   selections (fgsea's gene permutations called sets on random factor scores). The selection was chosen on
##   these data, so the sets describe it.
##   Can also compare two selections (A vs B). The groups are chosen by eye on these data, so the
##   p-values describe them; they do not show the groups exist.
##   Also the viewer's Enrichment panel (EnrichScatterTable), on whatever its Ranked Features table shows.
##   Needs util_factor_atlas.R (.fa.enrich.factor) and enrich_utils.R (.loadEnrichLib).
###################################################

# idFile: text file with one selected sample id per line (written by the servlet, so sample names
# never go into an R command). refFile: optional second selection (group B); without it the
# selection is compared with all other samples. Returns 1 when written, 0 without data, -1 when
# either side has fewer than 3 samples in every layer.
CompareSampleSelection <- function(filenm, idFile, refFile = ""){
  if(!file.exists(idFile)) return(0);
  .ids <- function(f){ x <- unique(readLines(f, warn = FALSE)); x[nzchar(x)] }
  sel <- .ids(idFile);
  if(length(sel) == 0) return(0);
  ref <- if(nzchar(refFile) && file.exists(refFile)) setdiff(.ids(refFile), sel) else NULL;
  if(!is.null(ref) && length(ref) == 0) return(-1);
  sel.nms <- names(mdata.all)[mdata.all == 1];
  org <- if(exists("data.org") && !is.null(data.org)) data.org else NA;
  rdt <- if(file.exists("rdt.set.qs")) .get.rdt.set() else NULL;
  opt <- if(is.null(rdt)) NULL else rdt$reductionOpt;
  res <- if(is.null(opt)) NULL else rdt[[opt]];
  load <- if(!is.null(res)) res$loading.pos.xyz else NULL;

  runs <- list(); allSmpl <- character();
  for(nm in sel.nms){
    ds <- readDataset(nm);
    X <- .unscaled(ds);   # logFC in the data's units, not SDs (the set test uses correlations, which scaling leaves alone)
    rownames(X) <- gsub("[[:cntrl:]]|[^[:ascii:]]", "_", rownames(X), perl = TRUE);
    allSmpl <- union(allSmpl, colnames(X));
    inA <- colnames(X) %in% sel;
    inB <- if(is.null(ref)) !inA else colnames(X) %in% ref;
    if(sum(inA) < 3 || sum(inB) < 3) next;
    tt <- .ss.limma(X, inA, inB);
    ids <- rownames(tt);
    lab <- ids;
    if(!is.null(load) && !is.null(load$label)){
      m <- load[load$type == ds$type, , drop = FALSE];
      hit <- match(ids, as.character(m$ids));
      ok <- !is.na(hit) & !is.na(m$label[hit]) & m$label[hit] != "";
      lab[ok] <- as.character(m$label[hit[ok]]);
    }
    runs[[length(runs) + 1]] <- list(fileName = nm, type = ds$type,
      name = if(!is.null(ds$readableType)) ds$readableType else ds$type,
      nSel = sum(inA), nRest = sum(inB), tt = tt, ids = ids, labels = lab, X = X[, inA | inB, drop = FALSE], inA = inA[inA | inB]);
  }
  if(length(runs) == 0) return(-1);
  # the full tables, for the viewer's Enrichment panel on "Selection vs rest" (EnrichScatterTable)
  qs::qsave(stats::setNames(lapply(runs, function(r) data.frame(ids = r$ids, stat = r$tt$t, p = r$tt$P.Value, fdr = r$tt$adj.P.Val,
                                                                stringsAsFactors = FALSE)), vapply(runs, `[[`, "", "type")),
            "selection_signature_last.qs");

  # GO BP sets against random sets of the same size and shuffled selections, BH over the sets, layers and both ends
  enr <- .ss.enrich(runs, org);

  layers <- lapply(seq_along(runs), function(i){
    r <- runs[[i]]; tt <- r$tt;
    top <- seq_len(min(1000, nrow(tt)));
    list(name = r$name, type = r$type, nSel = r$nSel, nRest = r$nRest,
         nSig = sum(tt$adj.P.Val < 0.05), nUp = sum(tt$adj.P.Val < 0.05 & tt$logFC > 0), nDown = sum(tt$adj.P.Val < 0.05 & tt$logFC < 0),
         sig = list(ids = I(r$ids[top]), label = I(r$labels[top]), t = I(signif(tt$t[top], 4)), logFC = I(signif(tt$logFC[top], 4)),
                    P.Value = I(signif(tt$P.Value[top], 4)), adj.P.Val = I(signif(tt$adj.P.Val[top], 4))),
         enrich = enr[[i]]);
  });

  # metadata the selection shares: categories over-represented (Fisher, per level), numbers shifted
  # (Wilcoxon); BH over all tests. Against group B, only the samples of the two groups count, and a
  # category may lean either way (two-sided)
  meta <- if(!is.null(rdt)) rdt$dataSet$meta.info else NULL;
  if(!is.null(meta) && !is.null(ref)) meta <- meta[rownames(meta) %in% c(sel, ref), , drop = FALSE];
  mres <- if(is.null(meta)) list() else .ss.meta(meta, sel, if(is.null(rdt$dataSet$meta.types)) NULL else rdt$dataSet$meta.types,
                                                 if(is.null(ref)) "greater" else "two.sided");
  supervised <- if(identical(opt, "diablo") && !is.null(rdt$diabloMeta)) rdt$diabloMeta else NULL;

  out <- list(nSel = length(intersect(sel, allSmpl)), nAll = length(allSmpl), mode = if(is.null(ref)) "rest" else "ref",
              nRef = if(is.null(ref)) NULL else length(intersect(ref, allSmpl)),
              layers = layers, meta = mres, supervised = supervised);
  jsonlite::write_json(out, filenm, auto_unbox = TRUE, digits = NA, na = "null", null = "null");
  return(1);
}

# limma, group A vs group B (samples in neither are left out)
.ss.limma <- function(X, inA, inB){
  keep <- inA | inB;
  grp <- factor(ifelse(inA[keep], "sel", "rest"), levels = c("rest", "sel"));
  fit <- limma::eBayes(limma::lmFit(X[, keep, drop = FALSE], stats::model.matrix(~ grp)));
  limma::topTable(fit, coef = 2, number = Inf, sort.by = "P");
}

.ss.enrich <- function(runs, org, nShow = 5){
  layers <- lapply(runs, function(r) list(name = r$name, ids = r$ids, labels = r$labels, X = r$X[r$ids, , drop = FALSE]));
  lib <- .fa.libs.avail(layers, org)$default;   # KEGG, else GO BP, else the first library the layers have (KEGG, taxon sets, ...)
  if(!nzchar(lib)) return(lapply(layers, function(x) NULL));
  smp <- unique(unlist(lapply(runs, function(r) colnames(r$X))));
  S <- matrix(NA_real_, length(smp), 1, dimnames = list(smp, NULL));
  for(r in runs) S[colnames(r$X), 1] <- as.numeric(r$inA);
  en <- .fa.enrich.factor(layers, 1, org, S, lib, B = 200);
  lapply(en, function(x){
    if(is.null(x) || isTRUE(x$na) || isTRUE(x$short) || is.null(x$pos)) return(NULL);
    pick <- function(e) lapply(e[.fa.distinct(lapply(e, `[[`, "ids"), nShow)], function(y) list(term = y$term, lib = y$lib, size = y$size, d = y$d, fdr = y$fdr, le = y$le));
    list(libs = I(lib), up = pick(x$pos), down = pick(x$neg), nUp = x$nSig$pos, nDown = x$nSig$neg);
  });
}

.ss.meta <- function(meta, sel, types, alternative = "greater"){
  inS <- rownames(meta) %in% sel;
  if(sum(inS) < 2 || sum(!inS) < 2) return(list());
  rows <- list();
  for(cn in colnames(meta)){
    ty <- if(!is.null(types) && cn %in% names(types)) types[[cn]] else "disc";
    v <- meta[[cn]];
    if(identical(ty, "cont")){
      x <- suppressWarnings(as.numeric(as.character(v)));
      a <- x[inS & !is.na(x)]; b <- x[!inS & !is.na(x)];
      if(length(a) < 2 || length(b) < 2) next;
      p <- suppressWarnings(stats::wilcox.test(a, b)$p.value);
      rows[[length(rows) + 1]] <- data.frame(meta = cn, level = "", kind = "cont", inSel = stats::median(a), overall = stats::median(x, na.rm = TRUE),
                                             nIn = length(a), p = p, stringsAsFactors = FALSE);
    } else {
      v <- as.character(v); ok <- !is.na(v) & v != "";
      for(lv in sort(unique(v[ok]))){
        a <- sum(inS & ok & v == lv); b <- sum(!inS & ok & v == lv);
        tab <- matrix(c(a, sum(inS & ok) - a, b, sum(!inS & ok) - b), 2);
        p <- stats::fisher.test(tab, alternative = alternative)$p.value;
        rows[[length(rows) + 1]] <- data.frame(meta = cn, level = lv, kind = "disc", inSel = a / max(1, sum(inS & ok)), overall = (a + b) / max(1, sum(ok)),
                                               nIn = a, p = p, stringsAsFactors = FALSE);
      }
    }
  }
  if(length(rows) == 0) return(list());
  d <- do.call(rbind, rows);
  d$fdr <- stats::p.adjust(d$p, "BH");
  d <- d[order(d$p), , drop = FALSE];
  lapply(seq_len(min(8, nrow(d))), function(j) list(meta = d$meta[j], level = d$level[j], kind = d$kind[j],
    inSel = signif(d$inSel[j], 3), overall = signif(d$overall[j], 3), nIn = d$nIn[j], p = signif(d$p[j], 3), fdr = signif(d$fdr[j], 3)));
}

# Enrichment panel of the 2D scatter: ORA or GSEA on the features its Ranked Features table shows for
# one layer. source "sig" = the layer's own significant features (dataSet$sig.mat), "lasso" = the
# last selection vs rest. ORA: features at FDR < 0.05 (the 300 with the smallest p at most) against
# all features tested in the layer, sets of 5-500 measured features; GSEA: fgsea on the statistic
# (t signed; F only says how strongly, so only one direction is tested), sets of 15-500. Writes {pathname, hits, pval,
# padj} for the panel. Returns 1, 0 (no table / library), -1 (too few significant features for ORA).
EnrichScatterTable <- function(filenm, method = "ora", db = "kegg", omicsType = "", source = "sig"){
  tab <- .es.table(omicsType, source);
  if(is.null(tab) || nrow(tab) < 15) return(0);
  # miRNA libraries name precursors (hsa-mir-17); data name mature miRNAs (hsa-miR-17-5p): map, and keep
  # the stronger arm where both map to one precursor
  if(mean(grepl("^[a-z]{3}-(miR|let|mir)-", tab$ids)) > 0.5){
    tab$ids <- tolower(sub("-[35]p$", "", tab$ids));
    tab <- tab[order(tab$p), , drop = FALSE];
    tab <- tab[!duplicated(tab$ids), , drop = FALSE];
  }
  if(db %in% names(.fa.taxon.dbs)){   # taxon sets, each as the layer's taxa it names (.fa.taxon.libs: level by the layer's rank)
    sets <- .fa.taxon.libs(.fa.taxon.keys(tab$ids))$libs[[.fa.taxon.dbs[[db]]]];
    if(is.null(sets)) return(0);
  } else if(grepl("^(msea_|lipid_)", db)){   # MetaboAnalyst's and lipid sets, keyed as the layer's metabolites (.fa.set.libs)
    sl <- .fa.set.libs(tab$ids, data.org); sets <- sl$libs[[.fa.met.code.label(db)]];
    if(is.null(sets)) return(0);
    ok <- !is.na(sl$key) & !duplicated(sl$key);
    tab <- tab[ok, , drop = FALSE]; tab$ids <- sl$key[ok];
  } else {
    fun <- c(tam_hmdd = "mirdisease", tam_func = "mirfunction")[db];
    fun <- if(is.na(fun)) db else unname(fun);
    lib <- tryCatch(.loadEnrichLib(fun, data.org), error = function(e){ print(paste("[EnrichScatterTable]", conditionMessage(e))); NULL });
    if(is.null(lib)) return(0);
    sets <- lib$current.geneset;
  }
  sets <- lapply(sets, function(x) intersect(as.character(x), tab$ids));
  minSize <- if(identical(method, "gsea")) 15 else 5;   # ORA: smaller sets are fine (miRNA families)
  sets <- sets[lengths(sets) >= minSize & lengths(sets) <= 500 & !is.na(names(sets))];
  sets <- sets[!duplicated(names(sets))];
  if(length(sets) == 0) return(0);
  if(identical(method, "gsea")){
    st <- stats::setNames(tab$stat, tab$ids);
    st <- st[is.finite(st) & !duplicated(names(st))];
    signed <- any(st < 0);
    set.seed(1);
    g <- suppressWarnings(fgsea::fgsea(pathways = sets, stats = st, minSize = 15, maxSize = 500, scoreType = if(signed) "std" else "pos", nproc = 1));
    if(is.null(g) || nrow(g) == 0) return(0);
    g <- g[order(g$pval), ][seq_len(min(50, nrow(g))), ];
    res <- list(pathname = paste(ifelse(g$NES > 0, "\u2191", "\u2193"), g$pathway),
                hits = paste0(lengths(g$leadingEdge), "/", g$size), pval = signif(g$pval, 3), padj = signif(g$padj, 3));
    if(!signed) res$pathname <- g$pathway;
  } else {
    q <- tab[!is.na(tab$fdr) & tab$fdr < 0.05, , drop = FALSE];
    q <- q$ids[order(q$p)][seq_len(min(300, nrow(q)))];
    if(length(q) < 5) return(-1);
    bg <- unique(unlist(sets));
    q <- intersect(q, bg);
    k <- vapply(sets, function(s) sum(q %in% s), 0L);
    keep <- k >= 2;
    if(!any(keep)) return(-1);
    size <- lengths(sets)[keep];
    p <- stats::phyper(k[keep] - 1, size, length(bg) - size, length(q), lower.tail = FALSE);
    o <- order(p)[seq_len(min(50, sum(keep)))];
    res <- list(pathname = names(sets)[keep][o], hits = paste0(k[keep][o], "/", size[o]),
                pval = signif(p[o], 3), padj = signif(stats::p.adjust(p, "BH")[o], 3));
  }
  res <- lapply(res, function(x) I(unname(x)));
  jsonlite::write_json(res, filenm, auto_unbox = TRUE, digits = NA);
  return(1);
}

.es.table <- function(omicsType, source){
  if(identical(source, "lasso")){
    if(!file.exists("selection_signature_last.qs")) return(NULL);
    return(qs::qread("selection_signature_last.qs")[[omicsType]]);
  }
  for(nm in names(mdata.all)[mdata.all == 1]){
    ds <- readDataset(nm);
    if(!identical(ds$type, omicsType) || (is.null(ds$comp.res) && is.null(ds$sig.mat))) next;
    sm <- as.data.frame(if(!is.null(ds$comp.res)) ds$comp.res else ds$sig.mat);   # every tested feature: sig.mat holds only the significant ones
    stat <- if("t" %in% colnames(sm)) sm$t else if("F" %in% colnames(sm)) sm$F else NULL;
    if(is.null(stat)) return(NULL);
    ids <- if(!is.null(sm$ids)) as.character(sm$ids) else rownames(sm);
    return(data.frame(ids = ids, stat = stat, p = sm$P.Value, fdr = sm$adj.P.Val, stringsAsFactors = FALSE));
  }
  NULL;
}
