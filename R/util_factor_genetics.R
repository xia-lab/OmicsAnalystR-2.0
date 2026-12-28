##################################################
## R script for OmicsAnalyst
## Description: genetic anchors of the factors on the dimension-reduction summary pages (DRSummary*.xhtml).
##   For each factor: are its top features (largest weights, every layer) more often genetically supported
##   than features of the same layer, level and variability (.sg.matched), and do top features of different
##   molecules meet at the same genomic region (a metabolite QTL locus and the genes whose eQTL, pQTL or coding
##   variant matches it), more often than matched random sets? No genotypes: the public QTL studies of
##   qtl.sqlite (util_sysgen.R). Human only.
###################################################

# Returns 1 when written, 0 when there is no dimension-reduction result, -2 when the stored result is from another
# method, -3 when the data are not human or qtl.sqlite is missing.
FactorGenetics <- function(filenm, method = "", B = 500, max.top = 50, top.frac = 0.05){
  if(!file.exists("rdt.set.qs")) return(0);
  rdt <- .get.rdt.set();
  opt <- rdt$reductionOpt;
  res <- if(is.null(opt)) NULL else rdt[[opt]];
  if(is.null(res) || is.null(res$loading.pos.xyz)) return(0);
  if(nzchar(method) && !identical(method, opt)) return(-2);
  if(!identical(omicsnet.org(), "hsa")) return(-3);
  db <- tryCatch(omicsnet.sqlite.file("qtl.sqlite"), error = function(e) "");
  if(!nzchar(db) || !file.exists(db)) return(-3);
  con <- RSQLite::dbConnect(RSQLite::SQLite(), db);
  on.exit(RSQLite::dbDisconnect(con));
  if(!RSQLite::dbExistsTable(con, "hsa_mqtl_candidate")) return(-3);

  load <- res$loading.pos.xyz;
  K <- min(10, length(grep("^Loading", colnames(load))));
  lcols <- grep("^Loading", colnames(load), value = TRUE)[seq_len(K)];
  # every feature of the gene, protein and metabolite layers, with its weights, level and variability
  F <- list(); W <- list();
  for(nm in names(mdata.all)[mdata.all == 1]){
    ds <- readDataset(nm);
    kind <- .sg.kind(ds$type);
    if(is.na(kind)) next;
    X <- as.matrix(.int.data(ds));
    sub <- load[load$type == ds$type, , drop = FALSE];
    if(!is.null(sub$filenm)) sub <- sub[sub$filenm == nm | is.na(sub$filenm), , drop = FALSE];
    sub <- sub[as.character(sub$ids) %in% rownames(X), , drop = FALSE];
    if(nrow(sub) < 20) next;
    x <- X[as.character(sub$ids), , drop = FALSE];
    lab <- ifelse(is.na(sub$label) | sub$label == "", as.character(sub$ids), as.character(sub$label));
    nmL <- if(!is.null(ds$readableType)) ds$readableType else ds$type;
    F[[nm]] <- data.frame(layer = nmL, kind = kind, id = as.character(sub$ids), label = lab,
                          mean = rowMeans(x, na.rm = TRUE), sd = apply(x, 1, stats::sd, na.rm = TRUE), stringsAsFactors = FALSE);
    W[[nm]] <- as.matrix(sub[, lcols, drop = FALSE]);
  }
  if(!length(F)) return(.fg.write(filenm, list(method = toupper(opt), reason = "No gene, protein or metabolite layer in this result.")));
  F <- do.call(rbind, F); W <- do.call(rbind, W);
  F <- .sg.annotate(F, con);
  strata <- .sg.strata(F$layer, F$mean, F$sd);
  TS <- .fg.tissues(con, F);
  gi <- which(!is.na(TS[, 1]));
  M <- .fg.regions(con, F);
  keyOf <- split(paste(M$region, M$entity, sep = "|"), factor(M$row, levels = seq_len(nrow(F))));
  regInfo <- M[!duplicated(M$region), c("region", "chr", "pos")];
  cand <- tapply(M$cand, M$region, function(v) paste(head(unique(unlist(strsplit(v[nzchar(v)], ","))), 3), collapse = ", "));

  # convergent regions of a top set: distinct molecules (gene or protein = its Entrez id, metabolite) per region
  regCount <- function(rows){ k <- unique(unlist(keyOf[rows], use.names = FALSE)); table(sub("\\|.*", "", k)); };
  idx <- split(seq_len(nrow(F)), strata);

  out <- lapply(seq_len(K), function(k){
    w <- W[, k];
    top <- rep(FALSE, nrow(F));
    for(l in unique(F$layer)){
      i <- which(F$layer == l);
      n <- min(max.top, max(10, ceiling(top.frac * length(i))));
      top[i[order(-abs(w[i]))[seq_len(min(n, length(i)))]]] <- TRUE;
    }
    sup <- .sg.matched(F$support, top, strata);
    # naive: matched on layer only, as a plain enrichment test would be; shown beside the matched range so the
    # part of the apparent enrichment that is only abundance (QTLs are easier to detect in abundant features) is visible
    nv <- .sg.matched(F$support, top, F$layer);
    perLayer <- lapply(unique(F$layer), function(l){
      i <- F$layer == l; s <- .sg.matched(F$support[i], top[i], strata[i]);
      if(is.null(s)) NULL else list(layer = l, kind = F$kind[i][1], n = s$n, share = round(s$share, 3), expShare = round(s$expShare, 3),
                                   fold = round(s$fold, 2), p = signif(s$p, 3));
    });
    tis <- if(length(gi) >= 50) .fg.tissue.shift(abs(w[gi]), F$layer[gi], strata[gi], TS[gi, , drop = FALSE]) else list();
    # the same draws for the regions: top sets of matched random features (same count per stratum)
    obs <- regCount(which(top));
    kk <- tapply(top, strata, sum);
    set.seed(k);
    nullConv <- numeric(B); nullAt <- matrix(0, B, length(obs), dimnames = list(NULL, names(obs)));
    for(b in seq_len(B)){
      rows <- unlist(lapply(names(kk)[kk > 0], function(z){ v <- idx[[z]]; v[sample.int(length(v), kk[[z]])] }), use.names = FALSE);
      cnt <- regCount(rows);
      nullConv[b] <- sum(cnt >= 2);
      hit <- intersect(names(obs), names(cnt));
      nullAt[b, hit] <- cnt[hit];
    }
    conv <- names(obs)[obs >= 2];
    regs <- lapply(conv, function(r){
      rows <- unname(which(top & vapply(keyOf, function(v) any(startsWith(v, paste0(r, "|"))), TRUE)));
      ri <- regInfo[regInfo$region == r, ];
      # named by the genes these features point to (the proposed gene of each metabolite's locus, or the matching gene itself),
      # most often first; the region's best-ranked genes over every metabolite in the studies only when none is known
      gn <- M$gene[M$row %in% rows & M$region == r & nzchar(M$gene)];
      cn <- if(length(gn)){ tb <- table(gn); paste(head(names(tb)[order(-tb, match(names(tb), gn))], 3), collapse = ", ") } else unname(cand[[r]]);
      list(region = r, chr = ri$chr, pos = ri$pos, n = as.integer(obs[[r]]), candidates = cn,
           layers = I(unique(F$layer[rows])),
           p = (sum(nullAt[, r] >= obs[[r]]) + 1) / (B + 1),
           features = lapply(rows, function(j) list(layer = F$layer[j], kind = F$kind[j], label = F$label[j],
                                                     symbol = if(F$kind[j] == "metabolite") NA else F$symbol[j], w = signif(w[j], 3))));
    });
    if(length(regs)){
      q <- p.adjust(vapply(regs, `[[`, 0, "p"), "BH");
      for(i in seq_along(regs)){ regs[[i]]$fdr <- signif(q[i], 3); regs[[i]]$p <- signif(regs[[i]]$p, 3); }
      regs <- regs[order(vapply(regs, `[[`, 0, "p"), -vapply(regs, `[[`, 0, "n"))];
    }
    # every top feature placed on the genome, for the plot (a feature at several regions once per region)
    tr <- which(top);
    pts <- M[M$row %in% tr, ];
    pts <- pts[!duplicated(paste(pts$row, pts$region)), ];
    list(factor = k, nTop = sum(top),
         support = if(is.null(sup)) NULL else list(n = sup$n, obs = sup$obs, share = round(sup$share, 3), expShare = round(sup$expShare, 3),
                                                   expLo = round(stats::quantile(sup$sim, 0.025)[[1]] / sup$n, 3), expHi = round(stats::quantile(sup$sim, 0.975)[[1]] / sup$n, 3),
                                                   fold = round(sup$fold, 2), p = signif(sup$p, 3),
                                                   naiveShare = if(is.null(nv)) NULL else round(nv$expShare, 3), naiveFold = if(is.null(nv)) NULL else round(nv$fold, 2)),
         perLayer = Filter(Negate(is.null), perLayer),
         tissues = Filter(Negate(is.null), tis),
         convergence = list(obs = length(conv), exp = round(mean(nullConv), 2), p = signif((sum(nullConv >= length(conv)) + 1) / (B + 1), 3)),
         regions = head(regs, 25),
         points = lapply(seq_len(nrow(pts)), function(i){
           j <- pts$row[i];
           list(chr = pts$chr[i], pos = pts$pos[i], layer = F$layer[j], label = if(F$kind[j] == "metabolite") F$label[j] else .sg.or(F$symbol[j], F$label[j]),
                w = signif(w[j], 3), conv = pts$region[i] %in% conv);
         }));
  });
  # BH over the factors, for each test; a factor is anchored when either passes
  fs <- p.adjust(vapply(out, function(o) if(is.null(o$support)) NA_real_ else o$support$p, 0), "BH");
  fc <- p.adjust(vapply(out, function(o) o$convergence$p, 0), "BH");
  tp <- unlist(lapply(out, function(o) if(length(o$tissues)) setNames(vapply(o$tissues, `[[`, 0, "p"), paste(o$factor, vapply(o$tissues, `[[`, "", "key")))));
  ft <- as.list(p.adjust(tp, "BH"));                                                                 # BH over every factor and tissue
  for(k in seq_along(out)){
    if(!is.null(out[[k]]$support)) out[[k]]$support$fdr <- signif(fs[k], 3);
    out[[k]]$convergence$fdr <- signif(fc[k], 3);
    for(i in seq_along(out[[k]]$tissues)) out[[k]]$tissues[[i]]$fdr <- signif(ft[[paste(k, out[[k]]$tissues[[i]]$key)]], 3);
    out[[k]]$anchored <- isTRUE(fs[k] < 0.05 && out[[k]]$support$fold > 1) || isTRUE(fc[k] < 0.05);
  }
  .fg.write(filenm, list(method = toupper(opt), fit = signif(sum(abs(as.matrix(load[, grep("^Loading", colnames(load))]))), 10),   # = .fit.key, util_factor_atlas.R
                         B = B, layers = I(unique(F$layer)),
                         tissues = lapply(colnames(TS), function(t) list(key = t, label = .sg.tissues[[match(t, vapply(.sg.tissues, `[[`, "", "key"))]]$label,
                                                                         base = if(length(gi)) round(mean(TS[gi, t]), 3) else NULL)),
                         nMapped = list(regions = length(unique(M$region)), features = length(unique(M$row))),
                         factors = out));
}

.fg.write <- function(filenm, x){
  jsonlite::write_json(x, filenm, auto_unbox = TRUE, digits = NA, na = "null", null = "null");
  return(1);
}

# Feature -> genomic regions of metabolite QTL loci: a metabolite at its own loci, a gene or protein at the loci where its
# eQTL, pQTL or coding variant matches the signal (hsa_mqtl_candidate; trans pQTLs left out, hubs such as GCKR would join
# hundreds of proteins). Region = chromosome and 1 Mb bin of the lead variant (GRCh38 where placed).
# shortcut: fixed bins split a locus that straddles a bin edge; cluster the lead positions if that shows up in practice
.fg.regions <- function(con, F){
  cols <- RSQLite::dbListFields(con, "hsa_mqtl_candidate");
  ev <- paste(c("c.eqtl_match > 0", if("pqtl_match" %in% cols) "c.pqtl_match > 0", "c.coding = 1"), collapse = " OR ");
  C <- RSQLite::dbGetQuery(con, paste0("SELECT c.locus_id, c.symbol, c.entrez, l.chr, COALESCE(l.lead_pos38, l.lead_pos) pos, l.metabolite_id ",
                                       "FROM hsa_mqtl_candidate c JOIN hsa_mqtl_locus l ON l.locus_id = c.locus_id WHERE ", ev, " ORDER BY c.rank"));   # best-ranked gene names the region
  C$entrez <- as.character(C$entrez);
  bin <- function(chr, pos) paste0(chr, ":", floor(pos / 1e6));
  C$region <- bin(C$chr, C$pos);
  cr <- tapply(C$symbol, C$region, function(v) paste(unique(v), collapse = ","));
  g <- which(F$kind %in% c("gene", "protein") & !is.na(F$entrez));
  a <- merge(data.frame(row = g, entrez = F$entrez[g], stringsAsFactors = FALSE), C, by = "entrez");
  G <- if(nrow(a)) data.frame(row = a$row, region = a$region, chr = a$chr, pos = a$pos, entity = paste0("g", a$entrez), gene = a$symbol, stringsAsFactors = FALSE) else NULL;
  mi <- which(F$kind == "metabolite" & lengths(F$metabolite_id) > 0);
  ids <- unique(unlist(F$metabolite_id[mi]));
  Lc <- if(length(ids)) .sg.in(con, "hsa_mqtl_locus", "metabolite_id", ids) else NULL;
  Mt <- if(!is.null(Lc) && nrow(Lc)){
    Lc$pos <- ifelse(is.na(Lc$lead_pos38), Lc$lead_pos, Lc$lead_pos38);
    R1 <- .sg.in(con, "hsa_mqtl_candidate", "locus_id", unique(Lc$locus_id));          # the proposed gene of each of the metabolite's own loci
    R1 <- R1[R1$rank == 1, ];
    do.call(rbind, lapply(mi, function(i){
      l <- Lc[Lc$metabolite_id %in% F$metabolite_id[[i]], ];
      if(!nrow(l)) return(NULL);
      data.frame(row = i, region = bin(l$chr, l$pos), chr = l$chr, pos = l$pos, entity = paste0("m", F$label[i]),
                 gene = ifelse(is.na(R1$symbol[match(l$locus_id, R1$locus_id)]), "", R1$symbol[match(l$locus_id, R1$locus_id)]), stringsAsFactors = FALSE);
    }));
  } else NULL;
  M <- rbind(G, Mt);
  if(is.null(M)) return(data.frame(row = integer(0), region = character(0), chr = character(0), pos = numeric(0), entity = character(0), gene = character(0), cand = character(0)));
  M <- M[!duplicated(paste(M$row, M$region)), ];
  M$cand <- ifelse(is.na(cr[M$region]), "", cr[M$region]);
  M;
}

# Tissue context, over every gene and protein (a top set of 50 is too small for eQTLs found in 1-20% of genes per tissue):
# do features with an eQTL in the tissue carry larger weights than matched features (same stratum) without one?
# Weight percentile within the layer, both sides centred within strata (stratified regression); shift in percentile points
.fg.tissue.shift <- function(aw, layer, strata, TS){
  y <- ave(aw, layer, FUN = function(v) rank(v) / length(v));
  yc <- y - ave(y, strata);
  Filter(Negate(is.null), lapply(colnames(TS), function(t){
    x <- as.numeric(TS[, t]); xc <- x - ave(x, strata);
    if(sum(x) < 5 || sum(xc^2) == 0) return(NULL);
    cf <- summary(stats::lm(yc ~ 0 + xc))$coefficients;
    df <- length(yc) - length(unique(strata)) - 1;                                                   # the centring used one df per stratum
    tt <- cf[1, 1] / (cf[1, 2] * sqrt((length(yc) - 1) / df));
    list(key = t, nQtl = sum(x), shift = round(100 * cf[1, 1], 2), p = signif(2 * stats::pt(-abs(tt), df), 3));
  }));
}

# Gene and protein features x tissue groups of the Systems genetics page (.sg.tissues): TRUE when the gene has a
# fine-mapped eQTL in a dataset of that tissue; NA for metabolites, and for every feature with a qtl.sqlite built before
# hsa_gene_eqtl_source (make_sysgen_tables.R)
.fg.tissues <- function(con, F){
  keys <- Filter(function(t) nzchar(t$eqtl), .sg.tissues);
  TS <- matrix(NA, nrow(F), length(keys), dimnames = list(NULL, vapply(keys, `[[`, "", "key")));
  g <- which(F$kind %in% c("gene", "protein") & !is.na(F$entrez));
  if(!length(g) || !RSQLite::dbExistsTable(con, "hsa_gene_eqtl_source")) return(TS);
  TS[g, ] <- FALSE;
  E <- .sg.in(con, "hsa_gene_eqtl_source", "entrez", F$entrez[g]);
  src <- RSQLite::dbGetQuery(con, "SELECT source_id, tissue FROM eqtl_source");
  E$tissue <- src$tissue[match(E$source_id, src$source_id)];
  E$entrez <- as.character(E$entrez);
  for(t in keys) TS[g, t$key] <- F$entrez[g] %in% E$entrez[grepl(t$eqtl, E$tissue)];
  TS;
}
