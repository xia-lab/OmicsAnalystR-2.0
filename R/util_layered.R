##################################################
## R script for OmicsAnalyst
## Description: data for the layered heatmap viewer (html/_layered_viewer_1.0.html) of the factor and cluster explorers:
##   factor scores, metadata, and per-omics loadings + processed values of the top-loading
##   features, from the current dimension-reduction result (MCIA, MOFA, DIABLO, ...), or the clusters as factors.
###################################################

# Returns 1 when written, 0 when the session has no dimension-reduction result. links (the 3D overview): also the known
# links between the layers' features (.layered.links), the metadata's number columns as a layer (.layered.clin) and the
# design the page's observed links are within (.layered.within).
# topPerFactor: features kept per omics = union of the top-|loading| features of each factor,
#   plus the topPerFactor most significant features of the app's own differential analysis.
# Significance shown in the explorer is only the app's (limma, Sig. Features step: dataSet$comp.res).
# The leading features of the factor summary's pathways, by data file (factor_atlas_cache.rds, util_factor_atlas.R),
# so the summary page can show any of its pathways in the embedded heatmap. Empty before the summary has run.
.layered.path.ids <- function(){
  cache <- tryCatch(readRDS("factor_atlas_cache.rds"), error = function(e) NULL);
  if(is.null(cache$enrich) || is.null(cache$files)) return(list());
  out <- list();
  for(fk in unlist(unname(cache$enrich), recursive = FALSE)) for(i in seq_along(fk)){   # every library run, every factor
    nm <- cache$files[i]; e <- fk[[i]];
    if(is.null(e) || is.na(nm)) next;
    out[[nm]] <- unique(c(out[[nm]], unlist(lapply(c(e$pos, e$neg), function(x) as.character(x$ids)))));
  }
  out;
}

# Known links between features of different layers (the 3D overview draws those between the features it shows): the same
# ID in two layers (a gene's transcript and protein), protein interactions, TF and miRNA targets, metabolite-enzyme links
# (QueryKnowledgeDatabases), and microbe-metabolite links replicated across stool studies (.layered.micmet). omics:
# GenerateLayeredJson's layers. A data.frame (la, a, lb, b, db; la < lb,
# 0-based layer indices; db: the databases, ", "-joined), NULL without any. universe: every feature the layers could show
# (.layered.kb: their links read once, then subset). within: also pairs in one layer (WGCNA's module network).
.layered.links <- function(omics, org = "hsa", universe = NULL, within = FALSE){
  ids <- lapply(omics, function(o) vapply(o$features, function(f) f$id, ""));
  types <- vapply(omics, function(o) as.character(o$type), "");
  feat <- data.frame(l = rep(seq_along(ids) - 1L, lengths(ids)), id = unlist(ids), stringsAsFactors = FALSE);
  all <- unique(feat$id);
  d <- unique(feat$id[duplicated(feat$id)]);
  e <- list(data.frame(id1 = d, id2 = d, db = rep("same ID", length(d)), stringsAsFactors = FALSE));
  if(!exists("QueryKnowledgeDatabases", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_causal_discovery.R");
  kb <- tryCatch(.layered.kb(all, org, universe),
                 error = function(err) { print(sprintf("Known links skipped: %s", conditionMessage(err))); NULL });
  if(!is.null(kb) && nrow(kb) > 0) e[[2]] <- kb[, c("id1", "id2", "db")];
  lab <- unlist(lapply(omics, function(o) vapply(o$features, function(f) as.character(f$label %||% f$id), "")));
  e[[3]] <- tryCatch(.layered.micmet(data.frame(feat, label = lab, stringsAsFactors = FALSE), types),
                     error = function(err) { print(sprintf("Microbe-metabolite links skipped: %s", conditionMessage(err))); NULL });
  e <- do.call(rbind, e);
  x <- merge(merge(e, setNames(feat, c("la", "id1")), by = "id1"), setNames(feat, c("lb", "id2")), by = "id2");
  x <- x[x$la != x$lb | (within & x$id1 != x$id2), , drop = FALSE];
  ay <- tryCatch(.layered.assay(data.frame(feat, label = lab, stringsAsFactors = FALSE), types),
                 error = function(err) { print(sprintf("Clinical test links skipped: %s", conditionMessage(err))); NULL });
  if(!is.null(ay)) x <- rbind(x[, c("id1", "id2", "db", "la", "lb")], ay);
  if(nrow(x) == 0) return(NULL);
  s <- x$la > x$lb | (x$la == x$lb & x$id1 > x$id2);   # one row per pair, from the lower layer (in one layer: from the lower ID)
  x[s, c("la", "lb", "id1", "id2")] <- x[s, c("lb", "la", "id2", "id1")];
  nm <- c(string = "STRING", innate = "InnateDB", intact = "IntAct", trrust = "TRRUST", encode = "ENCODE", tarbase = "TarBase",
          kegg = "KEGG", recon3 = "Recon3D");
  d <- sub("^[a-z]+_", "", x$db); x$db <- ifelse(d %in% names(nm), nm[d], x$db);   # hsa_kegg -> KEGG
  k <- paste(x$la, x$id1, x$lb, x$id2, sep = "\r");
  dbs <- tapply(x$db, k, function(v) paste(unique(v), collapse = ", "));
  x <- x[!duplicated(k), , drop = FALSE];
  out <- data.frame(la = x$la, a = x$id1, lb = x$lb, b = x$id2, db = unname(dbs[k[!duplicated(k)]]), stringsAsFactors = FALSE);
  sg <- tryCatch(.layered.signs(out$a, out$b, org), error = function(err) { print(sprintf("Link signs skipped: %s", conditionMessage(err))); NULL });
  if(!is.null(sg)){ out$sign <- sg$sign; out$sdb <- sg$sdb; }
  out;
}

# The direction the databases give a known gene pair, either way round: 1 activates, -1 inhibits (TRRUST, CollecTRI, SIGNOR),
# so the 3D overview can tell a correlation that goes against it; NA when none gives one or they differ. sdb: those giving it
.layered.signs <- function(a, b, org){
  g <- unique(c(a, b)); g <- g[grepl("^[0-9]+$", g)];
  none <- list(sign = rep(NA_integer_, length(a)), sdb = rep(NA_character_, length(a)));
  if(!length(g)) return(none);
  if(!exists(".kgdb.edges", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_kg.R");
  nm <- c(trrust = "TRRUST", collectri = "CollecTRI", signor = "SIGNOR");
  e <- do.call(rbind, lapply(names(nm), function(s){
    r <- tryCatch(.kgdb.edges(org, s, ids = g, side = "both"), error = function(err) NULL);
    if(is.null(r) || !nrow(r)) return(NULL);
    r <- r[r$sign %in% c(1, -1) & !is.na(r$sid) & !is.na(r$did), , drop = FALSE];
    if(!nrow(r)) NULL else data.frame(k = paste(pmin(r$sid, r$did), pmax(r$sid, r$did)), s = r$sign, db = nm[[s]], stringsAsFactors = FALSE);
  }));
  if(is.null(e) || !nrow(e)) return(none);
  s <- tapply(e$s, e$k, function(v){ v <- unique(v); if(length(v) == 1) as.integer(v) else NA_integer_ });
  d <- tapply(e$db, e$k, function(v) paste(unique(v), collapse = ", "));
  k <- paste(pmin(a, b), pmax(a, b));
  list(sign = as.vector(as.integer(s[k])), sdb = as.vector(ifelse(is.na(s[k]), NA_character_, d[k])));   # plain vectors: tapply's array shape broke the JSON
}

# QueryKnowledgeDatabases' links among ids (both ends in them), from those among the universe (ids included), read once and
# kept while the universe is the same, so another factor pair or number of features only subsets them (TCGA's 2000
# features: 1.1 s once, against 0.4 s for each view's 1300 features; 3.2 and 2.3 s on tables without the indexes of
# tools/index_link_tables.R, which scan them whatever the number of IDs).
# shortcut: over 8000 features each call queries its own ids (a large universe returns too many links to keep)
.layered.kb <- function(ids, org, universe = NULL){
  q <- function(x) QueryKnowledgeDatabases(x[grepl("^[0-9]+$", x)], x[grepl("^C[0-9]{5}$", x)], x[grepl("^[a-z]{3}-(mir|let|lin)-", x, ignore.case = TRUE)], org);
  u <- sort(unique(c(as.character(universe), ids)));
  if(length(u) > 8000) return(q(ids));
  key <- paste(c(org, u), collapse = "\r");
  if(!exists(".layered.kb.cache") || !identical(.layered.kb.cache$key, key)) .layered.kb.cache <<- list(key = key, kb = q(u));
  kb <- .layered.kb.cache$kb;
  if(is.null(kb) || nrow(kb) == 0) kb else kb[kb$id1 %in% ids & kb$id2 %in% ids, , drop = FALSE];
}

# The uploaded lists beside the tables (ListUploadBean.shareListItemsWithR: list.rows.list, .type, .forms, one per item;
# forms: "query\thit\tsymbol\tname"): per list, each item's features in the tables (measured: its ID or name is one's)
# and those one known link away (.lt.pairs, the stacked knowledge map's databases: a gene's protein interactors, the TFs
# regulating it or a TF's targets, the miRNAs targeting it, its enzymes' compounds; a metabolite's enzymes; a miRNA's
# targets; a microbe's measured genus and the metabolites its genus is linked to in stool studies, as the overview's lines,
# .layered.micmet.ref; types: the layers' types, which say which are microbes and metabolites), and per factor whether all those features lean to one end: the mean of their signed loading
# ranks in their layers (-1 the most negative, +1 the most positive) against B random lists, each item replaced by a
# database member reaching about as many features (a list of hubs reaches much of the data, so it would lean anywhere).
# subs: per layer, in the JSON's order, its features (ids, label) and loadings (L). Kept for the same lists and loadings.
.layered.lists <- function(lst, typ, forms, subs, org = "hsa", B = 1000, types = NULL){
  key <- paste(c(org, B, lst, typ, forms, types, vapply(subs, function(s) sprintf("%d %.8g", nrow(s$L), sum(s$L * seq_along(s$L), na.rm = TRUE)), "")), collapse = "\r");
  if(exists(".layered.lists.cache") && identical(.layered.lists.cache$key, key)) return(.layered.lists.cache$out);
  if(!exists(".lt.pairs", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_list_tests.R");
  K <- ncol(subs[[1]]$L);
  feat <- do.call(rbind, lapply(seq_along(subs), function(i) data.frame(li = i - 1L, id = as.character(subs[[i]]$ids),
                                                                       label = as.character(subs[[i]]$label), stringsAsFactors = FALSE)));
  S <- do.call(rbind, lapply(subs, function(s) matrix(apply(s$L, 2, function(v) 2 * (rank(v, na.last = "keep") - 0.5) / sum(!is.na(v)) - 1), ncol = K)));
  fk <- unique(data.frame(k = tolower(c(feat$id, feat$label)), f = rep(seq_len(nrow(feat)), 2), stringsAsFactors = FALSE));
  fk <- fk[!is.na(fk$k) & nzchar(fk$k), , drop = FALSE];
  # each kind of list: its database members (u), the keys naming them (ukey), and the keys of what each is linked to (E)
  P <- function(k) .lt.pairs(k, org) %||% data.frame(g = character(0), gl = character(0), x = character(0), xl = character(0));
  ppi <- P("ppi"); tf <- P("tf"); mir <- P("mir"); met <- P("met");
  e <- function(u, k, db) data.frame(u = as.character(u), k = tolower(as.character(k)), db = rep(db, length(u)), stringsAsFactors = FALSE);
  kinds <- list(
    gene = list(ukey = rbind(e(c(ppi$g, tf$g, mir$g, met$g), c(ppi$g, tf$g, mir$g, met$g), ""), e(c(ppi$g, tf$g, mir$g, met$g), c(ppi$gl, tf$gl, mir$gl, met$gl), "")),
                E = rbind(e(ppi$g, ppi$x, "ppi"), e(tf$g, tf$x, "tf"), e(tf$x, tf$g, "tf"), e(mir$g, mir$xl, "mir"), e(mir$g, mir$x, "mir"),
                          e(met$g, met$x, "met"), e(met$g, met$xl, "met"))),
    met = list(ukey = rbind(e(met$x, met$x, ""), e(met$x, met$xl, "")), E = e(met$x, met$g, "met")),
    mir = list(ukey = rbind(e(mir$xl, mir$xl, ""), e(mir$xl, mir$x, "")), E = e(mir$xl, mir$g, "mir")));
  ref <- if(any(typ == "mic")) .layered.micmet.ref();
  if(!is.null(ref)){   # microbes: the measured taxa and Muller's genera, each reaching itself and its genus's measured metabolites
    ly <- if(length(types)) as.character(types)[feat$li + 1] else rep("", nrow(feat));
    mic <- which(startsWith(ly, "mic")); met <- which(grepl("^met_", ly));
    tx <- if(length(mic)) attr(.fa.taxon.keys(feat$id[mic]), "taxa") else list(mixed = character(0), genus = character(0));
    fk <- unique(rbind(fk, data.frame(k = tolower(tx$mixed), f = mic, stringsAsFactors = FALSE)[!is.na(tx$mixed), , drop = FALSE]));   # a taxon by its current name too
    mem <- unique(data.frame(u = c(ref$pairs$g, tx$mixed), g = c(ref$pairs$g, tx$genus), stringsAsFactors = FALSE));
    mem <- mem[!is.na(mem$u), , drop = FALSE];
    mf <- merge(mem, merge(ref$pairs, data.frame(k = ref$key(feat$id[met], feat$label[met]), id = feat$id[met], stringsAsFactors = FALSE), by = "k"), by = "g");
    mf <- mf[!is.na(mf$g) & !is.na(mf$k), , drop = FALSE];   # merge pairs NA with NA
    kinds$mic <- list(ukey = e(mem$u, mem$u, ""), E = e(mf$u, mf$id, "micmet"));
  }
  kinds <- lapply(kinds, function(kd){
    m <- merge(kd$E, fk, by = "k");
    d <- unique(kd$ukey[, c("u", "k")]); d <- merge(d, fk, by = "k");   # a member measured itself
    kd$reach <- lapply(split(c(m$f, d$f), c(m$u, d$u)), unique);
    kd$db <- m[!duplicated(m[, c("u", "f")]), c("u", "f", "db")];
    kd$ukey <- kd$ukey[!duplicated(kd$ukey$k), c("u", "k")];
    kd$U <- unique(kd$ukey$u);
    kd
  });
  # a random list reaching about as many features: each item drawn from the members in its tenth by number reached
  if(exists(".Random.seed", envir = globalenv())){ seed <- get(".Random.seed", envir = globalenv()); on.exit(assign(".Random.seed", seed, envir = globalenv())); }
  set.seed(1);
  out <- lapply(unique(lst), function(nm){
    i <- which(lst == nm); ty <- typ[i[1]]; kd <- kinds[[switch(ty, gene = , protein = "gene", met = "met", mir = "mir", mic = "mic", "none")]];
    items <- lapply(strsplit(forms[i], "\t", fixed = TRUE), function(v){
      v <- c(v, rep("", 4 - length(v)));
      fm <- unique(tolower(trimws(v))); fm <- fm[nzchar(fm)]; gm <- character(0);
      if(ty == "mic" && !is.null(kd)){ t <- attr(.fa.taxon.keys(trimws(v)[nzchar(trimws(v))]), "taxa"); fm <- unique(c(fm, tolower(stats::na.omit(t$mixed)))); gm <- tolower(stats::na.omit(t$genus)) }
      m <- unique(fk$f[fk$k %in% fm]);
      u <- if(is.null(kd)) character(0) else unique(kd$ukey$u[kd$ukey$k %in% c(fm, gm)]);   # a microbe through its genus too
      r <- if(length(u)) setdiff(unique(unlist(kd$reach[u])), m) else integer(0);
      db <- if(length(r)){ x <- kd$db[kd$db$u %in% u, , drop = FALSE]; unname(tapply(x$db, x$f, function(v) paste(unique(v), collapse = ","))[as.character(r)]) } else character(0);
      if(ty == "mic") db[is.na(db)] <- "genus";   # reached as itself: a species' genus measured
      list(q = if(nzchar(v[3])) v[3] else v[1], m = m, r = r, db = db);
    });
    hit <- unique(unlist(lapply(items, function(x) c(x$m, x$r))));
    fac <- NULL;
    if(!is.null(kd) && length(hit) >= 3 && any(lengths(kd$reach) > 0)){
      size <- lengths(kd$reach); U <- names(size)[size > 0];
      br <- unique(stats::quantile(size[U], seq(0, 1, 0.1), names = FALSE));
      bin <- function(n) findInterval(n, br, rightmost.closed = TRUE, all.inside = TRUE);
      pool <- split(U, bin(size[U]));
      n <- vapply(items, function(x) length(x$m) + length(x$r), 0); n <- n[n > 0];
      draw <- lapply(as.character(bin(n)), function(b) pool[[b]] %||% U);
      obs <- colMeans(S[hit, , drop = FALSE], na.rm = TRUE);
      nul <- t(vapply(seq_len(B), function(b) colMeans(S[unique(unlist(kd$reach[vapply(draw, function(p) p[sample.int(length(p), 1)], "")])), , drop = FALSE], na.rm = TRUE), numeric(K)));
      if(K == 1) nul <- matrix(nul, ncol = 1);
      mu <- colMeans(nul); sdv <- apply(nul, 2, stats::sd);
      p <- (colSums(abs(sweep(nul, 2, mu)) >= rep(abs(obs - mu), each = B)) + 1) / (B + 1);
      fdr <- stats::p.adjust(p, "BH");
      fac <- lapply(seq_len(K), function(k) list(z = round((obs[k] - mu[k]) / max(sdv[k], 1e-9), 2), p = signif(p[k], 3), fdr = signif(fdr[k], 3)));
    }
    ft <- function(f) lapply(f, function(j) list(feat$li[j], feat$id[j]));
    list(name = nm, type = ty, n = length(items), reached = length(hit), factors = fac,
         items = lapply(items, function(x) list(q = x$q, m = ft(x$m),
                        r = lapply(utils::head(seq_along(x$r), 200), function(j) list(feat$li[x$r[j]], feat$id[x$r[j]], x$db[j])))));
  });
  ids <- lapply(stats::setNames(seq_along(subs) - 1L, names(subs)), function(li)   # per layer, the ids reached (the JSON keeps them)
    unique(unlist(lapply(out, function(l) unlist(lapply(l$items, function(x) c(vapply(x$m, function(z) if(z[[1]] == li) z[[2]] else NA_character_, ""),
                                                                              vapply(x$r, function(z) if(z[[1]] == li) z[[2]] else NA_character_, ""))))))));
  out <- list(lists = out, ids = lapply(ids, function(v) v[!is.na(v)]));
  .layered.lists.cache <<- list(key = key, out = out);
  out
}

# A clinical variable and the omics features that are the molecule its test measures (util_clin_tests.R: CRP and the CRP
# protein or transcript, lab glucose and measured glucose). feat: data.frame(l, id, label); types: the layers' types (the
# clinical ones: .is.clin, the 3D overview's clinical plane included). A data.frame(id1, id2, db, la, lb), NULL without any.
.layered.assay <- function(feat, types){
  ty <- types[feat$l + 1]; cl <- feat[.is.clin(ty), , drop = FALSE];
  if(!nrow(cl)) return(NULL);
  if(!exists(".clin.test.of", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_clin_tests.R");
  tst <- .clin.test.of(cl$id);
  om <- feat[!.is.clin(ty), , drop = FALSE];
  if(!nrow(om) || !length(unlist(tst))) return(NULL);
  hit <- .layered.assay.hit(om$id, om$label, types[om$l + 1]);
  src <- sub(":.*", "", .clin.tests$src);   # the ontology each test's molecule comes from (OBA, EFO): the link's database
  x <- do.call(rbind, lapply(seq_len(nrow(cl)), function(i){
    j <- which(vapply(hit, function(h) any(h %in% tst[[i]]), TRUE));
    if(length(j)) data.frame(id1 = cl$id[i], id2 = om$id[j], db = vapply(j, function(q) paste(unique(src[intersect(hit[[q]], tst[[i]])]), collapse = ", "), ""),
                             la = cl$l[i], lb = om$l[j], stringsAsFactors = FALSE) }));
  if(is.null(x) || !nrow(x)) NULL else x;
}

# For each omics feature, the clinical tests (rows of .clin.tests) that measure it: genes and proteins by Entrez ID or symbol,
# metabolites by KEGG compound (from the ID, else the name through compound_db, .layered.cmpd.key).
.layered.assay.hit <- function(ids, labels, types){
  if(!exists(".clin.tests")) source("../../rscripts/OmicsAnalystR/R/util_clin_tests.R");
  T <- .clin.tests;
  by <- function(v){ k <- strsplit(v, ";", fixed = TRUE); split(rep(seq_len(nrow(T)), lengths(k)), unlist(k)) };   # key -> rows
  gene <- grepl("^(rna|prot)", types); met <- grepl("^met_", types);
  out <- rep(list(integer(0)), length(ids));
  if(any(gene)){ ez <- by(T$entrez); sy <- by(toupper(T$sym));
    out[gene] <- Map(function(a, b) unique(c(a, b)), ez[as.character(ids[gene])], sy[toupper(as.character(labels[gene]))]) }
  if(any(met)){ kg <- by(T$kegg);
    out[met] <- kg[.layered.cmpd.key()(as.character(ids[met]), as.character(labels[met]))];
    # no compound ID: the name or its part in brackets as a test calls it (Biocrates "Hexose (H1)": glucose)
    cs <- which(nzchar(T$kegg)); syn <- strsplit(T$syn[cs], "|", fixed = TRUE);
    key <- stats::setNames(rep(cs, lengths(syn)), .clin.norm(unlist(syn)));
    for(i in which(met)) if(!length(unlist(out[[i]]))) out[[i]] <- unique(unname(stats::na.omit(key[.clin.norm(strsplit(as.character(labels[i]), "[()]")[[1]])]))) }
  lapply(out, function(h) as.integer(unlist(h)));
}

# A measured metabolite's compound_db key (KEGG, else HMDB) from its id or name: key(id, name).
.layered.cmpd.key <- function(){
  if(!exists(".fa.cmpd", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_factor_atlas.R");
  cmp <- .fa.cmpd(); syn <- attr(cmp, "syn");
  function(id, nm){ n <- tolower(nm);
    k <- ifelse(grepl("^C[0-9]{5}$", id), id, cmp$key[match(.fa.hmdb.norm(id), cmp$hmdb, incomparables = NA)]);   # NA would match a row without HMDB
    k <- ifelse(is.na(k), cmp$key[match(n, cmp$name)], k);
    ifelse(is.na(k), unname(syn[n]), k) };
}

# Microbe-metabolite links other studies found: the genus-metabolite associations replicated across 3-10 stool studies
# (Muller, Algavi & Borenstein 2022; microbiome/micmet_replicated.rds, as the correlation filter's .cor.link.evidence).
# Genus by name (.fa.taxon.keys), metabolite by compound_db's key (KEGG, else HMDB) from its id or name. These replaced
# AGORA's metabolic potentials (2026-12), which barely tell producers from non-producers (butyrate: Faecalibacterium 0.63,
# Bacteroides 0.64; 0.8 kept Fusobacterium only). feat: data.frame(l, id, label); types: the layers' types.
.layered.micmet <- function(feat, types){
  ty <- types[feat$l + 1]; mic <- feat[startsWith(ty, "mic"), ]; met <- feat[grepl("^met_", ty), ];
  ref <- if(nrow(mic) && nrow(met)) .layered.micmet.ref();
  if(is.null(ref)) return(NULL);
  x <- merge(merge(data.frame(id1 = mic$id, g = attr(.fa.taxon.keys(mic$id), "taxa")$genus, stringsAsFactors = FALSE), ref$pairs, by = "g"),
             data.frame(id2 = met$id, k = ref$key(met$id, met$label), stringsAsFactors = FALSE), by = "k");
  x <- unique(x[!is.na(x$g) & !is.na(x$k), c("id1", "id2")]);
  if(!nrow(x)) return(NULL);
  data.frame(id1 = x$id1, id2 = x$id2, db = rep("Muller 2022", nrow(x)), stringsAsFactors = FALSE);
}

# Muller 2022's replicated pairs: g the genus (its current name, .fa.taxon.keys), k the metabolite's compound_db key
# (KEGG, else HMDB), and key(id, name), a measured metabolite's; NULL without the file
.layered.micmet.ref <- function(){
  f <- .oa.lib.file("microbiome/micmet_replicated.rds");
  if(!file.exists(f)) return(NULL);
  if(!exists(".fa.taxon.keys", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_factor_atlas.R");
  P <- readRDS(f)$pairs; key <- .layered.cmpd.key();
  list(pairs = unique(data.frame(g = attr(.fa.taxon.keys(P$genus), "taxa")$genus, k = key(P$hmdb, P$metabolite), stringsAsFactors = FALSE)), key = key);
}

# The 3D overview's clinical metadata plane, when the model has no clinical layer: the metadata's number columns (numbers
# with 3 or more values, as GetSheetNumberColumns) z-scored, each a supplementary variable placed at its correlation with
# each factor's scores, which stands for its loading. Not in the model: no share of variance, no feature sets. Columns
# that say the same thing (.clin.groups) are one point, their average z-score ("BMI, Waist"; a member against the first
# one enters negated, "-" before its name). meta: the columns aligned to the scores' samples; NULL without such a column.
.layered.clin <- function(meta, scores){
  num <- lapply(meta, function(v) suppressWarnings(as.numeric(as.character(v))));
  ok <- vapply(names(num), function(cn){ v <- as.character(meta[[cn]]); v <- v[!is.na(v) & v != "" & v != "NA"];
    length(v) > 0 && !anyNA(suppressWarnings(as.numeric(v))) && length(unique(v)) >= 3 }, TRUE);
  if(!any(ok)) return(NULL);
  z <- function(v) (v - mean(v, na.rm = TRUE)) / stats::sd(v, na.rm = TRUE);
  Z <- vapply(num[ok], z, numeric(nrow(scores)));
  grp <- lapply(.clin.groups(Z), function(g){
    s <- sign(suppressWarnings(stats::cor(Z[, g, drop = FALSE], use = "pairwise.complete.obs"))[1, ]); s[!is.finite(s)] <- 1;
    v <- rowMeans(sweep(Z[, g, drop = FALSE], 2, s, `*`), na.rm = TRUE); v[is.nan(v)] <- NA;
    list(id = paste0(ifelse(s < 0, "-", ""), g, collapse = ", "), members = g, x = z(v)) });
  X <- t(vapply(grp, `[[`, numeric(nrow(scores)), "x"));
  L <- suppressWarnings(stats::cor(t(X), scores, use = "pairwise.complete.obs")); L[!is.finite(L)] <- 0;
  list(name = "Clinical metadata", type = "clin", supp = TRUE, fileName = "", nTotal = nrow(X),
       maxLoad = I(signif(pmax(apply(abs(L), 2, max), 1e-12), 5)),
       features = lapply(seq_along(grp), function(i) c(list(id = grp[[i]]$id, label = grp[[i]]$id, loading = I(round(unname(L[i, ]), 5))),
                                                       if(length(grp[[i]]$members) > 1) list(members = I(grp[[i]]$members)))),
       matrix = lapply(seq_len(nrow(X)), function(i) round(unname(X[i, ]), 4)));
}

# Number columns that say the same thing, so a finding is not repeated (BMI and waist): |r| >= cut with every other member
# of the group (complete linkage on 1 - |r|) over at least 10 samples in common. X: samples x columns; the groups as lists
# of column names, in the columns' order.
.clin.groups <- function(X, cut = 0.8){
  if(ncol(X) < 2) return(as.list(colnames(X)));
  d <- 1 - abs(suppressWarnings(stats::cor(X, use = "pairwise.complete.obs")));
  d[!is.finite(d) | crossprod(!is.na(X)) < 10] <- 1;
  g <- stats::cutree(stats::hclust(stats::as.dist(d), "complete"), h = 1 - cut);
  unname(split(colnames(X), factor(g, unique(g))));
}

# A clinical or phenome layer's values on samples with its gaps put back as missing (the layer was written filled, .sheet.write,
# which saves where they were in <file>.na.qs): so the 3D overview's correlations, its Y and the observed links do not count them
.layered.clin.vals <- function(nm, samples){
  ds <- readDataset(nm);
  X <- .layered.vals(ds, rownames(ds$data.proc), samples);
  f <- paste0(nm, ".na.qs");
  if(file.exists(f)){ M <- qs::qread(f); r <- intersect(rownames(X), rownames(M)); s <- intersect(samples, colnames(M));
    if(length(r) && length(s)) X[r, s][M[r, s, drop = FALSE]] <- NA }
  X;
}

# A layer's values of features ids on the samples shown; with partial overlap (NEMO's and MOFA's scores cover every sample)
# those outside the shared set from the layer's own data (.layer.data), NA where the layer did not measure the sample
# A layer's own sample scores (the Integration Explorer's Samples per layer, factor methods): every feature it has a loading for,
# z-scored, weighted by its loadings (MCIA's and DIABLO's block scores; for MOFA the layer projected on its weights), each factor
# scaled to unit variance and signed as the joint score, so the planes compare where the layers place a sample. A gap counts as
# the feature's mean; a sample the layer did not measure: none. One vector per factor over samples
.layered.block <- function(ds, sub, lcols, samples, scores){
  X <- .layered.vals(ds, as.character(sub$ids), samples);
  Z <- scale(t(X)); Z[!is.finite(Z)] <- 0;
  B <- scale(Z %*% as.matrix(sub[, lcols, drop = FALSE])); B[!is.finite(B)] <- NA;
  for(k in seq_len(ncol(B))){ r <- suppressWarnings(stats::cor(B[, k], scores[, k], use = "pairwise.complete.obs")); if(is.finite(r) && r < 0) B[, k] <- -B[, k] }
  B[colSums(!is.na(X)) == 0, ] <- NA;
  lapply(seq_len(ncol(B)), function(k) round(unname(B[, k]), 4));
}
.layered.vals <- function(ds, ids, samples){
  X <- as.matrix(.int.data(ds));
  if(all(samples %in% colnames(X))) return(X[ids, samples, drop = FALSE]);
  out <- matrix(NA_real_, length(ids), length(samples), dimnames = list(ids, samples));
  s <- intersect(samples, colnames(X)); out[, s] <- X[ids, s, drop = FALSE];
  L <- as.matrix(.layer.data(ds)); e <- setdiff(intersect(samples, colnames(L)), s);
  if(length(e) && all(ids %in% rownames(L))) out[, e] <- L[ids, e, drop = FALSE];
  out;
}

# The design the 3D overview's observed links are within: the metadata columns cols (the first, the samples' colour at
# first, and the individual when individuals have several samples, as the Correlation page's default) on the samples
# that have them all; groups as factors, numbers as numbers (.cor.residualize). Returns the columns used, those samples
# (0-based), an orthonormal basis Q of the design, intercept included (the page takes each feature's projection on it
# away, so a link is a correlation within those groups) and the df of such a correlation; the intercept alone when none
# of the columns varies or too few samples would be left.
.layered.within <- function(ds, samples, cols){
  mi <- ds$meta.info[samples, intersect(cols, colnames(ds$meta.info)), drop = FALSE];
  for(cn in colnames(mi)){ v <- as.character(mi[[cn]]); v[v %in% c("", "NA")] <- NA;
    mi[[cn]] <- if(identical(unname(ds$meta.types[cn]), "cont")) suppressWarnings(as.numeric(v)) else factor(v) }
  ok <- if(ncol(mi)) stats::complete.cases(mi) else rep(TRUE, length(samples));
  mi <- droplevels(mi[ok, , drop = FALSE]);
  mi <- mi[, vapply(mi, function(v) if(is.numeric(v)) stats::sd(v) > 0 else nlevels(v) > 1, TRUE), drop = FALSE];
  H <- if(ncol(mi)) qr(stats::model.matrix(~ ., data = mi)) else NULL;
  if(is.null(H) || sum(ok) - H$rank < 5){ ok <- rep(TRUE, length(samples)); mi <- mi[0]; H <- qr(matrix(1, length(samples), 1)) }
  Q <- qr.Q(H)[, seq_len(H$rank), drop = FALSE];
  list(cols = I(colnames(mi)), idx = I(which(ok) - 1L), Q = lapply(seq_len(ncol(Q)), function(j) I(round(Q[, j], 6))), df = sum(ok) - H$rank - 1L);
}

# top, pair: also each layer's top features with the largest loadings on the two factors pair (1-based), each factor's
# loadings scaled by the layer's largest (|loading| / max |loading|, as MOFA's plot_top_weights), ranked by the length of
# that pair: the 3D overview's "Features per layer" (up to 1000). maxLoad: each layer's largest |loading| per factor, so the
# page ranks the same way.
# pheno: a number column of the metadata on the 3D overview's Y ("Clinical value"): each layer's max(top, 100) features
# with the largest |r| with it are read too, so its strongest correlates are there to place (a layer's top by loading need not hold them)
GenerateLayeredJson <- function(filenm, topPerFactor = 100, links = FALSE, top = 0, pair = NULL, pheno = "", plain = FALSE){
  if(!file.exists("rdt.set.qs")) return(0);
  rdt <- .get.rdt.set();
  opt <- rdt$reductionOpt;
  if(is.null(opt) || is.null(rdt[[opt]]) || is.null(rdt[[opt]]$pos.xyz) || is.null(rdt[[opt]]$loading.pos.xyz)) return(0);
  res <- rdt[[opt]];
  if(isTRUE(plain) && opt %in% c("wgcna", "corrnet", "knet")){ res$modules <- NULL; opt <- "de" }   # Per layer analysis: the last method's scores, not its modules or network (their features, edges and names)
  scores <- as.matrix(res$pos.xyz);
  K <- min(ncol(scores), 10);
  scores <- scores[, seq_len(K), drop = FALSE];
  samples <- rownames(scores);

  # metadata aligned to the samples; continuous columns are stored as factors upstream
  meta <- .meta.all(rdt);   # every sample's: NEMO's and MOFA's scores can cover those in only some layers
  meta <- meta[match(samples, rownames(meta)), setdiff(colnames(meta), .id.columns(rdt)), drop = FALSE];   # no track per individual
  types <- rdt$dataSet$meta.types[colnames(meta)];
  types[is.na(types)] <- "disc";
  metaVals <- lapply(colnames(meta), function(cn){
    v <- as.character(meta[[cn]]);
    if(types[[cn]] == "cont") suppressWarnings(as.numeric(v)) else v;
  });

  # variance explained per factor (percent): the factor summary's measure (each layer's share, GetLayerFactorR2, the
  # same for every method), averaged over the layers; the methods' own figures measure different things
  r2 <- GetLayerFactorR2();
  varExp <- if(is.null(r2) || nrow(r2) < K) NULL else round(100 * rowMeans(r2[seq_len(K), , drop = FALSE], na.rm = TRUE), 1);

  load <- res$loading.pos.xyz;
  lcols <- grep("^Loading", colnames(load), value = TRUE)[seq_len(K)];
  sel.nms <- names(mdata.all)[mdata.all == 1];
  # biological order (the 3D overview's planes, bottom up): known links then join neighbouring planes; other types, then clinical, last
  tp <- vapply(sel.nms, function(nm) as.character(readDataset(nm)$type), "");
  sel.nms <- sel.nms[order(match(.base.type(tp), c("mirna", "rna_b", "prot", "met_t", "met_u", "mic_m"), nomatch = 7) + .is.clin(tp))];
  pathIds <- .layered.path.ids();
  # the molecules the clinical variables' tests measure (metadata number columns, clinical layers' features): kept, so their links show
  if(!exists(".clin.test.of", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_clin_tests.R");
  clinTests <- unique(unlist(.clin.test.of(if(any(.is.clin(tp))) unlist(lapply(sel.nms[.is.clin(tp)], function(nm) rownames(readDataset(nm)$data.proc)))
                                           else colnames(meta)[types[colnames(meta)] == "cont"])));
  subs <- list();   # each layer's features with loadings
  for(nm in sel.nms){
    ds <- readDataset(nm);
    sub <- load[load$type == ds$type, , drop = FALSE];
    if(!is.null(sub$filenm)) sub <- sub[sub$filenm == nm | is.na(sub$filenm), , drop = FALSE];
    sub <- sub[sub$ids %in% rownames(ds$data.proc), , drop = FALSE];
    if(nrow(sub) > 0) subs[[nm]] <- sub;
  }
  if(length(subs) == 0) return(0);
  lists <- if(exists("list.rows.list") && length(list.rows.list)) tryCatch(.layered.lists(list.rows.list, list.rows.type, list.rows.forms,
    lapply(subs, function(s) list(ids = s$ids, label = s$label, L = as.matrix(s[, lcols, drop = FALSE]))), if(exists("data.org") && !is.null(data.org)) data.org else "hsa",
    types = tp[names(subs)]),
    error = function(err) { print(sprintf("Lists beside the tables skipped: %s", conditionMessage(err))); NULL }) else NULL;
  py <- if(nzchar(pheno) && pheno %in% colnames(meta) && identical(unname(types[[pheno]]), "cont")) metaVals[[match(pheno, colnames(meta))]] else NULL;
  if(nzchar(pheno) && is.null(py)) for(nm in names(subs)){   # else a variable of a clinical or phenome layer, its gaps missing
    if(!grepl("^clin", as.character(readDataset(nm)$type))) next;
    v <- .layered.clin.vals(nm, samples);
    if(pheno %in% rownames(v)){ py <- unname(v[pheno, ]); break }
  }
  omics <- list();
  for(nm in names(subs)){
    ds <- readDataset(nm); sub <- subs[[nm]];
    L <- as.matrix(sub[, lcols, drop = FALSE]);
    maxLoad <- pmax(apply(abs(L), 2, max, na.rm = TRUE), 1e-12);
    keep <- unique(unlist(lapply(seq_len(K), function(k) order(-abs(L[, k]))[seq_len(min(topPerFactor, nrow(L)))])));
    mf <- res$modules$features;   # WGCNA: each feature's module (.dr.wgcna); the module on X keeps its members, the hubs first
    net <- if(opt %in% c("corrnet", "knet")) which(paste(ds$type, sub$ids) %in% paste(mf$type, mf$ids)) else integer(0);   # the correlation or knowledge network's features, all kept
    keep <- unique(c(keep, net));
    if(!is.null(mf) && length(pair) == 2 && pair[1] >= 1 && pair[1] <= K){
      mi <- which(mf$module[match(paste(ds$type, sub$ids), paste(mf$type, mf$ids))] == pair[1]);
      keep <- unique(c(keep, mi[order(-abs(L[mi, pair[1]]))][seq_len(min(max(top, topPerFactor), length(mi)))]));
    }
    if(top > 0 && length(pair) == 2 && all(pair >= 1 & pair <= K)){
      s <- sqrt((L[, pair[1]] / maxLoad[pair[1]])^2 + (L[, pair[2]] / maxLoad[pair[2]])^2);
      keep <- unique(c(keep, order(-s)[seq_len(min(top, nrow(L)))]));
    }
    if(length(py) && sum(!is.na(py)) >= 5){
      Xa <- .layered.vals(ds, as.character(sub$ids), samples[!is.na(py)]);
      rr <- abs(suppressWarnings(stats::cor(t(Xa), py[!is.na(py)], use = "pairwise.complete.obs"))[, 1]); rr[!is.finite(rr)] <- 0;
      keep <- unique(c(keep, order(-rr)[seq_len(min(max(top, 100), nrow(sub)))]));
    }
    de <- .layered.de(ds);
    if(!is.null(de)){
      topDE <- rownames(de$res)[order(de$res$P.Value)][seq_len(min(max(top, topPerFactor), nrow(de$res)))];   # the explorer's Features number of the most significant
      keep <- unique(c(keep, which(as.character(sub$ids) %in% topDE)));
    }
    keep <- unique(c(keep, which(as.character(sub$ids) %in% pathIds[[nm]])));   # so a pathway can be shown
    if(length(clinTests) && !.is.clin(ds$type))
      keep <- unique(c(keep, which(vapply(.layered.assay.hit(as.character(sub$ids), as.character(sub$label), rep(ds$type, nrow(sub))), function(h) any(h %in% clinTests), TRUE))));
    if(exists("pathway.member.ids")) keep <- unique(c(keep, which(as.character(sub$ids) %in% pathway.member.ids[[nm]])));   # the 3D overview's WikiPathways diagram (util_wikipathways.R)
    if(exists("list.member.ids") && length(list.member.ids)) keep <- unique(c(keep, head(which(tolower(as.character(sub$ids)) %in% list.member.ids |
      tolower(as.character(sub$label)) %in% list.member.ids), 500)));   # the uploaded lists' items, lower case (ListUploadBean.shareListItemsWithR): the 3D overview rings them
    if(!is.null(lists)) keep <- unique(c(keep, utils::head(which(as.character(sub$ids) %in% lists$ids[[nm]]), 500)));   # and those one known link away
    cloud <- .layered.cloud(ds, sub, L, keep, samples, scores, de, mf);   # every other feature, light: the explorer's point cloud
    sub <- sub[keep, , drop = FALSE]; L <- L[keep, , drop = FALSE];
    X <- if(grepl("^clin", as.character(ds$type))) .layered.clin.vals(nm, samples)[as.character(sub$ids), , drop = FALSE]   # a clinical or phenome layer: its gaps missing
         else .layered.vals(ds, as.character(sub$ids), samples);
    lab <- as.character(sub$label);
    if(grepl("^mic", ds$type)) lab <- sub("^.*;", "", lab);   # taxa: the genus, not the whole lineage
    mod <- if(is.null(mf)) NULL else mf$module[match(paste(ds$type, sub$ids), paste(mf$type, mf$ids))];
    # the knowledge network: each gene or protein's cellular compartments, main first (the 3D Knowledge Explorer's, for its cell layout)
    cp <- if(identical(opt, "knet") && .base.type(ds$type) %in% c("rna_b", "prot")){
      if(!exists(".kg.compartments", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_list_tests.R");
      .kg.compartments(as.character(sub$ids), stats::setNames(lab, sub$ids), if(exists("data.org") && !is.null(data.org)) data.org else "hsa")$all;
    } else NULL;
    feats <- lapply(seq_len(nrow(sub)), function(i){
      f <- list(id = as.character(sub$ids[i]), label = lab[i], loading = I(round(unname(L[i, ]), 5)));
      if(length(mod) && !is.na(mod[i]) && mod[i] > 0) f$module <- mod[i];
      if(length(net) && !is.na(mod[i])) f$net <- 1;   # a node of the correlation network (its module 0: a smaller community)
      if(length(cp)) f$comps <- I(cp[[i]]);
      if(!is.null(de)) f$de <- .layered.de.row(de, as.character(sub$ids[i]));
      f;
    });
    o <- list(
      name = if(!is.null(ds$readableType)) ds$readableType else ds$type, type = ds$type, fileName = nm,
      nTotal = nrow(ds$data.proc), maxLoad = I(signif(unname(maxLoad), 5)), features = feats, de = if(is.null(de)) NULL else de$info,
      matrix = lapply(seq_len(nrow(X)), function(i) round(unname(X[i, ]), 4)));
    if(is.null(mf) && !.is.clin(ds$type)) o$blockScores <- .layered.block(ds, subs[[nm]], lcols, samples, scores);   # a factor method's: the layer's own scores
    if(!is.null(cloud)) o$cloud <- cloud;
    omics[[length(omics) + 1]] <- o;
  }
  if(length(omics) == 0) return(0);
  within <- NULL;
  if(links){   # the 3D overview's: the number columns as a plane of their own (last: the top one), the observed links' design
    if(!any(.is.clin(tp[names(subs)]))) omics <- c(omics, Filter(Negate(is.null), list(.layered.clin(meta, scores))));
    if(!exists(".study.design.facts", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_study_design.R");
    dsm <- rdt$dataSet; dsm$meta.info <- .meta.all(rdt);   # every sample's metadata, as meta above
    within <- .layered.within(dsm, samples, c(colnames(meta)[1], attr(.person.of(samples, rdt), "column")));
  }

  # I(): arrays stay arrays in the JSON when they have one element (a single metadata column, one factor)
  mods <- res$modules;   # WGCNA: the modules' colours, layers, sizes per layer and each network's facts (the explorer's key)
  if(!is.null(mods)) mods <- list(colors = I(mods$colors[seq_len(K)]), layer = I(mods$layer[seq_len(K)]), main = mods$main %||% "",
                                  coherence = if(is.null(mods$coherence)) NULL else I(round(mods$coherence[seq_len(K)], 3)),   # WGCNA: its members' variance its eigengene explains
                                  power = as.list(mods$power), fit = as.list(mods$fit), scaleFree = as.list(mods$scaleFree),
                                  found = as.list(mods$found), nFeat = as.list(mods$nFeat),
                                  sizes = lapply(seq_len(K), function(k) as.list(table(mods$features$type[mods$features$module == k]))),
                                  adjusted = if(is.null(mods$adjusted)) NULL else I(mods$adjusted), pars = mods$pars);   # pars: the correlation network's settings, as run
  out <- list(method = if(identical(opt, "corrnet")) "Correlation network" else if(identical(opt, "knet")) "Knowledge network" else toupper(opt), samples = samples,
              factors = I(paste(if(opt %in% c("wgcna", "corrnet", "knet")) "Module" else "Factor", seq_len(K))), varExp = if(is.null(varExp)) NULL else I(varExp),
              factorScores = lapply(seq_len(K), function(k) round(unname(scores[, k]), 5)),
              meta = list(names = I(colnames(meta)), types = I(unname(types)), values = metaVals,
                          levels = lapply(colnames(meta), function(cn) if(types[[cn]] == "cont") NULL else I(levels(as.factor(rdt$dataSet$meta.info[, cn]))))),   # the app's group order (GetUniqueMetaNames: limma's reference first)
              omics = omics, topPerFactor = topPerFactor, top = top, pair = if(length(pair) == 2) I(pair) else NULL,
              lists = if(is.null(lists)) NULL else lists$lists, within = within, pheno = if(length(py)) pheno else NULL);
  out$modules <- mods;   # not in the list() call: a NULL there is written as {} (which the explorer reads as modules)
  E <- res$modules$edges;   # the correlation network's links (.dr.corrnet), by the layers' indexes here: la, a, lb, b, r
  if(!is.null(E)){ tps <- vapply(omics, function(o) as.character(o$type), ""); out$net <- data.frame(la = match(E$ta, tps) - 1L, a = E$a, lb = match(E$tb, tps) - 1L, b = E$b, r = E$r, db = E$db %||% NA)[E$ta %in% tps & E$tb %in% tps, , drop = FALSE] }   # db: the knowledge network's (the correlation network's NA)
  if(links && identical(opt, "knet") && !is.null(out$net)){   # the knowledge network: its known edges are its own (.dr.knet: STRING at 900, not 400)
    out$links <- out$net[, c("la", "a", "lb", "b", "db")];
    sg <- tryCatch(.layered.signs(out$links$a, out$links$b, if(exists("data.org") && !is.null(data.org)) data.org else "hsa"), error = function(err) NULL);
    if(!is.null(sg)){ out$links$sign <- sg$sign; out$links$sdb <- sg$sdb }
  } else if(links) out$links <- .layered.links(omics, if(exists("data.org") && !is.null(data.org)) data.org else "hsa", unlist(lapply(subs, function(s) as.character(s$ids))),
                                        within = opt %in% c("wgcna", "corrnet", "knet"));   # the 3D overview's
  out$omics <- lapply(out$omics, function(o){ if(is.null(o$de)) o$de <- NULL; o });   # not compared: left out (a NULL is written as {}, which the explorer reads as tested)
  jsonlite::write_json(out, filenm, auto_unbox = TRUE, digits = NA, na = "null");
  return(1);
}

# The cluster explorer's heatmap: the clusters in the same format, each cluster as one of its "factors". A feature's
# loading is its Welch t, the cluster against the rest (.ce.t, util_cluster_eval.R, as the clusters' top features); a
# sample's score is how much it carries the cluster's markers: per layer the mean z of the cluster's 20 most raised
# features minus that of its 20 most lowered, averaged over the layers, so ordering by it puts the cluster's samples
# first. Features per layer: the union of each cluster's topPerCluster by |t|. The cluster is the first metadata track.
# Descriptive: the features were picked on these clusters. Returns 1 when written, 0 without clusters.
GenerateClusterLayeredJson <- function(filenm, topPerCluster = 50){
  if(!exists(".ce.input", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_cluster_eval.R");
  inp <- .ce.input();
  if(is.null(inp) || !is.null(inp$reason)) return(0);
  cl <- inp$cl; K <- max(cl); samples <- inp$samples; rdt <- inp$rdt;
  meta <- rdt$dataSet$meta.info;
  meta <- meta[match(samples, rownames(meta)), setdiff(colnames(meta), .id.columns(rdt)), drop = FALSE];
  types <- rdt$dataSet$meta.types[colnames(meta)];
  types[is.na(types)] <- "disc";
  metaVals <- c(list(paste("Cluster", cl)), lapply(colnames(meta), function(cn){
    v <- as.character(meta[[cn]]);
    if(types[[cn]] == "cont") suppressWarnings(as.numeric(v)) else v;
  }));

  sel.nms <- names(mdata.all)[mdata.all == 1];   # the order of inp$dsl
  score <- matrix(0, length(samples), K);
  omics <- list();
  for(j in seq_along(inp$dsl)){
    ds <- inp$dsl[[j]]; X <- inp$data.list[[j]];
    Tm <- matrix(vapply(seq_len(K), function(k) .ce.t(X, cl == k), numeric(nrow(X))), nrow(X));   # features x clusters
    Z <- t(scale(t(X))); Z[!is.finite(Z)] <- 0;
    nm <- min(20, nrow(X));
    for(k in seq_len(K)) score[, k] <- score[, k] + colMeans(Z[order(-Tm[, k])[seq_len(nm)], , drop = FALSE]) - colMeans(Z[order(Tm[, k])[seq_len(nm)], , drop = FALSE]);
    keep <- unique(unlist(lapply(seq_len(K), function(k) order(-abs(Tm[, k]))[seq_len(min(topPerCluster, nrow(X)))])));
    lab <- .ce.lab(X, ds)[keep];
    if(grepl("^mic", ds$type)) lab <- sub("^.*;", "", lab);   # taxa: the genus, not the whole lineage
    de <- .layered.de(ds);
    feats <- lapply(seq_along(keep), function(i){
      id <- rownames(X)[keep[i]];
      f <- list(id = id, label = lab[i], loading = I(round(unname(Tm[keep[i], ]), 3)));
      if(!is.null(de)) f$de <- .layered.de.row(de, id);
      f;
    });
    omics[[length(omics) + 1]] <- list(
      name = if(!is.null(ds$readableType)) ds$readableType else ds$type, type = ds$type, fileName = sel.nms[j],
      nTotal = nrow(ds$data.proc), features = feats, de = if(is.null(de)) NULL else de$info,
      matrix = lapply(keep, function(r) round(unname(X[r, ]), 4)));
  }
  score <- score / length(inp$dsl);
  out <- list(method = trimws(paste(rdt$clustType %||% "", "clusters")), kind = "cluster", samples = samples,
              factors = I(paste("Cluster", seq_len(K))),
              factorScores = lapply(seq_len(K), function(k) round(unname(score[, k]), 4)),
              meta = list(names = I(c("Cluster", colnames(meta))), types = I(c("disc", unname(types))), values = metaVals),
              omics = omics, topPerFactor = topPerCluster);
  out$omics <- lapply(out$omics, function(o){ if(is.null(o$de)) o$de <- NULL; o });   # not compared: left out (a NULL is written as {}, which the explorer reads as tested)
  jsonlite::write_json(out, filenm, auto_unbox = TRUE, digits = NA, na = "null");
  return(1);
}

# The app's differential analysis of one omics dataset (limma from the Sig. Features step), or NULL.
.de.fdrs <- c(0.01, 0.05, 0.1); .de.fc.cuts <- c(0, 0.5, 1, 2);   # the explorer's FDR and |log2FC| menus: display cuts, the test is not run again
# per contrast, the features at each FDR (rows) whose log2FC goes the way of sgn by at least each cut (columns)
.de.count <- function(res, fc, sgn) lapply(seq_len(ncol(fc)), function(k) I(t(vapply(.de.fdrs, function(f) vapply(.de.fc.cuts, function(c)
  sum(!is.na(res$adj.P.Val) & res$adj.P.Val < f & sgn * fc[, k] > 0 & abs(fc[, k]) >= c, na.rm = TRUE), 0), numeric(length(.de.fc.cuts))))));
.layered.de <- function(ds){
  res <- ds$comp.res;
  if(is.null(res) || is.null(ds$analysis.var) || !all(c("P.Value", "adj.P.Val") %in% colnames(res))) return(NULL);
  res <- as.data.frame(res);
  res$P.Value <- as.numeric(res$P.Value); res$adj.P.Val <- as.numeric(res$adj.P.Val);
  # one group: limma then tests each mean against zero, no comparison
  cmp <- tryCatch({ m <- .meta.all(.get.rdt.set()); as.character(m[rownames(m) %in% colnames(ds$data.proc), as.character(ds$analysis.var)[1]]) }, error = function(e) NULL);
  if(length(cmp) && length(unique(cmp[!is.na(cmp) & !cmp %in% c("", "NA")])) < 2) return(NULL);
  hasFC <- "logFC" %in% colnames(res);
  if(hasFC) res$logFC <- as.numeric(res$logFC);
  if("AveExpr" %in% colnames(res)) res$AveExpr <- as.numeric(res$AveExpr);   # the mean level (normalized values): the explorer's MA plot
  cons <- tryCatch(colnames(ds$fit.obj$contrasts), error = function(e) NULL);
  contrast <- paste(cons, collapse = ", ");
  # log2 fold change per contrast (the 3D overview's pathway boxes): limma's logFC for one, else a column each (topTable
  # names them as make.names does: "B-A" -> B.A); none for a numeric variable
  fc <- if(hasFC) matrix(res$logFC, ncol = 1, dimnames = list(rownames(res), if(length(cons) == 1) cons else "the comparison"))
        else if(length(cons) > 1 && all(make.names(cons) %in% colnames(res))) `colnames<-`(as.matrix(res[, make.names(cons)]), cons);
  if(!is.null(fc)) colnames(fc) <- gsub("-", " vs ", colnames(fc));
  cov <- setdiff(as.character(ds$de.adj), c("NA", ""));
  thr <- if(is.numeric(ds$pval)) ds$pval else 0.05;
  info <- list(var = as.character(ds$analysis.var), method = if(!is.null(ds$de.method)) ds$de.method else "limma",
               contrast = gsub("-", " vs ", contrast), covariates = cov, threshold = thr,
               nSig = sum(res$adj.P.Val < thr, na.rm = TRUE), nTested = nrow(res),
               # how many pass and go up or down in each contrast (its log2FC's sign; several groups: the F test passes), at each FDR
               # and |log2FC| of the explorer's menus (up, down: per contrast, fdrs x cuts); the volcano's line at each FDR: the largest p passing
               fdrs = I(.de.fdrs), cuts = I(.de.fc.cuts), up = if(is.null(fc)) NULL else .de.count(res, fc, 1), down = if(is.null(fc)) NULL else .de.count(res, fc, -1),
               pCuts = I(vapply(.de.fdrs, function(f){ w <- which(res$adj.P.Val < f); if(length(w)) signif(max(res$P.Value[w]), 4) else NA_real_ }, 0)),
               pCut = if(any(res$adj.P.Val < thr, na.rm = TRUE)) signif(max(res$P.Value[which(res$adj.P.Val < thr)]), 4),   # the 3D overview's volcano line: the largest p passing
               contrasts = if(is.null(fc)) NULL else I(colnames(fc)));
  list(res = res, hasFC = hasFC, fc = fc, info = info);
}

# The Integration Explorer's Differential analysis, its Highlight menu: feature sets on each tested layer's comparison by the
# factor summary's test (.fa.enrich.factor: the samples shuffled, and random sets of the same size), the comparison as the
# score (.de.score), the layer's own samples (.layer.data, as its test). The covariates the comparison was adjusted for are
# left out. contrast: "B vs A", one of the layers' contrasts (default the first); lib: one library for every layer ("" each
# layer's default, as on the factor summary). Writes one entry per tested layer, {fileName, lib, pos: sets higher in B (or
# rising with a number column), neg: lower}; 1 when written, 0 when no layer was tested.
GenerateDeSets <- function(filenm, contrast = "", lib = "", test = "ora", fdr = 0, fc = 0){
  test <- if(test %in% c("gsea", "combined")) "gsea" else "ora";   # the explorer's Test menu (ora: the passing features, as the planes colour them); combined: GSEA (the old multiGSEA option)
  if(!exists(".fa.enrich.factor", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_factor_atlas.R");
  meta <- .meta.all(.get.rdt.set());
  org <- if(exists("data.org") && !is.null(data.org)) data.org else NA;
  layers <- list(); sc <- c();
  for(nm in names(mdata.all)[mdata.all == 1]){
    ds <- readDataset(nm); de <- .layered.de(ds);
    if(is.null(de) || !(de$info$var %in% colnames(meta))) next;
    X <- as.matrix(.layer.data(ds));
    s <- .de.score(meta[match(colnames(X), rownames(meta)), de$info$var], de$info$contrasts, contrast);
    ids <- intersect(rownames(X), rownames(de$res));
    if(sum(!is.na(s)) < 5 || length(ids) < 10) next;
    lab <- if("label" %in% colnames(de$res)) as.character(de$res[ids, "label"]) else ids;
    # each feature's direction (its log2FC in the contrast shown; a number column: its coefficient), its p and FDR: ORA's lists
    # (FDR under the cut, |log2FC| at least the explorer's), GSEA's ranking (sign x -log10 p)
    r <- de$res[ids, , drop = FALSE];
    lfc <- if(!is.null(de$fc) && nzchar(contrast) && contrast %in% colnames(de$fc)) de$fc[ids, contrast] else if(de$hasFC) r$logFC else if("t" %in% colnames(r)) r$t else rep(1, length(ids));
    dir <- sign(suppressWarnings(as.numeric(lfc))); dir[is.na(dir)] <- 0;
    q <- suppressWarnings(as.numeric(r$adj.P.Val)); thr <- if(fdr > 0) fdr else de$info$threshold;
    pass <- !is.na(q) & q < thr & (!de$hasFC | fc <= 0 | abs(suppressWarnings(as.numeric(lfc))) >= fc);
    layers[[length(layers) + 1]] <- list(fileName = nm, type = ds$type, name = if(!is.null(ds$readableType)) ds$readableType else ds$type,
                                         X = X[ids, !is.na(s), drop = FALSE], ids = ids, labels = ifelse(is.na(lab) | lab == "", ids, lab),
                                         list = ifelse(pass, dir, 0), rank = dir * -log10(pmax(suppressWarnings(as.numeric(r$P.Value)), 1e-300)), nPass = sum(pass));
    sc[colnames(X)[!is.na(s)]] <- s[!is.na(s)];
  }
  if(!length(layers)) return(0);
  avail <- .fa.libs.avail(layers, org)$perLayer;
  lib <- .fa.lib.split(lib, length(layers));   # per layer ("|"), or one for all
  libs <- vapply(seq_along(layers), function(i) if(lib[i] %in% avail[[i]]$libs) lib[i] else avail[[i]]$default, "");
  e <- .fa.enrich.factor(layers, 1, org, matrix(sc, ncol = 1, dimnames = list(names(sc), NULL)), libs, test = if(test == "ora") "ora" else "gsea");
  comb <- .sets.combined(attr(e, "runs"), layers, sided = test == "ora");   # Layers: All layers (GSEA: multiGSEA's combination), read beside each layer's own
  # libs, def: the layer's libraries and its default (the explorer's library menu: Differential analysis tests no factors' sets)
  out <- lapply(seq_along(layers), function(i) list(fileName = layers[[i]]$fileName, lib = libs[i], libs = I(avail[[i]]$libs), def = avail[[i]]$default, kind = avail[[i]]$kind, nPass = layers[[i]]$nPass,
    pos = if(is.null(e[[i]]$pos)) list() else e[[i]]$pos, neg = if(is.null(e[[i]]$neg)) list() else e[[i]]$neg));
  jsonlite::write_json(list(contrast = contrast, test = test, layers = out, combined = comb), filenm, auto_unbox = TRUE, digits = NA, null = "null");
  1;
}

# The Integration Explorer's networks by module: the feature sets over-represented (hypergeometric, as .fa.ora.sets) in each group of
# a layer's features, against every feature measured in the layer that the library knows. ids, grp: features and their group (1, 2, ...;
# 0 none); lib: the library ("" the layer's default). BH over all sets and groups; per group up to nTop sets with FDR < 0.05 and at least
# 3 of its features, smallest p first. Writes {lib, groups: [[{term, k, size, p, fdr}]]}; 1 when written, 0 when the layer has no library.
# The groups are kept beside it (<filenm>_groups.csv); ids that file's name and no grp: read from it (as Rhistory.R records the call)
GenerateGroupSets <- function(filenm, nm, lib = "", ids, grp = NULL, nTop = 3){
  if(is.null(grp)){ g <- utils::read.csv(ids, colClasses = c("character", "integer")); ids <- g$id; grp <- g$group; }
  else utils::write.csv(data.frame(id = ids, group = as.integer(grp)), sub("\\.json$", "_groups.csv", filenm), row.names = FALSE);
  if(!exists(".fa.enrich.factor", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_factor_atlas.R");
  if(!(nm %in% names(mdata.all))) return(0);
  org <- if(exists("data.org") && !is.null(data.org)) data.org else NA;
  all.ids <- rownames(as.matrix(.layer.data(readDataset(nm))));
  av <- .fa.libs.avail(list(list(ids = all.ids)), org)$perLayer[[1]];
  if(!(lib %in% av$libs)) lib <- av$default;
  if(!nzchar(lib)) return(0);
  sl <- .fa.set.libs(all.ids, org); ok <- !is.na(sl$key) & !duplicated(sl$key);
  sets <- .lib.sets(sl, lib, org);
  cellLib <- lib %in% c("Cell types", "TF regulons");
  res <- .group.ora(sl$key[ok], grp[match(all.ids[ok], ids)], max(grp), sets, if(cellLib) 10 else sl$minSize, if(cellLib) Inf else 500, nTop);
  jsonlite::write_json(list(lib = lib, groups = res), filenm, auto_unbox = TRUE, digits = NA, null = "null");
  1;
}
# a library's sets, as .fa.set.libs read them or the two it leaves out
.lib.sets <- function(sl, lib, org) if(lib == "Cell types") .fa.cell.sets(org) else if(lib == "TF regulons") .fa.tf.sets(org) else sl$libs[[lib]];

# The Integration Explorer's Functions view: every measured feature of the layer nm in each of the sets terms of the library lib (the tests'
# answers name the leading ones only), one per library id as the tests count them. meta: a meta-analysis, the features the studies share.
# Writes {lib, sets: [{term, ids}]}; 1 when written, 0 when the layer or the library is not there.
GenerateSetMembers <- function(filenm, nm, lib, terms, meta = FALSE){
  if(!exists(".fa.enrich.factor", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_factor_atlas.R");
  if(!meta && !(nm %in% names(mdata.all))) return(0);
  org <- if(exists("data.org") && !is.null(data.org)) data.org else NA;
  all.ids <- if(meta) qs::qread(.meta.res.file)$features else rownames(as.matrix(.layer.data(readDataset(nm))));
  sl <- .fa.set.libs(all.ids, org); ok <- !is.na(sl$key) & !duplicated(sl$key);
  sets <- .lib.sets(sl, lib, org);
  if(!length(sets)) return(0);
  out <- lapply(intersect(terms, names(sets)), function(t){
    x <- sets[[t]]; if(is.numeric(x) && !is.null(names(x))) x <- names(x);   # a signed set (regulon): its targets
    list(term = t, ids = I(all.ids[ok & sl$key %in% x])) });
  jsonlite::write_json(list(lib = lib, sets = out), filenm, auto_unbox = TRUE);
  1;
}
# key: the features' library ids; g: each one's group (NA or 0 none); K groups
.group.ora <- function(key, g, K, sets, minSize = 15, maxSize = 500, nTop = 3){
  g[is.na(g)] <- 0; none <- rep(list(list()), K);
  sets <- lapply(sets, function(x) if(is.numeric(x) && !is.null(names(x))) names(x) else x);
  ix <- match(unlist(sets, use.names = FALSE), key); st <- rep(seq_along(sets), lengths(sets));
  d <- unique(data.frame(st = st, ix = ix)[!is.na(ix), , drop = FALSE]);
  m <- tabulate(d$st, length(sets)); keep <- which(m >= minSize & m <= maxSize);
  if(!length(keep)) return(none);
  k <- table(factor(d$st, levels = keep), factor(g[d$ix], levels = seq_len(K)));   # sets x groups: the group's features in the set
  n <- tabulate(g, K); M <- m[keep]; N <- length(key);
  p <- vapply(seq_len(K), function(j) stats::phyper(k[, j] - 1, M, N - M, n[j], lower.tail = FALSE), numeric(length(keep)));
  p <- matrix(p, ncol = K); has <- n > 0; q <- p; q[] <- NA; q[, has] <- stats::p.adjust(p[, has], "BH");
  lapply(seq_len(K), function(j){
    o <- order(p[, j], -k[, j]); o <- o[!is.na(q[o, j]) & q[o, j] < 0.05 & k[o, j] >= 3]; o <- utils::head(o, nTop);
    lapply(o, function(i) list(term = names(sets)[keep[i]], k = as.integer(k[i, j]), size = M[i], p = signif(p[i, j], 3), fdr = signif(q[i, j], 3)));
  });
}

# The comparison as a score per sample: a number column as it is; groups, contrast "B vs A" (default the first of contrasts;
# group names as limma's contrasts write them, make.names) as 1 in B and 0 in A, the other groups NA; one comparison of two
# groups without contrasts: the second level 1, the first 0.
.de.score <- function(v, contrasts = NULL, contrast = ""){
  if(is.numeric(v)) return(as.numeric(v));
  v <- as.character(v); lv <- unique(v[!is.na(v)]);
  con <- if(nzchar(contrast)) contrast else if(length(contrasts)) contrasts[[1]] else "";
  ab <- if(nzchar(con)) strsplit(con, " vs ", fixed = TRUE)[[1]] else NULL;
  if(length(ab) != 2){
    if(length(lv) != 2) return(rep(NA_real_, length(v)));
    lv <- levels(factor(v)); ab <- rev(lv);
  }
  g <- match(make.names(v), make.names(ab));
  c(1, 0)[g];
}

# A feature's row of .layered.de: log2FC (one contrast), p, FDR and fc, its log2 fold change in each of info$contrasts; NULL untested

# A layer's features not sent in full (rows of sub not in keep), for the explorer's point cloud: each one's r with each factor
# score, its loadings and its significant features test (p, FDR, log2FC or per-contrast fc), no values by sample, so a plane
# can show every feature (the method's own, at most 5000 per layer) cheaply. NULL for a clinical layer (all its columns sent)
.layered.cloud <- function(ds, sub, L, keep, samples, scores, de, mf = NULL){
  i <- setdiff(seq_len(nrow(sub)), keep);
  if(!length(i) || .is.clin(ds$type)) return(NULL);
  ids <- as.character(sub$ids[i]); lab <- as.character(sub$label[i]);
  if(grepl("^mic", ds$type)) lab <- sub("^.*;", "", lab);   # taxa: the genus
  r <- suppressWarnings(stats::cor(t(.layered.vals(ds, ids, samples)), scores, use = "pairwise.complete.obs")); r[!is.finite(r)] <- 0;
  col <- function(M) lapply(seq_len(ncol(M)), function(k) I(signif(unname(M[, k]), 3)));
  out <- list(id = I(ids), label = I(lab), r = col(r), loading = col(L[i, , drop = FALSE]));
  if(!is.null(mf)) out$module <- I(mf$module[match(paste(ds$type, ids), paste(mf$type, mf$ids))]);   # WGCNA: each one's module, for the explorer's result table
  if(!is.null(de)){
    m <- match(ids, rownames(de$res));
    out$p <- I(signif(de$res$P.Value[m], 3)); out$fdr <- I(signif(de$res$adj.P.Val[m], 3));
    if(de$hasFC) out$logFC <- I(signif(de$res$logFC[m], 3));
    if(!is.null(de$fc)) out$fc <- col(de$fc[m, , drop = FALSE]);
  }
  out;
}

.layered.de.row <- function(de, id){
  r <- match(id, rownames(de$res));
  if(is.na(r)) return(NULL);
  list(logFC = if(de$hasFC) signif(de$res$logFC[r], 4) else NULL, p = signif(de$res$P.Value[r], 4), fdr = signif(de$res$adj.P.Val[r], 4),
       ave = if(is.numeric(de$res$AveExpr)) signif(de$res$AveExpr[r], 4) else NULL,
       fc = if(is.null(de$fc)) NULL else I(signif(unname(de$fc[r, ]), 4)));
}

# One feature's values by sample with a metadata column (feature_plot.js: the chord view, the Feature View dialog, the 3D
# scatter): dataName + id (a dataset's feature), or a network node's featureId / id (an id may end in "_<type>") in the
# layer whose rows hold it, molType naming the layer when two do. meta: the column (default the first); meta2: a second one
# (the plot split by its groups). "{}" when no layer holds it.
FeatureValuesJson <- function(id, fid = "", mtype = "", dataName = "", meta = "", meta2 = ""){
  rdt <- .get.rdt.set(); info <- rdt$dataSet$meta.info;
  cand <- unique(c(fid, id, sub("_[^_]+$", "", id)));
  cand <- cand[nzchar(cand)];
  hit <- NULL; sets <- names(mdata.all);
  if(nzchar(dataName)){   # that dataset only when it can be read (a layer, or "varPart" of Variance decomposition)
    d0 <- tryCatch(readDataset(dataName), error = function(e) NULL);
    if(!is.null(d0) && !is.null(d0$data.proc)) sets <- dataName;
  }
  for(n in sets){
    d <- tryCatch(readDataset(n), error = function(e) NULL); m <- d$data.proc;
    if(is.null(m)) next;
    r <- intersect(cand, rownames(m));
    if(!length(r)) next;
    lab <- if(is.null(d$readableType)) d$type else d$readableType;
    score <- as.integer(mtype %in% c(d$type, d$name, lab));
    if(is.null(hit) || score > hit$score) hit <- list(d = d, row = r[1], score = score, lab = lab);
  }
  if(is.null(hit)) return("{}");
  m <- hit$d$data.proc; smp <- colnames(m);
  col <- function(cn){   # a column's value for each sample, numbers or groups in the app's order (control-like first)
    g <- info[match(smp, rownames(info)), cn]; cont <- identical(unname(rdt$dataSet$meta.types[cn]), "cont");
    list(groups = if(cont) suppressWarnings(as.numeric(as.character(g))) else as.character(g), levels = if(cont) NULL else I(levels(as.factor(info[, cn]))));
  }
  cn1 <- if(nzchar(meta) && meta %in% colnames(info)) meta else colnames(info)[1];
  cn2 <- if(nzchar(meta2) && meta2 %in% colnames(info) && meta2 != cn1) meta2 else NULL;
  g1 <- col(cn1); g2 <- if(is.null(cn2)) NULL else col(cn2);
  if(!is.null(g2) && is.null(g2$levels)) g2 <- cn2 <- NULL;   # a numeric second column: no split
  lbl <- names(hit$d$enrich_ids)[match(hit$row, hit$d$enrich_ids)];
  out <- list(label = if(length(lbl) && !is.na(lbl)) lbl else hit$row, layer = hit$lab, type = hit$d$type, column = cn1,
              values = round(as.numeric(m[hit$row, ]), 5), groups = g1$groups, levels = g1$levels,
              column2 = cn2, groups2 = g2$groups, levels2 = g2$levels);
  jsonlite::toJSON(Filter(Negate(is.null), out), auto_unbox = TRUE, na = "null");
}

# Known paths for pairs no database links directly (the 3D overview's observed links "in the data only"): one intermediate X
# with a known link to each end, from the link tables the stacked knowledge map reads (.lt.pairs: protein interactions between
# genes at STRING 900 and more, TF targets, enzymes' compounds). k: "bind" (both bind X), "reg" (X regulates both), "regbind"
# (the end from regulates X, which binds the other), "enz" (the gene end from binds X, an enzyme acting on the compound),
# "regenz" (it regulates X, such an enzyme). X with over 300 links of that kind left out (hubs would explain anything), the
# most specific (fewest links) first, at most 3 per pair. pairs: "a,b;a,b" (feature ids: Entrez genes, KEGG compounds).
# JSON {"a,b": [{"via", "k", "from"}]}, only the pairs with a path
GetKnownPaths <- function(pairs, org = if(exists("data.org") && !is.null(data.org)) data.org else "hsa"){
  p <- strsplit(strsplit(pairs, ";", fixed = TRUE)[[1]], ",", fixed = TRUE);
  p <- p[lengths(p) == 2];
  if(!length(p)) return("{}");
  if(!exists(".lt.pairs", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_list_tests.R");
  tab <- function(kind) tryCatch(.lt.pairs(kind, org), error = function(e) NULL);
  ppi <- tab("ppi"); tf <- tab("tf"); met <- tab("met");
  ids <- unique(unlist(p));
  nb <- function(d, from, to) if(is.null(d)) list() else { d <- d[d[[from]] %in% ids, , drop = FALSE]; split(as.character(d[[to]]), d[[from]]) };
  ppiN <- nb(ppi, "g", "x"); regN <- nb(tf, "g", "x"); tgtN <- nb(tf, "x", "g"); enzN <- nb(met, "x", "g");   # partners; regulators; a TF's targets; a compound's enzymes
  deg <- function(d, col) if(is.null(d)) integer(0) else table(as.character(d[[col]]));
  ppiD <- deg(ppi, "g"); tfD <- deg(tf, "x");
  labs <- unlist(lapply(list(list(ppi, "x", "xl"), list(tf, "x", "xl"), list(met, "g", "gl")), function(z)
    if(is.null(z[[1]])) NULL else stats::setNames(as.character(z[[1]][[z[[3]]]]), as.character(z[[1]][[z[[2]]]]))));
  labs <- labs[!duplicated(names(labs))];
  out <- list();
  for(q in p){
    a <- q[1]; b <- q[2]; hits <- list();
    add <- function(xs, k, from, d){
      xs <- setdiff(unique(xs), c(a, b));
      if(!length(xs)) return(invisible());
      n <- as.integer(d[xs]); n[is.na(n)] <- 0L;
      hits[[length(hits) + 1]] <<- data.frame(x = xs, n = n, k = k, from = from, stringsAsFactors = FALSE)[n <= 300, , drop = FALSE];
    };
    add(intersect(ppiN[[a]], ppiN[[b]]), "bind", "a", ppiD);
    add(intersect(regN[[a]], regN[[b]]), "reg", "a", tfD);
    add(intersect(tgtN[[a]], ppiN[[b]]), "regbind", "a", ppiD);
    add(intersect(tgtN[[b]], ppiN[[a]]), "regbind", "b", ppiD);
    add(intersect(ppiN[[a]], enzN[[b]]), "enz", "a", ppiD);
    add(intersect(ppiN[[b]], enzN[[a]]), "enz", "b", ppiD);
    add(intersect(tgtN[[a]], enzN[[b]]), "regenz", "a", ppiD);
    add(intersect(tgtN[[b]], enzN[[a]]), "regenz", "b", ppiD);
    h <- do.call(rbind, hits);
    if(is.null(h) || !nrow(h)) next;
    h <- h[order(h$n), , drop = FALSE][seq_len(min(3, nrow(h))), , drop = FALSE];
    v <- labs[h$x]; v[is.na(v)] <- h$x[is.na(v)];
    out[[paste(a, b, sep = ",")]] <- data.frame(via = unname(v), k = h$k, from = h$from, stringsAsFactors = FALSE);
  }
  if(!length(out)) return("{}");
  as.character(jsonlite::toJSON(out, auto_unbox = TRUE));
}

# WGCNA's module map, the Integration Explorer's first view (overview3d.js mapFlat): laid out as the Functional modules page's
# (.nm.map, util_network_modules.R: a circle per module by .cl.layout, the links between two modules counted). Nodes: each
# module's members with the largest |kME|, top a layer (the explorer's data has them); links: each member's 2 strongest
# correlates among them all (|r| of at least 0.5), inside its module or between two. Writes filenm: .nm.map's id, x, y, m
# (0-based module), e (pairs inside), links ([a, b, n]); f, fid, label, w (|kME|) per node; mod (the modules, 1-based)
GenerateWgcnaMap <- function(filenm, top = 100){
  if(!file.exists("rdt.set.qs")) return(0);
  rdt <- .get.rdt.set(); opt <- rdt$reductionOpt;
  if(!opt %in% c("wgcna", "corrnet", "knet") || is.null(rdt[[opt]]$modules) || is.null(rdt[[opt]]$loading.pos.xyz)) return(0);
  res <- rdt[[opt]]; mf <- res$modules$features;
  K <- min(ncol(as.matrix(res$pos.xyz)), 10); samples <- rownames(as.matrix(res$pos.xyz));
  load <- res$loading.pos.xyz; lcols <- grep("^Loading", colnames(load), value = TRUE)[seq_len(K)];
  rows <- list(); X <- list();
  for(nm in names(mdata.all)[mdata.all == 1]){
    ds <- readDataset(nm);
    if(.is.clin(ds$type)) next;
    sub <- load[load$type == ds$type, , drop = FALSE];
    if(!is.null(sub$filenm)) sub <- sub[sub$filenm == nm | is.na(sub$filenm), , drop = FALSE];
    sub <- sub[sub$ids %in% rownames(ds$data.proc), , drop = FALSE];
    m <- mf$module[match(paste(ds$type, sub$ids), paste(mf$type, mf$ids))];
    for(k in seq_len(K)){
      i <- which(m == k);
      if(!length(i)) next;
      i <- i[order(-abs(sub[i, lcols[k]]))][seq_len(min(top, length(i)))];
      lab <- as.character(sub$label[i]);
      if(grepl("^mic", ds$type)) lab <- sub("^.*;", "", lab);
      rows[[length(rows) + 1]] <- data.frame(f = nm, t = ds$type, id = as.character(sub$ids[i]), label = lab, m = k, w = abs(sub[i, lcols[k]]), stringsAsFactors = FALSE);
      X[[length(X) + 1]] <- as.matrix(.int.data(ds)[as.character(sub$ids[i]), samples, drop = FALSE]);
    }
  }
  if(!length(rows)) return(0);
  nd <- do.call(rbind, rows); key <- paste(nd$f, nd$id, sep = "\t"); X <- do.call(rbind, X);
  Rm <- suppressWarnings(stats::cor(t(X), use = "pairwise.complete.obs")); diag(Rm) <- 0; Rm[!is.finite(Rm)] <- 0;
  el <- do.call(rbind, lapply(seq_len(nrow(Rm)), function(i){ j <- order(-abs(Rm[i, ]))[1:2]; j <- j[abs(Rm[i, j]) >= 0.5]; if(length(j)) cbind(i, j) }));
  E <- res$modules$edges;   # the correlation network: its own links among the members drawn
  if(!is.null(E)){ nk <- paste(nd$t, nd$id); el <- cbind(match(paste(E$ta, E$a), nk), match(paste(E$tb, E$b), nk)); el <- el[stats::complete.cases(el), , drop = FALSE] }
  g <- igraph::graph_from_data_frame(data.frame(a = key[el[, 1]], b = key[el[, 2]]), directed = FALSE, vertices = data.frame(name = key));
  g <- igraph::simplify(g);
  mods <- sort(unique(nd$m)); grp <- stats::setNames(lapply(mods, function(k) key[nd$m == k]), paste("Module", mods));
  if(!exists(".nm.map", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_network_modules.R");
  mp <- .nm.map(g, grp);
  i <- match(mp$id, key);
  mp$colors <- NULL;   # WGCNA's own (the explorer's modColor)
  out <- c(mp, list(f = I(nd$f[i]), fid = I(nd$id[i]), label = I(nd$label[i]), w = I(round(nd$w[i], 4)), mod = I(mods)));
  jsonlite::write_json(out, filenm, auto_unbox = TRUE, digits = NA, na = "null");
  1;
}

# The Integration Explorer's PCA view (Differential analysis): each layer's samples on its own first two principal components
# of all its features as scaled for the integration (.int.data), each component's sign matched to the consensus of the layers
# (no turn, so the axes stay its PC1 and PC2 and can be labelled with their share of its variance). The top plane holds the
# consensus. Each layer's PCA on all its samples (layers sharing only some samples: more than the joint method used), the
# consensus on those all layers share. x, y per explorer sample (null: not in the layer or not the method's); n: the layer's
# samples; pct: the layer's PC1 and PC2 share of its variance; r: how well the layer's shape agrees with the consensus
# (Procrustes correlation, 1: the same)
GenerateLayerPca <- function(filenm){
  if(!file.exists("rdt.set.qs")) return(0);
  rdt <- .get.rdt.set(); opt <- rdt$reductionOpt;
  if(is.null(opt) || is.null(rdt[[opt]]$pos.xyz)) return(0);
  smp <- rownames(rdt[[opt]]$pos.xyz);
  nms <- names(mdata.all)[mdata.all == 1];
  dsl <- setNames(lapply(nms, readDataset), nms);
  # the consensus leaves out an Other features layer of fewer than 5 columns, which counts as no second layer (the explorer's
  # oneLayer, AnalysisPlanner.relatedLayers): one omics layer is then its own consensus, its plain PCA
  inC <- nms[!vapply(dsl, function(ds) .is.clin(ds$type) && NROW(ds$data.proc) < 5, TRUE)];
  res <- .layers.pca(lapply(dsl, function(ds) t(as.matrix(.pca.input(ds, rdt, dsl)))), inC);
  if(is.null(res)) return(0);
  at <- function(s, k){ v <- rep(NA_real_, length(smp)); i <- match(rownames(s), smp); v[i[!is.na(i)]] <- round(s[!is.na(i), k], 4); I(v) };
  out <- list(consensus = list(x = at(res$consensus, 1), y = at(res$consensus, 2), pct = I(res$pct), n = nrow(res$consensus)),
              layers = lapply(names(res$layers), function(nm){ L <- res$layers[[nm]]; list(fileName = nm, x = at(L$s, 1), y = at(L$s, 2), pct = I(L$pct), r = L$r, n = nrow(L$s)) }));
  qs::qsave(list(consensus = stats::dist(res$J), layers = lapply(res$layers, function(L) stats::dist(L$x))), "layer_pca_dist.qs");   # for LayerPcaPermanova
  jsonlite::write_json(out, filenm, auto_unbox = TRUE, digits = NA, na = "null");
  1;
}

# A layer's data for its PCA: as the integration methods use it (.int.data), and with layers sharing only some samples on all
# of its own, the batch columns removed there as RemoveTechnicalEffects removes them from the shared ones (the same model,
# .tech.model); its shared samples only when a batch column has gaps among the others.
.pca.input <- function(ds, rdt, all.ds){
  if(!.partial.overlap(rdt) || !length(ds$extra.samples)) return(.int.data(ds));
  X <- as.matrix(.layer.data(ds, rdt)); tr <- rdt$dataSet$tech.removed;
  if(length(tr$cols)){
    tm <- .tech.model(ds, tr$cols, tr$keep, colnames(X), .meta.all(rdt), rdt$dataSet$meta.types, all.ds);
    if(is.character(tm)) return(.int.data(ds));
    if(!is.null(tm$Tm)) X <- limma::removeBatchEffect(X, covariates = tm$Tm, design = tm$D);
  }
  .block.weighted(X, ds);
}

# The PCA view's test of the Colour by column cn on every plane: its PERMANOVA on the distances among the samples in the data the
# plane's PCA was made from (GenerateLayerPca's, every component, not only the two drawn), the column alone, 999 permutations
# (.var.permanova; several samples per individual: permutations that keep each individual's samples together).
# JSON {column, consensus: {r2, f, p, n} or null, layers: {fileName: ...}}; "{}" before the PCAs are made or for a column not there
LayerPcaPermanova <- function(cn){
  if(!file.exists("layer_pca_dist.qs")) return("{}");
  rdt <- .get.rdt.set(); meta <- .meta.all(rdt);
  if(!(cn %in% colnames(meta))) return("{}");
  if(!exists(".var.permanova", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_variation.R");
  kind <- if(identical(as.character(rdt$dataSet$meta.types[cn]), "cont")) "number" else "group";
  test <- function(d){ s <- labels(d); tryCatch(.var.permanova(d, meta, s, cn, kind, character(0), 999, .person.of(s, rdt)), error = function(e) NULL) };
  d <- qs::qread("layer_pca_dist.qs");
  as.character(jsonlite::toJSON(list(column = cn, consensus = test(d$consensus), layers = lapply(d$layers, test)), auto_unbox = TRUE, null = "null", digits = NA));
}

# X: per layer a samples x features matrix. Each layer's PCA (a gap: the feature's mean); the consensus on the samples all layers
# share: one PCA of the layers side by side, each scaled to the same total variance (pct: its PC1 and PC2 share of that); then each
# layer's components, all its samples, each with the sign of the consensus axis it goes with.
# inC: the layers the consensus is made of (all when none of them has a PCA). NULL when no layer has a PCA or the layers share
# fewer than 3 samples
.layers.pca <- function(X, inC = names(X)){
  P <- lapply(X, function(x){
    x[!is.finite(x)] <- NA;
    m <- colMeans(x, na.rm = TRUE); g <- which(is.na(x), arr.ind = TRUE); x[g] <- m[g[, 2]];
    x <- x[, is.finite(m) & apply(x, 2, var) > 0, drop = FALSE];
    if(nrow(x) < 3 || ncol(x) < 2) return(NULL);
    p <- prcomp(x, rank. = 2);
    list(x = x, s = p$x[, 1:2, drop = FALSE], pct = round(100 * p$sdev[1:2]^2 / sum(p$sdev^2), 1));
  });
  P <- P[!vapply(P, is.null, TRUE)];
  if(!length(P)) return(NULL);
  sh <- Reduce(intersect, lapply(P, function(p) rownames(p$s)));
  if(length(sh) < 3) return(NULL);
  PC <- if(any(names(P) %in% inC)) P[names(P) %in% inC] else P;
  # the consensus: one PCA of the layers side by side on the samples they share, each centred and scaled to the same total
  # variance (an equal say; CPCA-W, Westerhuis 1998), so its axes are principal components with a share of the layers' variance
  J <- do.call(cbind, lapply(PC, function(p){ z <- scale(p$x[sh, , drop = FALSE], scale = FALSE); z / sqrt(max(sum(z^2), .Machine$double.eps)) }));
  pj <- prcomp(J, center = FALSE, rank. = 2);
  cons <- pj$x[, 1:2, drop = FALSE]; rownames(cons) <- sh;
  pr <- function(a, b){ a <- scale(a, scale = FALSE); b <- scale(b, scale = FALSE); sum(svd(crossprod(a, b))$d) / sqrt(sum(a^2) * sum(b^2)) };
  list(consensus = cons, pct = round(100 * pj$sdev[1:2]^2 / sum(pj$sdev^2), 1), J = J, layers = lapply(P, function(p){   # J, x: the data the PCAs were made from
    s <- p$s[sh, , drop = FALSE]; c0 <- colMeans(s);
    sg <- ifelse(colSums(sweep(s, 2, c0) * cons) < 0, -1, 1);   # a sign flip only: a turn would mix PC1 and PC2
    list(s = sweep(sweep(p$s, 2, c0), 2, sg, `*`), pct = p$pct, r = round(pr(s, cons), 3), x = p$x);
  }));
}
