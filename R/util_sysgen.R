##################################################
## R scripts for OmicsAnalyst
## Description: Systems genetics (Secure/SysGenView.xhtml). Ties the features that change in the
##   user's data to human genetics from public QTL studies: does a gene have fine-mapped eQTLs, a
##   protein pQTLs, a metabolite genome-wide QTLs, and which gene at a metabolite's QTL locus is the
##   likely cause. No genotypes are needed: the variants are the shared coordinate between the user's
##   samples and the public cohorts. The user's data decides which features matter; the genetics says
##   how they may connect. Correlation in the user's samples is shown, not used to filter (genetic
##   links rarely show up as correlation in tens of samples).
##
##   All lookups read qtl.sqlite (eQTL Catalogue fine-mapped eQTLs, mGWAS metabolite QTLs, candidate
##   genes per metabolite locus), built offline by rscripts/make_qtl_sqlite.R and make_sysgen_tables.R.
##   Human only. The QTL studies are mostly of European ancestry.
###################################################

# var: metadata column (groups or a number); covs: columns to adjust for; person: person column or
# "NA"; fdr: cutoff for the features that change; max.feat: most features kept per layer.
# Returns JSON for the page; writes sysgen_features.csv and sysgen_links.csv.
GetSysGenAnalysis <- function(var = "", covs = character(0), person = "NA", fdr = 0.05, max.feat = 300){
  t0 <- proc.time()[["elapsed"]];
  if(!identical(omicsnet.org(), "hsa")) return(.sg.json(list(error = "Systems genetics uses human QTL studies; it needs human data.")));
  db <- tryCatch(omicsnet.sqlite.file("qtl.sqlite"), error = function(e) "");
  if(!nzchar(db) || !file.exists(db)) return(.sg.json(list(error = "qtl.sqlite is not installed on this server.")));
  con <- RSQLite::dbConnect(RSQLite::SQLite(), db);
  on.exit(RSQLite::dbDisconnect(con));
  if(!RSQLite::dbExistsTable(con, "hsa_mqtl_candidate")) return(.sg.json(list(error = "qtl.sqlite lacks the Systems genetics tables (run make_sysgen_tables.R).")));
  rdtSet <- .get.rdt.set();
  meta <- .meta.all(rdtSet);

  layers <- list(); feats <- list(); trends <- list();
  for(nm in names(mdata.all)){
    ds <- tryCatch(readDataset(nm), error = function(e) NULL);
    if(is.null(ds)) next;
    kind <- .sg.kind(ds$type);
    if(is.na(kind)) next;
    x <- .layer.data(ds, rdtSet);
    x <- x[rowSums(!is.na(x)) >= max(3, 0.5 * ncol(x)), , drop = FALSE];
    x <- t(apply(x, 1, function(r){ r[is.na(r)] <- mean(r, na.rm = TRUE); r }));
    fit <- .reg.fit(x, meta, var, covs, person);
    if(!is.null(fit$error)) return(.sg.json(fit));
    f <- data.frame(layer = nm, kind = kind, id = rownames(x), label = .plan.labels(ds, rownames(x)), stat = as.numeric(fit$stat),
                    p = as.numeric(fit$p), mean = rowMeans(x), sd = apply(x, 1, stats::sd), stringsAsFactors = FALSE);
    f$fdr <- p.adjust(f$p, "BH");
    f$dir <- if(fit$trait) sign(fit$rho) else NA;
    layers[[nm]] <- list(name = nm, label = .var.label(ds), kind = kind, model = fit$model, units = fit$units);
    feats[[nm]] <- f;
    # groups compared: each feature's mean z-score per group, in the order of the levels (the direction of the change, for the chains)
    if(!isTRUE(fit$trait) && length(fit$levels) >= 2){
      g <- as.character(meta[match(colnames(x), rownames(meta)), var]);
      z <- t(scale(t(x)));
      tr <- vapply(fit$levels, function(lv) rowMeans(z[, g %in% lv, drop = FALSE], na.rm = TRUE), numeric(nrow(z)));
      trends[[nm]] <- round(matrix(tr, nrow = nrow(z), dimnames = list(rownames(x), fit$levels)), 3);
    }
    fit.last <- fit;
  }
  if(length(feats) == 0) return(.sg.json(list(error = "No gene, protein or metabolite table to look up.")));
  F <- do.call(rbind, feats);
  F$sig <- F$fdr < fdr;
  F <- .sg.annotate(F, con);

  # does genetic support differ between the features that change and features of the same level and variability?
  # (both drive QTL discovery; .sg.matched)
  for(nm in names(layers)){
    f <- F[F$layer == nm, ];
    L <- layers[[nm]];
    L$n <- nrow(f); L$nSig <- sum(f$sig); L$nMapped <- sum(f$mapped); L$nSupport <- sum(f$support);
    if(L$kind == "protein") L$supportDef <- if(any(!is.na(F$pqtl_fm))) "fine-mapped" else "any";   # see .sg.annotate
    # over every feature of the layer: a metabolite missing from the QTL studies counts as without support
    L$supportSig <- if(any(f$sig)) round(mean(f$support[f$sig]), 3) else NA;
    L$supportRest <- if(any(!f$sig)) round(mean(f$support[!f$sig]), 3) else NA;
    if(sum(f$sig) >= 5 && sum(!f$sig) >= 5 && length(unique(f$support)) == 2){
      mt <- .sg.matched(f$support, f$sig, .sg.strata(f$layer, f$mean, f$sd));
      if(!is.null(mt)){ L$supportExp <- round(mt$expShare, 3); L$fold <- round(mt$fold, 2); L$foldP <- signif(mt$p, 3); }
    }
    layers[[nm]] <- L;
  }

  # the features each layer contributes: those that pass FDR, else (flagged) its top 20 by p
  F$pick <- F$sig; F$nominal <- FALSE;
  for(nm in names(layers)){
    i <- which(F$layer == nm);
    if(!any(F$sig[i])){ j <- i[order(F$p[i])][seq_len(min(20, length(i)))]; F$pick[j] <- TRUE; F$nominal[j] <- TRUE; layers[[nm]]$nominal <- TRUE; }
    else layers[[nm]]$nominal <- FALSE;
  }
  S <- F[F$pick, ];
  S <- S[order(S$p), ];
  S <- do.call(rbind, lapply(split(S, S$layer), function(s) head(s, max.feat)));
  # metabolites that change: their QTL loci and candidate genes, with the candidates measured in the user's data
  inData <- F[F$kind %in% c("gene", "protein") & !is.na(F$entrez), c("layer", "kind", "id", "label", "entrez", "fdr", "stat", "sig", "pick")];
  mets <- S[S$kind == "metabolite" & S$mapped, ];
  loci <- .sg.loci(con, mets, inData);

  # cross-layer links: a candidate gene of a changed metabolite's locus measured in the user's data
  links <- .sg.links(loci, inData, F);
  .sg.seeds <<- .sg.seed.list(links, F);                                   # Proceed: the knowledge network starts from these
  .sg.qtl.edges <<- .sg.qtl.edge.list(links, F, con);                      # ... and lists these links as a network of their own
  links <- .sg.link.cor(links, rdtSet);
  .sg.state <<- list(F = F, loci = loci, var = var, covs = covs, person = person,
                     fdr = fdr, layers = layers, nLinks = length(links));   # for the ladder (GetSysGenLadder) and the analysis summary

  rows <- lapply(seq_len(nrow(S)), function(i){
    s <- S[i, ];
    r <- list(layer = s$layer, kind = s$kind, id = s$id, label = s$label, stat = signif(s$stat, 4), p = signif(s$p, 3), fdr = signif(s$fdr, 3),
              nominal = s$nominal, mapped = s$mapped, support = s$support);
    if(!is.null(trends[[s$layer]])) r$trend <- I(unname(trends[[s$layer]][s$id, ]));
    if(s$kind != "metabolite"){
      r$symbol <- s$symbol; r$eqtlTissues <- s$eqtl_tissues; r$eqtlSignals <- s$eqtl_max_signals; r$eqtlBest <- s$eqtl_best_tissue;
      r$eqtlSingle <- s$eqtl_single; r$pqtl <- s$pqtl; r$pqtlCis <- s$pqtl_cis;
      r$pqtlFm <- s$pqtl_fm; r$pqtlFmSingle <- s$pqtl_fm_single; r$epClpp <- s$ep_clpp; r$epTissue <- s$ep_tissue;
      r$pqtlFmPav <- s$pqtl_fm_pav; r$epTissues <- s$ep_ntissues;
      r$pqtlTrans <- s$pqtl_trans; r$pqtlCsf <- s$pqtl_csf; r$pqtlCsfTrans <- s$pqtl_csf_trans; r$pqtlBrain <- s$pqtl_brain; r$pqtlBrainTrans <- s$pqtl_brain_trans;
      r$pqtlOther <- s$pqtl_other; r$pqtlOtherTrans <- s$pqtl_other_trans; r$pqtlOtherTissues <- s$pqtl_other_tissues;
      r$metabolites <- I(as.character(s$metab_links[[1]]));
    }else{
      r$mgwasName <- s$mgwas_name; r$nLoci <- s$n_loci; r$match <- s$match_by;
    }
    r;
  });
  feat.out <- S[, c("layer", "kind", "id", "label", "stat", "p", "fdr", "mapped", "support")];
  utils::write.csv(feat.out, "sysgen_features.csv", row.names = FALSE);
  if(length(links)) utils::write.csv(do.call(rbind, lapply(links, function(l) as.data.frame(l[c("gene", "geneLayer", "metabolite", "metLayer", "evidence", "alsoAtLocus", "geneFdr", "metFdr", "r")]))),
                                     "sysgen_links.csv", row.names = FALSE);
  src <- RSQLite::dbGetQuery(con, "SELECT COUNT(*) n FROM eqtl_source")$n;
  res <- list(var = var, trait = isTRUE(fit.last$trait), levels = fit.last$levels, covariates = as.list(fit.last$covs), model = fit.last$model,
              fdr = fdr, layers = unname(layers), features = rows, loci = loci, links = links,
              sources = list(eqtl = paste0("eQTL Catalogue release 8: ", src, " fine-mapped datasets (49 GTEx v10 tissues, pancreatic islets", if(src > 52) ", blood and immune cells" else ", monocytes", if(src > 71) ", brain cortex (ROSMAP, CommonMind, BrainSeq)" else "", ")"),
                             mqtl = paste0("mGWAS-Explorer metabolite QTLs (genome-wide hits from 65 studies, 2022)", if(RSQLite::dbExistsTable(con, "mqtl_extra_hit")) paste0(", plus GWAS Catalog metabolite studies not in it (", RSQLite::dbGetQuery(con, "SELECT COUNT(DISTINCT pmid) n FROM mqtl_extra_hit")$n, " papers, at least 1,000 people each)") else ""),
                             pqtl = if(RSQLite::dbExistsTable(con, "pqtl_source")) paste0("fine-mapped plasma pQTLs: Sun 2018 (INTERVAL, 3,301 people, SomaScan; eQTL Catalogue release 8; cis)",
                                                                          if("UKB_PPP_EUR" %in% RSQLite::dbGetQuery(con, "SELECT dataset_id FROM pqtl_source")$dataset_id) paste0(" and UKB-PPP (Sun 2023, about 34,000 people, Olink; Open Targets Platform; cis",
                                                                            if(RSQLite::dbExistsTable(con, "hsa_pqtl_lead")) " and trans)" else ")") else "",
                                                                          if(RSQLite::dbExistsTable(con, "hsa_pqtl_lead")) "; CSF and brain pQTL lead variants: Western 2024 (CSF, 3,506 people, SomaScan 7k), Western 2026 (CSF, 2,524, Olink), Yang 2021 (CSF 835 and brain 380, SomaScan 1.3k); tissue pQTL lead variants: Hartley 2025 (liver, aorta, mammary artery, skeletal muscle, about 250 people, Olink); immune-cell surface proteins: Orru 2020 (Sardinia, 3,657 people, flow cytometry); all from the GWAS Catalog" else "",
                                                                          ", plus the mGWAS-Explorer pQTL collection (genome-wide hits)") else "mGWAS-Explorer pQTL collection (genome-wide hits)",
                             ld = "1000 Genomes European panel (the QTL studies are mostly European)",
                             coloc = if(RSQLite::dbExistsTable(con, "coloc_source")) .sg.coloc.sources(con) else NULL),
              files = list(features = "sysgen_features.csv", links = if(length(links)) "sysgen_links.csv" else ""),
              seconds = round(proc.time()[["elapsed"]] - t0, 2));
  return(.sg.json(res));
}

# Features with the same chance of genetic support for reasons other than biology: QTL discovery follows expression
# level and variability, so a selected set is compared with features of the same layer, mean decile and SD tercile
.sg.strata <- function(layer, mean, sd){
  bin <- function(v, n) ave(v, layer, FUN = function(x) ceiling(n * rank(x, ties.method = "first", na.last = "keep") / sum(!is.na(x))));
  paste(layer, bin(mean, 10), bin(sd, 3));
}

# Share of the selected features with genetic support against matched features: within each stratum the selected
# count is drawn at random (hypergeometric, exact for a permutation of the selection within strata); two-sided p
.sg.matched <- function(support, sel, strata, B = 2000){
  ok <- !is.na(support) & !is.na(strata);
  support <- as.logical(support[ok]); sel <- as.logical(sel[ok]); strata <- strata[ok];
  n <- sum(sel);
  if(n < 3 || n == length(sel)) return(NULL);
  m <- tapply(support, strata, sum); N <- tapply(support, strata, length); k <- tapply(sel, strata, sum);
  s <- names(k)[k > 0];
  set.seed(1);
  sim <- rowSums(vapply(s, function(z) as.numeric(stats::rhyper(B, m[[z]], N[[z]] - m[[z]], k[[z]])), numeric(B)));
  obs <- sum(support & sel); ex <- sum(k[s] * m[s] / N[s]);
  list(n = n, obs = obs, share = obs / n, expShare = ex / n, fold = if(ex > 0) obs / ex else NA_real_,
       p = min(1, 2 * min(sum(sim >= obs) + 1, sum(sim <= obs) + 1) / (B + 1)), sim = sim);
}

.sg.json <- function(x) as.character(jsonlite::toJSON(x, auto_unbox = TRUE, null = "null", na = "null", digits = I(4)));

.sg.kind <- function(type){
  type <- as.character(type);
  if(grepl("^rna", type)) return("gene");
  if(grepl("^prot", type)) return("protein");
  if(grepl("^met", type)) return("metabolite");
  return(NA_character_);
}

# genes/proteins: Entrez ids -> eQTL/pQTL summary; metabolites: KEGG id, name (compound database and
# synonyms), or lipid species key -> mGWAS metabolites with a genome-wide hit
.sg.annotate <- function(F, con){
  F$mapped <- FALSE; F$support <- FALSE;
  g <- F$kind %in% c("gene", "protein");
  F$entrez <- ifelse(g, F$id, NA);
  gg <- .sg.in(con, "hsa_gene_genetics", "entrez", unique(F$entrez[g]));
  i <- match(F$entrez, gg$entrez);
  for(col in c("symbol", "eqtl_tissues", "eqtl_max_signals", "eqtl_best_tissue", "eqtl_single", "pqtl", "pqtl_cis",
               "pqtl_fm", "pqtl_fm_single", "pqtl_fm_pav", "ep_clpp", "ep_tissue", "ep_ntissues",
               "pqtl_trans", "pqtl_csf", "pqtl_csf_trans", "pqtl_brain", "pqtl_brain_trans", "pqtl_other", "pqtl_other_trans", "pqtl_other_tissues")) F[[col]] <- if(is.null(gg[[col]])) NA else gg[[col]][i];   # pqtl_fm*/ep_*: builds with fine-mapped pQTLs
  F$mapped[g] <- TRUE;
  F$eqtl_tissues[g & is.na(F$eqtl_tissues)] <- 0; F$eqtl_max_signals[g & is.na(F$eqtl_max_signals)] <- 0;
  F$pqtl[g & is.na(F$pqtl)] <- 0; F$pqtl_cis[g & is.na(F$pqtl_cis)] <- 0;
  fm <- !is.null(gg$pqtl_fm);
  if(fm){ F$pqtl_fm[g & is.na(F$pqtl_fm)] <- 0; F$pqtl_fm_single[g & is.na(F$pqtl_fm_single)] <- 0; }
  F$support[g & F$kind == "gene"] <- F$eqtl_tissues[g & F$kind == "gene"] > 0;
  # proteins: a cis pQTL, fine-mapped in plasma or a lead variant in CSF or brain; nearly every protein has some genome-wide
  # pQTL, trans ones included, so that alone says little
  pr <- g & F$kind == "protein";
  for(col in c("pqtl_trans", "pqtl_csf", "pqtl_csf_trans", "pqtl_brain", "pqtl_brain_trans", "pqtl_other", "pqtl_other_trans")) if(!is.null(gg[[col]])) F[[col]][g & is.na(F[[col]])] <- 0;
  cisx <- (!is.na(F$pqtl_csf) & F$pqtl_csf > 0) | (!is.na(F$pqtl_brain) & F$pqtl_brain > 0) | (!is.na(F$pqtl_other) & F$pqtl_other > 0);   # cis lead variants, other tissues
  F$support[pr] <- if(fm) F$pqtl_fm[pr] > 0 | cisx[pr] else (F$pqtl[pr] == 1) | (F$eqtl_tissues[pr] > 0);
  F$symbol[g & is.na(F$symbol)] <- F$label[g & is.na(F$symbol)];
  # metabolite partners of genes: loci where the gene is the proposed one or matches by eQTL
  sy <- unique(na.omit(F$symbol[g]));
  F$metab_links <- I(rep(list(character(0)), nrow(F)));
  if(length(sy)){
    cand <- RSQLite::dbGetQuery(con, paste0("SELECT c.symbol, m.name FROM hsa_mqtl_candidate c JOIN hsa_mqtl_locus l ON l.locus_id = c.locus_id ",
                                            "JOIN hsa_mqtl_met m ON m.metabolite_id = l.metabolite_id WHERE (c.rank = 1 OR c.eqtl_match > 0",
                                            if("pqtl_match" %in% RSQLite::dbListFields(con, "hsa_mqtl_candidate")) " OR c.pqtl_match > 0" else "", ") AND c.symbol IN (",
                                            paste(sprintf("'%s'", gsub("'", "", sy)), collapse = ","), ")"));
    ml <- lapply(split(cand$name, cand$symbol), function(v) head(unique(v), 8));
    F$metab_links[g] <- lapply(F$symbol[g], function(s) if(!is.na(s) && !is.null(ml[[s]])) ml[[s]] else character(0));
  }
  # metabolites
  mi <- which(F$kind == "metabolite");
  F$metabolite_id <- I(rep(list(character(0)), nrow(F))); F$mgwas_name <- NA; F$n_loci <- 0; F$match_by <- NA;
  if(length(mi)){
    mm <- RSQLite::dbGetQuery(con, "SELECT metabolite_id, hmdb, kegg, name, lipid, n_loci FROM hsa_mqtl_met");
    hmdb <- .sg.name2hmdb(F$label[mi]);
    lip <- .sg.lipid.key(F$label[mi]);
    # looser routes, tried only when the exact ones fail: the name as the QTL studies spell it, then without L-/D-,
    # punctuation and a duplicate-peak number ("L-Alanine2", "Butanoic acid_3")
    loose <- .sg.name.norm(F$label[mi]); bare <- .sg.name.norm(F$label[mi], strip.dup = TRUE);
    mmn <- .sg.name.norm(mm$name);
    hmdb2 <- .sg.name2hmdb(F$label[mi], loose = TRUE);
    for(j in seq_along(mi)){
      id <- F$id[mi[j]];
      hit <- if(grepl("^C[0-9]{5}$", id)) mm[mm$kegg %in% id, ] else mm[0, ];
      by <- "KEGG id"; lz <- FALSE;
      if(!nrow(hit) && !is.na(hmdb[j])){ hit <- mm[mm$hmdb %in% hmdb[j], ]; by <- "name"; }
      if(!nrow(hit) && !is.na(lip[j])){ hit <- mm[mm$lipid %in% lip[j], ]; by <- "lipid species (class and total C:DB)"; }
      if(!nrow(hit) && nchar(loose[j]) >= 4){ hit <- mm[mmn %in% loose[j], ]; by <- "name as in the QTL study"; lz <- TRUE; }
      if(!nrow(hit) && !is.na(hmdb2[j])){ hit <- mm[mm$hmdb %in% hmdb2[j], ]; by <- "name, ignoring L-/D-, punctuation and a duplicate-peak number"; lz <- TRUE; }
      if(!nrow(hit) && nchar(bare[j]) >= 4 && bare[j] != loose[j]){ hit <- mm[mmn %in% bare[j], ]; by <- "name as in the QTL study, ignoring a duplicate-peak number"; lz <- TRUE; }
      if(nrow(hit) > 1 && lz){                                             # loose routes: keep the stated L-/D- form
        st <- tolower(substr(trimws(F$label[mi[j]]), 1, 2)); hl <- tolower(substr(hit$name, 1, 2));
        keep <- if(st %in% c("l-", "d-")) hl == st | !hl %in% c("l-", "d-") else hl != "d-";
        if(any(keep)) hit <- hit[keep, ];
      }
      if(nrow(hit)){
        F$metabolite_id[[mi[j]]] <- hit$metabolite_id; F$mgwas_name[mi[j]] <- hit$name[1]; F$n_loci[mi[j]] <- max(hit$n_loci);
        F$match_by[mi[j]] <- by; F$mapped[mi[j]] <- TRUE; F$support[mi[j]] <- TRUE;
      }
    }
  }
  return(F);
}

.sg.in <- function(con, table, key, ids){
  ids <- unique(as.character(ids[!is.na(ids)]));
  if(!length(ids)) return(RSQLite::dbGetQuery(con, paste0("SELECT * FROM ", table, " LIMIT 0")));
  RSQLite::dbGetQuery(con, paste0("SELECT * FROM ", table, " WHERE ", key, " IN (", paste(rep("?", length(ids)), collapse = ","), ")"), params = as.list(ids));
}

# names -> HMDB with the compound database and its synonyms (as the metabolite name mapping)
.sg.name2hmdb <- function(q, loose = FALSE){
  if(!exists("lib.path")) return(rep(NA_character_, length(q)));
  cmpd <- tryCatch(readRDS(.oa.lib.file("compound_db.rds")), error = function(e) NULL);
  if(is.null(cmpd)) return(rep(NA_character_, length(q)));
  syn <- tryCatch(readRDS(.oa.lib.file("syn_nms.rds"))$syns.list, error = function(e) NULL);
  nm <- tolower(cmpd$name); ix <- seq_len(nrow(cmpd));
  if(!is.null(syn)){ nm <- c(nm, tolower(unlist(syn))); ix <- c(ix, rep(seq_along(syn), lengths(syn))); }
  if(loose){                                                              # first the name, then without a duplicate-peak number;
    k <- .sg.name.norm(nm); h <- cmpd$hmdb_id[ix];                       # a loose name of two compounds, or under 4 characters, is not used
    u <- !duplicated(paste(k, h, sep = "\r"));                         # keys of two compounds (vectorized: tapply took 2 s)
    ok <- nchar(k) >= 4 & !(k %in% k[u][duplicated(k[u])]) & !duplicated(k);
    i <- ix[ok][match(.sg.name.norm(q), k[ok])];
    j <- is.na(i); i[j] <- ix[ok][match(.sg.name.norm(q[j], strip.dup = TRUE), k[ok])];
    return(cmpd$hmdb_id[i]);
  }
  keep <- !duplicated(nm);
  i <- ix[keep][match(tolower(trimws(q)), nm[keep])];
  return(cmpd$hmdb_id[i]);
}

.sg.greek <- c("\u03b1" = "alpha", "\u03b2" = "beta", "\u03b3" = "gamma", "\u03b4" = "delta", "\u03c9" = "omega", "\u03b5" = "epsilon");

# a name for loose matching: lower case, Greek letters spelled out, no L-/D-/DL- prefix, letters and digits only.
# strip.dup also drops a trailing duplicate-peak number after a word of 4+ letters or "acid" ("L-Alanine2",
# "Butanoic acid_3"; not "PGE2" or "Vitamin B12")
.sg.name.norm <- function(x, strip.dup = FALSE){
  x <- tolower(trimws(as.character(x))); x[is.na(x)] <- "";
  for(g in names(.sg.greek)) x <- gsub(g, .sg.greek[[g]], x, fixed = TRUE);           # "\u03b2-hydroxy..." = "beta-hydroxy...", not "hydroxy..."
  if(strip.dup) x <- sub("([a-z]{4,}|acid)[ _]?[0-9]$", "\\1", x);
  x <- gsub("^(l|d|dl)-|(?<=[ ,(])(l|d)-(?=[a-z])", "", x, perl = TRUE);
  gsub("[^a-z0-9]", "", x)
}

# lipid species -> "CLASS_C:DB" (total carbons and double bonds; ether/plasmalogen species are their own
# class, e.g. PC.O). Understands "PC(16:0/18:1)", "PC aa C34:1", "PC ae C34:1", "LysoPC(O-18:0)",
# "Cer(d18:1/16:0)", "TG(16:0/18:1/18:2)" and dotted exports such as "PC.O.16.0.0.18.1.0", "SM.34.1.2",
# "TAG.52.2.0" and compact exports such as "PC140/18111Z" (.sg.lipid.compact). Ratios, percentages and sums return NA.
.sg.lipid.key <- function(x){
  x <- as.character(x);
  out <- rep(NA_character_, length(x));
  pat <- list(LPC = "^(lysoPC a C|LysoPC|LPC|lysoPhosphatidylCholine acyl C)", LPE = "^(LysoPE|LPE)",
              PC = "^(PC aa C|PC ae C|PhosphatidylCholine (diacyl|acyl-alkyl) C|PC)", PE = "^(PE)", PI = "^(PI)", PS = "^(PS)", PG = "^(PG)",
              SM = "^(SM|sphingomyelin)", Cer = "^(Cer)", TAG = "^(TAG|TG)", DAG = "^(DAG|DG)", MAG = "^(MAG|MG)[ (]", CE = "^(CE)");
  for(i in seq_along(x)){
    s <- trimws(x[i]);
    if(is.na(s) || grepl("%|ratio| to |^Total|^Sum", s, ignore.case = TRUE)) next;
    # class last (the Broad's LC-MS names): "C18:1 LPC", "C34:1 PC plasmalogen-A", "C18:0e MAG"; SM and ceramide name
    # the N-acyl chain, on sphingosine (d18:1)
    b <- regmatches(s, regexec("^C([0-9]+:[0-9]+)(e?) (LPC|LPE|PC|PE|SM|CE|TAG|DAG|MAG|ceramide)( plasmalogen)?(-[A-Z])?( \\(d18:1\\))?$", s))[[1]];
    if(length(b)){
      k <- if(b[4] == "ceramide") "Cer" else b[4];
      s <- if(k %in% c("SM", "Cer")) paste0(k, " d18:1/", b[2]) else paste0(k, if(nzchar(b[3]) || nzchar(b[5])) " O-" else " ", b[2]);
    }
    if(grepl("/(?![OoPp]-)[A-Za-z]{2,}", s, perl = TRUE)) next;            # "A/B" ratio of two metabolites
    s <- gsub("\\([0-9]+[ZE](,[0-9]+[ZE])*\\)", "", s);                     # double-bond positions
    s <- sub("_\\[M.*$", "", s);
    cl <- NA_character_;
    for(k in names(pat)) if(grepl(pat[[k]], s, ignore.case = k %in% c("SM"))){ cl <- k; rest <- sub(pat[[k]], "", s, ignore.case = TRUE); break; }
    if(is.na(cl)) next;
    ether <- grepl("(^|[ (/._])[OoPp]-|^PC ae|acyl-alkyl|^[.]O[.]|^ ?O[ .-]", rest) || grepl("^(PC ae|PhosphatidylCholine acyl-alkyl)", s);
    rest <- sub("^[.]O[.]|^ ?O[ .-]", "", rest);
    if(!grepl(":", rest) && grepl("^[. ]?[0-9]+([.][0-9]+)+$", rest)){        # dotted export
      v <- as.integer(strsplit(sub("^[. ]", "", rest), ".", fixed = TRUE)[[1]]);
      if(cl %in% c("SM", "Cer")){ cc <- v[1]; db <- v[2] }
      else { n3 <- 3 * floor(length(v) / 3); if(n3 == 0) next; m <- matrix(v[seq_len(n3)], nrow = 3); cc <- sum(m[1, ]); db <- sum(m[2, ]) }
    }else if(!grepl(":", rest)){                                             # compact export: "PC140/18111Z", "SMd181/120", "PE1619Z/P-18111Z"
      cd <- .sg.lipid.compact(rest);
      if(is.null(cd)) next;
      cc <- cd[1]; db <- cd[2];
    }else{
      num <- regmatches(rest, gregexpr("[0-9]+:[0-9]+", rest))[[1]];
      if(!length(num)) next;
      cd <- do.call(rbind, lapply(strsplit(num, ":"), as.integer));
      cc <- sum(cd[, 1]); db <- sum(cd[, 2]);
    }
    if(ether && cl %in% c("PC", "PE", "LPC", "LPE")) cl <- paste0(cl, ".O");
    out[i] <- paste0(cl, "_", cc, ":", db);
  }
  return(out);
}

# chains written without separators: two digits of carbons, one of double bonds, then the double-bond positions
# ("18111Z" = 18:1(11Z), "2264Z,7Z,10Z,13Z,16Z,19Z" = 22:6, "160" = 16:0, "00" = empty). The number of positions must
# equal the double bonds, or the split is ambiguous and NULL is returned. Returns c(carbons, double bonds).
.sg.lipid.compact <- function(rest){
  r <- sub("^ *([OoPp]-|d|t)", "", rest);
  ch <- strsplit(r, "/", fixed = TRUE)[[1]];
  if(!length(ch)) return(NULL);
  cc <- 0; db <- 0;
  for(c in ch){
    c <- sub("^([OoPp]-|d|t)", "", c);
    if(grepl("^0+$", c)) next;
    m <- regmatches(c, regexec("^([0-9]{2})([0-9])((?:[0-9]{1,2}[ZE],?)*)$", c, perl = TRUE))[[1]];
    if(!length(m)) return(NULL);
    d <- as.integer(m[3]);
    if(nzchar(m[4]) && length(strsplit(sub(",$", "", m[4]), ",")[[1]]) != d) return(NULL);
    cc <- cc + as.integer(m[2]); db <- db + d;
  }
  if(cc == 0) return(NULL);
  c(cc, db)
}

# loci of the changed metabolites, each with its top candidate genes and the ones measured in the data
.sg.loci <- function(con, mets, inData, top = 5){
  if(is.null(mets) || !nrow(mets)) return(list());
  ids <- unique(unlist(mets$metabolite_id));
  L <- .sg.in(con, "hsa_mqtl_locus", "metabolite_id", ids);
  if(!nrow(L)) return(list());
  C <- .sg.in(con, "hsa_mqtl_candidate", "locus_id", L$locus_id);
  C$entrez <- as.character(C$entrez);
  if(is.null(C$pqtl_match)){ C$pqtl_match <- rep(0L, nrow(C)); C$pqtl_score <- rep(0, nrow(C)); }   # builds without fine-mapped pQTLs
  if(is.null(C$metabolic)) C$metabolic <- rep(NA, nrow(C));                                          # builds before the metabolic prior
  out <- list();
  CL <- .sg.coloc.rows(con, L$locus_id); CT <- .sg.coloc.tested(con, L$locus_id);                   # colocalisation, builds with make_sysgen_coloc.R
  TI <- .sg.cand.tissue(con, L$locus_id);                                                            # eQTL matches per tissue, builds with hsa_mqtl_candidate_tissue
  PL <- .sg.plink(con, L$locus_id, CL);                                                              # trans and CSF/brain pQTLs, builds with hsa_mqtl_plink
  MD <- .sg.met.disease(con, ids);                                                                   # diseases of the metabolites, builds with met_disease
  for(i in seq_len(nrow(mets))){
    m <- mets[i, ];
    li <- L[L$metabolite_id %in% m$metabolite_id[[1]], ];
    li <- li[order(li$lead_p), ];
    li <- li[!duplicated(paste(li$chr, round(li$lead_pos / 5e5))), ];        # one row per region when a name maps to several mGWAS traits
    for(j in seq_len(nrow(li))){
      c <- C[C$locus_id == li$locus_id[j], ];
      c <- c[order(c$rank), ];
      meas <- c$entrez %in% inData$entrez;
      show <- c[c$rank <= top | meas | c$entrez %in% CL$entrez[CL$locus_id == li$locus_id[j] & CL$pp_h4 >= 0.8], ];
      out[[length(out) + 1]] <- list(
        metabolite = m$label, metLayer = m$layer, metFdr = signif(m$fdr, 3), metStat = signif(m$stat, 4), metNominal = m$nominal, mgwasName = m$mgwas_name,
        locusId = li$locus_id[j], coloc = .sg.coloc.info(CT, li$locus_id[j]),
        chr = li$chr[j], lead = li$lead_rsid[j], leadPos = li$lead_pos[j], leadP = signif(li$lead_p[j], 3), nSignals = li$n_signals[j],
        source = if(is.null(li$source)) "mGWAS-Explorer" else li$source[j],                 # or the GWAS Catalog study (make_mqtl_gwascat.R)
        hub = li$n_metab_region[j],
        # every gene at the locus whose eQTL, pQTL or coding variant matches the signal, shown or not: LD cannot tell them apart
        evGenes = I(unique(as.character(c$symbol[c$eqtl_match > 0 | c$pqtl_match > 0 | c$coding == 1]))),
        proteins = .sg.plink.of(PL, li$locus_id[j], inData), diseases = .sg.met.disease.of(MD, li$metabolite_id[j]), nProteins = sum(PL$locus_id == li$locus_id[j] & !duplicated(paste(PL$locus_id, PL$entrez))),
        candidates = lapply(seq_len(nrow(show)), function(k){
          s <- show[k, ];
          d <- inData[inData$entrez %in% s$entrez, ];
          list(symbol = s$symbol, entrez = s$entrez, rank = s$rank, distKb = s$dist_kb, nearest = s$nearest == 1, eqtlMatch = s$eqtl_match,
               eqtlScore = s$eqtl_score, eqtlPrimary = s$eqtl_primary == 1, eqtlTissue = s$eqtl_tissue, eqtlIn = .sg.cand.tissues.of(TI, li$locus_id[j], s$entrez),
               pqtlMatch = s$pqtl_match, pqtlScore = s$pqtl_score, coding = s$coding == 1, known = s$known == 1, metabolic = isTRUE(s$metabolic == 1),
               inData = if(nrow(d)) lapply(seq_len(nrow(d)), function(z) list(layer = d$layer[z], kind = d$kind[z], id = d$id[z], fdr = signif(d$fdr[z], 3),
                                                                             stat = signif(d$stat[z], 4), sig = d$sig[z], pick = d$pick[z])) else list(),
               coloc = .sg.coloc.of(CL, li$locus_id[j], s$entrez));
        }));
    }
  }
  return(out);
}

.sg.links <- function(loci, inData, F){
  out <- list();
  for(l in loci) for(c in l$candidates){
    if(!length(c$inData)) next;
    ev <- c();
    if(c$eqtlMatch > 0) ev <- c(ev, paste0("eQTL ", c$eqtlMatch, " signal", ifelse(c$eqtlMatch > 1, "s", ""), " (", c$eqtlTissue, ifelse(c$eqtlPrimary, "", ", secondary"), ")"));
    if(c$pqtlMatch > 0) ev <- c(ev, paste0("pQTL ", c$pqtlMatch, " signal", ifelse(c$pqtlMatch > 1, "s", ""), " (plasma)"));
    if(c$coding) ev <- c(ev, "coding variant");
    if(c$known) ev <- c(ev, "known biochemistry");
    if(c$rank == 1 && !length(ev)) ev <- if(isTRUE(c$metabolic)) "enzyme or transporter of other metabolites" else "nearest gene";
    if(!length(ev)) next;
    # genetic: an eQTL, pQTL or coding variant of the gene matches the signal; strong: and no other gene at the locus has one
    genetic <- c$eqtlMatch > 0 || c$pqtlMatch > 0 || c$coding;
    also <- if(genetic) setdiff(as.character(l$evGenes), c$symbol) else character(0);
    for(d in c$inData){
      out[[length(out) + 1]] <- list(gene = c$symbol, geneLayer = d$layer, geneKind = d$kind, geneId = d$id, geneFdr = d$fdr, geneSig = d$sig,
                                     metabolite = l$metabolite, metLayer = l$metLayer, metFdr = l$metFdr, metNominal = l$metNominal, rank = c$rank, hub = l$hub,
                                     evidence = paste(ev, collapse = "; "), genetic = genetic, strong = genetic && !length(also),
                                     also = I(also), alsoAtLocus = paste(also, collapse = ", "));
    }
  }
  # proteins anywhere in the genome whose trans pQTL (or CSF/brain pQTL) shares the metabolite signal, changed in the user's data
  # too: hubs (GCKR, APOE) share signals with hundreds of proteins, so a measured but unchanged one is not a link
  for(l in loci) for(p in l$proteins){
    ev <- paste0(p$evidence, " shares the metabolite signal");
    for(d in Filter(function(d) isTRUE(d$pick) && (!p$trans || d$kind == "protein"), p$inData))   # trans: the protein level, not its RNA
      out[[length(out) + 1]] <- list(gene = p$symbol, geneLayer = d$layer, geneKind = d$kind, geneId = d$id, geneFdr = d$fdr, geneSig = d$sig,
                                     metabolite = l$metabolite, metLayer = l$metLayer, metFdr = l$metFdr, metNominal = l$metNominal, rank = NA, hub = l$hub,
                                     evidence = ev, genetic = TRUE, strong = FALSE, trans = p$trans, also = I(character(0)), alsoAtLocus = "");
  }
  if(!length(out)) return(out);
  key <- vapply(out, function(o) paste(o$gene, o$geneLayer, o$metabolite), "");
  out <- out[!duplicated(key)];
  out[order(-vapply(out, function(o) 4 * o$strong + 2 * o$genetic + o$geneSig - 1.5 * isTRUE(o$trans), 0), vapply(out, function(o) o$metFdr, 0))];   # trans: indirect, after cis evidence
}

# Seeds of the knowledge network that follows Genetic links (GetEnrichList(type = "sysgen")): per layer, the linked genes
# and proteins with genetic or biochemical evidence (the only matching gene at a locus first) and the metabolites they
# link to, i.e. the nodes of the genetic network. data.frame(id, label, stat) per layer name.
.sg.seed.list <- function(links, F, max.n = 200){
  # the same links as the genetic network (.sg.qtl.edge.list): genetic or biochemical evidence, not "nearest gene"
  links <- Filter(function(l) isTRUE(l$genetic) || grepl("known biochemistry", l$evidence), links);
  if(!length(links)) return(list());
  w <- vapply(links, function(l) 4 * isTRUE(l$strong) + 2 * isTRUE(l$genetic) + isTRUE(l$geneSig), 0);
  links <- links[order(-w)];
  g <- do.call(rbind, lapply(links, function(l) data.frame(layer = l$geneLayer, id = as.character(l$geneId)[1], stringsAsFactors = FALSE)));
  m <- do.call(rbind, lapply(links, function(l){
    i <- which(F$layer == l$metLayer & F$label == l$metabolite)[1];
    if(is.na(i)) NULL else data.frame(layer = l$metLayer, id = as.character(F$id[i]), stringsAsFactors = FALSE);
  }));
  a <- unique(rbind(g, m));
  a <- a[!is.na(a$id), ];
  out <- lapply(split(a, a$layer), function(x){
    x <- head(x[!duplicated(x$id), ], max.n);
    f <- F[F$layer == x$layer[1], ];
    j <- match(x$id, f$id);
    data.frame(id = x$id, label = f$label[j], stat = signif(f$stat[j], 4), stringsAsFactors = FALSE);
  });
  out[vapply(out, nrow, 0L) > 0];
}

# The links with genetic or biochemical evidence as gene (Entrez) - metabolite (KEGG) edges, the IDs the knowledge network
# uses; "nearest gene" and "metabolic" links are left out. Metabolites without a KEGG ID cannot join that network.
.sg.qtl.edge.list <- function(links, F, con){
  none <- data.frame(entrez = character(0), symbol = character(0), kind = character(0), kegg = character(0), met = character(0),
                     evidence = character(0), strong = logical(0), stringsAsFactors = FALSE);
  links <- Filter(function(l) isTRUE(l$genetic) || grepl("known biochemistry", l$evidence), links);
  if(!length(links)) return(none);
  mm <- RSQLite::dbGetQuery(con, "SELECT metabolite_id, kegg FROM hsa_mqtl_met WHERE kegg IS NOT NULL AND kegg != ''");
  e <- do.call(rbind, lapply(links, function(l){
    g <- which(F$layer == l$geneLayer & F$id == as.character(l$geneId)[1])[1];
    m <- which(F$layer == l$metLayer & F$label == l$metabolite)[1];
    if(is.na(g) || is.na(m) || is.na(F$entrez[g])) return(NULL);
    k <- if(grepl("^C[0-9]{5}$", F$id[m])) F$id[m] else mm$kegg[match(unlist(F$metabolite_id[[m]]), mm$metabolite_id)];
    k <- k[!is.na(k) & grepl("^C[0-9]{5}$", k)][1];                         # a real KEGG compound ID ("NA" text occurs)
    if(is.na(k)) return(NULL);
    data.frame(entrez = as.character(F$entrez[g]), symbol = l$gene, kind = l$geneKind, kegg = k, met = l$metabolite,
               evidence = l$evidence, strong = isTRUE(l$strong), stringsAsFactors = FALSE);
  }));
  if(is.null(e) || !nrow(e)) return(none);
  e[!duplicated(paste(e$entrez, e$kegg)), ];
}

# Called on the knowledge-network page (DatabaseSelection) after the seeds are mapped: adds the links of Genetic links as an
# individual network ("qtl_gene_<org>_sysgen"), listed last; it joins the combined network like the database networks.
AddSysGenNetwork <- function(){
  if(!exists(".sg.qtl.edges") || is.null(.sg.qtl.edges) || !nrow(.sg.qtl.edges) || !exists("edgeu.res.list")) return(0);
  e <- .sg.qtl.edges;
  org <- if(exists("data.org") && length(data.org) && !is.na(data.org[1])) data.org[1] else "hsa";
  nm <- paste0("qtl_gene_", org, "_sysgen");
  l <- edgeu.res.list;
  l[[nm]] <- list(table = data.frame(Source = e$entrez, Target = e$kegg, stringsAsFactors = FALSE), database = "Systems genetics");
  edgeu.res.list <<- l;
  nodeu.ids <<- c(nodeu.ids, e$entrez, e$kegg);
  nodeu.nms <<- c(nodeu.nms, e$symbol, e$met);
  ni <- if(exists("net.info") && is.list(net.info)) net.info else list();
  ni$gene.ids <- unique(c(ni$gene.ids, e$entrez[e$kind != "protein"]));
  ni$protein.ids <- unique(c(ni$protein.ids, e$entrez[e$kind == "protein"]));
  ni$met.ids <- unique(c(ni$met.ids, e$kegg));
  net.info <<- ni;
  edge.res <- do.call(rbind, lapply(edgeu.res.list, function(x) x$table));
  on <- if(exists("omics.net") && is.list(omics.net)) omics.net else list(netw.type = "abc", order = 1, seeds = " ", table.nm = " ", require.exp = FALSE, min.score = 900);
  on$node.data <- data.frame(Id = nodeu.ids, Label = nodeu.nms);
  on$edge.data <- edge.res;
  omics.net <<- on;
  nrow(e);
}

# Spearman correlation of each linked pair across the samples both layers share (shown, not filtered on)
.sg.link.cor <- function(links, rdtSet){
  if(!length(links)) return(links);
  cache <- list();
  get <- function(nm){ if(is.null(cache[[nm]])) cache[[nm]] <<- .layer.data(readDataset(nm), rdtSet); cache[[nm]] };
  for(i in seq_along(links)){
    l <- links[[i]];
    a <- get(l$geneLayer); b <- get(l$metLayer);
    bi <- which(.plan.labels(readDataset(l$metLayer), rownames(b)) == l$metabolite)[1];
    ai <- match(as.character(l$geneId), rownames(a));
    s <- intersect(colnames(a), colnames(b));
    if(length(l$geneId) != 1 || is.na(ai) || is.na(bi) || length(s) < 6){ links[[i]]$r <- NA; links[[i]]$n <- length(s); next; }
    links[[i]]$r <- round(suppressWarnings(stats::cor(as.numeric(a[ai, s]), as.numeric(b[bi, s]), method = "spearman", use = "pairwise.complete.obs")), 3);
    links[[i]]$n <- length(s);
  }
  links;
}

## ---------- Ladder: variant -> RNA -> protein -> metabolite ----------
# The genotype is the anchor: each metabolite QTL lead variant ties a changed metabolite to the genes
# at its locus, and through them to the user's RNA and proteins. Edges carry their kind of evidence:
#   genetic  the metabolite QTL itself, or an eQTL / pQTL / protein-altering variant of the gene that
#            tags the same signal ("locus" when the gene is only the proposed or nearby one)
#   db       known biochemistry (KEGG enzyme-metabolite, or the candidate's own "known" flag)
#   ppi      protein interactions, per tissue (TissueNet v.3) or any tissue (STRING)
#   same     RNA and protein of one gene
#   cor      Spearman correlation in the user's samples (cross-layer, BH), drawn only where no other
#            evidence joins the pair
# Tissue context is applied in the browser: PPI edges, tissue-enhanced expression and eQTL tissue
# labels are sent for every tissue below.
.sg.tissues <- list(
  list(key = "any", label = "Any tissue", ppi = "", hpa = character(0), gtex = character(0), eqtl = ""),
  list(key = "liver", label = "Liver", ppi = "^Liver$", hpa = "Liver", gtex = "Liver", eqtl = "^liver$"),
  list(key = "kidney", label = "Kidney", ppi = "^Kidney", hpa = "Kidney", gtex = "Kidney", eqtl = "kidney"),
  list(key = "muscle", label = "Skeletal muscle", ppi = "^Muscle - Skeletal$", hpa = "Skeletal.Muscle", gtex = "Muscle", eqtl = "^muscle$"),
  list(key = "adipose", label = "Adipose", ppi = "^Adipose", hpa = "Adipose.Tissue", gtex = "Adipose.Tissue", eqtl = "^adipose"),
  list(key = "blood", label = "Blood and immune", ppi = "^Whole Blood$", hpa = c("Bone.Marrow", "Lymph.Node"), gtex = character(0), eqtl = "^blood$|monocyte|LCL|neutrophil| cell$"),
  list(key = "pancreas", label = "Pancreas and islet", ppi = "^Pancreas$", hpa = "Pancreas", gtex = "Pancreas", eqtl = "pancrea"),
  list(key = "intestine", label = "Intestine", ppi = "^Colon|^Small Intestine", hpa = c("Small.Intestine", "Duodenum", "Colon", "Rectum"), gtex = c("Small.Intestine", "Colon"), eqtl = "colon|intestine"),
  list(key = "heart", label = "Heart", ppi = "^Heart", hpa = "Heart.Muscle", gtex = "Heart", eqtl = "^heart"),
  list(key = "lung", label = "Lung", ppi = "^Lung$", hpa = "Lung", gtex = "Lung", eqtl = "^lung$"),
  list(key = "brain", label = "Brain", ppi = "^Brain - ", hpa = "Cerebral.Cortex", gtex = "Brain", eqtl = "^brain"));

# F: every feature (annotated); loci: from .sg.loci. At most max.loci loci (those reaching the user's
# measurements first), max.add user features attached through database or PPI edges, max.cor
# correlation-only edges.

# The ladder of the last GetSysGenAnalysis run (JSON), built on demand: the page asks for it when its tab opens.
GetSysGenLadder <- function(){
  if(!exists(".sg.state") || is.null(.sg.state$F)) return(.sg.json(list(error = "Run the analysis first.")));
  db <- tryCatch(omicsnet.sqlite.file("qtl.sqlite"), error = function(e) "");
  if(!nzchar(db) || !file.exists(db)) return(.sg.json(list(error = "qtl.sqlite is not installed on this server.")));
  con <- RSQLite::dbConnect(RSQLite::SQLite(), db);
  on.exit(RSQLite::dbDisconnect(con));
  st <- .sg.state;
  .sg.json(tryCatch(.sg.ladder(con, st$F, st$loci, .get.rdt.set(), st$var, st$covs, st$person), error = function(e) list(error = conditionMessage(e))));
}

.sg.ladder <- function(con, F, loci, rdtSet, var, covs, person, max.loci = 40, max.add = 40, max.cor = 60, cor.fdr = 0.05){
  nodes <- list(); edges <- list();
  addN <- function(id, ...){ if(is.null(nodes[[id]])) nodes[[id]] <<- c(list(id = id), list(...)); id };
  addE <- function(from, to, cls, label, ...){ edges[[length(edges) + 1]] <<- c(list(from = from, to = to, cls = cls, label = label), list(...)); };
  Fg <- F[F$kind %in% c("gene", "protein") & !is.na(F$entrez), ];
  Fg <- Fg[order(Fg$p), ];
  # the user's feature of a gene in a layer kind (the most significant when several tables hold it)
  feat <- function(entrez, kind){ i <- which(Fg$entrez == entrez & Fg$kind == kind); if(length(i)) Fg[i[1], ] else NULL };
  fnode <- function(f, tier, attached = ""){
    addN(paste0(substr(tier, 1, 1), ":", .sg.or(f$entrez, f$id)), tier = tier, label = if(!is.null(f$symbol) && !is.na(f$symbol)) f$symbol else f$label,
         entrez = f$entrez, layer = f$layer, fid = f$id, measured = TRUE, pick = isTRUE(f$pick), sig = isTRUE(f$sig), nominal = isTRUE(f$nominal),
         fdr = signif(f$fdr, 3), stat = signif(f$stat, 4), attached = attached);
  };
  geneNode <- function(entrez, symbol){            # the RNA rung: the user's measurement, else an unmeasured gene
    f <- feat(entrez, "gene");
    if(!is.null(f)) return(fnode(f, "gene"));
    addN(paste0("g:", entrez), tier = "gene", label = symbol, entrez = entrez, measured = FALSE, attached = "");
  };
  protNode <- function(entrez){ f <- feat(entrez, "protein"); if(is.null(f)) NULL else fnode(f, "protein") };
  # the node a gene's product acts through: the protein when measured, else the RNA rung
  actNode <- function(entrez, symbol){ p <- protNode(entrez); if(!is.null(p)) p else geneNode(entrez, symbol) };

  # loci that reach the user's measurements first, then by metabolite FDR
  if(length(loci)){
    # colocalising genes first, then genes the user measured with matching QTL evidence, then any measured gene
    reach <- vapply(loci, function(l){ s <- 0; for(c in l$candidates){
      if(any(vapply(.sg.or(c$coloc, list()), function(x) x$pp4 >= 0.8, TRUE))) s <- max(s, 3 + (length(c$inData) > 0));
      if(length(c$inData)) s <- max(s, 1 + (c$eqtlMatch > 0 || c$pqtlMatch > 0 || c$coding)) }; s }, 0);
    o <- order(-reach, vapply(loci, function(l) l$metFdr, 0), vapply(loci, function(l) l$leadP, 0));
    loci <- loci[head(o, max.loci)];
  }
  mrow <- function(layer, label){ i <- which(F$layer == layer & F$label == label & F$kind == "metabolite"); if(length(i)) F[i[1], ] else NULL };
  for(l in loci){
    fr <- mrow(l$metLayer, l$metabolite);
    if(is.null(fr)) next;
    # one variant node per (lead variant, metabolite): the eQTL/pQTL matching is per metabolite signal, so a lead shared by
    # two metabolites must not carry one metabolite's gene matches over to the other (the page notes the shared lead)
    v <- addN(paste0("v:", l$lead, "|", fr$layer, ":", fr$id), tier = "variant", label = l$lead, rsid = l$lead, chr = l$chr, pos = l$leadPos, p = l$leadP, hub = l$hub,
              nSignals = l$nSignals, measured = FALSE);
    m <- addN(paste0("m:", fr$layer, ":", fr$id), tier = "metabolite", label = fr$label, layer = fr$layer, fid = fr$id, measured = TRUE, pick = isTRUE(fr$pick),
              sig = isTRUE(fr$sig), nominal = isTRUE(fr$nominal), fdr = signif(fr$fdr, 3), stat = signif(fr$stat, 4), mgwas = unlist(fr$metabolite_id), attached = "");
    addE(v, m, "genetic", paste0("metabolite QTL (p ", signif(l$leadP, 3), if(isTRUE(l$nSignals > 1)) paste0(", ", l$nSignals, " signals") else "", ")"), kind = "mqtl", locus = l$metabolite);
    for(c in l$candidates){
      co <- Filter(function(x) x$pp4 >= 0.8, .sg.or(c$coloc, list()));                 # colocalisations (PP.H4 >= 0.8), best per tissue
      ev <- c$eqtlMatch > 0 || c$pqtlMatch > 0 || c$coding || c$known || length(co) > 0;
      changed <- any(vapply(c$inData, function(d) isTRUE(d$pick), TRUE));
      if(!(c$rank == 1 || ev || changed)) next;                # genes at the locus with neither evidence nor a change are left out
      if(is.na(c$entrez) || !nzchar(c$entrez)) next;
      g <- geneNode(c$entrez, c$symbol);
      nodes[[g]]$candidate <- TRUE;
      p <- protNode(c$entrez);
      if(length(co)){
        ti <- vapply(co, function(x) x$tissue, "");
        addE(v, g, "genetic", paste0("colocalises with the ", l$metabolite, " signal in ", length(ti), " tissue", ifelse(length(ti) > 1, "s", ""), " (best PP.H4 ", co[[1]]$pp4, ", ",
                                     ti[1], if(length(ti) > 1) paste0("; also ", paste(head(ti[-1], 4), collapse = ", "), if(length(ti) > 5) ", ..." else "") else "", ")"),
             kind = "coloc", pp4 = co[[1]]$pp4, ctissues = I(ti), locus = l$metabolite);
      }
      if(c$eqtlMatch > 0 && !length(co)) addE(v, g, "genetic", paste0("eQTL ", c$eqtlMatch, " signal", ifelse(c$eqtlMatch > 1, "s", ""), " (best tissue: ", c$eqtlTissue, ifelse(c$eqtlPrimary, "", "; secondary"), if(length(c$eqtlIn) > 1) paste0("; matches in ", length(c$eqtlIn), " tissues") else "", ") shares variants with the ", l$metabolite, " signal"),
                               kind = "eqtl", tissue = c$eqtlTissue, etissues = I(as.character(unlist(.sg.or(c$eqtlIn, c$eqtlTissue)))), locus = l$metabolite);
      if(c$pqtlMatch > 0) addE(v, if(is.null(p)) g else p, "genetic", paste0("plasma pQTL ", c$pqtlMatch, " signal", ifelse(c$pqtlMatch > 1, "s", ""), " shares variants with the ", l$metabolite, " signal"), kind = "pqtl", locus = l$metabolite);
      if(c$coding) addE(v, g, "genetic", paste0("a protein-altering variant of the gene tags the ", l$metabolite, " signal"), kind = "coding", locus = l$metabolite);
      if(!(c$eqtlMatch > 0 || c$pqtlMatch > 0 || c$coding || length(co)))
        addE(v, g, "locus", paste0(if(c$rank == 1) "proposed gene" else paste0("gene #", c$rank), if(isTRUE(c$metabolic)) " (enzyme or transporter of other metabolites)" else "", ", ", c$distKb, " kb from the lead variant"), kind = "locus", rank = c$rank, locus = l$metabolite);
      if(c$known) addE(if(is.null(p)) g else p, m, "db", "known biochemistry (KEGG, Recon3D or TCDB)", kind = "known");
    }
    # proteins elsewhere that the same variants change (trans plasma pQTL, CSF/brain pQTL), when they changed in the user's data
    # too; at most 8 per locus, since hubs (GCKR, APOE) share signals with hundreds of proteins
    np <- 0;
    for(q in .sg.or(l$proteins, list())){
      if(np >= 8) break;
      d <- Filter(function(d) isTRUE(d$pick) && (!q$trans || d$kind == "protein"), q$inData);   # trans: the protein level, not its RNA
      if(!length(d)) next;
      k <- if(any(vapply(d, function(x) x$kind == "protein", TRUE))) "protein" else "gene";
      f <- feat(q$entrez, k); if(is.null(f)) next;
      if(!is.null(nodes[[paste0(substr(k, 1, 1), ":", q$entrez)]]) && q$entrez %in% vapply(l$candidates, function(c) .sg.or(c$entrez, ""), "")) next;   # cis: drawn above
      addE(v, fnode(f, k), "genetic", paste0(q$evidence, " shares the ", l$metabolite, " signal", if(!is.null(q$pp4) && q$pp4 >= 0.8) paste0(" (colocalises, PP.H4 ", q$pp4, ")") else "",
                                              if(q$trans) "; a trans effect usually runs through a gene at this locus" else ""), kind = "ptrans", trans = q$trans, locus = l$metabolite);
      np <- np + 1;
    }
  }
  # RNA and protein of one gene
  for(n in names(nodes)) if(nodes[[n]]$tier == "protein" && !is.null(nodes[[paste0("g:", nodes[[n]]$entrez)]])) addE(paste0("g:", nodes[[n]]$entrez), n, "same", "RNA and protein of one gene", kind = "same");

  # database edges: KEGG enzyme -> metabolite, for the ladder's genes and the user's picked genes/proteins
  ids <- function(t) names(nodes)[vapply(nodes, function(x) x$tier == t, TRUE)];
  mk <- list();                                        # KEGG id -> metabolite nodes
  if(length(ids("metabolite"))){
    mm <- .sg.in(con, "hsa_mqtl_met", "metabolite_id", unique(unlist(lapply(ids("metabolite"), function(n) nodes[[n]]$mgwas))));
    for(n in ids("metabolite")){
      k <- unique(c(if(grepl("^C[0-9]{5}$", nodes[[n]]$fid)) nodes[[n]]$fid, mm$kegg[mm$metabolite_id %in% nodes[[n]]$mgwas]));
      for(kk in k[!is.na(k) & nzchar(k)]) mk[[kk]] <- unique(c(mk[[kk]], n));
    }
  }
  added <- 0;
  pickE <- unique(Fg$entrez[Fg$pick]);
  ladderE <- unique(unlist(lapply(c(ids("gene"), ids("protein")), function(n) nodes[[n]]$entrez)));
  if(length(mk)){
    # by the ladder's metabolites (a few ids; a gene list can exceed SQLite's parameter limit), genes filtered here
    kg <- tryCatch({ r <- .kgdb.edges("hsa", "kegg", names(mk), "dst");   # KEGG's enzymes and compounds (kg_hsa.sqlite)
                     data.frame(entrez = r$sid, symbol = r$sname, kegg = r$did, met = r$dname, stringsAsFactors = FALSE) }, error = function(e) data.frame());
    if(nrow(kg)){
      kg$entrez <- as.character(kg$entrez);
      # currency metabolites (Huss & Holme 2007): more than 100 KEGG genes (water, ATP, ADP, NAD(P)(H), CoA, phosphate, SAM...), plus
      # CO2, S-adenosylhomocysteine and generic classes (protein, fatty acid, carboxylic acid, thiol) just below that cut
      hubs <- union(names(which(table(kg$kegg[!duplicated(paste(kg$kegg, kg$entrez))]) > 100)), c("C00011", "C00021", "C00017", "C00162", "C00060", "C00145"));
      kg <- kg[kg$entrez %in% c(ladderE, pickE) & !(kg$kegg %in% hubs), ];
      for(i in seq_len(nrow(kg))){
        e <- as.character(kg$entrez[i]);
        if(!(e %in% ladderE)){
          if(added >= max.add) next;
          f <- feat(e, "protein"); if(is.null(f)) f <- feat(e, "gene");
          if(is.null(f) || !isTRUE(f$pick)) next;
          fnode(f, f$kind, attached = "db"); added <- added + 1; ladderE <- c(ladderE, e);
        }
        src <- actNode(e, kg$symbol[i]);
        for(m in mk[[kg$kegg[i]]]) addE(src, m, "db", paste0("KEGG: ", kg$symbol[i], " acts on ", kg$met[i]), kind = "kegg");
      }
    }
  }

  # protein interactions per tissue (TissueNet v.3: both proteins expressed there, the pair among the tissue's 10% most
  # tissue-preferential; its tissues matched by the ppi pattern), and in any tissue (STRING, experimental, score >= 900)
  ppiE <- list();
  geneSet <- unique(c(ladderE, pickE));
  tctx <- .kgdb.ctx("hsa", "tissuenet"); if(is.null(tctx)) tctx <- data.frame(cid = integer(0), label = character(0));
  # pairs with one end on the ladder (a bounded list; the user's picked genes can exceed SQLite's parameter limit) and the other among geneSet
  pairs2 <- function(source, where, ctx = NULL){
    if(!length(ladderE)) return(data.frame());
    r <- tryCatch({ e <- .kgdb.edges("hsa", source, ladderE, "either", where = where, ctx = ctx); data.frame(a = e$sid, b = e$did, stringsAsFactors = FALSE) },
                  error = function(e) data.frame());
    if(nrow(r)) r[r$a %in% geneSet & r$b %in% geneSet, , drop = FALSE] else r;
  };
  # "any": STRING combined score >= 900 with experimental support (a functional-association score; its experimental channel
  # can include evidence transferred from other species)
  rows <- list();
  for(t in .sg.tissues){
    res <- if(t$key == "any") pairs2("string", "e.score >= 900 AND e.flag = 1")
           else if(nzchar(t$ppi)) do.call(rbind, lapply(tctx$cid[grepl(t$ppi, tctx$label)], function(cid) pairs2("tissuenet", NULL, cid)));
    if(is.null(res) || !nrow(res)) next;
    res <- res[res$a != res$b, ];
    if(nrow(res)) rows[[t$key]] <- data.frame(k = paste(pmin(res$a, res$b), pmax(res$a, res$b), sep = "|"), t = t$key, stringsAsFactors = FALSE);
  }
  if(length(rows)){ D <- unique(do.call(rbind, rows)); ppiE <- split(D$t, D$k); }
  if(length(ppiE)){
    # the other end of a pair may be a picked user feature (attached, at most max.add)
    ext <- unique(unlist(lapply(names(ppiE), function(k){ e <- strsplit(k, "|", fixed = TRUE)[[1]]; e[!(e %in% ladderE)] })));
    if(length(ext)){
      fp <- Fg[Fg$entrez %in% ext & Fg$pick, ];
      fp <- fp[!duplicated(fp$entrez), ];
      keepExt <- head(fp$entrez, max(0, max.add - added));
      for(e in keepExt){ f <- feat(e, "protein"); if(is.null(f) || !isTRUE(f$pick)) f <- feat(e, "gene"); fnode(f, f$kind, attached = "ppi"); }
      ladderE <- c(ladderE, keepExt);
    }
    for(k in names(ppiE)){
      e <- strsplit(k, "|", fixed = TRUE)[[1]];
      if(!all(e %in% ladderE)) next;
      sy <- function(x){ n <- .sg.or(nodes[[paste0("p:", x)]], nodes[[paste0("g:", x)]]); n$label };
      addE(actNode(e[1], sy(e[1])), actNode(e[2], sy(e[2])), "ppi", "protein interaction", kind = "ppi", tissues = I(as.character(ppiE[[k]])));
    }
  }

  # tissue-enhanced expression (HPA, GTEx) of the ladder's genes, as tissue keys
  if(all(c("tissue_hpa", "tissue_gtex") %in% .kgdb.sources("hsa")$source)){   # tissue_filter's tables (kg_hsa.sqlite)
    ge <- unique(unlist(lapply(c(ids("gene"), ids("protein")), function(n) nodes[[n]]$entrez)));
    tis <- function(src){ r <- .kgdb.edges("hsa", src, ge, "src"); data.frame(Gene = r$sid, Tissue = r$did, grp = r$info, stringsAsFactors = FALSE) };
    hpa <- tis("tissue_hpa"); gtx <- tis("tissue_gtex");
    for(n in c(ids("gene"), ids("protein"))){
      e <- nodes[[n]]$entrez;
      up <- c("Tissue-Enriched", "Group-Enriched", "Tissue-Enhanced");   # the elevated classes of Uhlen et al. 2015 (not "expressed in all", mixed or not detected)
      h <- hpa$Tissue[hpa$Gene == e & hpa$grp %in% up]; x <- gtx$Tissue[gtx$Gene == e & gtx$grp %in% up];
      nodes[[n]]$enh <- I(as.character(unique(unlist(lapply(.sg.tissues, function(t) if(any(h %in% t$hpa) || any(x %in% t$gtex)) t$key)))));
    }
  }

  # correlation in the user's samples between changed, measured nodes of different tables, as a partial correlation:
  # ranks, residualised on the same design as the per-feature tests (the comparison, the covariates and, when each
  # person is their own control, the person; samples of a person averaged when the comparison is between people).
  # Features picked because they change with the comparison would otherwise correlate through it.
  meas <- names(nodes)[vapply(nodes, function(x) isTRUE(x$measured) && isTRUE(x$pick) && !is.null(x$layer), TRUE)];
  corTested <- 0; pr <- list(); corModel <- "";
  if(length(meas) > 1){
    cache <- list();
    getL <- function(nm){ if(is.null(cache[[nm]])) cache[[nm]] <<- .layer.data(readDataset(nm), rdtSet); cache[[nm]] };
    lay <- vapply(meas, function(n) nodes[[n]]$layer, "");
    # supported: joined by an edge other than "gene near the variant" or correlation, or both on one variant's genetic edges
    adj <- new.env();
    for(e in edges) if(!(e$cls %in% c("cor", "locus"))){ assign(paste(e$from, e$to), TRUE, adj); assign(paste(e$to, e$from), TRUE, adj); }
    ge <- Filter(function(e) e$cls == "genetic" && startsWith(e$from, "v:"), edges);
    vn <- lapply(split(vapply(ge, function(e) e$to, ""), vapply(ge, function(e) e$from, "")), unique);
    sameOf <- list(); for(e in edges) if(e$cls == "same") sameOf[[e$from]] <- e$to;
    for(v in names(vn)){ t <- unique(c(vn[[v]], unlist(sameOf[vn[[v]]]))); for(a in t) for(b in t) assign(paste(a, b), TRUE, adj); }
    meta <- .meta.all(rdtSet);
    P <- list();   # one data frame per pair of tables
    lays <- unique(lay);
    for(ai in seq_along(lays)) for(bi in seq_along(lays)){
      if(bi <= ai) next;
      na <- meas[lay == lays[ai]]; nb <- meas[lay == lays[bi]];
      xa <- getL(lays[ai]); xb <- getL(lays[bi]);
      s <- intersect(colnames(xa), colnames(xb));
      if(length(s) < 6) next;
      ra <- match(vapply(na, function(n) as.character(nodes[[n]]$fid), ""), rownames(xa)); rb <- match(vapply(nb, function(n) as.character(nodes[[n]]$fid), ""), rownames(xb));
      na <- na[!is.na(ra)]; ra <- ra[!is.na(ra)]; nb <- nb[!is.na(rb)]; rb <- rb[!is.na(rb)];
      if(!length(na) || !length(nb)) next;
      M <- rbind(as.matrix(xa[ra, s, drop = FALSE]), as.matrix(xb[rb, s, drop = FALSE]));
      storage.mode(M) <- "numeric";
      M <- t(apply(M, 1, function(r){ r[is.na(r)] <- mean(r, na.rm = TRUE); r }));
      fit <- .reg.fit(M, meta, var, covs, person);                 # the design on the samples both tables share
      if(!is.null(fit$error) || is.null(fit$X)) next;
      U <- fit$prep(M);                                            # samples, or person means
      U <- t(apply(U, 1, rank));
      X <- fit$X;
      if(nrow(X) != ncol(U) || ncol(U) - ncol(X) < 4) next;
      Rz <- t(stats::lm.fit(X, t(U))$residuals);
      r <- suppressWarnings(stats::cor(t(Rz[seq_along(na), , drop = FALSE]), t(Rz[length(na) + seq_along(nb), , drop = FALSE])));
      df <- ncol(U) - ncol(X) - 1;                                  # partial correlation: n - 2 - (design columns besides the intercept)
      tt <- r * sqrt(df / pmax(1e-12, 1 - r^2)); pv <- 2 * stats::pt(-abs(tt), df);
      corModel <- fit$model;
      d <- data.frame(from = rep(na, each = length(nb)), to = rep(nb, length(na)), r = as.vector(t(r)), p = as.vector(t(pv)), n = ncol(U), stringsAsFactors = FALSE);
      P[[length(P) + 1]] <- d[!is.na(d$r), ];
    }
    P <- do.call(rbind, P);
    corTested <- if(is.null(P)) 0L else nrow(P);
    if(corTested > 0){
      q <- P$fdr <- p.adjust(P$p, "BH");
      P$supported <- paste(P$from, P$to) %in% ls(adj, all.names = TRUE);
      # supported pairs: the r goes on the detail panel; unsupported and significant: correlation-only edges
      keep <- which(q < cor.fdr & !P$supported);
      keep <- head(keep[order(-abs(P$r[keep]))], max.cor);
      for(i in keep) addE(P$from[i], P$to[i], "cor", paste0("partial correlation in your samples r ", round(P$r[i], 2), " (FDR ", signif(P$fdr[i], 2), ", ", P$n[i],
                                                               if(corModel == "people") " people" else " samples", ")"),
                          kind = "cor", r = round(P$r[i], 3), fdr = signif(P$fdr[i], 3), n = P$n[i]);
      pr <- lapply(which(P$supported), function(i) list(a = P$from[i], b = P$to[i], r = round(P$r[i], 3), fdr = signif(P$fdr[i], 3), n = P$n[i]));
    }
  }
  # one edge per (from, to, kind)
  key <- vapply(edges, function(e) paste(e$from, e$to, e$kind), "");
  edges <- edges[!duplicated(key)];
  tis <- lapply(.sg.tissues, function(t) list(key = t$key, label = t$label, eqtl = t$eqtl,
                                              ppi = t$key == "any" || (nzchar(t$ppi) && any(grepl(t$ppi, tctx$label))), expr = length(c(t$hpa, t$gtex)) > 0));
  list(nodes = unname(nodes), edges = edges, tissues = tis, nLoci = length(loci), maxLoci = max.loci, corTested = corTested,
       corPairs = pr, corFdr = cor.fdr, corModel = corModel);
}

.sg.or <- function(a, b) if(is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a;

## ---------- colocalisation (tables of make_sysgen_coloc.R: Chen 2023 metabolite QTLs x eQTL Catalogue SuSiE) ----------
# rows with PP.H4 >= 0.5 for the given loci, with the eQTL tissue
.sg.coloc.rows <- function(con, ids){
  none <- data.frame(locus_id = integer(0), entrez = character(0), pp_h4 = numeric(0), tissue = character(0), L = integer(0), hit = character(0), study = character(0));
  r <- if(RSQLite::dbExistsTable(con, "hsa_mqtl_coloc")) .sg.in(con, "hsa_mqtl_coloc", "locus_id", ids) else none;
  if(nrow(r)){
    src <- RSQLite::dbGetQuery(con, "SELECT source_id, tissue FROM eqtl_source");
    r$tissue <- src$tissue[match(r$source_id, src$source_id)];
    r$entrez <- as.character(r$entrez);
    if(is.null(r$study)) r$study <- "Chen 2023";
    r <- r[, names(none)];
  }
  if(RSQLite::dbExistsTable(con, "hsa_mqtl_pcoloc")){   # plasma protein levels (make_sysgen_coloc.R step 4c), listed as one more "tissue"
    p <- .sg.in(con, "hsa_mqtl_pcoloc", "locus_id", ids);
    if(nrow(p)) r <- rbind(r, data.frame(locus_id = p$locus_id, entrez = as.character(p$entrez), pp_h4 = p$pp_h4, tissue = p$tissue, L = NA, hit = NA, study = p$study));
  }
  r;
}
.sg.coloc.tested <- function(con, ids) if(RSQLite::dbExistsTable(con, "hsa_mqtl_coloc_tested")) .sg.in(con, "hsa_mqtl_coloc_tested", "locus_id", ids) else NULL;
# the metabolite studies colocalisation used (coloc_source: one row per study; builds before the label column had one, Chen 2023)
.sg.coloc.sources <- function(con){
  cs <- RSQLite::dbGetQuery(con, "SELECT * FROM coloc_source");
  if(is.null(cs$label)) cs$label <- "Chen 2023";
  list(studies = lapply(seq_len(nrow(cs)), function(i) list(label = cs$label[i], study = cs$study[i])), eqtl = cs$eqtl[1], method = cs$method[1], priors = cs$priors[1]);
}
# was the locus tested (its metabolite in one of the studies with the locus's own signal there), with which trait; several
# studies: the tested ones, and of those the one with the strongest signal near the lead
.sg.coloc.info <- function(CT, id){
  if(is.null(CT)) return(list(available = FALSE));
  t <- CT[CT$locus_id == id, ];
  if(!nrow(t)) return(list(available = TRUE, tested = FALSE, why = "the metabolite is not in the studies with full summary statistics"));
  if(is.null(t$status)) t$status <- ifelse(t$tested == 1, "tested", "no_signal");   # tables built before the status column
  if(is.null(t$study)) t$study <- "Chen 2023";                                         # ... and before several studies
  t <- t[order(-t$tested, t$status != "other_signal", t$chen_minp), ];
  st <- unique(t$study[t$tested == 1]);
  t <- t[1, ];
  list(available = TRUE, tested = t$tested == 1, trait = t$trait, minp = t$chen_minp, study = t$study, studies = I(st),
       why = if(t$tested == 1) "" else if(t$status == "other_signal") paste0(t$study, " has a signal nearby, but not this locus's (none within 50 kb of the lead, or a stronger one more than 100 kb away), so a colocalisation would be about a neighbouring signal")
             else "no signal within 500 kb of the lead (p 1e-5 or more) in the studies with full summary statistics");
}
# a gene's colocalisations at a locus: best eQTL signal per tissue, highest PP.H4 first
.sg.coloc.of <- function(CL, id, entrez){
  if(is.null(CL) || !nrow(CL) || is.na(entrez)) return(list());
  r <- CL[CL$locus_id == id & CL$entrez %in% entrez, ];
  if(!nrow(r)) return(list());
  r <- r[order(-r$pp_h4), ];
  r <- r[!duplicated(r$tissue), ];
  lapply(seq_len(nrow(r)), function(i) list(tissue = r$tissue[i], pp4 = round(r$pp_h4[i], 3), L = r$L[i], hit = r$hit[i], study = if(is.null(r$study)) "Chen 2023" else r$study[i]));
}

## ---------- eQTL matches per tissue (hsa_mqtl_candidate_tissue of make_sysgen_tables.R) ----------
# diseases and phenotypes of the loci's metabolites (make_met_disease.R: HMDB, OmicsPred, Nightingale Atlas via MetaboAnalyst 7.0),
# by HMDB id; direction only from the Atlas (measured levels in the UK Biobank)
.sg.met.disease <- function(con, ids){
  if(!RSQLite::dbExistsTable(con, "met_disease")) return(NULL);
  mm <- .sg.in(con, "hsa_mqtl_met", "metabolite_id", ids);
  h <- unique(mm$hmdb[!is.na(mm$hmdb) & nzchar(mm$hmdb)]);
  if(!length(h)) return(NULL);
  d <- .sg.in(con, "met_disease", "hmdb", h);
  d$metabolite_id <- NULL;
  merge(mm[, c("metabolite_id", "hmdb")], d, by = "hmdb");
}
.sg.met.disease.of <- function(MD, id, top = 8){
  if(is.null(MD)) return(list());
  d <- MD[MD$metabolite_id == id, ];
  d <- head(d[order(d$direction == "none", d$ord), ], top);   # with a direction first, then the library's order
  lapply(seq_len(nrow(d)), function(i) list(disease = d$disease[i], direction = d$direction[i], source = gsub("\\+", ", ", d$source[i])));
}
# proteins whose trans plasma pQTL (UKB-PPP credible set) or CSF/brain lead variant shares a locus's metabolite signal (make_sysgen_tables.R),
# with the best protein colocalisation of that protein at the locus when one was run (trans plasma credible sets)
.sg.plink <- function(con, ids, CL){
  if(!RSQLite::dbExistsTable(con, "hsa_mqtl_plink")) return(NULL);
  p <- .sg.in(con, "hsa_mqtl_plink", "locus_id", ids);
  if(!nrow(p)) return(NULL);
  ps <- RSQLite::dbGetQuery(con, "SELECT pstudy, study FROM pqtl_source");
  p$study <- sub("_", " ", sub("Sun_2023", "UKB-PPP", ps$study[match(p$pstudy, ps$pstudy)]));
  p$entrez <- as.character(p$entrez);
  pc <- if(!is.null(CL) && nrow(CL)) CL[grepl("^plasma protein", CL$tissue), ] else NULL;
  p$pp4 <- if(is.null(pc) || !nrow(pc)) NA else vapply(seq_len(nrow(p)), function(i){ v <- pc$pp_h4[pc$locus_id == p$locus_id[i] & pc$entrez == p$entrez[i]]; if(length(v)) max(v) else NA }, 0);
  p;
}
# one locus: a row per protein (its studies joined), changed ones first, then measured, colocalising, trans; at most 25
.sg.plink.of <- function(PL, id, inData, top = 25){
  if(is.null(PL)) return(list());
  p <- PL[PL$locus_id == id, ];
  if(!nrow(p)) return(list());
  out <- lapply(split(p, p$entrez), function(q){
    d <- inData[inData$entrez %in% q$entrez[1], ];
    ev <- paste0(ifelse(q$trans == 1, "trans", "cis"), " pQTL (", q$tissue, ", ", q$study, ")");
    list(symbol = q$symbol[1], entrez = q$entrez[1], trans = any(q$trans == 1), tissues = I(unique(q$tissue)), evidence = paste(unique(ev), collapse = "; "),
         pp4 = if(all(is.na(q$pp4))) NULL else max(q$pp4, na.rm = TRUE),
         inData = if(nrow(d)) lapply(seq_len(nrow(d)), function(z) list(layer = d$layer[z], kind = d$kind[z], id = d$id[z], fdr = signif(d$fdr[z], 3),
                                                                       stat = signif(d$stat[z], 4), sig = d$sig[z], pick = d$pick[z])) else list());
  });
  o <- order(-vapply(out, function(x) any(vapply(x$inData, function(d) isTRUE(d$pick), TRUE)), TRUE), -vapply(out, function(x) length(x$inData) > 0, TRUE), -vapply(out, function(x) if(is.null(x$pp4)) 0 else x$pp4, 0), -vapply(out, function(x) x$trans, TRUE),
             vapply(out, function(x) x$symbol, ""));
  unname(head(out[o], top));
}
.sg.cand.tissue <- function(con, ids){
  if(!RSQLite::dbExistsTable(con, "hsa_mqtl_candidate_tissue")) return(NULL);
  r <- .sg.in(con, "hsa_mqtl_candidate_tissue", "locus_id", ids);
  if(!nrow(r)) return(NULL);
  src <- RSQLite::dbGetQuery(con, "SELECT source_id, tissue FROM eqtl_source");
  r$tissue <- src$tissue[match(r$source_id, src$source_id)];
  r$entrez <- as.character(r$entrez);
  r[r$eqtl_match > 0 & !is.na(r$tissue), ];
}
# the tissues where a candidate's eQTL matches the signal, best score first (primary eQTL signals before secondary)
.sg.cand.tissues.of <- function(TI, id, entrez){
  if(is.null(TI) || is.na(entrez)) return(I(character(0)));
  r <- TI[TI$locus_id == id & TI$entrez %in% entrez, ];
  r <- r[order(-r$eqtl_primary, -r$eqtl_score), ];
  I(unique(as.character(r$tissue)));
}
