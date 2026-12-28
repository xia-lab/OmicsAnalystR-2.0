##################################################
## Lists only (the Integration Explorer's lists mode: ListLayered*Json, AjaxCallServlet; the 3D Knowledge Explorer): one list's gene sets and its
## partners in the databases, and the tests across several lists (the links between them, their KEGG pathways side by
## side). Lists only, no data: the IDs matched at upload (Entrez genes, KEGG compounds, miRBase accessions). Each
## function writes <file.nm>.json for the page (and <file.nm>.csv to download); 1 = written, 0 = nothing to show.
###################################################

.lt.json <- function(x, file.nm){
  writeLines(jsonlite::toJSON(x, auto_unbox = TRUE, digits = I(4), na = "null", null = "null"), paste0(file.nm, ".json"));
  1;
}

# Readable names for list IDs: gene symbols (Entrez) and KEGG compound names; the ID where none is known
.lt.labels <- function(ids, kind, org = "hsa"){
  ids <- as.character(ids);
  if(!length(ids)) return(character(0));
  lab <- if(kind == "met"){
    km <- tryCatch(unlist(unname(lapply(qs::qread(.oa.lib.file(paste0(org, "/keggm_name.qs")))$mset.list,
                                        function(s) stats::setNames(names(s), s)))), error = function(e) NULL);
    l <- if(is.null(km)) rep(NA_character_, length(ids)) else unname(km[ids]);
    if(anyNA(l)){ db <- readRDS(.oa.lib.file("compound_db.rds")); l[is.na(l)] <- as.character(db$name)[match(ids[is.na(l)], as.character(db$kegg_id))]; }
    l;
  } else if(kind == "gene"){
    s <- omicsnet.entrez2symbol(ids); unname(s[ids]);
  } else ids;
  ifelse(is.na(lab) | !nzchar(lab), ids, lab);
}

# Database pairs of one kind for the organism (g: Entrez gene, or symbol for drugs; gl: its symbol; x: the partner;
# xl: its name), kept for the session: miRNAs and their validated targets (miRTarBase), TFs and targets (CollecTRI for
# human, Mueller-Dott et al. 2023: 1,207 TFs, 64,495 signed links, from OmniPath; TRRUST for the other organisms),
# enzymes and their compounds (KEGG), protein interactors (STRING, score >= 900 with experimental evidence, both
# directions), drugs and their targets (DrugBank, human), signaling proteins and the genes they reach through the TFs
# they act on (.kg.sig.pairs). NULL where the organism has no table. db: the database of a kind with a choice (.lt.dbs;
# NULL, NA or unknown: the default).
.lt.tf.db <- function(org) if(org == "hsa") "CollecTRI" else "TRRUST";
# The databases the stacked knowledge map's planes can use (its Databases menus): the source in kg_<org>.sqlite (miRNAs:
# mir2gene's databases; microbes: kg_microbe's, .kg.mic.pairs) and the name the map
# shows; the default first (TFs: .lt.tf.db).
.lt.dbs <- list(
  ppi = c(string = "STRING (score ≥ 900, experimental evidence)", intact = "IntAct", irefinx = "iRefIndex", huri = "HuRI",
          rolland = "Rolland et al. 2014 (HI-II-14)", innate = "InnateDB"),
  tf = c(collectri = "CollecTRI", trrust = "TRRUST", encode = "ENCODE", jaspar = "JASPAR", chea = "ChEA"),
  mir = c(mirtarbase = "miRTarBase (validated targets)", tarbase = "TarBase", mirecords = "miRecords"),
  met = c(kegg = "KEGG (enzymes and their compounds)", recon3 = "Recon3D (compounds with a KEGG ID)"),
  mic = c(agora = "AGORA (gut microbes' metabolic models, potential ≥ 0.8)", embl = "EMBL GEMs (CarveMe models of 5,587 genomes, potential ≥ 0.8)"));
.lt.db <- function(kind, org, db = NULL){
  ch <- names(.lt.dbs[[kind]]);
  if(is.null(ch)) return("");
  if(length(db) == 1 && !is.na(db) && db %in% ch) db else if(kind == "tf") tolower(.lt.tf.db(org)) else ch[1];
}
# The databases each kind has for the organism (its table, or its miRNA column, holds rows): list(kind = c(id = name))
.lt.db.avail <- function(org){
  s <- .kgdb.sources(org); s <- if(is.null(s)) character(0) else s$source[s$n_edges > 0];
  ok <- lapply(stats::setNames(c("ppi", "tf", "mir", "met"), c("ppi", "tf", "mir", "met")), function(k)
    vapply(names(.lt.dbs[[k]]), function(d) (k == "tf" && org == "hsa" && d == "collectri") || d %in% s, TRUE));
  lapply(stats::setNames(names(ok), names(ok)), function(k) as.list(.lt.dbs[[k]][ok[[k]]]));
}
# A link table a session builds from SQLite (.lt.pairs, .kg.tf.signs, .kg.sig.edges: ~12 s on a session's first map, each
# session being its own R process) kept on disk for the sessions after it (qs, in the R user's cache folder), read back
# unless a link database changed since; build() makes it
.lt.keep <- function(key, build){
  if(!exists("sqlite.path") || is.null(sqlite.path) || !nzchar(sqlite.path)) .init.sqlite.path();
  st <- file.info(c(Sys.glob(file.path(sqlite.path, "kg_*.sqlite")), file.path(sqlite.path, c("hsa_genes.sqlite", "mmu_genes.sqlite"))));
  dir <- tools::R_user_dir("OmicsAnalystR", "cache");
  f <- file.path(dir, sprintf("lt_%s_%.0f.qs", gsub("[^A-Za-z0-9]+", "_", key), sum(as.numeric(st$mtime), st$size, na.rm = TRUE)));
  d <- if(file.exists(f)) tryCatch(qs::qread(f), error = function(e) NULL);
  if(!is.null(d)) return(if(identical(d, "none")) NULL else d);
  d <- build();
  tryCatch({   # a new file under a temporary name, then renamed: a session reading meanwhile never sees half of it
    dir.create(dir, recursive = TRUE, showWarnings = FALSE);
    unlink(Sys.glob(file.path(dir, sprintf("lt_%s_*.qs", gsub("[^A-Za-z0-9]+", "_", key)))));   # the same table from older databases
    tmp <- tempfile(tmpdir = dir); qs::qsave(if(is.null(d)) "none" else d, tmp); file.rename(tmp, f);
  }, error = function(e) print(sprintf("Link table not kept on disk: %s", conditionMessage(e))));
  d
}
.lt.pairs <- function(kind, org = "hsa", db = NULL){
  db <- .lt.db(kind, org, db);
  key <- paste(kind, org, db);
  if(!exists(".lt.cache")) .lt.cache <<- list();
  if(!is.null(.lt.cache[[key]])) return(.lt.cache[[key]]);
  e <- function(src, where = NULL, key = "row") if(src %in% .kgdb.sources(org)$source) .kgdb.edges(org, src, where = where, key = key);   # NULL: no such table
  d <- .lt.keep(key, function(){ d <- switch(kind,
    mir = { r <- e("mir2gene", sprintf("(e.flag & %d) > 0", c(mirtarbase = 1, tarbase = 2, mirecords = 4)[[db]]));
            if(!is.null(r)) data.frame(g = r$did, gl = r$dname, x = r$sid, xl = r$sname) },
    tf = { r <- if(org == "hsa" && db == "collectri") e("omnipath", "e.evidence LIKE '%CollecTRI%'") else e(db);
           if(!is.null(r)) data.frame(g = r$did, gl = r$dname, x = r$sid, xl = r$sname) },
    met = { r <- e(db, "b.id GLOB 'C[0-9][0-9][0-9][0-9][0-9]'"); if(!is.null(r)) data.frame(g = r$sid, gl = r$sname, x = r$did, xl = r$dname) },
    ppi = {   # the genes' nodes: UniProt-keyed rows (Rolland, iRefIndex) are on them when mapped, unmapped left out
      r <- e(db, c(if(db == "string") "e.score >= 900 AND e.flag = 1", "a.type = 'gene' AND b.type = 'gene'"), key = "node");
      if(is.null(r)) NULL else rbind(data.frame(g = r$sid, gl = r$sname, x = r$did, xl = r$dname),
                                     data.frame(g = r$did, gl = r$dname, x = r$sid, xl = r$sname));
    },
    drug = { r <- if(org == "hsa") e("drug"); if(!is.null(r)) data.frame(g = r$did, gl = r$dname, x = r$sid, xl = r$sname) },
    sig = .kg.sig.pairs(org));
  if(!is.null(d)){
    d[] <- lapply(d, as.character);
    d <- d[!is.na(d$g) & nzchar(d$g) & !is.na(d$x) & nzchar(d$x) & d$g != d$x, , drop = FALSE];
    d <- d[!duplicated(d[, c("g", "x")]), , drop = FALSE];
  }
  d });
  .lt.cache[[key]] <<- d;
  d;
}

# Each partner b of a list L (pairs d: a, al, b, bl, one row per pair): k members of L linked to b, of the K members of
# the database's universe (N of them, n in L) linked to b; hypergeometric p, BH over the partners L reaches, ordered by
# p. Counting k alone would put the partners with the most links first (a hub miRNA targets half the genome).
.lt.partner.test <- function(d, L){
  U <- unique(d$a); L <- intersect(unique(L), U); n <- length(L); N <- length(U);
  if(!n) return(NULL);
  K <- table(d$b);
  h <- d[d$a %in% L, , drop = FALSE];
  mem <- split(h$a, h$b); k <- lengths(mem); Kb <- as.numeric(K[names(mem)]);
  p <- stats::phyper(k - 1, Kb, N - Kb, n, lower.tail = FALSE);
  o <- order(p, -k);
  list(n = n, N = N, id = names(mem)[o], name = h$bl[match(names(mem), h$b)][o], k = unname(k[o]), K = Kb[o],
       expected = (n * Kb / N)[o], p = p[o], fdr = stats::p.adjust(p, "BH")[o],
       members = lapply(mem[o], function(m) unique(h$al[h$a %in% m])), mids = lapply(mem[o], function(m) unique(as.character(m))));
}

# The partners of one list: a gene/protein list's miRNAs, TFs, metabolites, interactors or drugs (ptype); a miRNA
# list's target genes; a metabolite list's enzymes; the metabolites a microbe list's models make (AGORA, .kg.mic.pairs). The 1,000 best to the page (its network draws the 15 best), all to
# the CSV.
ListPartnersJson <- function(file.nm, list.type, ptype, ids, org = "hsa", top = 1000){
  ids <- unique(as.character(ids));
  kind <- switch(list.type, mir = "mir", met = "met", mic = "mic", ptype);
  if(kind == "mic"){   # taxon names (Faecalibacterium_prausnitzii) at the list's rank, as the table names them
    if(!exists(".fa.taxon.keys")) source("../../rscripts/OmicsAnalystR/R/util_factor_atlas.R");
    ids <- unique(trimws(gsub("_", " ", ids))); rk <- attr(.fa.taxon.keys(ids), "rank");
    d <- .kg.mic.pairs(if(rk %in% .fa.taxon.levels) rk else "species"); ids <- .kg.canon(ids);
  } else d <- .lt.pairs(kind, org);
  if(is.null(d) || !nrow(d) || !length(ids)) return(0);
  if(list.type == "gene"){
    if(kind == "drug"){ s <- omicsnet.entrez2symbol(ids); ids <- unique(unname(s[ids][!is.na(s[ids])])); }
    d <- data.frame(a = d$g, al = d$gl, b = d$x, bl = d$xl, stringsAsFactors = FALSE);
  }else{
    if(list.type == "mir") ids <- unique(c(ids, d$x[tolower(d$xl) %in% tolower(ids)]));   # names (hsa-miR-21-5p, whatever their case: an upload can lower it) or accessions
    d <- data.frame(a = d$x, al = d$xl, b = d$g, bl = d$gl, stringsAsFactors = FALSE);
  }
  r <- .lt.partner.test(d, ids);
  if(is.null(r) || !length(r$id)) return(0);
  db <- switch(kind, mir = "miRTarBase (validated targets)", tf = .lt.tf.db(org), met = "KEGG (enzymes and their compounds)",
               ppi = "STRING (score ≥ 900, experimental evidence)", drug = "DrugBank", mic = .lt.dbs$mic[["agora"]]);
  utils::write.csv(data.frame(Partner = r$name, ID = r$id, Your_list = r$k, In_database = r$K, Expected = signif(r$expected, 3),
                              P.Value = signif(r$p, 3), FDR = signif(r$fdr, 3),
                              Members = vapply(r$members, paste, "", collapse = "; "), check.names = FALSE),
                   paste0(file.nm, ".csv"), row.names = FALSE);
  i <- seq_len(min(top, length(r$id)));
  .lt.json(list(list = list.type, kind = kind, db = db, n = r$n, N = r$N, reached = length(r$id),
                rows = lapply(i, function(j) list(id = r$id[j], name = r$name[j], k = r$k[j], K = r$K[j],
                                                  expected = r$expected[j], p = r$p[j], fdr = r$fdr[j], members = I(r$members[[j]]), ids = I(r$mids[[j]])))),
           file.nm);
}

# Sets whose hits are mostly (>= 80%) another, better set's hits fold into it: Measles, Malaria and Toxoplasmosis
# hit by the same few interleukin genes are one finding. H: the hits of each set, best first; size: each set's members,
# one over 500 folding nothing in (the knowledge map leaves it off, knowledge3d.js: "Metabolic pathways", or the
# microbial GEM's Peptide metabolism holding every microbe, would take the list's other sets with it). Returns each set's lead.
.lt.group <- function(H, size = NULL){
  lead <- seq_along(H);
  for(j in seq_along(H)){
    if(length(H[[j]]) < 2) next;
    for(i in seq_len(j - 1)){
      if(lead[i] == i && !isTRUE(size[i] > 500) && mean(H[[j]] %in% H[[i]]) >= 0.8){ lead[j] <- i; break; }
    }
  }
  lead;
}

# The gene sets of one list (over-representation, PerformScatterOrNetEnrichment, which writes <file.nm>.csv; the sets
# it keeps, up to 120), best first, each with its hits (labels), a link to the set, the set it is folded into (lead,
# 0-based; its own index when none) and, for a lead, the sets folded into it.
ListSetsJson <- function(file.nm, lib, ids, list.type = "gene", org = "hsa"){
  ids <- unique(as.character(ids));
  if(list.type == "mic") return(.lt.mic.sets(file.nm, lib, ids));
  res <- PerformScatterOrNetEnrichment(file.nm, lib, paste(ids, collapse = "; "), "listenrich");
  if(!identical(as.numeric(res), 1)) return(0);
  et <- readSet(infoSet, "infoSet")$imgSet$enrTables$listenrich;
  tb <- et$table; H <- lapply(et$hits.query, function(h) unique(as.character(h)));
  if(is.null(tb) || !nrow(tb)) return(0);
  num <- function(x) suppressWarnings(as.numeric(as.character(x)));
  lead <- .lt.group(H, as.numeric(vapply(strsplit(as.character(tb$Hits), "/"), `[`, "", 2)));
  lb <- tryCatch(.loadEnrichLib(lib, data.org), error = function(e) NULL);
  link <- function(nm){
    if(is.null(lb) || !nzchar(lb$current.setlink[1])) return("");
    id <- unname(lb$current.setids[nm]);
    if(is.na(id)) "" else paste0(lb$current.setlink[1], id);
  }
  kind <- if(list.type == "met") "met" else "gene";
  labs <- stats::setNames(.lt.labels(unique(unlist(H)), kind, org), unique(unlist(H)));
  hs <- strsplit(as.character(tb$Hits), "/");
  rows <- lapply(seq_len(nrow(tb)), function(i) list(
    name = as.character(tb$Pathway[i]), link = link(as.character(tb$Pathway[i])),
    k = as.numeric(hs[[i]][1]), size = as.numeric(hs[[i]][2]), expected = num(tb$Expected[i]), p = num(tb$P.Value[i]),
    fdr = num(tb$FDR[i]), members = I(unname(labs[H[[i]]])), lead = lead[i] - 1L,
    also = I(as.character(tb$Pathway[lead == i & seq_along(lead) != i]))));
  .lt.json(list(lib = lib, n = length(ids), rows = rows), file.nm);
}

# A microbe list's sets on the list page (as on the stacked knowledge map, .kg.taxa, .kg.sets): lib a taxon library
# ("" the first), with libs, the libraries the list can be tested on, for the page's menu; the CSV beside it.
.lt.mic.sets <- function(file.nm, lib, ids){
  if(!exists(".fa.taxon.keys")) source("../../rscripts/OmicsAnalystR/R/util_factor_atlas.R");
  ids <- unique(trimws(gsub("_", " ", ids))); sl <- .kg.taxa(ids);
  s <- .kg.sets(sl, .kg.lib(sl, lib), ids, stats::setNames(ids, ids), "mic");
  if(is.null(s)) return(0);
  r <- s$rows;
  utils::write.csv(data.frame(Set = vapply(r, `[[`, "", "name"), Your_list = vapply(r, `[[`, 0, "k"), Set_size = vapply(r, `[[`, 0, "size"),
                              Expected = signif(vapply(r, `[[`, 0, "expected"), 3), P.Value = signif(vapply(r, `[[`, 0, "p"), 3),
                              FDR = signif(vapply(r, `[[`, 0, "fdr"), 3), Members = vapply(r, function(x) paste(unlist(x$members), collapse = "; "), ""),
                              check.names = FALSE), paste0(file.nm, ".csv"), row.names = FALSE);
  .lt.json(c(s, list(libs = I(names(sl$libs)))), file.nm);
}

# Members of list b with a database link to list a (pairs a - b), against B random b lists of the same size and mix of
# link counts (bins of half a log2 step) drawn from the table's b's; p = (1 + random >= observed) / (B + 1). Counting
# members, not links: a few genes with hundreds of compound partners would carry a link count (glycolysis: 4 of its 10
# compounds linked, random 0.6, p 0.002; as links 13 vs 2.8, p 0.05). NULL when either list misses the table.
.lt.links <- function(pairs, a, b, B){
  a <- intersect(a, pairs$a); b <- intersect(b, pairs$b);
  if(!length(a) || !length(b)) return(NULL);
  deg <- table(pairs$b); pool <- names(deg); bin <- stats::setNames(round(2 * log2(as.numeric(deg) + 1)), pool);
  linked <- unique(pairs$b[pairs$a %in% a]);
  need <- table(bin[b]); cand <- lapply(names(need), function(k){ c <- pool[bin == as.numeric(k)]; if(length(c) < need[[k]]) pool else c });
  null <- replicate(B, sum(unlist(lapply(seq_along(need), function(i) sample(cand[[i]], need[[i]]))) %in% linked));
  ab <- pairs[pairs$a %in% a & pairs$b %in% b, , drop = FALSE];
  list(obs = sum(b %in% linked), expected = mean(null), p = (1 + sum(null >= sum(b %in% linked))) / (B + 1),
       links = nrow(ab), nA = length(unique(ab$a)), inA = length(a), inB = length(b));
}

# Across the lists: (1) are they linked in the databases more than random lists? Enzymes and their compounds (KEGG)
# between the genes/proteins and the metabolites; miRNAs and their validated targets (miRTarBase) between the miRNAs
# and the genes/proteins; with the linked pairs and the list of each side. (2) Pathways side by side, on an integrated
# library of genes and compounds (lib: integ = KEGG, reactome_integ, wikipathways_integ): each list against its kind of
# pathway member, all lists pooled against all members (MetaboAnalyst's joint pathway analysis, Chong 2018); BH over the
# pathways the lists hit, among those every list's kind can hit; up to 200 with 2+ hits, best joint p first.
# (3) how many genes the gene and protein lists share.
ListAcrossJson <- function(file.nm, mrna, prot, mets, mirs, org = "hsa", lib.nm = "integ", B = 1000){
  set.seed(1);
  mrna <- unique(as.character(mrna)); prot <- unique(as.character(prot));
  mets <- unique(as.character(mets)); mirs <- unique(as.character(mirs));
  genes <- unique(c(mrna, prot));
  out <- list(links = list(), heat = NULL, overlap = NULL);
  link <- function(kind, bs, lists, db, whatB, lb){
    d <- .lt.pairs(kind, org);
    if(is.null(d)) return(NULL);
    r <- .lt.links(data.frame(a = d$g, b = d$x, stringsAsFactors = FALSE), genes, bs, B);
    if(is.null(r)) return(NULL);
    pr <- d[d$g %in% genes & d$x %in% bs, , drop = FALSE];
    c(list(lists = lists, db = db, what = "genes and proteins", whatB = whatB), r,
      list(pairs = lapply(seq_len(min(nrow(pr), 500)), function(i) list(a = pr$gl[i], la = if(pr$g[i] %in% mrna) "mrna" else "protein",
                                                                          b = pr$xl[i], lb = lb))));
  }
  if(length(genes) && length(mets)){
    r <- link("met", mets, "Genes and proteins – metabolites", "Enzymes and their compounds (KEGG)", "metabolites", "met");
    if(!is.null(r)) out$links[[length(out$links) + 1]] <- r;
  }
  if(length(genes) && length(mirs)){
    d <- .lt.pairs("mir", org);
    mm <- if(is.null(d)) mirs else unique(c(mirs, d$x[tolower(d$xl) %in% tolower(mirs)]));   # a list of names (hsa-miR-21-5p, any case) or accessions
    r <- link("mir", mm, "miRNAs – genes and proteins", "Validated targets (miRTarBase)", "miRNAs", "mir");
    if(!is.null(r)) out$links[[length(out$links) + 1]] <- r;
  }
  if(length(mrna) && length(prot)) out$overlap <- list(mrna = length(mrna), protein = length(prot), both = length(intersect(mrna, prot)));

  lib <- readRDS(.oa.lib.file(paste0(org, "/", lib.nm, ".rds")));
  lib <- lib[lengths(lib) > 0];
  U <- unique(unlist(lib)); isC <- grepl("^C[0-9]{5}$", U); Ug <- U[!isC]; Um <- U[isC];
  cols <- list(list(key = "mrna", label = "Genes", ids = intersect(mrna, Ug), uni = Ug, kind = "gene"),
               list(key = "protein", label = "Proteins", ids = intersect(prot, Ug), uni = Ug, kind = "gene"),
               list(key = "met", label = "Metabolites", ids = intersect(mets, Um), uni = Um, kind = "met"));
  cols <- Filter(function(c) length(c$ids) > 0, cols);
  if(length(cols) >= 2){
    ora <- function(k, n, N, q) stats::phyper(k - 1, n, N - n, q, lower.tail = FALSE);
    per <- lapply(cols, function(c){
      sz <- vapply(lib, function(s) sum(s %in% c$uni), 0); k <- vapply(lib, function(s) sum(s %in% c$ids), 0);
      list(k = k, sz = sz, p = ora(k, sz, length(c$uni), length(c$ids)));
    });
    all <- unique(unlist(lapply(cols, `[[`, "ids"))); uall <- unique(unlist(lapply(cols, `[[`, "uni")));
    kj <- vapply(lib, function(s) sum(s %in% all), 0); szj <- vapply(lib, function(s) sum(s %in% uall), 0);
    pj <- ora(kj, szj, length(uall), length(all));
    can <- Reduce(`&`, lapply(per, function(x) x$sz > 0));   # a signalling map has no compounds
    hit <- which(can & kj >= 1);
    if(length(hit)){
      fdr <- function(p){ f <- rep(NA_real_, length(p)); f[hit] <- stats::p.adjust(p[hit], "BH"); f };
      fj <- fdr(pj); fc <- lapply(per, function(x) fdr(x$p));
      nl <- Reduce(`+`, lapply(per, function(x) as.integer(x$k > 0)));
      o <- hit[order(pj[hit], -kj[hit])];
      o <- utils::head(o[kj[o] >= 2], 200);
      labs <- lapply(cols, function(c) stats::setNames(.lt.labels(c$ids, c$kind, org), c$ids));
      out$heat <- list(lib = lib.nm, nTested = length(hit),   # nTested: the pathways the FDRs are over (testable on every list, a joint hit), not every pathway of one list
        cols = lapply(cols, function(c) list(key = c$key, label = c$label, n = length(c$ids))),
        rows = lapply(unname(o), function(i) list(name = names(lib)[i], lists = nl[i],
          cells = lapply(seq_along(cols), function(j){
            m <- intersect(lib[[i]], cols[[j]]$ids);
            list(k = per[[j]]$k[i], size = per[[j]]$sz[i], fdr = fc[[j]][i], members = I(unname(labs[[j]][m])));
          }),
          joint = list(k = kj[i], size = szj[i], fdr = fj[i]))));
    }
  }
  if(!length(out$links) && is.null(out$heat) && is.null(out$overlap)) return(0);
  .lt.json(out, file.nm);
}

# The Integration Explorer's Feature lists mode (overview3d.js drawLists): a plane per uploaded list, its items with their
# names (genes and proteins also their cell compartments, .kg.compartments), and the database links among them: protein
# interactions (STRING, as .lt.pairs) and TFs to their targets (CollecTRI; TRRUST elsewhere) within and between the gene and
# protein lists, the same gene in both, enzymes to their compounds (KEGG) in the metabolite lists, validated targets
# (miRTarBase) to the miRNA lists. keys: each list's kind (mrna, protein, met, mir, mic) in the planes' order; labels: its
# name; ids: its IDs matched at upload, tab-separated. Writes <file.nm>.json: lists [{key, name, ids, labels, comps}], links
# [{la, a, lb, b, db}] (la, lb: 0-based list indexes; a pair several databases know once, their names joined); 1 = written
ListLayeredJson <- function(file.nm, keys, labels, ids, org = "hsa"){
  ids <- lapply(strsplit(as.character(ids), "\t", fixed = TRUE), function(v) unique(v[!is.na(v) & nzchar(v)]));
  if(!length(keys) || !any(lengths(ids) > 0)) return(0);
  kind <- ifelse(keys %in% c("mrna", "protein"), "gene", keys);
  lists <- lapply(seq_along(keys), function(i){
    lab <- .lt.labels(ids[[i]], kind[i], org);
    l <- list(key = keys[i], name = labels[i], ids = I(ids[[i]]), labels = I(lab));
    if(kind[i] == "gene") l$comps <- unname(lapply(.kg.compartments(ids[[i]], lab, org)$all, I));
    l;
  });
  E <- list();
  add <- function(la, lb, a, b, db) if(length(a)) E[[length(E) + 1]] <<- data.frame(la = la - 1, a = a, lb = lb - 1, b = b, db = db, stringsAsFactors = FALSE);
  gi <- which(kind == "gene");
  ppi <- .lt.pairs("ppi", org); tf <- .lt.pairs("tf", org);
  for(i in gi) for(j in gi){
    if(!is.null(ppi) && j >= i){   # the table holds both directions: within a list each pair once
      h <- ppi[ppi$g %in% ids[[i]] & ppi$x %in% ids[[j]], , drop = FALSE];
      if(i == j) h <- h[h$g < h$x, , drop = FALSE];
      add(i, j, h$g, h$x, "STRING");
    }
    if(j > i){ s <- intersect(ids[[i]], ids[[j]]); add(i, j, s, s, "same ID") }
    if(!is.null(tf)){ h <- tf[tf$x %in% ids[[i]] & tf$g %in% ids[[j]], , drop = FALSE]; add(i, j, h$x, h$g, .lt.tf.db(org)) }   # list i's TFs to their targets in list j
  }
  mir <- .lt.pairs("mir", org); met <- .lt.pairs("met", org);
  for(i in which(kind == "mir")) if(!is.null(mir)) for(j in gi){   # a miRNA list holds accessions or names (any case): each link on the list's own ID
    lid <- tolower(ids[[i]]);
    h <- mir[(mir$x %in% ids[[i]] | tolower(mir$xl) %in% lid) & mir$g %in% ids[[j]], , drop = FALSE];
    add(i, j, ifelse(h$x %in% ids[[i]], h$x, ids[[i]][match(tolower(h$xl), lid)]), h$g, "miRTarBase");
  }
  for(i in which(kind == "met")) if(!is.null(met)) for(j in gi){
    h <- met[met$x %in% ids[[i]] & met$g %in% ids[[j]], , drop = FALSE];
    add(j, i, h$g, h$x, "KEGG");
  }
  L <- if(length(E)) do.call(rbind, E) else data.frame(la = integer(0), a = character(0), lb = integer(0), b = character(0), db = character(0));
  if(nrow(L)){
    k <- ifelse(paste(L$la, L$a) < paste(L$lb, L$b), paste(L$la, L$a, L$lb, L$b), paste(L$lb, L$b, L$la, L$a));
    db <- tapply(L$db, k, function(v) paste(unique(v), collapse = ", "));
    L <- L[!duplicated(k), , drop = FALSE]; L$db <- as.character(db[k[!duplicated(k)]]);
  }
  .lt.json(list(org = org, lists = lists, links = L), file.nm);
}

# The Feature lists mode's feature sets plane: each list's sets (ListSetsJson): genes and proteins on the library lib,
# metabolites on met.lib ("": lib's compound sets, kegg -> keggm as the list page had it; GO has none; or a metabolite set
# library, msea_*), microbes on the taxon library mic.lib ("": their first), miRNAs none. keys, ids: as ListLayeredJson.
# Writes <file.nm>.json: lib, lists [{key, lib, rows, message; a microbe list's libs too}] in the lists' order; 1 = written
ListLayeredSetsJson <- function(file.nm, keys, ids, lib = "kegg", org = "hsa", met.lib = "", mic.lib = ""){
  ids <- lapply(strsplit(as.character(ids), "\t", fixed = TRUE), function(v) unique(v[!is.na(v) & nzchar(v)]));
  out <- lapply(seq_along(keys), function(i){
    type <- if(keys[i] %in% c("mrna", "protein")) "gene" else keys[i];
    ml <- if(nzchar(met.lib)) met.lib else lib;
    l <- if(type == "mic") mic.lib else if(type == "met" && !startsWith(ml, "msea_") && !grepl("m$", ml)) paste0(ml, "m") else if(type == "met") ml else lib;
    msg <- if(type == "mir") "miRNAs are not tested for functions: their target genes are in the Linked molecules view." else if(type == "met" && startsWith(ml, "go_")) "GO has no metabolites."
           else if(!length(ids[[i]])) "No ID of this list was matched.";
    if(!is.null(msg)) return(list(key = keys[i], lib = l, rows = list(), message = msg));
    fn <- paste0(file.nm, "_", i);
    if(!identical(as.numeric(tryCatch(ListSetsJson(fn, l, ids[[i]], type, org), error = function(e) 0)), 1))
      return(list(key = keys[i], lib = l, rows = list(), message = "No set of the library holds two of its items."));
    c(list(key = keys[i]), jsonlite::fromJSON(paste0(fn, ".json"), simplifyVector = FALSE));
  });
  .lt.json(list(lib = lib, lists = out), file.nm);
}

# The Feature lists mode's Partners view: the partners the databases link to more of a list's items than chance
# (ListPartnersJson): the gene and protein lists together, as the list page tests them, against each kind (TFs, miRNAs,
# metabolites, protein interactors, drugs); a miRNA list's target genes, a metabolite list's enzymes, the metabolites a microbe
# list makes. keys, ids: as ListLayeredJson. Writes <file.nm>.json: partners [{list, kind, db, n, N, rows}] (the best top of
# each); 1 = written
ListLayeredPartnersJson <- function(file.nm, keys, ids, org = "hsa", top = 200){
  ids <- stats::setNames(lapply(strsplit(as.character(ids), "\t", fixed = TRUE), function(v) unique(v[!is.na(v) & nzchar(v)])), keys);
  gene <- unique(unlist(ids[keys %in% c("mrna", "protein")]));
  jobs <- c(if(length(gene)) lapply(c("tf", "mir", "met", "ppi", "drug"), function(p) list(type = "gene", ptype = p, ids = gene)),
            lapply(intersect(keys, c("mir", "met", "mic")), function(k) list(type = k, ptype = k, ids = ids[[k]])));
  out <- lapply(seq_along(jobs), function(i){
    j <- jobs[[i]]; fn <- paste0(file.nm, "_", i);
    ok <- length(j$ids) && identical(as.numeric(tryCatch(ListPartnersJson(fn, j$type, j$ptype, j$ids, org, top), error = function(e) 0)), 1);
    if(ok) jsonlite::fromJSON(paste0(fn, ".json"), simplifyVector = FALSE) else list(list = j$type, kind = j$ptype, rows = list());
  });
  .lt.json(list(partners = out), file.nm);
}

# The stacked knowledge map of a gene list (Secure/vis/Knowledge3DView.xhtml, knowledge3d.js): its feature sets (lib,
# as ListSetsJson), the partners the databases link to more of its genes than expected (drugs, TFs, miRNAs, metabolites;
# .lt.partner.test), its protein interactors outside the list and the protein links among its genes (STRING, as
# .lt.pairs), the signaling proteins acting on the TFs of its genes (sig, .kg.sig.pairs), the tissues whose HPA-elevated
# genes it holds more of than expected, and the tissue and cell-type networks its protein links are in (.kg.tnet). The
# best `top` of each, FDR included; the viewer draws those that pass. Members are gene symbols throughout, as the sets' are.
# db: the database of each plane with a choice (c(ppi = "intact", tf = "encode"); .lt.dbs), the defaults for the rest.
# The signaling plane keeps the default TF database (SIGNOR's TFs are matched to its signs).
ListKnowledgeJson <- function(file.nm, ids, org = "hsa", lib = "kegg", top = 30, title = "", fc = NULL, db = NULL, kind = "gene"){
  ids <- unique(as.character(ids));
  if(!length(ids)) return(0);
  db <- lapply(stats::setNames(names(.lt.dbs), names(.lt.dbs)), function(k) .lt.db(k, org, if(k %in% names(db)) db[[k]] else NULL));
  if(kind %in% c("met", "mir", "mic")) return(.kg.other(file.nm, ids, kind, org, lib, title, fc, db[kind]));   # its own plane's
  db <- db[names(db) != "mic"];
  .kg.last <<- list(ids = ids, org = org);   # the pathway layer's genes (KnowledgePathwayJson)
  lab <- stats::setNames(.lt.labels(ids, "gene", org), ids);
  # fc: a value per ID (a log fold change pasted beside the list; NA none): each TF's and miRNA's predicted activity
  fc <- if(length(fc) == length(ids)) stats::setNames(suppressWarnings(as.numeric(fc)), ids) else NULL;
  if(!is.null(fc) && !any(is.finite(fc) & fc != 0)) fc <- NULL;
  rows <- function(r, keep = seq_along(r$id)){
    i <- utils::head(keep, top);
    lapply(i, function(j) list(id = r$id[j], name = r$name[j], k = r$k[j], K = r$K[j], expected = r$expected[j],
                               p = r$p[j], fdr = r$fdr[j], members = I(r$members[[j]])));
  }
  part <- function(kind){
    d <- .lt.pairs(kind, org, db[[kind]]);
    if(is.null(d) || !nrow(d)) return(NULL);
    q <- if(kind == "drug") unique(stats::na.omit(unname(omicsnet.entrez2symbol(ids)[ids]))) else ids;   # DrugBank: symbols
    # members named as the sets name them (a database's own symbol can be an older one)
    al <- if(kind == "drug") d$gl else ifelse(d$g %in% ids, lab[d$g], d$gl);
    r <- .lt.partner.test(data.frame(a = d$g, al = al, b = d$x, bl = d$xl, stringsAsFactors = FALSE), q);
    if(is.null(r) || !length(r$id)) return(NULL);
    if(kind == "met"){   # cofactors and generic classes (water, ATP, "Protein": every kinase) say nothing of the list
      keep <- which(!r$id %in% .kg.currency());
      r$fdr[keep] <- stats::p.adjust(r$p[keep], "BH");
      return(list(n = r$n, rows = rows(r, keep)));
    }
    if(!is.null(fc) && kind %in% c("tf", "mir", "sig")) return(list(n = r$n, rows = .kg.activity(rows(r), kind, fc, lab, ids, org, db)));
    if(kind == "ppi"){   # interactors outside the list (BH again over those), and the links among the list's genes
      out <- which(!r$id %in% ids);
      r$fdr[out] <- stats::p.adjust(r$p[out], "BH");
      e <- d[d$g %in% ids & d$x %in% ids & d$g < d$x, , drop = FALSE];
      return(list(n = r$n, rows = rows(r, out), links = lapply(seq_len(nrow(e)), function(j) unname(lab[c(e$g[j], e$x[j])]))));
    }
    list(n = r$n, rows = rows(r));
  }
  tissue <- function(){
    if(!"tissue_hpa" %in% .kgdb.sources(org)$source) return(NULL);
    h <- .kgdb.edges(org, "tissue_hpa"); h <- unique(data.frame(Gene = h$sid, Tissue = h$did));
    # "All" (expressed in all tissues) keeps those genes in the universe; it is not a tissue, so BH again without it
    r <- .lt.partner.test(data.frame(a = h$Gene, al = ifelse(h$Gene %in% ids, lab[h$Gene], h$Gene), b = h$Tissue,
                                     bl = gsub(".", " ", h$Tissue, fixed = TRUE), stringsAsFactors = FALSE), ids);
    if(is.null(r)) return(NULL);
    keep <- which(r$id != "All");
    r$fdr[keep] <- stats::p.adjust(r$p[keep], "BH");
    rs <- rows(r, keep);
    # tissues full of dividing cells: the share of the tissue's genes in GO's mitotic cell cycle (a list of
    # proliferation genes "passes" there whatever tissue it came from; the viewer says so)
    cyc <- unname(lab[intersect(ids, .kg.cycle(org))]);
    rs <- lapply(rs, function(x){ if(grepl("^(Testis|Bone.Marrow|Lymphoid.Tissue|Placenta)$", x$id)) x$prolif <- round(mean(unlist(x$members) %in% cyc), 2); x });
    list(db = "Human Protein Atlas (tissue-elevated genes)", n = r$n, N = r$N, rows = rs);
  }
  # the cell types whose enriched genes (Human Protein Atlas single cell type groups, Karlsson et al. 2021, as the factor
  # page's "Cell types": cell type or group enriched, proliferation genes a group of their own) hold more of the list than
  # expected; the universe: the genes the atlas classifies, with the sets' own
  cells <- function(){
    f <- .oa.lib.file(paste0(org, "/cell_type_groups.rds"));
    if(!file.exists(f)) return(NULL);
    sets <- readRDS(f)$sets;
    d <- utils::stack(lapply(sets, as.character)); names(d) <- c("a", "b");
    U <- if("tissue_hpa" %in% .kgdb.sources(org)$source) unique(.kgdb.edges(org, "tissue_hpa")$sid) else character(0);
    d$b <- as.character(d$b);
    pad <- setdiff(as.character(U), d$a);   # the classified genes in no set: in the universe, linked to nothing
    d <- rbind(data.frame(a = d$a, al = ifelse(d$a %in% ids, lab[d$a], d$a), b = d$b, bl = d$b),
               if(length(pad)) data.frame(a = pad, al = pad, b = "(none)", bl = "(none)") else NULL);
    r <- .lt.partner.test(d, ids);
    if(is.null(r)) return(NULL);
    keep <- which(r$id != "(none)");
    r$fdr[keep] <- stats::p.adjust(r$p[keep], "BH");
    list(db = "Human Protein Atlas (single cell type groups)", n = r$n, N = r$N, rows = rows(r, keep));
  }
  # the sets are one plane of several: a failed test leaves the rest of the map, and says why
  setsErr <- NULL;
  sets <- tryCatch(if(identical(as.numeric(ListSetsJson(paste0(file.nm, "_sets"), lib, ids, "gene", org)), 1))
    jsonlite::read_json(paste0(file.nm, "_sets.json")) else NULL, error = function(e){ setsErr <<- conditionMessage(e); NULL });
  pl <- list(drug = part("drug"), tf = part("tf"), mir = part("mir"), met = part("met"), sig = part("sig"));
  if(!is.null(pl$tf)) pl$tf$rows <- .kg.families(pl$tf$rows, "tf", org);
  if(!is.null(pl$mir)) pl$mir$rows <- .kg.families(pl$mir$rows, "mir", org);
  if(!is.null(pl$sig)){ pl$sig$db <- paste0("SIGNOR, through the TFs (", .lt.tf.db(org), ")"); pl$sig$rows <- .kg.sig.via(pl$sig$rows, org, ids); }
  .lt.json(list(org = org, lib = lib, n = length(ids), title = title, setsError = setsErr,
                signed = !is.null(fc), genes = { cp <- .kg.compartments(ids, lab[ids], org);
                  lapply(ids, function(g) list(id = g, label = lab[[g]], comp = cp$primary[[g]], comps = I(cp$all[[g]]),
                                               fc = if(is.null(fc) || !is.finite(fc[[g]])) NULL else fc[[g]])) },
                sets = sets, tissue = tissue(), cells = tryCatch(cells(), error = function(e) NULL), ppi = part("ppi"),
                tnet = tryCatch(.kg.tnet(ids, lab, org, top), error = function(e) NULL),
                planes = pl, regLinks = .kg.reg.links(org, pl, db),
                db = db, dbName = lapply(stats::setNames(names(db), names(db)), function(k) .lt.dbs[[k]][[db[[k]]]]), dbs = .lt.db.avail(org)),
           file.nm);
}

# Cofactors and generic classes (water, ATP, "Protein": every kinase) and the other nucleoside di- and triphosphates (ITP,
# IDP, CTP, CDP, dNTPs: every kinase's, as ATP is): they say nothing of a list
.kg.currency <- function(){
  if(!exists(".nm.currency")) source("../../rscripts/OmicsAnalystR/R/util_network_modules.R");
  c(.nm.currency, "C00081", "C00104", "C00063", "C00112", "C00131", "C00206", "C00286", "C00361", "C00458", "C00705", "C00459", "C00363");
}

# The stacked knowledge map of a metabolite (KEGG compound IDs), miRNA or microbe (taxon names) list: the list on its own
# plane; its feature sets on the library picked of those the factor test has for that kind (.fa.set.libs: KEGG, Reactome,
# Human-GEM, the microbial GEM, SMPDB, ... for metabolites; miRNA function, disease and family for miRNAs; microbes:
# .kg.taxa), over-representation against the library's members (as ListSetsJson); and what the databases link to more
# of the list than expected on a plane above: a metabolite list's enzymes (cofactors left out), a miRNA list's validated
# targets, the metabolites a microbe list's models make (.kg.mic.pairs) (enz / tgt / mmet). The JSON is the gene map's,
# without its gene-only parts (tissues, cell types, interactors), plus kind and libs; a microbe list's also made: each
# metabolite (KEGG) its microbes make, the pathway layer's boxes.
.kg.other <- function(file.nm, ids, kind, org, lib, title, fc, db){
  if(!exists(".fa.set.libs")) source("../../rscripts/OmicsAnalystR/R/util_factor_atlas.R");
  if(kind == "mic") ids <- unique(trimws(gsub("_", " ", ids)));   # as written: Faecalibacterium_prausnitzii
  sl <- if(kind == "mic") .kg.taxa(ids) else .fa.set.libs(ids, org, kind);
  pairs <- if(kind == "mic") .kg.mic.pairs(if(sl$rank %in% .fa.taxon.levels) sl$rank else "species", db$mic) else .lt.pairs(kind, org, db[[kind]]);
  lab <- if(kind == "met") .lt.labels(ids, "met", org) else if(kind == "mic") ids else {   # a miRNA accession by its name
    nm <- if(is.null(pairs)) NA else pairs$xl[match(ids, pairs$x)]; ifelse(is.na(nm), ids, nm) };
  lab <- stats::setNames(lab, ids);
  .kg.last <<- list(ids = ids, org = org);   # the pathway layer's boxes (KnowledgePathwayJson)
  fc <- if(length(fc) == length(ids)) stats::setNames(suppressWarnings(as.numeric(fc)), ids) else NULL;
  if(!is.null(fc) && !any(is.finite(fc) & fc != 0)) fc <- NULL;
  lib <- .kg.lib(sl, lib); sets <- .kg.sets(sl, lib, ids, lab, kind);
  # the genes linked to more of the list than expected
  part <- NULL; made <- NULL;
  if(!is.null(pairs) && nrow(pairs)){
    hit <- tolower(pairs$xl) %in% tolower(ids);   # a miRNA's accession by its name in the list, any case (the table has old names too: hsa-let-7a)
    q <- switch(kind, met = setdiff(ids, .kg.currency()), mic = .kg.canon(ids), unique(c(ids, pairs$x[hit])));   # miRNAs: names or accessions
    own <- switch(kind, met = lab, mic = stats::setNames(lab, q), c(lab, stats::setNames(pairs$xl[hit], pairs$x[hit])));
    al <- ifelse(pairs$x %in% names(own), own[pairs$x], pairs$xl);
    r <- .lt.partner.test(data.frame(a = pairs$x, al = al, b = pairs$g, bl = pairs$gl, stringsAsFactors = FALSE), q);
    if(!is.null(r) && length(r$id)) part <- list(n = r$n, rows = .kg.rows(r, seq_len(min(30, length(r$id)))));
    if(kind == "mic"){ m <- pairs$x %in% q & grepl("^C[0-9]{5}$", pairs$g); made <- lapply(split(al[m], pairs$g[m]), unique); .kg.last$ids <<- names(made) }
  }
  dbs <- if(kind == "mic") list(mic = as.list(.lt.dbs$mic)) else .lt.db.avail(org)[kind];
  .lt.json(list(kind = kind, org = org, lib = lib, libs = I(names(sl$libs)), n = length(ids), title = title, signed = !is.null(fc),
                genes = lapply(ids, function(g) list(id = g, label = lab[[g]], comp = "Not annotated", comps = I("Not annotated"),
                                                     fc = if(is.null(fc) || !is.finite(fc[[g]])) NULL else fc[[g]])),
                sets = sets, planes = stats::setNames(list(part), switch(kind, met = "enz", mir = "tgt", mic = "mmet")), made = made,
                db = db, dbName = stats::setNames(list(.lt.dbs[[kind]][[db[[kind]]]]), kind), dbs = dbs),
           file.nm);
}

# a result's rows for the JSON (the best 120)
.kg.rows <- function(r, i = seq_along(r$id)) lapply(utils::head(i, 120), function(j) list(id = r$id[j], name = r$name[j], k = r$k[j], K = r$K[j],
  size = r$K[j], expected = r$expected[j], p = r$p[j], fdr = r$fdr[j], members = I(r$members[[j]])));
# the library picked if the list has it, else the default, else the first
.kg.lib <- function(sl, lib) if(isTRUE(lib %in% names(sl$libs))) lib else if(isTRUE(sl$default %in% names(sl$libs))) sl$default else names(sl$libs)[1];
# A metabolite, miRNA or microbe list's sets on library lib of sl (.fa.set.libs, .kg.taxa): each set a "partner" of the
# list members it holds (.lt.partner.test), sets mostly holding a better one's members folded into it; lab: the members'
# names by id. NULL when none holds one.
.kg.sets <- function(sl, lib, ids, lab, kind){
  if(!length(lib) || is.na(lib)) return(NULL);
  S <- sl$libs[[lib]]; key <- if(kind == "mic") sl$keys[[lib]] else sl$key; ok <- !is.na(key);
  d <- data.frame(a = unlist(S, use.names = FALSE), b = rep(names(S), lengths(S)), stringsAsFactors = FALSE);
  d$al <- if(kind == "mic") d$a else ifelse(d$a %in% key[ok], unname(lab[ids[ok]][match(d$a, key[ok])]), d$a); d$bl <- d$b;
  r <- .lt.partner.test(d, key[ok]);
  if(kind == "mic" && !is.null(r)) r$members <- lapply(r$members, function(m) unname(lab[ids[key %in% m]]));   # a genus set: the list's species of its genera
  if(is.null(r) || !length(r$id)) return(NULL);
  rs <- .kg.rows(r); lead <- .lt.group(lapply(rs, function(x) unlist(x$members)), vapply(rs, `[[`, 0, "size"));
  list(lib = lib, n = r$n, rows = lapply(seq_along(rs), function(i) c(rs[[i]], list(link = "", lead = lead[i] - 1L,
    also = I(vapply(rs[lead == i & seq_along(lead) != i], `[[`, "", "name"))))));
}

# A microbe list's libraries: the taxon libraries (.fa.taxon.lib: the microbial GEM's maps by the taxa whose models mostly
# carry them, MicrobiomeAnalyst's taxon sets),
# each at the list's rank, else the next coarser level the library has (as .fa.taxon.libs), whole: a list has no measured
# background, so a library's universe is its own taxa. Per library its sets and each list name at that level (keys,
# .fa.taxon.keys's names); one with no set holding 2 of the list left out.
.kg.taxa <- function(ids){
  key <- .fa.taxon.keys(ids); nm <- attr(key, "taxa"); rk <- attr(key, "rank");
  L <- .fa.taxon.lib(); lv.all <- c(.fa.taxon.levels, "mixed");
  libs <- lapply(stats::setNames(names(L$mixed), names(L$mixed)), function(ln) stats::setNames(lapply(lv.all, function(l) L[[l]][[ln]]), lv.all));
  lvs <- if(rk %in% .fa.taxon.levels) rev(.fa.taxon.levels[seq_len(match(rk, .fa.taxon.levels))]) else "mixed";
  out <- list(libs = list(), keys = list(), rank = rk);
  for(ln in names(libs)){
    lv <- Filter(function(l) length(libs[[ln]][[l]]) > 0, lvs)[1];
    if(is.na(lv)) next;
    S <- libs[[ln]][[lv]]; x <- nm[[lv]];
    if(!any(vapply(S, function(s) sum(x %in% s) >= 2, TRUE))) next;
    out$libs[[ln]] <- S; out$keys[[ln]] <- x;
  }
  out;
}
# a taxon name as the taxon sets name it (their synonyms), lower case: the AGORA table's names and the list's meet there
.kg.canon <- function(v){ y <- .fa.taxon.lib()$syn[tolower(v)]; tolower(unname(ifelse(is.na(y), v, y))) }
# Microbes and the metabolites their models can make, as the knowledge network's microbe links (OmicsNet's AGORA or
# EMBL GEMs table, db, at the level: potential >= 0.8, ExcluUni 0, metabolites in a pathway, met4path), cofactors left
# out: x the taxon (.kg.canon), xl its name, g the metabolite's KEGG ID (else the table's), gl its name. NULL without the table.
.kg.mic.pairs <- function(level, db = "agora"){
  ck <- paste("mic", level, db);
  if(!exists(".lt.cache")) .lt.cache <<- list();
  if(!is.null(.lt.cache[[ck]])) return(.lt.cache[[ck]]);
  if(!db %in% .kgdb.sources("microbe")$source) return(NULL);
  r <- .kgdb.edges("microbe", db, where = sprintf("a.type = 'taxon:%s' AND e.score >= 0.8 AND e.flag = 0", gsub("[^a-z]", "", level)));
  d <- unique(data.frame(xl = r$sid, metID = r$did, gl = r$dname));
  mi <- readRDS(.oa.lib.file("microbiome/met4path.rds"));
  d <- d[d$metID %in% mi$metID, , drop = FALSE];
  k <- as.character(mi$KEGG[match(d$metID, mi$metID)]);
  d$g <- ifelse(is.na(k) | !nzchar(k), d$metID, k); d$x <- .kg.canon(d$xl);
  d <- d[!d$g %in% .kg.currency() & !duplicated(d[, c("x", "g")]), c("g", "gl", "x", "xl"), drop = FALSE];
  .lt.cache[[ck]] <<- d;
  d;
}

# The stacked knowledge map of a result's genes ("Explain with knowledge" on a result page): src names them, then
# ListKnowledgeJson maps them. factor:<k>:<pos|neg>: the top n features by loading at that end of factor k of the
# current joint method, in each gene or protein layer (Entrez IDs; each layer's loadings on its own scale); both: the top
# n at each end, valued by their loadings (each layer's scaled to its largest), so the high end reads as up and the
# regulators get an activity toward it.
# cluster:<k>: the top n genes per gene or protein layer higher in cluster k than in the other clustered samples and
# the top n lower (the clustering page's t, .ce.t), valued by their t: up higher in the cluster. A network module's genes come as a list instead (KnowledgeModuleIds, then ListKnowledgeJson).
# pheno:<column>: the genes that follow a clinical variable (.kg.pheno.ids), valued by their r: up higher with it.
KnowledgeSourceJson <- function(file.nm, src, lib = "kegg", n = 100, db = NULL){
  p <- strsplit(src, ":", fixed = TRUE)[[1]];
  org <- if(exists("data.org") && !is.null(data.org) && !is.na(data.org)) data.org else "hsa";
  got <- switch(p[1], factor = .kg.factor.ids(as.integer(p[2]), p[3], n), cluster = .kg.cluster.ids(as.integer(p[2]), n),
                pheno = .kg.pheno.ids(paste(p[-1], collapse = ":"), n), NULL);
  if(is.null(got) || !length(got$ids)) return(0);
  ListKnowledgeJson(file.nm, got$ids, org, lib, title = got$title, fc = got$fc, db = db);
}

.kg.factor.ids <- function(k, end, n){
  if(!file.exists("rdt.set.qs") || is.na(k)) return(NULL);
  rdt <- .get.rdt.set(); opt <- rdt$reductionOpt; res <- if(is.null(opt)) NULL else rdt[[opt]];
  load <- if(is.null(res)) NULL else res$loading.pos.xyz;
  col <- grep("^Loading", colnames(load), value = TRUE)[k];
  if(is.null(load) || is.na(col)) return(NULL);
  g <- load[grepl("^[0-9]+$", as.character(load$ids)), , drop = FALSE];   # Entrez: the gene and protein layers
  v <- as.numeric(g[[col]]);
  ends <- if(identical(end, "both")) c(1, -1) else if(identical(end, "neg")) -1 else 1;
  got <- do.call(rbind, lapply(split(seq_len(nrow(g)), as.character(g$type)), function(i){
    m <- max(abs(v[i]), na.rm = TRUE);
    do.call(rbind, lapply(ends, function(sg){ j <- i[!is.na(v[i]) & sg * v[i] > 0]; j <- j[order(-sg * v[j])][seq_len(min(n, length(j)))];
      data.frame(id = as.character(g$ids[j]), fc = round(v[j] / m, 3)) }));
  }));
  got <- got[!duplicated(got$id), , drop = FALSE];
  nm <- c(mcia = "MCIA", mofa = "MOFA", diablo = "DIABLO", consensus_pca = "Consensus PCA")[opt];
  list(ids = got$id, fc = if(identical(end, "both")) got$fc else NULL,
       title = paste0(if(is.na(nm)) opt else nm, " factor ", k, ", ", switch(end, neg = "low end", both = "both ends", "high end"), ": top ", n,
                      " genes per layer", if(identical(end, "both")) " at each end by loading (up: toward the high end)" else " by loading"));
}

.kg.cluster.ids <- function(k, n){
  if(!exists(".ce.input")) source("../../rscripts/OmicsAnalystR/R/util_cluster_eval.R");
  inp <- tryCatch(.ce.input(), error = function(e) NULL);
  if(is.null(inp) || is.null(inp$cl) || is.na(k) || !any(inp$cl == k)) return(NULL);
  got <- do.call(rbind, lapply(inp$data.list, function(X){
    if(mean(grepl("^[0-9]+$", rownames(X))) <= 0.5) return(NULL);   # Entrez: the gene and protein layers
    t <- .ce.t(X, inp$cl == k); t <- t[t != 0 & grepl("^[0-9]+$", names(t))];
    up <- utils::head(sort(t[t > 0], decreasing = TRUE), n); dn <- utils::head(sort(t[t < 0]), n);
    data.frame(id = names(c(up, dn)), fc = round(c(up, dn), 2));
  }));
  if(is.null(got) || !nrow(got)) return(NULL);
  got <- got[!duplicated(got$id), , drop = FALSE];
  list(ids = got$id, fc = got$fc, title = paste0(if(is.null(inp$rdt$clustType)) "" else paste0(inp$rdt$clustType, " "), "cluster ", k,
       ": top ", n, " genes per layer higher (up) and lower (down) in it than in the other samples, valued by t"));
}

# Phenotype first: the genes that follow a clinical variable, to explain it with knowledge (the Integration Explorer's
# "Explain with knowledge" on a clinical variable). col: a number column of the metadata, or a feature of a clinical or
# phenome layer. In each gene or protein layer (Entrez IDs), on the samples that have the variable: each gene's r with it
# within the groups of the first metadata column and the individual when samples repeat (as the observed links,
# .layered.within), and at each end the top n with p < 0.05 (the t test of r), valued by r.
.kg.pheno.ids <- function(col, n){
  if(!file.exists("rdt.set.qs") || !nzchar(col)) return(NULL);
  rdt <- .get.rdt.set(); ds <- rdt$dataSet; meta <- ds$meta.info;
  if(!exists(".layered.within", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_layered.R");
  y <- NULL;
  if(col %in% colnames(meta)) y <- stats::setNames(suppressWarnings(as.numeric(as.character(meta[[col]]))), rownames(meta))
  else for(nm in names(mdata.all)){ d <- readDataset(nm);
    if(grepl("^clin", as.character(d$type)) && col %in% rownames(d$data.proc)){   # its gaps missing (.layered.clin.vals)
      v <- .layered.clin.vals(nm, colnames(d$data.proc)); y <- stats::setNames(as.numeric(v[col, ]), colnames(v)); break } }
  if(is.null(y) || sum(!is.na(y)) < 6) return(NULL);
  within <- "";
  got <- do.call(rbind, lapply(names(mdata.all), function(nm){
    X <- as.matrix(readDataset(nm)$data.proc);
    if(mean(grepl("^[0-9]+$", rownames(X))) <= 0.5) return(NULL);   # Entrez: the gene and protein layers
    smp <- intersect(colnames(X), names(y)[!is.na(y)]);
    if(length(smp) < 6) return(NULL);
    W <- .layered.within(ds, smp, c(colnames(meta)[1], attr(.person.of(smp, rdt), "column")));
    if(W$df < 3) return(NULL);
    within <<- if(length(W$cols)) paste("within", paste(W$cols, collapse = " and ")) else "over all samples";
    s <- smp[W$idx + 1L]; Q <- do.call(cbind, lapply(W$Q, unclass));
    X <- X[grepl("^[0-9]+$", rownames(X)), s, drop = FALSE];
    X[is.na(X)] <- rowMeans(X, na.rm = TRUE)[row(X)[is.na(X)]];   # a missing value as the gene's mean, as the observed links
    ry <- y[s] - drop(Q %*% crossprod(Q, y[s]));
    RX <- X - (X %*% Q) %*% t(Q);
    r <- suppressWarnings(drop(stats::cor(t(RX), ry))); r[!is.finite(r)] <- 0;
    p <- 2 * stats::pt(-abs(r * sqrt(W$df / pmax(1 - r^2, 1e-12))), W$df);
    ok <- p < 0.05;
    up <- utils::head(r[ok & r > 0][order(-r[ok & r > 0])], n); dn <- utils::head(r[ok & r < 0][order(r[ok & r < 0])], n);
    if(!length(c(up, dn))) return(NULL);
    data.frame(id = names(c(up, dn)), fc = round(c(up, dn), 3));
  }));
  if(is.null(got) || !nrow(got)) return(NULL);
  got <- got[!duplicated(got$id), , drop = FALSE];
  list(ids = got$id, fc = got$fc, title = paste0(col, ": the top ", n, " genes per layer that rise with it and the top ", n,
       " that fall (r, p < 0.05), ", within, "; up: higher with ", col));
}

# A network module's genes and proteins (Entrez; the modules page's last run, .nm.last), for the stacked knowledge map
KnowledgeModuleIds <- function(module){
  x <- if(exists(".nm.last")) .nm.last else NULL;
  m <- if(is.null(x)) NULL else x$grp[[module]];
  if(is.null(m)) return(character(0));
  ty <- x$type[m];
  unique(m[(is.na(ty) | ty %in% c("gene", "protein", "TF")) & grepl("^[0-9]+$", m)]);
}

# A regulator's predicted activity from the direction its targets moved (Kramer et al. 2014, IPA's upstream regulator
# z-score): each target with a known direction of regulation (.kg.tf.signs: activation +1, repression -1, unknown or
# both left out; a miRNA represses its targets) and a value adds +1 when it moved as the regulator acting would move it,
# -1 when against. Bias-corrected as Kramer's: mu = the list's up/down balance x the regulator's activating/repressing
# balance is the mean expected by chance, z = (sum - n mu) / sqrt(n (1 - mu^2)); so an all-up list, where every
# activating link agrees, calls nothing. |z| >= 2 is called activated (z > 0) or inhibited (z < 0), as IPA does.
.kg.activity <- function(rs, kind, fc, lab, ids, org, db = NULL){
  dirs <- NULL;
  if(kind %in% c("tf", "sig")){
    dirs <- if(kind == "tf") .kg.tf.signs(org, db[["tf"]]) else .kg.sig.signs(org, ids);   # sig: its sign through the TFs, in tfid its own id
    if(is.null(dirs)) return(rs);
    dirs <- dirs[as.character(dirs$entrez) %in% ids, , drop = FALSE];
  }
  byLab <- stats::setNames(fc[ids], lab[ids]);
  s <- sign(byLab); s <- s[is.finite(s) & s != 0];
  uD <- if(length(s)) mean(s) else 0;   # the list's up/down balance
  lapply(rs, function(x){
    m <- unlist(x$members);
    edge <- if(kind == "mir") stats::setNames(rep(-1, length(m)), m) else {
      e <- dirs[dirs$tfid == x$id, , drop = FALSE]; stats::setNames(e$s, lab[as.character(e$entrez)]) };
    v <- edge[m] * sign(byLab[m]);
    ok <- is.finite(v) & v != 0; n <- sum(ok);
    if(!n){ x$act <- NULL; return(x); }
    mu <- uD * mean(edge[m][ok]);
    z <- if(1 - mu^2 > 1e-9) (sum(v[ok]) - n * mu) / sqrt(n * (1 - mu^2)) else 0;   # mu = +-1: every target was bound to agree (or not)
    x$act <- list(z = round(z, 2), n = n, agree = sum(v[ok] > 0), expect = round(n * (1 + mu) / 2, 1),
                  edge = as.list(edge[m][is.finite(edge[m])]));
    x
  });
}

# GO BP's "mitotic cell cycle" genes (Entrez) of the organism, read once
.kg.cycle <- function(org){
  if(!exists(".kg.cycle.cache")) .kg.cycle.cache <<- list();
  if(is.null(.kg.cycle.cache[[org]])){
    f <- .oa.lib.file(paste0(org, "/go_bp.rds"));
    x <- if(file.exists(f)) readRDS(f) else list();
    s <- if(!is.null(x$sets)){ s <- x$sets; if(!is.null(x$term)) names(s) <- x$term; s } else x;
    .kg.cycle.cache[[org]] <<- as.character(unlist(s[["mitotic cell cycle"]]));
  }
  .kg.cycle.cache[[org]];
}

# Each gene's main cellular compartment and all of them, main first (the knowledge network's "Cellular compartment"
# layout, util_compartment_layout.R: UniProt / Human Protein Atlas main locations, <org>_localization.qs), by Entrez ID,
# else by symbol; "Not annotated" when the table has neither. list(primary: named by ID, all: a list named by ID)
.kg.compartments <- function(ids, labels, org){
  prim <- stats::setNames(rep("Not annotated", length(ids)), ids);
  out <- list(primary = prim, all = stats::setNames(as.list(prim), ids));
  f <- .oa.lib.file(paste0(org, "/", org, "_localization.qs"));
  if(!length(ids) || !file.exists(f)) return(out);
  if(!exists(".cl.primary.compartment")) source("../../rscripts/OmicsAnalystR/R/util_compartment_layout.R");
  loc <- qs::qread(f);
  hit <- match(ids, as.character(loc$EntrezID));
  miss <- is.na(hit);
  hit[miss] <- match(toupper(as.character(labels[miss])), toupper(as.character(loc$Gene.name)));
  ok <- !is.na(hit);
  if(any(ok)){
    pc <- .cl.primary.compartment(as.character(loc$Main.location[hit[ok]]), as.character(loc$Broad.category[hit[ok]]));
    out$primary[ok] <- pc$primary;
    out$all[ok] <- lapply(seq_along(pc$primary), function(i){
      a <- trimws(strsplit(pc$all[i], ";", fixed = TRUE)[[1]]); a <- a[nzchar(a) & a != "Not annotated"];
      unique(c(pc$primary[i], a));
    });
  }
  out
}

# The stacked knowledge map's pathway layer: a passing KEGG, Reactome, Human-GEM or microbial GEM set's diagram
# (util_pathway_maps.R, as the 3D overview's), its boxes matched to the map's list (.kg.last, ListKnowledgeJson's); the 3D overview's own pathway
# members (pathway.member.ids) left as they were. Writes <file.nm>.json; 1 = a diagram, 0 = none
KnowledgePathwayJson <- function(file.nm, lib, term){
  if(!exists(".kg.last") || !lib %in% c("kegg", "reactome", "metatlas", "microgem")) return(0);   # the last two: metabolite lists' (Human-GEM, microbial GEM)
  source("../../rscripts/OmicsAnalystR/R/util_pathway_maps.R");
  had <- exists("pathway.member.ids", envir = .GlobalEnv); old <- if(had) get("pathway.member.ids", envir = .GlobalEnv) else NULL;
  on.exit(if(had) assign("pathway.member.ids", old, envir = .GlobalEnv) else if(exists("pathway.member.ids", envir = .GlobalEnv)) rm("pathway.member.ids", envir = .GlobalEnv));
  if(!exists("data.org") || is.null(data.org)) data.org <<- .kg.last$org;
  ids <- .kg.last$ids;
  js <- GetPathwayDiagram(lib, term, feats = data.frame(f = "list", id = ids, key = toupper(ids), stringsAsFactors = FALSE));
  if(identical(js, "{}")) return(0);
  writeLines(js, paste0(file.nm, ".json"));
  1
}

# The signed TF links (tfid, entrez: the target, s: +1 activates, -1 represses, NA unknown or both): CollecTRI's consensus
# for human (OmniPath), the TF database's own direction otherwise (db: .lt.dbs; TRRUST's by default; ENCODE, JASPAR and
# ChEA have none); read once per organism and database
.kg.tf.signs <- function(org, db = NULL){
  db <- .lt.db("tf", org, db); key <- paste(org, db);
  if(!exists(".kg.sign.cache")) .kg.sign.cache <<- list();
  if(!is.null(.kg.sign.cache[[key]])) return(.kg.sign.cache[[key]]);
  d <- .lt.keep(paste("sign", key), function(){
  omni <- org == "hsa" && db == "collectri"; src <- if(omni) "omnipath" else db;
  if(!src %in% .kgdb.sources(org)$source) return(NULL);
  r <- .kgdb.edges(org, src, where = if(omni) "e.evidence LIKE '%CollecTRI%'");
  d <- data.frame(tfid = r$sid, entrez = r$did, s = ifelse(r$sign %in% c(1, -1), r$sign, NA));   # sign 0: both or unknown
  d <- unique(d);
  d[] <- lapply(d, function(v) if(is.numeric(v)) v else as.character(v));
  stats::aggregate(s ~ tfid + entrez, d, function(v){ v <- unique(v[!is.na(v)]); if(length(v) == 1) v else NA }, na.action = stats::na.pass) });   # both ways: unknown
  .kg.sign.cache[[key]] <<- d;
  d
}

# Each regulator's family, for the map to draw family members that share most of the list's targets as one node: a
# miRNA's seed family (the miRNA family library, its precursors) with its arm (3p and 5p have different seeds), a TF's
# DNA-binding family (Lambert et al. 2018, .reg.families); none (its own name) when unknown
.kg.families <- function(rs, kind, org){
  if(!length(rs)) return(rs);
  nm <- vapply(rs, function(x) as.character(x$name), "");
  fam <- if(kind == "tf"){
    if(!exists(".reg.families")) source("../../rscripts/OmicsAnalystR/R/util_regulators.R");
    # a complex ("NFKB1_REL"): its members' family, the first known
    f <- vapply(strsplit(nm, "_", fixed = TRUE), function(p){ g <- .reg.families(p, rep("tf", length(p))); g <- g[g != "Other or unknown family"]; if(length(g)) g[1] else "Other or unknown family" }, "");
    ifelse(f == "Other or unknown family", nm, paste("TF", f))
  } else {
    lib <- tryCatch(readRDS(.oa.lib.file(paste0(org, "/mirfamily.rds"))), error = function(e) NULL);
    pre <- if(is.null(lib)) character(0) else unlist(lapply(seq_along(lib$sets), function(i) stats::setNames(rep(lib$term[i], length(lib$sets[[i]]) - 1), tolower(lib$sets[[i]][-1]))));
    arm <- ifelse(grepl("-3p$", nm), "3p", ifelse(grepl("-5p$", nm), "5p", ""));
    p <- tolower(sub("-[35]p$", "", sub("miR", "mir", nm, fixed = TRUE)));
    f <- unname(pre[p]); f[is.na(f)] <- unname(pre[sub("-[0-9]+$", "", p[is.na(f)])]);   # a copy suffix (-1, -2) the library lacks
    ifelse(is.na(f), nm, paste(f, arm))
  };
  lapply(seq_along(rs), function(i){ rs[[i]]$fam <- fam[i]; rs[[i]] });
}

# The links among the regulators the map may draw (the top rows of each kind, pl): a TF's target that is another of the
# TFs (signed; a complex, "a_b", by each of its genes), a miRNA's validated target that is one of the TFs (it represses
# it). [from, to, sign] with the map's ids ("tf:<id>", "mir:<id>"); sign 0: unknown. db: the databases picked (.lt.db)
.kg.reg.links <- function(org, pl, db = list()){
  ids <- function(k) vapply(pl[[k]]$rows %||% list(), function(x) as.character(x$id), "");
  tfs <- ids("tf"); mirs <- ids("mir");
  if(!length(tfs)) return(list());
  to <- utils::stack(stats::setNames(lapply(tfs, function(x) strsplit(x, "_", fixed = TRUE)[[1]]), tfs)); names(to) <- c("entrez", "tf");   # gene -> the TF it makes
  to$tf <- as.character(to$tf);
  out <- list(); sg <- .kg.tf.signs(org, db[["tf"]]);
  e <- if(is.null(sg)) NULL else sg[sg$tfid %in% tfs & as.character(sg$entrez) %in% to$entrez, , drop = FALSE];
  if(!is.null(e) && nrow(e)){ m <- merge(e, to, by = "entrez"); m <- m[m$tfid != m$tf, , drop = FALSE];
    out <- c(out, lapply(seq_len(nrow(m)), function(j) list(paste0("tf:", m$tfid[j]), paste0("tf:", m$tf[j]), if(is.na(m$s[j])) 0 else m$s[j]))); }
  mir <- if(length(mirs)) .lt.pairs("mir", org, db[["mir"]]) else NULL;
  if(!is.null(mir)){ mm <- mir[mir$x %in% mirs & mir$g %in% to$entrez, , drop = FALSE];
    if(nrow(mm)){ m <- merge(data.frame(x = mm$x, entrez = mm$g), to, by = "entrez");
      out <- c(out, lapply(seq_len(nrow(m)), function(j) list(paste0("mir:", m$x[j]), paste0("tf:", m$tf[j]), -1))); } }
  out[!duplicated(vapply(out, function(z) paste(z[[1]], z[[2]]), ""))]
}

# The signaling plane: what acts on the TFs of the list's genes, as IPA's causal network analysis looks one level above
# its upstream regulators (Kramer et al. 2014; CARNIVAL, Liu et al. 2019, the same with a network solver). SIGNOR's causal
# links onto a TF (phosphorylation, binding, cleavage, ...; its transcriptional and post-transcriptional links left out:
# CollecTRI or TRRUST and miRTarBase hold those): x, xl the acting protein, complex or family, tfid the TF (a CollecTRI
# complex, "a_b", by each of its genes), s +1 up-regulates, -1 down-regulates, NA another effect or both. Read once.
.kg.sig.edges <- function(org){
  key <- paste("sigE", org);
  if(!exists(".lt.cache")) .lt.cache <<- list();
  if(!is.null(.lt.cache[[key]])) return(.lt.cache[[key]]);
  e <- .lt.keep(key, function(){
  tf <- .kg.tf.signs(org);
  if(is.null(tf) || !"signor" %in% .kgdb.sources(org)$source) return(NULL);
  r <- .kgdb.edges(org, "signor", where = "b.type = 'gene' AND a.type IN ('gene', 'signor:complex', 'signor:proteinfamily')");
  r <- r[!is.na(r$sign) & !is.na(r$evidence), , drop = FALSE];   # sign: SIGNOR's EFFECT; evidence: its MECHANISM (none: left out, not a NOT IN match)
  r <- r[!r$evidence %in% c("transcriptional regulation", "post transcriptional regulation"), , drop = FALSE];
  s <- unique(data.frame(id1 = r$sid, name1 = r$sname, id2 = r$did, sign = r$sign));
  tfs <- unique(as.character(tf$tfid));
  to <- utils::stack(stats::setNames(lapply(tfs, function(x) strsplit(x, "_", fixed = TRUE)[[1]]), tfs));
  e <- merge(data.frame(x = as.character(s$id1), xl = as.character(s$name1), gene = as.character(s$id2),
                        s = ifelse(s$sign %in% c(1, -1), s$sign, NA)),
             data.frame(gene = to$values, tfid = as.character(to$ind)), by = "gene");
  e <- e[e$x != e$gene, , drop = FALSE];
  stats::aggregate(s ~ x + xl + tfid, e, function(v){ v <- unique(v[!is.na(v)]); if(length(v) == 1) v else NA }, na.action = stats::na.pass) });
  .lt.cache[[key]] <<- e;
  e
}

# The pairs of the signaling plane's test (as .lt.pairs): each acting protein (x) and every gene a TF it acts on targets
# (g), so the hypergeometric test asks whether it reaches more of the list through its TFs than expected
.kg.sig.pairs <- function(org){
  e <- .kg.sig.edges(org); tf <- .lt.pairs("tf", org);
  if(is.null(e) || is.null(tf)) return(NULL);
  tg <- split(tf$g, tf$x);
  r <- lapply(split(e$tfid, e$x), function(t) unique(unlist(tg[t], use.names = FALSE)));
  x <- rep(names(r), lengths(r)); g <- unlist(r, use.names = FALSE);
  data.frame(g = g, gl = g, x = x, xl = e$xl[match(x, e$x)], stringsAsFactors = FALSE);
}

# The sign with which an acting protein moves each of the list's genes (ids) through its TFs: its effect on the TF times
# the TF's on the gene, NA where its paths disagree or a sign is unknown; tfid holds the acting protein (.kg.activity's form)
.kg.sig.signs <- function(org, ids){
  e <- .kg.sig.edges(org); tf <- .kg.tf.signs(org);
  if(is.null(e) || is.null(tf)) return(NULL);
  p <- merge(e, tf[as.character(tf$entrez) %in% ids, , drop = FALSE], by = "tfid");   # s.x: on the TF, s.y: the TF on the gene
  if(!nrow(p)) return(NULL);
  stats::aggregate(s ~ tfid + entrez, data.frame(tfid = p$x, entrez = as.character(p$entrez), s = p$s.x * p$s.y),
                   function(v){ v <- unique(v[!is.na(v)]); if(length(v) == 1) v else NA }, na.action = stats::na.pass);
}

# Each signaling row's TFs (via: [tfid, sign], 0 unknown) through which it reaches the list, for the map's arrows onto
# the TFs it draws; fam: those acting the same way on the same TFs, drawn as one node (seven proteins acting on PPARG
# alone reach the same genes)
.kg.sig.via <- function(rs, org, ids){
  e <- .kg.sig.edges(org); tf <- .lt.pairs("tf", org);
  if(!length(rs) || is.null(e) || is.null(tf)) return(rs);
  hit <- unique(tf$x[tf$g %in% ids]);   # the TFs with targets in the list
  lapply(rs, function(r){
    v <- e[e$x == r$id & e$tfid %in% hit, , drop = FALSE];
    v <- v[order(v$tfid), , drop = FALSE];
    r$via <- lapply(seq_len(nrow(v)), function(j) list(v$tfid[j], if(is.na(v$s[j])) 0 else v$s[j]));
    r$fam <- paste(ifelse(is.na(v$s), "?", ifelse(v$s > 0, "+", "-")), v$tfid, sep = "", collapse = " ");
    r
  });
}

# Where the list's genes work together: the tissue (TissueNet v.3 on GTEx) and cell-type (PINNACLE on Tabula Sapiens)
# protein networks, and the tissue (iNetModels) and mouse immune-cell (Immuno-Navigator) coexpression networks
# (.kgdb.ctx.all). Of the M links among the list's genes in any network of a source, k are in context t's; under the
# null they fall in t as often as all the source's links do (t's links / the source's distinct links): binomial p, BH
# over every context. Conditioning on the links that exist keeps hub genes from making every context pass. Rows as the
# partners' (k: links), with the genes (members) and the links themselves (label pairs), best `top` first.
.kg.tnet <- function(ids, lab, org, top = 30){
  ids <- unique(ids[grepl("^[0-9]+$", ids)]);   # Entrez IDs only
  ctx <- if(length(ids) >= 2) .kgdb.ctx.all(org);
  ctx <- if(!is.null(ctx)) ctx[!is.na(ctx$U), , drop = FALSE];   # TissueNet / PINNACLE need contextNet's counts (make_context_networks.R, then build_kg.R)
  if(is.null(ctx) || !nrow(ctx)) return(NULL);
  if(anyNA(ctx$n_edges)){   # a coexpression network's links: its rows (a pair listed twice counts twice, ~0.1%), counted once per database version
    n <- .lt.keep(paste0("ctxn_", org), function() do.call(rbind, lapply(unique(ctx$at[is.na(ctx$n_edges)]), function(f)
      cbind(.kgdb.query(f, "SELECT cid, count(*) n FROM edge_ctx GROUP BY cid"), at = f))));
    w <- is.na(ctx$n_edges); ctx$n_edges[w] <- n$n[match(paste(ctx$at[w], ctx$cid[w]), paste(n$at, n$cid))];
  }
  L <- do.call(rbind, lapply(split(ctx$source, ctx$at), function(f){ l <- .kgdb.ctx.links(org, ids, unique(f)); if(!is.null(l) && nrow(l)) cbind(l, at = .kgdb.at(org, f[1])) }));
  lk <- if(is.null(L)) character(0) else paste(L$at, L$cid);
  E <- lapply(paste(ctx$at, ctx$cid), function(k){
    e <- L[lk == k, , drop = FALSE];
    e <- unique(data.frame(a = pmin(e$sid, e$did), b = pmax(e$sid, e$did), stringsAsFactors = FALSE));
    e[e$a != e$b, , drop = FALSE]
  });
  key <- lapply(E, function(e) paste(e$a, e$b));
  Ms <- vapply(split(key, ctx$source), function(k) length(unique(unlist(k))), 0);
  M <- unname(Ms[ctx$source]); k <- lengths(key); pt <- ctx$n_edges / ctx$U;
  p <- stats::pbinom(k - 1, M, pt, lower.tail = FALSE); fdr <- stats::p.adjust(p, "BH");
  o <- utils::head(order(p, -k), top);
  nm <- c(tissuenet = "TissueNet v.3 (GTEx tissues)", pinnacle = "PINNACLE (Tabula Sapiens cell types)", tcoex = "iNetModels (tissue coexpression)",
          ccoex = "Immuno-Navigator (mouse immune-cell coexpression)");
  list(db = paste(nm[unique(ctx$source)], collapse = ", "), M = as.list(Ms),
       rows = lapply(o, function(j) list(id = ctx$tbl[j], name = ctx$label[j], src = ctx$source[j], k = k[j], K = ctx$n_edges[j],
                                         expected = M[j] * pt[j], p = p[j], fdr = fdr[j], members = I(unname(lab[unique(c(E[[j]]$a, E[[j]]$b))])),
                                         links = lapply(seq_len(nrow(E[[j]])), function(i) unname(lab[c(E[[j]]$a[i], E[[j]]$b[i])])))));
}
