# Regression check for the switch of every interaction reader to the knowledge-graph files (kg_<org>.sqlite,
# kg_microbe.sqlite; tools/build_kg.R, R/util_kg.R): `capture` runs the readers on fixed inputs and saves what they
# return; `check` runs them again on the current code and compares (data frames as sets of rows unless the reader's
# order is meaningful, unnamed lists of values such as a row's members as sets, numbers to 1e-9). Run capture once on the code before a change, check after it.
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/kg_regression.R capture|check [name regex]
# Baseline: <OA_SQLITE>/kg_baseline (machine-local; not in the WAR). The readers' disk cache (.lt.keep) is bypassed.
# Speed: each reader's time when it first passes is kept (kg_baseline/_times.rds; delete it to re-time); a reader over 3x
# that + 2 s, again when re-run (a cold disk cache), fails as SLOW.
args <- commandArgs(TRUE); mode <- if(length(args)) args[1] else "check"; pick <- if(length(args) > 1) args[2] else ".";
stopifnot(mode %in% c("capture", "check"));
Sys.setenv(R_USER_CACHE_DIR = tempfile("kgreg_cache"));   # never answer from .lt.keep's cache
oa <- getwd(); sq <- Sys.getenv("OA_SQLITE", "/home/zgy/sqlite/"); base <- file.path(sq, "kg_baseline");
suppressMessages({ library(RSQLite); library(igraph) });
for(f in c("data_utils", "anot_utils", "proc_utils", "util_omicsnet_net", "util_list_tests", "util_factor_atlas", "util_network_modules",
           "util_regulators", "util_compartment_layout", "util_causal_discovery", "util_layered", "util_correlation_filter",
           if(file.exists("R/util_kg.R")) "util_kg")) source(paste0("R/", f, ".R"));
if(nzchar(Sys.getenv("KG_OLD"))) source(Sys.getenv("KG_OLD"));   # older readers, to re-capture a baseline item after a switch
onr <- new.env();   # the vendored OmicsNetR's readers, as the knowledge network page runs them
for(f in c("MiscUtils", "DataUtils", "FunctionUtils", "NetworkUtils")) sys.source(paste0("../OmicsNetR/R/", f, ".R"), envir = onr);
cleanMem <- function(...) invisible(gc());   # the app's, from general_utils
lib.path <- paste0(normalizePath("../../data"), "/"); sqlite.path <- sq; .on.public.web <- TRUE; data.org <- "hsa";
work <- tempfile("kgreg"); dir.create(work); setwd(work);

# fixed inputs
genes <- as.character(read.delim(file.path(oa, "../../../../../../e2e/fixtures/knowledge_signed_list.txt"), comment.char = "#", header = FALSE)[[1]]);
fc <- read.delim(file.path(oa, "../../../../../../e2e/fixtures/knowledge_signed_list.txt"), comment.char = "#", header = FALSE)[[2]];
mets <- trimws(readLines(file.path(oa, "../../../../../../e2e/fixtures/knowledge_met_list.txt"))); mets <- mets[nzchar(mets)];
liver <- c("213", "335", "336", "338", "345", "350", "2243", "2244", "2266", "3240", "5004", "5005", "6906", "1576", "1571",
           "3053", "2147", "2153", "710", "462", "5340", "1356", "3263", "3818", "5265", "2335", "1361", "2919", "2920");
mir.nm <- c("hsa-let-7b-5p", "hsa-miR-21-5p", "hsa-miR-155-5p", "hsa-miR-34a-5p", "hsa-miR-17-5p", "hsa-miR-146a-5p",
            "hsa-miR-200c-3p", "hsa-miR-122-5p", "hsa-miR-145-5p", "hsa-miR-221-3p");
mics <- c("Akkermansia muciniphila", "Faecalibacterium prausnitzii", "Bacteroides fragilis", "Escherichia coli", "Bifidobacterium longum",
          "Roseburia intestinalis", "Prevotella copri", "Ruminococcus bromii", "Bacteroides thetaiotaomicron", "Clostridioides difficile",
          "Lactobacillus rhamnosus", "Blautia obeum");
genera <- c("Bacteroides", "Blautia", "Faecalibacterium", "Bifidobacterium", "Prevotella", "Roseburia", "Akkermansia", "Escherichia");
mmu.genes <- c("12043", "11651", "16193", "21926", "22059", "12575", "17869", "11461", "14433", "18033");   # Bcl2 Akt1 Il6 Tnf Trp53 Cdkn1a Myc Actb Gapdh Nfkb1
con <- dbConnect(SQLite(), file.path(sq, "hsa_genes.sqlite"));
uniprot <- dbGetQuery(con, sprintf("SELECT accession FROM entrez_uniprot WHERE gene_id IN (%s)", paste0("'", genes, "'", collapse = ",")))$accession;
set.seed(5); g5k <- sample(sort(dbGetQuery(con, "SELECT gene_id FROM entrez")$gene_id), 5000);   # a big universe (the 3D overview's known links)
dbDisconnect(con);
con <- dbConnect(SQLite(), file.path(sq, "mir2gene.sqlite"));   # the list page's miRNA ids (miRBase accessions), read here, not through a reader
acc <- dbGetQuery(con, sprintf("SELECT DISTINCT mir_acc, mir_id FROM hsa WHERE mir_id IN (%s)", paste0("'", mir.nm, "'", collapse = ",")));
dbDisconnect(con); mir.acc <- function() sort(unique(acc$mir_acc));
json <- function(f) jsonlite::fromJSON(f, simplifyVector = FALSE);
out <- function(r, f) list(ret = r, file = if(file.exists(f)) json(f));   # a reader that writes its result: return value + the file

# name -> list(fn, ordered): ordered = the row order is part of the result (a ranking); otherwise rows compared as a set
R <- list();
add <- function(nm, fn, ordered = FALSE, cols = NULL) R[[nm]] <<- list(fn = fn, ordered = ordered, cols = cols);   # cols: compare only these (a SELECT * reader's)
dbs <- .lt.dbs;
for(org in c("hsa", "mmu", "rno", "cel", "sce")){
  for(k in c("ppi", "tf", "mir", "met")) for(d in names(dbs[[k]])) local({ k <- k; d <- d; o <- org; add(sprintf("lt.pairs.%s.%s.%s", o, k, d), function() .lt.pairs(k, o, d)) });
  local({ o <- org; add(paste0("lt.db.avail.", o), function() .lt.db.avail(o)) });
}
add("lt.pairs.hsa.drug", function() .lt.pairs("drug", "hsa"));
add("lt.pairs.hsa.sig", function() .lt.pairs("sig", "hsa"));
for(org in c("hsa", "mmu")) local({ o <- org;
  add(paste0("kg.tf.signs.", o), function() .kg.tf.signs(o));
  add(paste0("kg.tf.signs.trrust.", o), function() .kg.tf.signs(o, "trrust"));
  add(paste0("kg.sig.edges.", o), function() .kg.sig.edges(o)) });
for(lv in c("genus", "species")) for(d in c("agora", "embl")) local({ lv <- lv; d <- d; add(sprintf("kg.mic.pairs.%s.%s", lv, d), function() .kg.mic.pairs(lv, d)) });
add("kg.tnet.liver", function() .kg.tnet(liver, stats::setNames(.lt.labels(liver, "gene"), liver), "hsa"), ordered = TRUE);
add("kg.tnet.genes", function() .kg.tnet(genes, stats::setNames(.lt.labels(genes, "gene"), genes), "hsa"), ordered = TRUE);
for(p in c("mir", "tf", "met", "ppi", "drug")) local({ p <- p; add(paste0("ListPartners.gene.", p), function() out(ListPartnersJson(paste0("lp_", p), "gene", p, genes), paste0("lp_", p, ".json")), ordered = TRUE) });
add("ListPartners.met", function() out(ListPartnersJson("lp_met_list", "met", "gene", mets), "lp_met_list.json"), ordered = TRUE);
add("ListPartners.mir", function() out(ListPartnersJson("lp_mir_list", "mir", "gene", mir.acc()), "lp_mir_list.json"), ordered = TRUE);
add("ListPartners.mic", function() out(ListPartnersJson("lp_mic_list", "mic", "met", mics), "lp_mic_list.json"), ordered = TRUE);
add("ListPartners.mmu.ppi", function() out(ListPartnersJson("lp_mmu", "gene", "ppi", mmu.genes, org = "mmu"), "lp_mmu.json"), ordered = TRUE);
add("ListSets.mic", function() out(ListSetsJson("ls_mic", "", mics, "mic"), "ls_mic.json"), ordered = TRUE);
add("ListAcross", function(){ set.seed(7); out(ListAcrossJson("la", genes[1:15], genes[10:30], mets, mir.acc(), B = 200), "la.json") }, ordered = TRUE);
kmap <- list(gene.default = list(ids = genes, fc = fc, kind = "gene", db = NULL),
             gene.alt = list(ids = genes, fc = fc, kind = "gene", db = c(ppi = "intact", tf = "encode", mir = "tarbase", met = "recon3")),
             gene.rolland = list(ids = genes, fc = NULL, kind = "gene", db = c(ppi = "rolland", tf = "trrust", mir = "mirecords")),
             met = list(ids = mets, fc = NULL, kind = "met", db = NULL), mir = list(ids = NULL, fc = NULL, kind = "mir", db = NULL),
             mic.agora = list(ids = mics, fc = NULL, kind = "mic", db = c(mic = "agora")), mic.embl = list(ids = mics, fc = NULL, kind = "mic", db = c(mic = "embl")));
for(nm in names(kmap)) local({ a <- kmap[[nm]]; nm <- nm; add(paste0("ListKnowledge.", nm), function(){
  set.seed(11); f <- paste0("km_", nm); out(ListKnowledgeJson(f, if(is.null(a$ids)) mir.acc() else a$ids, "hsa", "kegg", fc = a$fc, db = a$db, kind = a$kind), paste0(f, ".json")) }, ordered = TRUE) });
add("ListKnowledge.mmu", function(){ set.seed(11); out(ListKnowledgeJson("km_mmu", mmu.genes, "mmu", "kegg"), "km_mmu.json") }, ordered = TRUE);
# the 3D overview's and the causal pages' known links
add("QueryKnowledgeDatabases.hsa", cols = c("key", "db"), function() QueryKnowledgeDatabases(c(genes, liver), mets, mir.nm, "hsa", "auto"));
add("QueryKnowledgeDatabases.mmu", cols = c("key", "db"), function() QueryKnowledgeDatabases(mmu.genes, mets, character(0), "mmu", "auto"));
add("layered.micmet.ref", function() .layered.micmet.ref()$pairs);
add("kgdb.both.string5k", function() .kgdb.edges("hsa", "string", g5k, "both", where = "e.score >= 400")[, c("sid", "did")]);   # slow without util_kg.R's +e.dst
# regulators page, factor atlas libraries, correlation network, network-module viewer contexts
add("reg.tf.net.hsa", function() .reg.tf.net("hsa")); add("reg.tf.net.mmu", function() .reg.tf.net("mmu"));
add("reg.mir.net.hsa", function() .reg.mir.net("hsa"));
add("fa.tf.sets.hsa", function() .fa.tf.sets("hsa"), ordered = TRUE); add("fa.tf.sets.mmu", function() .fa.tf.sets("mmu"), ordered = TRUE);
add("fa.mir.keys", function() .fa.mir.keys(mir.acc(), "hsa"), ordered = TRUE);
add("M2Mscore", function() M2Mscore(genera, c("Butyrate", "Acetate", "Propionate", "L-Tryptophan", "Indole"), "Genus", "agora"));
add("GetLinkContexts", function(){ data.org <<- "hsa"; current.net.nm <<- "n1";
  ppi.comps <<- list(n1 = igraph::graph_from_data_frame(data.frame(a = c("7157", "7157", "3098", "1956", "2064"), b = c("4193", "1026", "2645", "2885", "1956")), directed = FALSE));
  jsonlite::fromJSON(GetLinkContexts(), simplifyVector = FALSE) });
# the knowledge network page (vendored OmicsNetR)
q <- function(fn, ...) get(fn, envir = onr)(...);
P4 <- c("id1", "id2", "name1", "name2");   # the columns SearchNetDB reads
add("onr.ppi.string900", function() q("QueryPpiSQLite", "hsa_string", genes, TRUE, 900), cols = P4);
add("onr.ppi.string400", function() q("QueryPpiSQLite", "hsa_string", genes, FALSE, 400), cols = P4);
for(t in c("hsa_intact", "hsa_innate", "hsa_huri", "mmu_string", "mmu_innate")) local({ t <- t; add(paste0("onr.ppi.", t), function() q("QueryPpiSQLite", t, if(grepl("^mmu", t)) mmu.genes else genes, TRUE, 900), cols = P4) });
add("onr.ppi.hsa_rolland", function() q("QueryPpiSQLite", "hsa_rolland", uniprot, TRUE, 900), cols = P4);
add("onr.ctx.tppi", function() q("QueryContextSQLite", "tppi:t_5:x", genes));
add("onr.ctx.cppi", function() q("QueryContextSQLite", "cppi:c_10:x", genes));
add("onr.ctx.tcoex", function() q("QueryContextSQLite", "tcoex:3:x", genes));
add("onr.ctx.ccoex", function() q("QueryContextSQLite", "ccoex:1:x", genes));
add("onr.ctx.opts", function() list(q("GetContextNetOpts", "tissuenet"), q("GetContextNetOpts", "pinnacle")), ordered = TRUE);
add("onr.size", function() c(q("GetNetDbSize", "gene", "string", "hsa"), q("GetNetDbSize", "gene", "rolland", "hsa"), q("GetNetDbSize", "tf", "trrust", "mmu"),
                             q("GetNetDbSize", "mir", "tarbase", "hsa"), q("GetNetDbSize", "met", "kegg", "hsa"), q("GetNetDbSize", "met", "keggp", "hsa"),
                             q("GetNetDbSize", "mic", "agora", "hsa"), q("GetNetDbSize", "gene", "nosuch", "hsa")), ordered = TRUE);
add("onr.mir.byid", cols = c("mir_id", "mir_acc", "symbol", "entrez", "experiment"), function() q("QueryMirSQLite", "hsa", "mir_id", mir.nm, "", "mirtarbase"));
add("onr.mir.inverse", cols = c("mir_id", "mir_acc", "symbol", "entrez", "experiment"), function() q("QueryMirSQLite", "hsa", "mir_id", genes, "inverse", "tarbase"));
add("onr.tf", cols = c("tfid", "entrez", "tfname", "symbol"), function() q("QueryTFSQLite", "hsa_trrust", c("7157", "4609", "2353"), ""));
add("onr.tf.inverse", cols = c("tfid", "entrez", "tfname", "symbol"), function() q("QueryTFSQLite", "hsa_encode", genes, "inverse"));
add("onr.met", cols = c("entrez", "symbol", "kegg", "met"), function() q("QueryMetSQLiteNet", "hsa_kegg", mets, ""));
add("onr.met.inverse", cols = c("entrez", "symbol", "kegg", "met"), function() q("QueryMetSQLiteNet", "hsa_recon3", genes, "inverse"));
add("onr.mic", function() q("QueryMicSQLite", mics, "species", "omicsnet_agora.sqlite", 0.6, TRUE, "TRUE", "TRUE"));
add("onr.mic.genus", function() q("QueryMicSQLite", genera, "genus", "omicsnet_embl.sqlite", 0.9, TRUE, "FALSE", "FALSE"));
add("onr.m2m", cols = c("sourceID", "sourceNM", "productID", "productNM"), function() q("QueryMicM2mSQLiteNet", "agora_kegg_m2m", mets));
add("onr.m2m.hsa", cols = c("sourceID", "sourceNM", "productID", "productNM"), function() q("QueryMicM2mSQLiteNet", "hsa_KEGG_m2m", mets));
add("onr.drug", cols = c("symbol", "upid", "dbid", "dbname"), function() q("QueryDrugSQLite", uniprot, NULL));
add("idmap.oa.acc", function() doIdMapping(mir.acc(), "mir_acc")); add("idmap.oa.id", function() doIdMapping(c(mir.nm, tolower(mir.nm)), "mir_id"));
add("idmap.onr.id", function() q("doProteinIDMapping", c(mir.nm, toupper(mir.nm[1:3])), "mir_id")); add("idmap.onr.acc", function() q("doProteinIDMapping", mir.acc(), "mir_acc"));
add("onr.filter.hpa", function() q("queryFilterDB", "hpa", "hsa")); add("onr.filter.gtex.mmu", function() q("queryFilterDB", "gtex", "mmu"));

# comparison form: data frames as character columns (rows sorted unless ordered), lists recursively
canon <- function(x, ordered){
  if(is.data.frame(x)){
    x <- as.data.frame(lapply(x, function(v) if(is.numeric(v)) signif(v, 10) else as.character(v)), stringsAsFactors = FALSE);
    if(!ordered && nrow(x) && ncol(x)) x <- x[do.call(order, unname(as.list(x))), , drop = FALSE];
    rownames(x) <- NULL; return(x);
  }
  if(is.list(x)){
    x <- lapply(x, canon, ordered = ordered);
    # an unnamed list of plain values (a row's members, its links) is a set: the old tables' indexes ordered it, not the code
    if(is.null(names(x)) && length(x) && all(vapply(x, is.atomic, TRUE))){ x <- lapply(x, sort); x <- x[order(vapply(x, paste, "", collapse = "\r"))] }
    # so are these components, also when their elements are records (a pair, a signed link) or an I() vector
    for(n in intersect(names(x), c("members", "links", "pairs", "regLinks")))
      x[[n]] <- if(is.atomic(x[[n]])) sort(x[[n]]) else x[[n]][order(vapply(x[[n]], function(e) paste(unlist(e), collapse = "\r"), ""))];
    return(x);
  }
  if(is.numeric(x)) return(signif(x, 10));
  x;
}
run <- function(it) tryCatch(canon(it$fn(), it$ordered), error = function(e) structure(conditionMessage(e), class = "kg_error"));
dir.create(base, showWarnings = FALSE);
todo <- names(R)[grepl(pick, names(R))]; bad <- character(0);
tf <- file.path(base, "_times.rds"); times <- if(file.exists(tf)) readRDS(tf) else numeric(0);   # [nm] of a missing one: NA
timed <- function(it){ t0 <- Sys.time(); v <- run(it); list(v = v, s = as.numeric(difftime(Sys.time(), t0, units = "secs"))) };
for(nm in todo){
  f <- file.path(base, paste0(nm, ".rds"));
  r <- timed(R[[nm]]); v <- r$v; el <- sprintf("%.1f secs", r$s);
  if(mode == "capture"){ saveRDS(v, f); cat(sprintf("%-40s captured (%s)%s\n", nm, el, if(inherits(v, "kg_error")) paste(" ERROR:", v) else "")); next; }
  if(!file.exists(f)){ cat(sprintf("%-40s NO BASELINE\n", nm)); bad <- c(bad, nm); next; }
  b <- readRDS(f); if(!inherits(b, "kg_error")) b <- canon(b, R[[nm]]$ordered);   # a baseline captured before a change to canon
  if(!is.null(R[[nm]]$cols) && is.data.frame(b) && is.data.frame(v)){   # those columns, as text (InnateDB's ids were integers)
    sel <- function(x) canon(as.data.frame(lapply(x[intersect(R[[nm]]$cols, names(x))], as.character), stringsAsFactors = FALSE), FALSE);
    b <- sel(b); v <- sel(v);
  }
  ok <- isTRUE(all.equal(b, v, tolerance = 1e-9, check.attributes = FALSE));
  lim <- 3 * times[nm] + 2;
  if(ok && !is.na(lim) && r$s > lim && (r$s <- timed(R[[nm]])$s) > lim){
    cat(sprintf("%-40s SLOW (%.1f secs, was %.1f)\n", nm, r$s, times[nm])); bad <- c(bad, nm); next;
  }
  if(ok && is.na(times[nm])) times[nm] <- r$s;
  cat(sprintf("%-40s %s (%s)\n", nm, if(ok) "same" else "DIFFERENT", el));
  if(!ok){ bad <- c(bad, nm); print(utils::head(all.equal(b, v, tolerance = 1e-9, check.attributes = FALSE), 5)); }
}
if(mode == "check") saveRDS(times, tf);
setwd(oa);
if(mode == "check"){ if(length(bad)) stop("regressions: ", paste(bad, collapse = ", ")); cat("ok:", length(todo), "readers give the same results\n"); }
