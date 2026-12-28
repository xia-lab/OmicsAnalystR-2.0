#!/usr/bin/env Rscript
# =============================================================================
# The knowledge graph every interaction reader of OmicsAnalyst reads (R/util_kg.R): one node + edge schema in place of
# the per-source sqlite files (ppi, tf2gene, omnipath_tf2gene, mir2gene, omicsnet_met, signor, drug, tissue_filter,
# contextNet, tissueCoex, <org>_immune, omicsnet_agora, omicsnet_embl). Those files stay the upstream source
# (OmicsNet, NetworkAnalyst and miRNet read them too); these are derived from them:
#   kg_<org>.sqlite    each organism's links          kg_microbe.sqlite   taxa -> metabolites (AGORA, EMBL GEMs) and the
#                                                                         microbial KEGG / m2m tables of omicsnet_met
#   kg_<org>_ctx.sqlite  its coexpression networks (tcoex, ccoex): most of the size, read by the knowledge network
#                        page's context options and the tissue tests (util_kg.R .kgdb.at routes them; DifferentialNet
#                        (tissuePPI) retired 2026-12: TissueNet covers it)
#   node     (nid, type, id, name)   gene (Entrez; also a UniProt-keyed PPI row's protein or a drug target's symbol that
#            <org>_genes.sqlite maps: one node per gene) | protein (UniProt, unmapped) | mirna (miRBase accession, name the
#            miRNA id; a mir2gene row without an accession: the one its name has in the other rows, when only one) |
#            metabolite (KEGG id as the source gives it; a KEGG glycan or drug id that KEGG links to exactly one compound:
#            that compound's, kegg_same_as.tsv) | vmh (AGORA/EMBL metabolite id) | taxon:<rank> | drug |
#            symbol (drug target, unmapped) | tissue | signor:<type> (SIGNOR's complexes, families, chemicals, ...)
#   edge     (eid, src, dst, rel, source, score, sign, flag, evidence, info, sname, dname, sorig, dorig)   ONE ROW PER
#            SOURCE ROW, in its order, so a reader gets what the old query got: source = the old table's name less the
#            organism ("string", "trrust", "kegg", "KEGG_m2m"; tissue_filter's "tissue_hpa", ...; the file's stem for one
#            table per organism: "mir2gene", "signor", "omnipath", "drug"; the whole table name in kg_microbe),
#            sname/dname = the row's own label where it differs from the node's, sorig/dorig = the row's own id where its
#            node is a merged one (the UniProt accession, the drug target's symbol; util_kg.R returns these by default)
#   edge_ctx (eid, cid, score)       a link in a tissue / cell-type network (context); those links are stored once per
#            family (tissuenet, pinnacle, tcoex, ccoex), one edge_ctx row per source row
#   context  (cid, source, tbl, label, n_edges), ctx_source (source, edges): contextNet's own tables
#   alias    (alias, nid)            every label a node carries (its name and the rows' own), for lookups by name
#   xref     (id, nid)               the rows' own ids of a merged node (sorig, dorig), for lookups by those ids
#   source   (source, rel, n_edges, lo, hi)  its edges' eid range (a source's rows are inserted together: a whole-source read
#            is one sequential range); incl. mir2gene's databases (mirtarbase, tarbase, mirecords: its flag bits)
#   meta     (key, value)            build date, builder version, the inputs' sizes and dates
# Columns a reader filters on: score (STRING combined_score, AGORA potential, a context's correlation or score); sign,
# the direction: +1 activates / up-regulates, -1 represses / down-regulates, 0 another or no stated direction (both,
# "Unknown", "form complex"), NULL none given (CollecTRI mor; tf2gene Direction; OmniPath consensus stimulation and
# inhibition; SIGNOR EFFECT); flag, a source's own filter bits (STRING experimental > 0; AGORA ExcluUni; mir2gene
# 1 miRTarBase + 2 TarBase + 4 miRecords + 8 row complete); evidence, the source's text on how the link is known
# (mir2gene experiment, OmniPath sources, SIGNOR MECHANISM); info, another attribute (tissue_filter Group, drug UniProt).
#
# Usage: Rscript tools/build_kg.R <sqlite dir> [all | microbe | <org> ...] [--out <dir>]   (default out: the sqlite dir)
# Each file is written under a temporary name and renamed into place. Rebuild after any source file changes; run
# tools/test_kg.R and tools/kg_regression.R check after.
# =============================================================================
suppressMessages(library(RSQLite))
a <- commandArgs(TRUE); if(!length(a)) stop("usage: build_kg.R <sqlite dir> [all | microbe | <org> ...] [--out <dir>]");
SQ <- normalizePath(a[1]); o <- which(a == "--out"); OUT <- if(length(o)) normalizePath(a[o + 1]) else SQ;
WHICH <- setdiff(a[-c(1, if(length(o)) c(o, o + 1))], character(0)); if(!length(WHICH)) WHICH <- "all";
f.in <- function(f) file.path(SQ, f);
tabs <- function(f){ if(!file.exists(f.in(f))) return(character(0)); con <- dbConnect(SQLite(), f.in(f)); on.exit(dbDisconnect(con)); dbListTables(con) };
cols <- function(con, t) dbGetQuery(con, sprintf("PRAGMA src.table_info(\"%s\")", t))$name;
NOTORG <- c("ko", "agora", "embl", "microbiome");   # omicsnet_met's microbial tables: kg_microbe

new.kg <- function(path){
  unlink(path); con <- dbConnect(SQLite(), path);
  for(s in c("PRAGMA journal_mode = OFF", "PRAGMA synchronous = OFF", "PRAGMA cache_size = -2000000", "PRAGMA temp_store = MEMORY",
             "CREATE TABLE node (nid INTEGER PRIMARY KEY, type TEXT NOT NULL, id TEXT NOT NULL, name TEXT, UNIQUE(type, id))",
             "CREATE TABLE edge (eid INTEGER PRIMARY KEY, src INTEGER, dst INTEGER, rel TEXT, source TEXT, score REAL, sign INTEGER, flag INTEGER, evidence TEXT, info TEXT, sname TEXT, dname TEXT, sorig TEXT, dorig TEXT)",
             "CREATE TABLE edge_ctx (eid INTEGER, cid INTEGER, score REAL)",
             "CREATE TABLE context (cid INTEGER PRIMARY KEY, source TEXT, tbl TEXT, label TEXT, n_edges INTEGER)",
             "CREATE TABLE ctx_source (source TEXT, edges INTEGER)",
             "CREATE TABLE alias (alias TEXT, nid INTEGER, PRIMARY KEY(alias, nid)) WITHOUT ROWID",
             "CREATE TABLE xref (id TEXT, nid INTEGER, PRIMARY KEY(id, nid)) WITHOUT ROWID",
             "CREATE TABLE source (source TEXT, rel TEXT, n_edges INTEGER, lo INTEGER, hi INTEGER)",
             "CREATE TABLE meta (key TEXT, value TEXT)",
             "CREATE INDEX edge_ssd ON edge(source, src, dst)")) dbExecute(con, s);
  con
}
att <- function(con, f){ dbExecute(con, sprintf("ATTACH '%s' AS src", f.in(f))); invisible() };
det <- function(con) dbExecute(con, "DETACH src");
q <- function(x) sprintf("\"%s\"", x);   # a column or table name as SQL

# One source table's rows as edges: s / d = c(type, id, name) as SQL expressions over the table (alias t, and what join
# adds: the id maps of merge()); every row becomes one edge, in the table's order (an empty id: the type's node char(1),
# read back as NA; CollecTRI's AP1 and NFKB have no TF id). Checks the count against the table's. CROSS JOIN: the rows (and
# join's maps) first, so each end is one index lookup (else SQLite may put a node before a map: mir2gene 9 h for 1 min)
add <- function(con, f, t, rel, source, s, d, score = "NULL", sign = "NULL", flag = "NULL", evidence = "NULL", info = "NULL", where = "1",
                join = "", sorig = "NULL", dorig = "NULL"){
  att(con, f); on.exit(det(con));
  id <- function(x) sprintf("coalesce(CAST(%s AS TEXT), char(1))", x);
  for(e in list(s, d))
    dbExecute(con, sprintf("INSERT OR IGNORE INTO node(type, id, name) SELECT %s, %s, %s FROM src.%s t %s WHERE (%s) ORDER BY t.rowid",
                           e[1], id(e[2]), e[3], q(t), join, where));
  n <- dbExecute(con, sprintf(paste("INSERT INTO edge(src, dst, rel, source, score, sign, flag, evidence, info, sname, dname, sorig, dorig)",
    "SELECT a.nid, b.nid, '%s', '%s', %s, %s, %s, %s, %s, CASE WHEN %s IS a.name THEN NULL ELSE %s END, CASE WHEN %s IS b.name THEN NULL ELSE %s END, %s, %s",
    "FROM src.%s t %s CROSS JOIN node a ON a.type = %s AND a.id = %s CROSS JOIN node b ON b.type = %s AND b.id = %s",
    "WHERE %s ORDER BY t.rowid"), rel, source, score, sign, flag, evidence, info, s[3], s[3], d[3], d[3], sorig, dorig, q(t), join, s[1], id(s[2]), d[1], id(d[2]), where));
  N <- dbGetQuery(con, sprintf("SELECT count(*) n FROM src.%s t WHERE (%s)", q(t), where))$n;
  if(n != N) stop(sprintf("%s %s: %d edges of %d rows", f, t, n, N));
  cat(sprintf("  %-22s %-28s %9d\n", f, t, n));
  n
}

# A context family's tables (ctx: data.frame(tbl, label)): each link once per family (the first row's labels), and one
# edge_ctx row per source row (score: an SQL expression over t)
add.ctx <- function(con, f, family, rel, ctx, score = "NULL", n.edges = NULL){
  att(con, f); on.exit(det(con));
  for(i in seq_len(nrow(ctx))){
    t <- ctx$tbl[i];
    dbExecute(con, "INSERT INTO context(source, tbl, label, n_edges) VALUES (?, ?, ?, ?)",
              params = list(family, t, ctx$label[i], if(is.null(n.edges)) NA_integer_ else n.edges[i]));
    cid <- dbGetQuery(con, "SELECT last_insert_rowid() cid")$cid;
    for(e in c("1", "2")) dbExecute(con, sprintf("INSERT OR IGNORE INTO node(type, id, name) SELECT 'gene', CAST(id%s AS TEXT), name%s FROM src.%s t WHERE id%s IS NOT NULL ORDER BY t.rowid", e, e, q(t), e));
    J <- sprintf("FROM src.%s t JOIN node a ON a.type = 'gene' AND a.id = CAST(t.id1 AS TEXT) JOIN node b ON b.type = 'gene' AND b.id = CAST(t.id2 AS TEXT)", q(t));
    dbExecute(con, sprintf(paste("INSERT INTO edge(src, dst, rel, source, sname, dname)",
      "SELECT a.nid, b.nid, '%s', '%s', CASE WHEN t.name1 IS a.name THEN NULL ELSE t.name1 END, CASE WHEN t.name2 IS b.name THEN NULL ELSE t.name2 END %s",
      "WHERE t.rowid IN (SELECT min(rowid) FROM src.%s GROUP BY CAST(id1 AS TEXT), CAST(id2 AS TEXT))",
      "AND NOT EXISTS (SELECT 1 FROM edge e WHERE e.source = '%s' AND e.src = a.nid AND e.dst = b.nid) ORDER BY t.rowid"), rel, family, J, q(t), family));
    n <- dbExecute(con, sprintf("INSERT INTO edge_ctx(eid, cid, score) SELECT e.eid, %d, %s %s JOIN edge e ON e.source = '%s' AND e.src = a.nid AND e.dst = b.nid ORDER BY t.rowid",
                                cid, score, J, family));
    N <- dbGetQuery(con, sprintf("SELECT count(*) n FROM src.%s WHERE id1 IS NOT NULL AND id2 IS NOT NULL", q(t)))$n;
    if(n != N) stop(sprintf("%s %s: %d context rows of %d", f, t, n, N));
  }
  cat(sprintf("  %-22s %-28s %9d tables\n", f, family, nrow(ctx)));
}

# The tables of omicsnet_met by their columns: enzyme -> compound, or compound -> compound; mk: KEGG glycan / drug ids
# onto their compound's node (kegg.same)
add.met <- function(con, t, source, mk = FALSE){
  att(con, "omicsnet_met.sqlite"); cl <- cols(con, t); det(con);
  ke <- function(x, m) if(mk) sprintf("coalesce(%s.gid, %s)", m, x) else x;
  kj <- function(m, x) if(mk) sprintf("LEFT JOIN temp.map_kegg %s ON %s.k = %s", m, m, x) else "";
  if(all(c("sourceID", "productID") %in% cl))
    add(con, "omicsnet_met.sqlite", t, "compound_compound", source, c("'metabolite'", ke("t.sourceID", "k1"), "t.sourceNM"), c("'metabolite'", ke("t.productID", "k2"), "t.productNM"),
        join = paste(kj("k1", "t.sourceID"), kj("k2", "t.productID")))
  else if(all(c("entrez", "kegg") %in% cl))
    add(con, "omicsnet_met.sqlite", t, "enzyme_compound", source, c("'gene'", "t.entrez", if("symbol" %in% cl) "t.symbol" else "NULL"),
        c("'metabolite'", ke("t.kegg", "k2"), if("met" %in% cl) "t.met" else "NULL"), join = kj("k2", "t.kegg"))
  else cat("  skipped omicsnet_met", t, "(", paste(cl, collapse = ", "), ")\n");
}

# KEGG's own links from a glycan (G) or drug (D) entry to the compound (C) that is the same molecule: temp.map_kegg(k, gid),
# only ids linked to exactly one compound. The links (KEGG REST link/compound/glycan + drug) are fetched once into
# <sqlite dir>/kegg_same_as.tsv; FALSE (ids kept as they are) without them
kegg.same <- function(con){
  f <- f.in("kegg_same_as.tsv");
  if(!file.exists(f)) tryCatch(writeLines(unlist(lapply(c("glycan", "drug"), function(d) readLines(paste0("https://rest.kegg.jp/link/compound/", d)))), f),
                               error = function(e) cat("  KEGG same-as links not fetched:", conditionMessage(e), "\n"));
  if(!file.exists(f)) return(FALSE);
  m <- read.delim(f, header = FALSE, col.names = c("k", "gid"), colClasses = "character"); m[] <- lapply(m, sub, pattern = "^[a-z]+:", replacement = "");
  dbWriteTable(con, "map_kegg", m[!m$k %in% m$k[duplicated(m$k)], ], temporary = TRUE, overwrite = TRUE);
  TRUE
}

# A UniProt accession's ("uniprot") or a symbol's gene, from <org>_genes.sqlite: temp.map_<kind>(k, gid), the first match
# in its table as the readers mapped them before (R match() on the same query); FALSE without that table
merge.map <- function(con, org, kind){
  f <- f.in(paste0(org, "_genes.sqlite"));
  m <- if(file.exists(f)) tryCatch({ g <- dbConnect(SQLite(), f); on.exit(dbDisconnect(g));
    dbGetQuery(g, if(kind == "uniprot") "SELECT accession, gene_id FROM entrez_uniprot" else "SELECT symbol, gene_id FROM entrez") }, error = function(e) NULL);
  if(is.null(m) || !nrow(m)) return(FALSE);
  k <- unique(m[[1]][!is.na(m[[1]])]);
  dbWriteTable(con, paste0("map_", kind), data.frame(k = k, gid = as.character(m$gene_id[match(k, m[[1]])])), temporary = TRUE, overwrite = TRUE);
  TRUE
}
# a merged end: the gene node when the map (alias m) has the id x, else the source's own type
merged <- function(m, x, nm, ty) c(sprintf("CASE WHEN %s.gid IS NULL THEN %s ELSE 'gene' END", m, ty), sprintf("coalesce(%s.gid, %s)", m, x), nm);

finish <- function(con, path, tmp){
  for(s in c("INSERT OR IGNORE INTO alias SELECT name, nid FROM node WHERE name IS NOT NULL",
             "INSERT OR IGNORE INTO xref SELECT sorig, src FROM edge WHERE sorig IS NOT NULL",
             "INSERT OR IGNORE INTO xref SELECT dorig, dst FROM edge WHERE dorig IS NOT NULL",
             "INSERT OR IGNORE INTO alias SELECT sname, src FROM edge WHERE sname IS NOT NULL",
             "INSERT OR IGNORE INTO alias SELECT dname, dst FROM edge WHERE dname IS NOT NULL",
             "INSERT INTO source SELECT source, rel, count(*), min(eid), max(eid) FROM edge GROUP BY source, rel",
             "CREATE INDEX edge_sd ON edge(source, dst)", "CREATE INDEX edge_ctx_c ON edge_ctx(cid)", "CREATE INDEX edge_ctx_e ON edge_ctx(eid)",
             "ANALYZE")) dbExecute(con, s);
  ins <- file.info(f.in(c("ppi.sqlite", "tf2gene.sqlite", "omnipath_tf2gene.sqlite", "mir2gene.sqlite", "omicsnet_met.sqlite", "signor.sqlite", "drug.sqlite",
                          "tissue_filter.sqlite", "contextNet.sqlite", "tissueCoex.sqlite", "omicsnet_agora.sqlite", "omicsnet_embl.sqlite")));
  ins <- ins[!is.na(ins$size), ];
  dbWriteTable(con, "meta", data.frame(key = c("built", "builder", "inputs"),
                                       value = c(format(Sys.time()), "build_kg.R 3", paste(basename(rownames(ins)), ins$size, format(ins$mtime), collapse = "; "))), append = TRUE);
  dbDisconnect(con); file.rename(tmp, path);
  cat(sprintf("-> %s %.0f MB\n", path, file.info(path)$size / 2^20));
}

build.org <- function(org){
  path <- file.path(OUT, paste0("kg_", org, ".sqlite")); tmp <- paste0(path, ".part"); con <- new.kg(tmp);
  none <- function(sql, what) if(dbGetQuery(con, sql)$n > 0) stop("left unmerged: ", what);
  cat("kg_", org, "\n", sep = "");
  pre <- paste0("^", org, "_");
  # proteins: Entrez ids, or UniProt (Rolland, iRefIndex) as the source has them
  for(t in grep(pre, tabs("ppi.sqlite"), value = TRUE)){
    att(con, "ppi.sqlite"); cl <- cols(con, t); num <- all(grepl("^[0-9]+$", dbGetQuery(con, sprintf("SELECT id1 FROM src.%s LIMIT 200", q(t)))$id1)); det(con);
    mp <- !num && merge.map(con, org, "uniprot");   # UniProt rows onto the genes' nodes; the accessions kept as sorig / dorig
    ty <- if(num) "'gene'" else "'protein'";
    add(con, "ppi.sqlite", t, "ppi", sub(pre, "", t),
        if(mp) merged("m1", "t.id1", "t.name1", ty) else c(ty, "t.id1", "t.name1"), if(mp) merged("m2", "t.id2", "t.name2", ty) else c(ty, "t.id2", "t.name2"),
        score = if("combined_score" %in% cl) "t.combined_score" else "NULL", flag = if("experimental" %in% cl) "(t.experimental > 0)" else "NULL",
        join = if(mp) "LEFT JOIN temp.map_uniprot m1 ON m1.k = t.id1 LEFT JOIN temp.map_uniprot m2 ON m2.k = t.id2" else "",
        sorig = if(mp) "CASE WHEN m1.gid IS NOT NULL THEN t.id1 END" else "NULL", dorig = if(mp) "CASE WHEN m2.gid IS NOT NULL THEN t.id2 END" else "NULL");
  }
  for(t in grep(pre, tabs("tf2gene.sqlite"), value = TRUE)){
    att(con, "tf2gene.sqlite"); cl <- cols(con, t); det(con);
    add(con, "tf2gene.sqlite", t, "tf_target", sub(pre, "", t), c("'gene'", "t.tfid", "t.tfname"), c("'gene'", "t.entrez", "t.symbol"),
        sign = if("mor" %in% cl) "t.mor"   # CollecTRI: its Direction says the same
               else if("Direction" %in% cl) "CASE WHEN t.Direction IS NULL THEN NULL WHEN t.Direction = 'Activation' THEN 1 WHEN t.Direction = 'Repression' THEN -1 ELSE 0 END" else "NULL");
  }
  if(org %in% tabs("omnipath_tf2gene.sqlite"))
    add(con, "omnipath_tf2gene.sqlite", org, "tf_target", "omnipath", c("'gene'", "t.tfid", "t.tfname"), c("'gene'", "t.entrez", "t.symbol"),
        sign = paste("CASE WHEN t.consensus_stimulation IS NULL OR t.consensus_inhibition IS NULL THEN NULL",
                     "WHEN t.consensus_stimulation = 1 AND t.consensus_inhibition != 1 THEN 1 WHEN t.consensus_inhibition = 1 AND t.consensus_stimulation != 1 THEN -1 ELSE 0 END"),
        evidence = "t.sources");
  if(org %in% tabs("mir2gene.sqlite")){
    att(con, "mir2gene.sqlite"); cl <- cols(con, org);
    # a row without an accession: the one its name has in the other rows, when only one (its flag still says incomplete)
    dbExecute(con, sprintf("CREATE TEMP TABLE map_mir AS SELECT mir_id k, min(mir_acc) gid FROM src.%s WHERE mir_acc IS NOT NULL GROUP BY mir_id HAVING count(DISTINCT mir_acc) = 1", q(org)));
    det(con);
    bit <- function(c, b) if(c %in% tolower(cl)) sprintf("(coalesce(t.%s = 1, 0) * %d)", c, b) else "0";
    add(con, "mir2gene.sqlite", org, "mir_target", "mir2gene", c("'mirna'", "coalesce(t.mir_acc, mm.gid)", "t.mir_id"), c("'gene'", "t.entrez", "t.symbol"),
        flag = paste(bit("mirtarbase", 1), bit("tarbase", 2), bit("mirecords", 4), sprintf("(%s) * 8", paste(sprintf("t.%s IS NOT NULL", q(cl)), collapse = " AND ")), sep = " + "),
        evidence = "t.experiment", join = "LEFT JOIN temp.map_mir mm ON t.mir_acc IS NULL AND mm.k = t.mir_id");
    none("SELECT count(*) n FROM edge e JOIN node a ON a.nid = e.src JOIN temp.map_mir m ON m.k = coalesce(e.sname, a.name) WHERE e.source = 'mir2gene' AND a.id = char(1)",
         "a mir2gene row without an accession whose name has one");
  }
  mk <- kegg.same(con);
  for(t in grep(pre, tabs("omicsnet_met.sqlite"), value = TRUE)) add.met(con, t, sub(pre, "", t), mk);
  if(mk) none("SELECT count(*) n FROM node n JOIN temp.map_kegg m ON m.k = n.id WHERE n.type = 'metabolite'", "a KEGG glycan / drug node beside its compound's");
  if(org %in% tabs("signor.sqlite")){
    ty <- function(c) sprintf("CASE WHEN t.%s = 'protein' THEN 'gene' ELSE 'signor:' || t.%s END", c, c);
    add(con, "signor.sqlite", org, "signaling", "signor", c(ty("TYPEA"), "t.id1", "t.name1"), c(ty("TYPEB"), "t.id2", "t.name2"),
        sign = "CASE WHEN t.EFFECT IS NULL THEN NULL WHEN t.EFFECT GLOB 'up-regulates*' THEN 1 WHEN t.EFFECT GLOB 'down-regulates*' THEN -1 ELSE 0 END",
        evidence = "t.MECHANISM");
  }
  if(org == "hsa" && "human" %in% tabs("drug.sqlite")){   # targets by symbol, onto the genes' nodes (the symbols kept as dorig)
    mp <- merge.map(con, org, "symbol");
    add(con, "drug.sqlite", "human", "drug_target", "drug", c("'drug'", "t.dbid", "t.dbname"), if(mp) merged("m", "t.symbol", "t.symbol", "'symbol'") else c("'symbol'", "t.symbol", "t.symbol"),
        info = "t.upid", join = if(mp) "LEFT JOIN temp.map_symbol m ON m.k = t.symbol" else "", dorig = if(mp) "CASE WHEN m.gid IS NOT NULL THEN t.symbol END" else "NULL");
  }
  for(t in grep(pre, tabs("tissue_filter.sqlite"), value = TRUE))
    add(con, "tissue_filter.sqlite", t, "expressed_in", paste0("tissue_", sub(pre, "", t)), c("'gene'", "t.Gene", "NULL"), c("'tissue'", "t.Tissue", "t.Tissue"), info = "t.\"Group\"");
  # tissue and cell-type networks
  if(org == "hsa" && "contexts" %in% tabs("contextNet.sqlite")){
    con2 <- dbConnect(SQLite(), f.in("contextNet.sqlite")); ctx <- dbGetQuery(con2, "SELECT source, tbl, label, edges FROM contexts ORDER BY rowid");
    srcs <- if(dbExistsTable(con2, "sources")) dbGetQuery(con2, "SELECT source, edges FROM sources") else NULL; dbDisconnect(con2);
    for(fam in unique(ctx$source)){ x <- ctx[ctx$source == fam, ]; add.ctx(con, "contextNet.sqlite", fam, "ppi", x, n.edges = x$edges) }
    if(!is.null(srcs)) dbWriteTable(con, "ctx_source", srcs, append = TRUE);
  }
  # coexpression networks: kg_<org>_ctx.sqlite
  cpath <- file.path(OUT, paste0("kg_", org, "_ctx.sqlite")); ctmp <- paste0(cpath, ".part"); cc <- NULL;
  ctxcon <- function(){ if(is.null(cc)) cc <<- new.kg(ctmp); cc };
  ct <- grep(pre, tabs("tissueCoex.sqlite"), value = TRUE);
  if(length(ct)) add.ctx(ctxcon(), "tissueCoex.sqlite", "tcoex", "coex", data.frame(tbl = ct, label = NA_character_), score = "t.correlation");
  ci <- grep(pre, tabs(paste0(org, "_immune.sqlite")), value = TRUE);
  if(length(ci)) add.ctx(ctxcon(), paste0(org, "_immune.sqlite"), "ccoex", "coex", data.frame(tbl = ci, label = NA_character_), score = "t.correlation");
  # self-check: links any reader of these sources expects
  chk <- function(sql, what) if(dbGetQuery(con, sql)$n < 1) stop("missing: ", what);
  if(org == "hsa" && dbGetQuery(con, "SELECT count(*) n FROM edge WHERE source = 'string'")$n > 1e5){   # the real files (not tools/test_kg.R's)
    chk("SELECT count(*) n FROM edge e JOIN node a ON a.nid = e.src JOIN node b ON b.nid = e.dst WHERE e.source = 'string' AND a.id = '1956' AND b.id = '2885' AND e.flag = 1", "EGFR - GRB2 (STRING, experimental)");
    chk("SELECT count(*) n FROM edge e JOIN node a ON a.nid = e.src JOIN node b ON b.nid = e.dst WHERE e.source = 'mir2gene' AND coalesce(e.sname, a.name) = 'hsa-miR-21-5p' AND coalesce(e.dname, b.name) = 'PDCD4' AND (e.flag & 1)", "miR-21-5p -> PDCD4 (miRTarBase)");
    chk("SELECT count(*) n FROM edge e JOIN node a ON a.nid = e.src WHERE e.source = 'trrust' AND coalesce(e.sname, a.name) = 'TP53'", "TP53's targets (TRRUST)");
    chk("SELECT count(*) n FROM edge_ctx x JOIN context c ON c.cid = x.cid WHERE c.source = 'tissuenet'", "TissueNet");
    chk("SELECT count(*) n FROM edge e JOIN node a ON a.nid = e.src WHERE e.source = 'rolland' AND a.type = 'gene' AND e.sorig GLOB '[A-Z]*'", "Rolland's proteins on gene nodes");
    chk("SELECT count(*) n FROM edge WHERE source = 'omnipath' AND sign = -1", "OmniPath's repressions (sign)");
  }
  # mir2gene's databases, as the flag bits
  m <- dbGetQuery(con, "SELECT sum((flag & 1) > 0) a, sum((flag & 2) > 0) b, sum((flag & 4) > 0) c FROM edge WHERE source = 'mir2gene'");
  if(!is.na(m$a)) dbWriteTable(con, "source", data.frame(source = c("mirtarbase", "tarbase", "mirecords"), rel = "mir_target", n_edges = unlist(m), lo = NA_integer_, hi = NA_integer_), append = TRUE);
  finish(con, path, tmp);
  if(!is.null(cc)) finish(cc, cpath, ctmp) else unlink(cpath);   # none: no stale one left
}

build.microbe <- function(){
  path <- file.path(OUT, "kg_microbe.sqlite"); tmp <- paste0(path, ".part"); con <- new.kg(tmp);
  cat("kg_microbe\n");
  for(db in c("agora", "embl")){
    f <- paste0("omicsnet_", db, ".sqlite");
    for(rk in intersect(c("phylum", "class", "order", "family", "genus", "species", "strain"), tabs(f))){
      att(con, f); tc <- if(rk %in% cols(con, rk)) rk else "taxname"; det(con);   # strain's column is taxname
      add(con, f, rk, "makes", db, c(sprintf("'taxon:%s'", rk), paste0("t.", q(tc)), paste0("t.", q(tc))), c("'vmh'", "t.metID", "t.metabolite"),
          score = "t.potential", flag = "t.ExcluUni");
    }
  }
  mt <- tabs("omicsnet_met.sqlite"); mk <- kegg.same(con);
  for(t in mt[!grepl("^[a-z]{3}_", mt) | sub("_.*", "", mt) %in% NOTORG]) add.met(con, t, t, mk);
  chk <- dbGetQuery(con, "SELECT count(*) n FROM edge e JOIN node a ON a.nid = e.src WHERE e.source = 'agora' AND a.type = 'taxon:species' AND a.id = 'Akkermansia muciniphila'")$n;
  if(chk < 1) stop("missing: Akkermansia muciniphila's AGORA metabolites");
  finish(con, path, tmp);
}

orgs <- function(){
  x <- c(sub("_.*", "", c(tabs("ppi.sqlite"), tabs("tf2gene.sqlite"), tabs("omicsnet_met.sqlite"), tabs("tissue_filter.sqlite"))),
         grep("^[a-z]{3}$", c(tabs("mir2gene.sqlite"), tabs("signor.sqlite")), value = TRUE));
  sort(setdiff(unique(x[grepl("^[a-z]{3}$", x)]), NOTORG));
}
todo <- if("all" %in% WHICH) c(orgs(), "microbe") else WHICH;
for(w in todo){ t0 <- Sys.time(); if(w == "microbe") build.microbe() else build.org(w); cat("  ", format(round(Sys.time() - t0)), "\n") }
