##################################################
## R scripts for OmicsAnalyst
## Description: the knowledge graph's reader. Every molecular link the app reads (protein interactions, TF and miRNA
##   targets, enzymes and compounds, signaling, drugs, tissue expression, tissue and cell-type networks, the metabolites
##   microbes make) is in kg_<org>.sqlite or kg_microbe.sqlite (tools/build_kg.R): one node + edge schema, an edge per
##   row of the source table it came from, in that table's order, so a reader gets what its old query got. The
##   coexpression networks are in kg_<org>_ctx.sqlite (.kgdb.at sends their reads there).
##################################################

.kgdb.cons <- new.env();

# the open connection to an organism's file ("microbe": kg_microbe); NULL when it is not there
.kgdb.con <- function(org){
  con <- .kgdb.cons[[org]];
  if(is.null(con) || !DBI::dbIsValid(con)){
    nm <- paste0("kg_", org, ".sqlite");
    f <- if(exists(".oa.sqlite.file", mode = "function")) .oa.sqlite.file(nm) else paste0(sqlite.path, nm);   # an OmicsNetR-only session
    if(!file.exists(f)) return(NULL);
    con <- DBI::dbConnect(RSQLite::SQLite(), f, flags = RSQLite::SQLITE_RO);
    assign(org, con, envir = .kgdb.cons);
  }
  con;
}

# the file a source's links are in: "<org>_ctx" (kg_<org>_ctx.sqlite) for the coexpression networks (DifferentialNet,
# retired 2026-12: TissueNet answers the same question from the same GTEx data)
.kgdb.at <- function(org, source) if(source %in% c("tcoex", "ccoex")) paste0(org, "_ctx") else org;

# An old table's place in the graph: "<org>_<db>" -> (org, db); omicsnet_met's microbial tables (ko_, agora_, embl_,
# microbiome_, keggp) -> ("microbe", the table)
.kgdb.table <- function(t){
  o <- sub("_.*", "", t);
  if(grepl("^[a-z]{3}_", t) && !o %in% c("ko", "agora", "embl", "microbiome")) list(org = o, source = sub("^[a-z]{3}_", "", t)) else list(org = "microbe", source = t);
}

# The edges of one source, in its rows' order: sid, sname, stype (the row's first end: its id, its label, the node type),
# did, dname, dtype, score, sign, flag, evidence, info (tools/build_kg.R says what each source keeps there); cscore with
# ctx (a context's cid: only its links, with their score there). key: "row", the id the source row has (a UniProt
# accession, a drug target's symbol), or "node", the graph's (their gene's Entrez id). ids: the seeds, matched by that
# id or (by = "name") by the row's label, at side "src", "dst", "either" or "both" ends. where: more SQL on e (the
# edge), a (src node), b (dst node). NULL when the organism has no file.
.kgdb.edges <- function(org, source, ids = NULL, side = "either", by = "id", where = NULL, ctx = NULL, key = "row"){
  org <- .kgdb.at(org, source); con <- .kgdb.con(org);
  if(is.null(con)) return(NULL);
  k <- function(x, n) if(key == "row") sprintf("coalesce(e.%sorig, %s.id)", x, n) else paste0(n, ".id");
  sel <- sprintf("SELECT %s sid, coalesce(e.sname, a.name) sname, a.type stype, %s did, coalesce(e.dname, b.name) dname, b.type dtype, e.score, e.sign, e.flag, e.evidence, e.info",
                 k("s", "a"), k("d", "b"));
  from <- "FROM edge e JOIN node a ON a.nid = e.src JOIN node b ON b.nid = e.dst";
  w <- c("e.source = :source", where); p <- list(source = source);
  s <- .kgdb.sources(org); s <- s[s$source == source & !is.na(s$lo), , drop = FALSE];
  if(is.null(ids) && nrow(s)){   # the whole source: its rows' range, read in order (+: not through the source index)
    w[1] <- "+e.source = :source AND e.eid BETWEEN :lo AND :hi"; p$lo <- min(s$lo); p$hi <- max(s$hi);
  }
  if(!is.null(ctx)){ sel <- paste0(sel, ", x.score cscore"); from <- paste(from, "JOIN edge_ctx x ON x.eid = e.eid"); w <- c(w, "x.cid = :cid"); p$cid <- as.integer(ctx) }
  if(!is.null(ids)){
    ids <- unique(as.character(ids[!is.na(ids)]));
    DBI::dbWriteTable(con, "kgdb_ids", data.frame(v = ids, stringsAsFactors = FALSE), temporary = TRUE, overwrite = TRUE);
    m <- if(by == "name") "SELECT nid FROM alias WHERE alias IN (SELECT v FROM temp.kgdb_ids)"
         else "SELECT nid FROM node WHERE id IN (SELECT v FROM temp.kgdb_ids) UNION SELECT nid FROM xref WHERE id IN (SELECT v FROM temp.kgdb_ids)";
    s <- sprintf("e.src IN (%s)", m); d <- sprintf("e.dst IN (%s)", m);
    w <- c(w, switch(side, src = s, dst = d, both = paste(s, "AND +", d), either = sprintf("(%s OR %s)", s, d)));   # +: else SQLite probes edge_ssd per src x dst pair (5000 ids: 30 s -> 0.1 s)
  }
  r <- DBI::dbGetQuery(con, paste(sel, from, "WHERE", paste(w, collapse = " AND "), "ORDER BY e.eid"), params = p);
  if(!is.null(ids)){   # a node found by a label or id that its other rows do not carry
    hs <- (if(by == "name") r$sname else r$sid) %in% ids; hd <- (if(by == "name") r$dname else r$did) %in% ids;
    r <- r[switch(side, src = hs, dst = hd, both = hs & hd, either = hs | hd), , drop = FALSE];
  }
  r$sid[r$sid == "\001"] <- NA; r$did[r$did == "\001"] <- NA;   # a row without an id (tools/build_kg.R)
  rownames(r) <- NULL;
  r;
}

# the sources an organism's files hold (source, rel, n_edges, lo, hi: the eid range in its file; mir2gene's databases by
# name), read once; NULL without the main file
.kgdb.sources <- function(org){
  one <- function(f){ k <- paste0(f, ":sources");
    if(is.null(.kgdb.cons[[k]])){ con <- .kgdb.con(f); if(is.null(con)) return(NULL); assign(k, DBI::dbGetQuery(con, "SELECT source, rel, n_edges, lo, hi FROM source"), envir = .kgdb.cons) }
    .kgdb.cons[[k]] };
  s <- one(org);
  if(is.null(s)) NULL else rbind(s, one(paste0(org, "_ctx")));
}

# the tissue and cell-type networks (cid, source, tbl, label, n_edges), in their source's order; family: one source's
# (without: the main file's, TissueNet's and PINNACLE's)
.kgdb.ctx <- function(org, family = NULL){
  con <- .kgdb.con(if(is.null(family)) org else .kgdb.at(org, family));
  if(is.null(con)) return(NULL);
  if(is.null(family)) DBI::dbGetQuery(con, "SELECT cid, source, tbl, label, n_edges FROM context ORDER BY cid")
  else DBI::dbGetQuery(con, "SELECT cid, source, tbl, label, n_edges FROM context WHERE source = ? ORDER BY cid", params = list(family));
}

# contextNet's per-source counts of distinct links (the tissue networks' test, .kg.tnet): source, edges; NULL without
.kgdb.ctx.sources <- function(org){
  con <- .kgdb.con(org);
  if(is.null(con)) NULL else DBI::dbGetQuery(con, "SELECT source, edges FROM ctx_source");
}

# The tissue and cell-type networks of an organism's tissue tests and link colours (.kg.tnet, GetLinkContexts): protein
# links active in a tissue (TissueNet v.3) or a cell type (PINNACLE), genes co-expressed in a tissue (iNetModels) or a
# mouse immune cell type (Immuno-Navigator)
.kgdb.ctx.use <- list(hsa = c("tissuenet", "pinnacle", "tcoex"), mmu = "ccoex");
# the coexpression networks' names (their files carry none), as the knowledge network page's menus (ListUploadBean)
.kgdb.coex.labels <- c(
  tcoex = c(hsa_1 = "Adipose (subcutaneous)", hsa_2 = "Adipose (visceral)", hsa_3 = "Adrenal gland", hsa_4 = "Artery (aorta)",
    hsa_5 = "Artery (coronary)", hsa_6 = "Artery (tibial)", hsa_7 = "Brain (amygdala)", hsa_8 = "Brain (anterior cingulate cortex, BA24)",
    hsa_9 = "Brain (caudate, basal ganglia)", hsa_10 = "Brain (cerebellar hemisphere)", hsa_11 = "Brain (cerebellum)", hsa_12 = "Brain (cortex)",
    hsa_13 = "Brain (frontal cortex)", hsa_14 = "Brain (hippocampus)", hsa_15 = "Brain (hypothalamus)", hsa_16 = "Brain (nucleus accumbens, basal ganglia)",
    hsa_17 = "Brain (putamen, basal ganglia)", hsa_18 = "Brain (spinal cord, cervical c-1)", hsa_19 = "Brain (substantia nigra)",
    hsa_20 = "Breast mammary tissue", hsa_21 = "Colon (sigmoid)", hsa_22 = "Colon (transverse)", hsa_23 = "Esophagus (gastroesophageal junction)",
    hsa_24 = "Esophagus (mucosa)", hsa_25 = "Esophagus (muscularis)", hsa_26 = "Heart (atrial appendage)", hsa_27 = "Heart (left ventricle)",
    hsa_28 = "Liver", hsa_29 = "Lung", hsa_30 = "Minor salivary gland", hsa_31 = "Skeletal muscle", hsa_32 = "Nerve (tibial)", hsa_33 = "Ovary",
    hsa_34 = "Pancreas", hsa_35 = "Pituitary", hsa_36 = "Prostate", hsa_37 = "Skin (suprapubic)", hsa_38 = "Skin (lower leg)",
    hsa_39 = "Small intestine (terminal ileum)", hsa_40 = "Spleen", hsa_41 = "Stomach", hsa_42 = "Testis", hsa_43 = "Thyroid", hsa_44 = "Uterus",
    hsa_45 = "Vagina", hsa_46 = "Whole blood"),
  ccoex = c(mmu_1 = "CD4 T cells", mmu_2 = "Macrophages", mmu_3 = "Mature B cells", mmu_4 = "CD8 T cells", mmu_5 = "Regulatory T cells",
    mmu_6 = "Hematopoietic stem cells", mmu_7 = "Conventional dendritic cells", mmu_8 = "Pre-B cells", mmu_9 = "Granulocyte-macrophage progenitors",
    mmu_10 = "Common myeloid progenitors", mmu_11 = "Mature NK cells", mmu_12 = "Double positive cells", mmu_13 = "Mast cells",
    mmu_14 = "Type 1 helper T cells", mmu_15 = "Memory T cells", mmu_16 = "Monocytes", mmu_17 = "Common lymphoid progenitors",
    mmu_18 = "Type 2 helper T cells", mmu_19 = "Plasmacytoid dendritic cells", mmu_20 = "Pro-B cells", mmu_21 = "Megakaryocyte-erythroid progenitors",
    mmu_22 = "Natural killer T cells", mmu_23 = "Common dendritic cell progenitors", mmu_24 = "Multipotent progenitor cells"));

# Those networks of an organism, from both its files: .kgdb.ctx's columns (labels filled), at (the file) and U (the
# source's distinct links: contextNet's counts, or a coexpression family's edges, each stored once); NULL when none
.kgdb.ctx.all <- function(org){
  x <- do.call(rbind, lapply(.kgdb.ctx.use[[org]], function(f){ d <- .kgdb.ctx(org, f); if(!is.null(d) && nrow(d)) cbind(d, at = .kgdb.at(org, f), stringsAsFactors = FALSE) }));
  if(is.null(x)) return(NULL);
  k <- paste(x$source, x$tbl, sep = "."); x$label <- ifelse(is.na(x$label), unname(.kgdb.coex.labels[k]), x$label);
  u <- rbind(.kgdb.ctx.sources(org), .kgdb.query(paste0(org, "_ctx"), "SELECT source, n_edges edges FROM source"));
  x$U <- if(is.null(u)) NA_real_ else u$edges[match(x$source, u$source)];
  x;
}

# The links among ids (both ends) in every network of the families (of one file): cid, sid, did, one row per row of the
# context's source table, in its order
.kgdb.ctx.links <- function(org, ids, families){
  con <- .kgdb.con(.kgdb.at(org, families[1]));
  if(is.null(con)) return(NULL);
  DBI::dbWriteTable(con, "kgdb_ids", data.frame(v = unique(as.character(ids)), stringsAsFactors = FALSE), temporary = TRUE, overwrite = TRUE);
  DBI::dbWriteTable(con, "kgdb_fam", data.frame(v = families, stringsAsFactors = FALSE), temporary = TRUE, overwrite = TRUE);
  m <- "SELECT nid FROM node WHERE id IN (SELECT v FROM temp.kgdb_ids)";
  DBI::dbGetQuery(con, paste("SELECT x.cid, a.id sid, b.id did FROM edge e JOIN edge_ctx x ON x.eid = e.eid JOIN node a ON a.nid = e.src JOIN node b ON b.nid = e.dst",
                             "WHERE e.source IN (SELECT v FROM temp.kgdb_fam) AND e.src IN (", m, ") AND +e.dst IN (", m, ") ORDER BY x.rowid"));   # +: as in .kgdb.edges
}

# a query of its own on an organism's file (e = edge, node, edge_ctx, context, ...); NULL without the file
.kgdb.query <- function(org, sql, params = NULL){
  con <- .kgdb.con(org);
  if(is.null(con)) NULL else DBI::dbGetQuery(con, sql, params = params);
}
