## util_hypothesis_net.R
## OmicsAnalyst-native cross-omics "predicted partners" for the hypothesis-driven
## flow. Reimplements, as self-contained native functions, the feature-list ->
## interaction-database lookups that previously lived only in the OmicsNetR
## engine (my.reg.enrich / Query*SQLite). This lets the omics.analyst R session
## predict cross-omics partners for an uploaded list WITHOUT loading OmicsNetR
## (the two engines collide), and is part of absorbing OmicsNet into OmicsAnalyst.
##
## Relies only on globals OmicsAnalystR already sets in-session: `sqlite.path`,
## `data.org`. Results are written to <file.nm>.csv (read by Java) and stashed in
## the dedicated global `omicsnet.netSet` (never the shared `dataSet`).

omicsnet.sqlite.file <- function(nm) {
  # sqlite.path is set by .init.sqlite.path() at omics.analyst load (server-aware:
  # /data/sqlite, /home/glassfish/sqlite, dev paths). If missing, re-init rather
  # than silently pointing at a developer's machine; error loudly if still unset.
  if (!exists("sqlite.path") || is.null(sqlite.path) || !nzchar(sqlite.path)) {
    if (exists(".init.sqlite.path")) try(.init.sqlite.path(), silent = TRUE);
  }
  if (!exists("sqlite.path") || is.null(sqlite.path) || !nzchar(sqlite.path)) {
    stop("omicsnet.sqlite.file: sqlite.path is not set; cannot locate interaction databases.");
  }
  if (exists(".oa.sqlite.file", mode = "function")) return(.oa.sqlite.file(nm));  # downloads it when standalone
  base <- sqlite.path;
  if (!grepl("/$", base)) base <- paste0(base, "/");
  paste0(base, nm);
}

omicsnet.org <- function() {
  if (exists("data.org") && !is.null(data.org) && nzchar(data.org)) data.org else "hsa";
}

## Generic "SELECT cols FROM table WHERE keycol IN (idvec)" with bound params.
omicsnet.query.in <- function(dbfile, table, keycol, idvec, cols) {
  if (!requireNamespace("RSQLite", quietly = TRUE)) {
    return(data.frame());
  }
  idvec <- unique(idvec[nzchar(idvec)]);
  if (length(idvec) == 0 || !file.exists(dbfile)) return(data.frame());
  con <- RSQLite::dbConnect(RSQLite::SQLite(), dbfile);
  on.exit(RSQLite::dbDisconnect(con));
  ph <- paste(rep("?", length(idvec)), collapse = ",");
  sql <- paste0("SELECT ", paste(cols, collapse = ","), " FROM ", table,
                " WHERE ", keycol, " IN (", ph, ")");
  tryCatch(RSQLite::dbGetQuery(con, sql, params = as.list(idvec)),
           error = function(e) { data.frame() });
}

omicsnet.store <- function(type, resTable, file.nm) {
  csv.nm <- paste0(file.nm, ".csv");
  utils::write.csv(resTable, file = csv.nm, row.names = FALSE);
  if (!exists("omicsnet.netSet") || is.null(omicsnet.netSet)) omicsnet.netSet <<- list();
  omicsnet.netSet[[type]] <<- list(table = resTable, type = type);
  invisible(1);
}

## Hand-build a {nodes,edges} JSON (no igraph / JSON-lib dependency) for a simple
## bipartite cross-omics graph: your input features on one side, predicted
## partners on the other. Written to <file.nm>_net.json for the D3 viewer.
omicsnet.write.netjson <- function(nodes, edges, path) {
  esc <- function(x) { x <- as.character(x); x[is.na(x)] <- ""; x <- gsub("\\\\", "\\\\\\\\", x); gsub("\"", "\\\\\"", x) }
  nstr <- if (nrow(nodes) > 0) paste0('{"id":"', esc(nodes$id), '","label":"', esc(nodes$label),
                                      '","group":"', esc(nodes$group), '","degree":', nodes$degree, '}', collapse = ",") else "";
  estr <- if (nrow(edges) > 0) paste0('{"source":"', esc(edges$source), '","target":"', esc(edges$target), '"}', collapse = ",") else "";
  cat(paste0('{"nodes":[', nstr, '],"edges":[', estr, ']}'), file = path);
}

## Build the network JSON from an edge data.frame. inGroup = your input features;
## partGroup = predicted partners. Keeps the top `topN` partners by degree so the
## graph stays readable.
omicsnet.netjson <- function(df, inIdCol, inLabCol, partIdCol, partLabCol, inGroup, partGroup, file.nm, topN = 60) {
  df <- df[!is.na(df[[partIdCol]]) & nzchar(as.character(df[[partIdCol]])) &
           !is.na(df[[inIdCol]]) & nzchar(as.character(df[[inIdCol]])), , drop = FALSE];
  if (nrow(df) == 0) return(invisible(0));
  deg <- sort(tapply(as.character(df[[inIdCol]]), as.character(df[[partIdCol]]),
                     function(x) length(unique(x))), decreasing = TRUE);
  keep <- names(utils::head(deg, topN));
  sub <- df[as.character(df[[partIdCol]]) %in% keep, , drop = FALSE];

  inId <- paste0("in_", as.character(sub[[inIdCol]]));
  partId <- paste0("pt_", as.character(sub[[partIdCol]]));
  gdeg <- tapply(partId, inId, function(x) length(unique(x)));
  pdeg <- tapply(inId, partId, function(x) length(unique(x)));

  gnodes <- unique(data.frame(id = inId, label = as.character(sub[[inLabCol]]), group = inGroup, stringsAsFactors = FALSE));
  gnodes$degree <- as.integer(gdeg[gnodes$id]);
  pnodes <- unique(data.frame(id = partId, label = as.character(sub[[partLabCol]]), group = partGroup, stringsAsFactors = FALSE));
  pnodes$degree <- as.integer(pdeg[pnodes$id]);
  nodes <- rbind(gnodes, pnodes);
  nodes <- nodes[!duplicated(nodes$id), , drop = FALSE];
  edges <- unique(data.frame(source = inId, target = partId, stringsAsFactors = FALSE));
  omicsnet.write.netjson(nodes, edges, paste0(file.nm, "_net.json"));
  invisible(1);
}

## -- gene list -> other predicted cross-omics partners (TF / metabolite / drug) --

omicsnet.gene.db <- function() paste0(omicsnet.org(), "_genes.sqlite");

## Entrez -> official symbol via <org>_genes.sqlite (table `entrez`: gene_id, symbol).
omicsnet.entrez2symbol <- function(entrez.vec) {
  res <- omicsnet.query.in(omicsnet.sqlite.file(omicsnet.gene.db()), "entrez", "gene_id", entrez.vec,
                      c("gene_id", "symbol"));
  if (nrow(res) == 0) return(stats::setNames(character(0), character(0)));
  stats::setNames(res$symbol, res$gene_id);
}

## Group an edge table by partner, count linked input genes, list example symbols.
omicsnet.summarize <- function(df, geneCol, idCol, nameCol, file.nm, type) {
  df <- df[!is.na(df[[idCol]]) & nzchar(as.character(df[[idCol]])), , drop = FALSE];
  if (nrow(df) == 0) return(0);
  symCol <- if ("symbol" %in% names(df)) "symbol" else geneCol;
  agg <- do.call(rbind, lapply(split(df, df[[idCol]]), function(d) {
    syms <- unique(as.character(d[[symCol]])[nzchar(as.character(d[[symCol]]))]);
    data.frame(
      Partner = as.character(d[[nameCol]][1]),
      Id = as.character(d[[idCol]][1]),
      Your_genes_linked = length(unique(d[[geneCol]])),
      Example_genes = paste(utils::head(syms, 8), collapse = ", "),
      stringsAsFactors = FALSE);
  }));
  agg <- agg[order(-agg$Your_genes_linked), , drop = FALSE];
  omicsnet.store(type, agg, file.nm);
  return(1);
}
