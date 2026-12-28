## util_hypothesis_graph.R
## Native graph analytics for the hypothesis-driven network build: igraph
## construction + topology (degree, betweenness) + community detection
## (walktrap) + connected-component decomposition + viewer-JSON / summary export.
## Deliberately separate from the DB lookups (util_hypothesis_net.R) and the
## network builders (util_hypothesis_ppi.R) so each concern lives in its own file.
## Part of absorbing OmicsNet's network pipeline into OmicsAnalyst natively.

## Build a simple undirected igraph from an edge data.frame (columns from, to).
omicsnet.build.igraph <- function(edges) {
  if (!requireNamespace("igraph", quietly = TRUE) || is.null(edges) || nrow(edges) == 0) return(NULL);
  e <- edges[!is.na(edges$from) & !is.na(edges$to) &
             nzchar(as.character(edges$from)) & nzchar(as.character(edges$to)) &
             as.character(edges$from) != as.character(edges$to), c("from", "to"), drop = FALSE];
  if (nrow(e) == 0) return(NULL);
  igraph::simplify(igraph::graph_from_data_frame(unique(e), directed = FALSE));
}

## Keep the largest connected component with >= min.size nodes.
omicsnet.graph.largest <- function(g, min.size = 3) {
  if (is.null(g)) return(NULL);
  comp <- igraph::components(g);
  if (max(comp$csize) < min.size) return(g);
  biggest <- which.max(comp$csize);
  igraph::induced_subgraph(g, which(comp$membership == biggest));
}

## Cap graph size for the viewer: always keep seed nodes, fill remaining slots
## with the highest-degree non-seed nodes, then re-take the largest component.
omicsnet.graph.cap <- function(g, seeds = character(0), maxNodes = 250) {
  if (is.null(g) || igraph::vcount(g) <= maxNodes) return(g);
  ids <- igraph::V(g)$name;
  deg <- igraph::degree(g);
  keep <- ids %in% seeds;
  rem <- maxNodes - sum(keep);
  if (rem > 0) {
    nonseed <- which(!keep);
    ord <- nonseed[order(deg[nonseed], decreasing = TRUE)];
    keep[utils::head(ord, rem)] <- TRUE;
  }
  omicsnet.graph.largest(igraph::induced_subgraph(g, which(keep)), 1);
}

## Hub filter: keep nodes with degree >= min.degree (seeds always kept), then
## re-take the largest component.
omicsnet.graph.filter.degree <- function(g, min.degree = 2, seeds = character(0)) {
  if (is.null(g)) return(NULL);
  deg <- igraph::degree(g);
  ids <- igraph::V(g)$name;
  keep <- deg >= min.degree | ids %in% seeds;
  if (sum(keep) == 0) return(g);
  omicsnet.graph.largest(igraph::induced_subgraph(g, which(keep)), 1);
}

## Minimum network: a minimal connected subnetwork that links the seeds -- a
## Steiner-tree approximation (MST over seed-pair shortest-path distances, then
## the union of the connecting shortest paths). Returns the largest component.
omicsnet.graph.minnetwork <- function(g, seeds = character(0)) {
  if (is.null(g)) return(NULL);
  ids <- igraph::V(g)$name;
  s <- intersect(seeds, ids);
  if (length(s) < 2) return(g);
  D <- igraph::distances(g, v = s, to = s);
  D[is.infinite(D)] <- NA;
  reach <- s[rowSums(!is.na(D)) > 1];
  if (length(reach) < 2) return(g);
  W <- D[reach, reach, drop = FALSE];
  W[is.na(W)] <- 0;
  sg <- igraph::graph_from_adjacency_matrix(W, mode = "undirected", weighted = TRUE, diag = FALSE);
  mst <- igraph::mst(sg);
  el <- igraph::as_edgelist(mst, names = TRUE);
  vset <- s;
  if (nrow(el) > 0) {
    for (i in seq_len(nrow(el))) {
      sp <- tryCatch(igraph::shortest_paths(g, from = el[i, 1], to = el[i, 2])$vpath[[1]],
                     error = function(e) NULL);
      if (!is.null(sp) && length(sp) > 0) vset <- union(vset, ids[as.integer(sp)]);
    }
  }
  omicsnet.graph.largest(igraph::induced_subgraph(g, which(ids %in% vset)), 1);
}

## Bottleneck filter: keep seeds + nodes whose normalized betweenness is at least
## the mean of the positive betweenness values, then the largest component.
omicsnet.graph.filter.betweenness <- function(g, seeds = character(0)) {
  if (is.null(g)) return(NULL);
  btw <- tryCatch(igraph::betweenness(g, normalized = TRUE), error = function(e) rep(0, igraph::vcount(g)));
  ids <- igraph::V(g)$name;
  pos <- btw[btw > 0];
  thr <- if (length(pos) > 0) mean(pos) else 0;
  keep <- btw >= thr | ids %in% seeds;
  if (sum(keep) == 0) return(g);
  omicsnet.graph.largest(igraph::induced_subgraph(g, which(keep)), 1);
}

## Prize-Collecting Steiner Forest approximation (native igraph; the PCSF package
## is not required). Treats seeds as terminals: within each component, connect the
## terminals via an MST over their shortest-path distances (a forest across
## components -- unreachable terminals are dropped, the "prize-collecting" part),
## then iteratively prune degree-1 non-seed leaves.
omicsnet.graph.pcsf <- function(g, seeds = character(0)) {
  if (is.null(g)) return(NULL);
  ids <- igraph::V(g)$name;
  s <- intersect(seeds, ids);
  if (length(s) < 2) return(g);
  comp <- igraph::components(g);
  vset <- character(0);
  for (ci in seq_len(comp$no)) {
    cs <- intersect(s, ids[comp$membership == ci]);
    if (length(cs) < 2) { vset <- union(vset, cs); next; }
    D <- igraph::distances(g, v = cs, to = cs);
    D[is.infinite(D)] <- 0;
    sg <- igraph::graph_from_adjacency_matrix(D, mode = "undirected", weighted = TRUE, diag = FALSE);
    mst <- igraph::mst(sg);
    el <- igraph::as_edgelist(mst, names = TRUE);
    vset <- union(vset, cs);
    if (nrow(el) > 0) for (i in seq_len(nrow(el))) {
      sp <- tryCatch(igraph::shortest_paths(g, from = el[i, 1], to = el[i, 2])$vpath[[1]],
                     error = function(e) NULL);
      if (!is.null(sp) && length(sp) > 0) vset <- union(vset, ids[as.integer(sp)]);
    }
  }
  h <- igraph::induced_subgraph(g, which(ids %in% vset));
  repeat {
    hids <- igraph::V(h)$name;
    hd <- igraph::degree(h);
    drop <- hids[hd <= 1 & !(hids %in% seeds)];
    if (length(drop) == 0 || igraph::vcount(h) <= length(s)) break;
    h <- igraph::induced_subgraph(h, which(!(hids %in% drop)));
  }
  h;
}

## Unified reduction dispatcher used by every network builder.
omicsnet.graph.reduce <- function(g, reduce = "none", min.degree = 2, seeds = character(0)) {
  if (is.null(g) || reduce == "none") return(g);
  switch(reduce,
    degree      = omicsnet.graph.filter.degree(g, min.degree, seeds),
    betweenness = omicsnet.graph.filter.betweenness(g, seeds),
    min         = omicsnet.graph.minnetwork(g, seeds),
    pcsf        = omicsnet.graph.pcsf(g, seeds),
    g);
}

## Node-level topology + community assignment for a graph.
omicsnet.graph.attrs <- function(g) {
  ids <- igraph::V(g)$name;
  deg <- igraph::degree(g);
  btw <- tryCatch(igraph::betweenness(g, normalized = TRUE), error = function(e) rep(0, igraph::vcount(g)));
  comm <- tryCatch(as.integer(igraph::membership(igraph::cluster_walktrap(g))),
                   error = function(e) rep(1L, igraph::vcount(g)));
  data.frame(id = ids, degree = as.integer(deg), between = round(as.numeric(btw), 4),
             community = comm, stringsAsFactors = FALSE);
}

## Write the viewer JSON (nodes carry degree/between/community/seed; edges source/target).
omicsnet.write.graphjson <- function(nodes, edges, path) {
  esc <- function(x) { x <- as.character(x); x[is.na(x)] <- ""; x <- gsub("\\\\", "\\\\\\\\", x); gsub("\"", "\\\\\"", x) }
  nstr <- if (nrow(nodes) > 0) paste0('{"id":"', esc(nodes$id), '","label":"', esc(nodes$label),
             '","group":"', esc(nodes$vgroup), '","degree":', nodes$degree,
             ',"between":', nodes$between, ',"seed":', nodes$seed, '}', collapse = ",") else "";
  estr <- if (nrow(edges) > 0) paste0('{"source":"', esc(edges$source), '","target":"', esc(edges$target), '"}', collapse = ",") else "";
  cat(paste0('{"nodes":[', nstr, '],"edges":[', estr, ']}'), file = path);
}

## Full export: compute attrs, write <file.nm>_net.json for the D3 viewer and a
## <file.nm>.csv node summary for the results table. Returns a small stats list.
omicsnet.graph.export <- function(g, file.nm, seeds = character(0), labels = NULL,
                                  type = "ppiNetwork", groups = NULL) {
  if (is.null(g) || igraph::vcount(g) == 0) return(NULL);
  attrs <- omicsnet.graph.attrs(g);
  ids <- attrs$id;
  lab <- if (!is.null(labels) && length(labels)) ifelse(ids %in% names(labels), labels[ids], ids) else ids;
  lab <- ifelse(is.na(lab) | !nzchar(lab), ids, lab);
  seedflag <- as.integer(ids %in% seeds);
  # node group for the viewer: explicit type map (bipartite partner nets) or community (PPI).
  grp <- if (!is.null(groups) && length(groups)) {
    ifelse(ids %in% names(groups), as.character(groups[ids]), "other");
  } else {
    paste0("c", attrs$community);
  };

  nodes <- data.frame(id = ids, label = as.character(lab), community = attrs$community,
                      degree = attrs$degree, between = attrs$between, seed = seedflag,
                      vgroup = grp, stringsAsFactors = FALSE);
  el <- igraph::as_edgelist(g, names = TRUE);
  edges <- if (nrow(el) > 0) data.frame(source = el[, 1], target = el[, 2], stringsAsFactors = FALSE)
           else data.frame(source = character(0), target = character(0));
  omicsnet.write.graphjson(nodes, edges, paste0(file.nm, "_net.json"));

  # node summary table, most-connected first
  tab <- data.frame(Node = nodes$label, Entrez = nodes$id, Degree = nodes$degree,
                    Betweenness = nodes$between, Community = nodes$community,
                    Seed = ifelse(nodes$seed == 1, "yes", ""), stringsAsFactors = FALSE);
  tab <- tab[order(-tab$Degree), , drop = FALSE];
  if (exists("omicsnet.store")) omicsnet.store(type, tab, file.nm) else utils::write.csv(tab, paste0(file.nm, ".csv"), row.names = FALSE);

  list(nodes = igraph::vcount(g), edges = igraph::ecount(g),
       communities = length(unique(attrs$community)));
}
