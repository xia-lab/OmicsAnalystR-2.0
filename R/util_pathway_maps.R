##################################################
## Pathway maps of the last multiGSEA / MOGSA result (pathway.res.mat, pathway.res.db) for the pathway map viewer
## (Secure/viewer/KeggNetworkFullViewer.xhtml, kegg_network_full_viewer_cytoscape.js): KEGG maps (data/kegg_pws, KGML
## as JSON), Reactome diagrams (data/reactome_pws, tools/build_reactome_maps.R) and Human-GEM maps from Metabolic Atlas
## (data/metatlas_pws, tools/build_metatlas_maps.R, in the Reactome diagrams' format). Every measured feature is coloured
## by its change, the pathway's tested members or not.
## Sourced on demand (RDataUtils.pathwayMapRows / pathwayMapFeature).
##################################################

# Each result pathway's map id (hsa00010 / R-HSA-70171 / Pyruvate_metabolism), NA without one
.pm.ids <- function(db) {
  nm <- as.character(pathway.res.mat$Name)
  if (db == "kegg") {
    t <- readRDS(.oa.lib.file(paste0(data.org, "/kegg.rds")))$term
    k <- names(t)[match(nm, t)]
    return(ifelse(!is.na(k) & file.exists(.oa.lib.file(paste0("kegg_pws/json/ko", sub("^[a-z]+", "", k), ".json"))), k, NA))
  }
  if (!db %in% c("reactome", "metatlas") || data.org != "hsa") return(rep(NA_character_, length(nm)))   # human diagrams only
  if (db == "metatlas") { t <- readRDS(.oa.lib.file("hsa/metatlas.rds"))$term; return(names(t)[match(nm, t)]) }   # every set has its map
  ix <- RJSONIO::fromJSON(.oa.lib.file("reactome_pws/index.json"))
  g <- readRDS(.oa.lib.file("hsa/reactome.rds"))
  st <- names(g$sets)[match(nm, g$term)]                      # gene library: by stable id
  by.nm <- names(ix)[match(nm, vapply(ix, `[[`, "", 2))]      # metabolite-only sets: by name
  st[is.na(st)] <- by.nm[is.na(st)]
  ifelse(st %in% names(ix), st, NA)
}

# For the result pages' links: each pathway's map id, "" without one
PathwayMapIds <- function() {
  db <- if (exists("pathway.res.db")) pathway.res.db else ""
  if (is.null(pathway.res.mat) || !nrow(pathway.res.mat)) return(character(0))
  id <- if (db %in% c("kegg", "reactome", "metatlas")) .pm.ids(db) else rep(NA_character_, nrow(pathway.res.mat))
  ifelse(is.na(id), "", id)
}

# The result's pathways that have a map, for the viewer's table
.pm.rows <- function(db) {
  d <- pathway.res.mat; if (is.null(d) || !nrow(d)) return(NULL)
  id <- .pm.ids(db)
  lapply(which(!is.na(id)), function(i) list(setName = as.character(d$Name[i]), pathwayId = id[i], match = as.character(d$Hits[i]),
                                              pVal = signif(d$Pval[i], 3), impVal = signif(d$Padj[i], 3)))
}

# Each measured feature's change (largest |coef| over the layers), keyed by its id as the maps carry it: Entrez and KEGG
# compound; for KEGG maps also the orthology (KO) of the gene's symbol (its <org>_ko_sym.json), the KEGG boxes' ids
.pm.fc <- function(db) {
  full <- .PathwayFullLayers(); if (!length(full)) return(numeric(0))
  a <- do.call(rbind, lapply(full, function(f) data.frame(id = toupper(f$id), coef = f$coef, gene = .base.type(f$type) %in% c("rna_b", "prot"))))
  a <- a[order(-abs(a$coef)), ]; a <- a[!duplicated(a$id), ]
  fc <- setNames(signif(a$coef, 4), a$id)
  if (db == "kegg" && any(a$gene)) {
    f <- .oa.lib.file(paste0("kegg_pws/org/", data.org, "_ko_sym.json"))
    if (file.exists(f)) {
      ks <- RJSONIO::fromJSON(f)                                   # KO -> "SYM1;SYM2"
      sym <- strsplit(unname(ks), ";", fixed = TRUE)
      ko <- setNames(rep(names(ks), lengths(sym)), toupper(unlist(sym)))
      g <- a[a$gene, ]; s <- toupper(doEntrez2SymbolMapping(g$id)); k <- ko[s]
      g <- g[!is.na(k), ]; k <- k[!is.na(k)]; o <- !duplicated(k)   # a is sorted: each KO keeps its strongest gene
      fc <- c(fc, setNames(signif(g$coef[o], 4), k[o]))
    }
  }
  fc
}

# Reactome: what is measured inside each pathway, for the maps that draw smaller pathways as boxes (249 of the 1390 maps draw
# nothing else). By stable id: "measured/members/ids of the 6 most changed". fc is sorted, the most changed first (.pm.fc)
.pm.inside <- function(fc) {
  g <- readRDS(.oa.lib.file("hsa/reactome.rds")); m <- readRDS(.oa.lib.file("hsa/reactomem.rds"))   # genes by stable id, metabolites by name
  sets <- Map(c, g$sets, unname(m[as.character(g$term)]))
  hit <- match(unlist(sets, use.names = FALSE), names(fc))
  hit <- split(hit, factor(rep(names(sets), lengths(sets)), levels = names(sets)))
  out <- vapply(names(sets), function(s) { h <- sort(hit[[s]]); if (!length(h)) "" else paste(length(h), length(sets[[s]]), paste(names(fc)[head(h, 6)], collapse = ","), sep = "/") }, "")
  as.list(out[nzchar(out)])
}

# The viewer's start: {source, orgCode, rows, nodeFc, nodeLabel, inside (Reactome)}; "" when the last result's library has no maps
PathwayMapRows <- function() {
  db <- if (exists("pathway.res.db")) pathway.res.db else ""
  if (!db %in% c("kegg", "reactome", "metatlas") || is.null(pathway.res.mat)) return("")
  rows <- .pm.rows(db); if (!length(rows)) return("")
  fc <- .pm.fc(db)
  pathway.map.fc <<- fc
  g <- grep("^[0-9]+$", names(fc), value = TRUE)                   # the measured features' names, for the boxes' details:
  lab <- if (length(g)) setNames(doEntrez2SymbolMapping(g), g) else character(0)   # gene symbols, compound names
  cp <- grep("^C[0-9]{5}$", names(fc), value = TRUE)
  if (length(cp)) { cmp <- readRDS(.oa.lib.file("compound_db.rds")); cn <- as.character(cmp$name)[match(cp, cmp$kegg_id)]
    lab <- c(lab, setNames(cn, cp)[!is.na(cn) & nzchar(cn)]) }
  RJSONIO::toJSON(list(source = db, orgCode = data.org, rows = unname(rows), nodeFc = as.list(fc), nodeLabel = as.list(lab),
                       inside = if (db == "reactome") .pm.inside(fc) else list()))
}

# What the KEGG maps colour: the measured compounds and the KO of the measured genes, with their change
PathwayMapMatches <- function() {
  fc <- if (exists("pathway.map.fc")) pathway.map.fc else numeric(0)
  cp <- grepl("^C[0-9]{5}$", names(fc)); ko <- grepl("^K[0-9]{5}$", names(fc))
  RJSONIO::toJSON(list(compounds = as.list(fc[cp]), enzymes = lapply(as.list(fc[ko]), function(v) list(fc = v))))
}

# The layer feature behind a map id (Entrez or KEGG compound), for its box plot: c(dataset, row id, label), or
# character(0)
PathwayMapFeature <- function(id) {
  for (nm in names(mdata.all)[unlist(mdata.all) == 1]) {
    ds <- tryCatch(readDataset(nm), error = function(e) NULL); cr <- ds$comp.res
    if (is.null(cr) || !nrow(cr)) next
    raw <- as.character(cr$ids); e <- raw
    if (!is.null(ds$enrich_ids)) { hit <- raw %in% names(ds$enrich_ids); e[hit] <- as.character(ds$enrich_ids[raw[hit]]) }
    i <- match(toupper(id), toupper(e))
    if (!is.na(i)) return(c(nm, raw[i], if (!is.null(cr$label)) as.character(cr$label[i]) else raw[i]))
  }
  character(0)
}

## ---- the 3D overview's Pathway plane (overview3d.js): a KEGG map, Reactome diagram or Human-GEM map in the format of GetWikiPathway
## (util_wikipathways.R): boxes (type GeneProduct / Protein / Metabolite / Pathway, centre, size, shape, m: their features),
## shapes, labels, lines (pts, head: Arrow / mim-catalysis / mim-inhibition) and complexes, in the diagram's own units

# each data file's features by the ids the maps use: data.frame(f, id = row name, key = Entrez / KEGG compound, upper case)
.pd.features <- function() {
  do.call(rbind, lapply(names(mdata.all)[unlist(mdata.all) == 1], function(nm) {
    ds <- tryCatch(readDataset(nm), error = function(e) NULL); rn <- rownames(ds$data.proc)
    if (is.null(rn)) return(NULL)
    e <- rn; if (!is.null(ds$enrich_ids)) { hit <- rn %in% names(ds$enrich_ids); e[hit] <- as.character(ds$enrich_ids[rn[hit]]) }
    unique(data.frame(f = nm, id = c(rn, rn), key = toupper(c(e, rn)), stringsAsFactors = FALSE))
  }))
}

# a label in lines that fit a box w wide at font size fs
.pd.wrap <- function(s, w, fs) {
  n <- max(4, floor(w / (fs * 0.55)))
  vapply(s, function(x) paste(strwrap(x, n), collapse = "\n"), "", USE.NAMES = FALSE)
}

# the end of a line from a to the box b (centre, w, h): where it meets b's edge, so an arrowhead is not under the box
.pd.clip <- function(a, b, w, h) {
  d <- b - a; if (!any(d != 0)) return(b)
  t <- min(c(if (d[1] != 0) (w / 2 + 2) / abs(d[1]), if (d[2] != 0) (h / 2 + 2) / abs(d[2])), 1)
  b - d * t
}

.pd.line <- function(a, b, head = NA, tail = NA, dash = FALSE, color = "555555", bw = 0, bh = 0)
  list(pts = unname(rbind(a, if (bw > 0) .pd.clip(a, b, bw, bh) else b)), head = head, tail = tail, color = color, lw = 1,
       dash = dash, elbow = FALSE, h0 = FALSE)

# the diagram as JSON; its features kept in pathway.member.ids (per data file) for the layered data, as GetWikiPathway
.pd.json <- function(id, name, src, link, nodes, shapes, labels, edges, complexes, feats) {
  # labels too: KEGG's title box starts left of every node (hsa04110's at -14.5), so its text was cut off at the edge
  x0 <- min(c(nodes$x - nodes$w / 2, shapes$x - shapes$w / 2, labels$x - labels$w / 2)) - 12; y0 <- min(c(nodes$y - nodes$h / 2, shapes$y - shapes$h / 2, labels$y - labels$h / 2)) - 12
  nodes$x <- nodes$x - x0; nodes$y <- nodes$y - y0
  if (nrow(shapes)) { shapes$x <- shapes$x - x0; shapes$y <- shapes$y - y0 }
  if (nrow(labels)) { labels$x <- labels$x - x0; labels$y <- labels$y - y0 }
  edges <- lapply(edges, function(e) { e$pts <- sweep(e$pts, 2, c(x0, y0)); e })
  w <- max(c(nodes$x + nodes$w / 2, shapes$x + shapes$w / 2, labels$x + labels$w / 2)) + 12   # a label's x: its centre, as GPML's
  h <- max(c(nodes$y + nodes$h / 2, shapes$y + shapes$h / 2, labels$y + labels$h / 2)) + 12
  m <- .pd.match(nodes$ids, feats); nodes$ids <- NULL; nodes$m <- m
  all <- do.call(rbind, m)
  pathway.member.ids <<- if (is.null(all) || !nrow(all)) list() else split(all$id, all$f)
  as.character(jsonlite::toJSON(list(id = id, name = name, src = src, link = link, w = w, h = h, nodes = nodes, shapes = shapes,
                                     labels = labels, edges = edges, complexes = I(complexes)), auto_unbox = TRUE, na = "null", digits = 4))
}

.pd.match <- function(idsList, feats) lapply(idsList, function(ids) {
  k <- if (is.null(feats) || !length(ids)) NULL else feats[feats$key %in% toupper(ids), intersect(c("f", "id", "label", "fc", "fdr"), colnames(feats))]   # a meta-analysis': with their combined result
  if (is.null(k) || !nrow(k)) data.frame(f = character(0), id = character(0)) else k[!duplicated(k), , drop = FALSE]
})

.pd.nodes <- function(label, type, x, y, w, h, shape, fs, ids, g = NA_character_, bold = FALSE) {
  d <- data.frame(label = label, type = type, g = g, x = x, y = y, w = w, h = h, shape = shape, color = "333333",
                  fs = fs, bold = bold, stringsAsFactors = FALSE)
  d$ids <- ids; d
}

# KEGG map (data/kegg_pws/json/ko<number>.json, KGML): gene boxes by their orthology (KO) as the organism's genes
# (kegg_pws/org/<org>_ko_sym.json symbols -> Entrez), compound circles named beside them, map boxes; lines: each reaction
# substrate -> enzyme box -> product, the relations (activation, inhibition, ...) and the links to other maps
.pd.kegg <- function(id, feats) {
  j <- jsonlite::fromJSON(.oa.lib.file(paste0("kegg_pws/json/ko", sub("^[a-z]+", "", id), ".json")), simplifyVector = FALSE)
  sf <- .oa.lib.file(paste0("kegg_pws/org/", data.org, "_ko_sym.json"))
  ks <- if (file.exists(sf)) jsonlite::fromJSON(sf) else list()
  cmp <- readRDS(.oa.lib.file("compound_db.rds"))
  E <- Filter(function(e) !is.null(e$graphics$x) && e$type %in% c("ortholog", "gene", "enzyme", "compound", "map"), j$entries)
  kos <- function(nm) regmatches(nm, gregexpr("K[0-9]{5}", nm))[[1]]
  syms <- function(nm) { v <- unlist(ks[intersect(kos(nm), names(ks))]); if (length(v)) unique(unlist(strsplit(v, ";", fixed = TRUE))) else character(0) }
  gs <- unique(unlist(lapply(E, function(e) if (e$type != "compound") syms(e$name))))
  ent <- if (length(gs)) setNames(as.character(doGeneIDMapping(gs, data.org, "symbol")), gs) else character(0)
  num <- function(v) as.numeric(v %||% 0)
  rows <- lapply(E, function(e) {
    g <- e$graphics; x <- num(g$x); y <- num(g$y)
    if (e$type == "compound") {
      cid <- regmatches(e$name, regexpr("C[0-9]{5}", e$name)); nm <- as.character(cmp$name)[match(cid, cmp$kegg_id)]
      nm <- if (length(nm) && !is.na(nm)) nm else if (length(cid)) cid else (g$name %||% "")
      return(.pd.nodes(nm, "Metabolite", x, y, 10, 10, "Oval", 0, list(cid)))   # its name beside it (labels)
    }
    if (e$type == "map") {
      nm <- sub("^TITLE:", "", g$name %||% "")
      return(.pd.nodes(.pd.wrap(nm, num(g$width), 10), "Pathway", x, y, num(g$width), num(g$height), "RoundedRectangle", 10, list(character(0))))
    }
    s <- syms(e$name); nm <- if (length(s)) s[1] else sub("\\.\\.\\.$", "", g$name %||% "")
    .pd.nodes(nm, "GeneProduct", x, y, num(g$width), num(g$height), "Rectangle", 9, list(unname(ent[s][!is.na(ent[s])])))
  })
  nodes <- do.call(rbind, rows); eid <- vapply(E, function(e) as.character(e$id), "")
  title <- vapply(E, function(e) startsWith(e$graphics$name %||% "", "TITLE:"), TRUE)
  cpd <- nodes$type == "Metabolite"; nc <- sum(cpd)   # rep(): a map without compounds (Ribosome) gets no rows, not an error
  # a compound's name just right of its circle: a label's x is its centre (the drawing starts a left-aligned one at x - w / 2)
  lw <- 7 * nchar(nodes$label[cpd])
  labels <- data.frame(text = nodes$label[cpd], x = nodes$x[cpd] + nodes$w[cpd] / 2 + 2 + lw / 2, y = nodes$y[cpd], w = lw, h = rep(12, nc),
                       fs = rep(9, nc), color = rep("333333", nc), bold = rep(FALSE, nc), align = rep("Left", nc), stringsAsFactors = FALSE)
  if (any(title)) labels <- rbind(labels, data.frame(text = nodes$label[title], x = nodes$x[title], y = nodes$y[title],
                                                     w = nodes$w[title], h = 16, fs = 13, color = "333333", bold = TRUE, align = "Left"))
  at <- function(i) { k <- match(as.character(i), eid); if (is.na(k) || title[k]) NULL else k }
  pt <- function(k) c(nodes$x[k], nodes$y[k])
  edges <- list()
  for (r in j$reactions) {
    k <- at(r$id); if (is.null(k)) next
    for (s in r$substrates) { a <- at(s$id); if (!is.null(a)) edges[[length(edges) + 1]] <- .pd.line(pt(a), pt(k), tail = if (identical(r$type, "reversible")) "Arrow" else NA) }
    for (p in r$products) { b <- at(p$id); if (!is.null(b)) edges[[length(edges) + 1]] <- .pd.line(pt(k), pt(b), head = "Arrow", bw = nodes$w[b], bh = nodes$h[b]) }
  }
  for (r in j$relations) {
    a <- at(r$entry1); b <- at(r$entry2); if (is.null(a) || is.null(b) || identical(r$type, "ECrel")) next
    st <- vapply(r$subtypes %||% list(), function(z) as.character(z$name %||% ""), "")
    head <- if (any(st %in% c("inhibition", "repression"))) "mim-inhibition" else if (identical(r$type, "maplink") || any(st %in% c("binding/association", "dissociation"))) NA else "Arrow"
    edges[[length(edges) + 1]] <- .pd.line(pt(a), pt(b), head = head, dash = identical(r$type, "maplink") || any(st == "indirect effect"),
                                           bw = if (is.na(head)) 0 else nodes$w[b], bh = nodes$h[b])
  }
  keep <- !title; old <- which(keep)
  shapes <- data.frame(x = numeric(0), y = numeric(0), w = numeric(0), h = numeric(0))
  .pd.json(id, j$title %||% id, "KEGG", paste0("https://www.kegg.jp/pathway/", id), nodes[keep, , drop = FALSE], shapes,
           labels, edges, character(0), feats)
}

# Reactome diagram (data/reactome_pws, tools/build_reactome_maps.R); a pathway drawn in its parent's diagram: its own
# reactions and their participants only. Boxes as Reactome draws them, compartments behind, a small square for each
# reaction: inputs -> square -> outputs, catalysts (circle end), inhibitors (bar), activators (dashed arrow)
# db: reactome, or metatlas / microgem for the Human-GEM / microbial GEM maps (build_metatlas_maps.R, build_microgem_maps.R write them in this format)
.pd.reactome <- function(id, feats, db = "reactome") {
  ix <- jsonlite::fromJSON(.oa.lib.file(paste0(db, "_pws/index.json")), simplifyVector = FALSE)
  ent <- ix[[id]]; if (is.null(ent)) return("{}")
  d <- jsonlite::fromJSON(.oa.lib.file(paste0(db, "_pws/", ent[[1]], ".json")), simplifyVector = FALSE)
  rx <- d$rx
  if (ent[[1]] != id) { hl <- unlist(d$sub[[id]]); if (length(hl)) rx <- Filter(function(r) r$rid %in% hl, rx) }
  part <- unique(unlist(lapply(rx, function(r) c(r[["in"]], r$out, r$cat, r$inh, r$act))))
  N <- if (ent[[1]] != id) Filter(function(n) n$id %in% part, d$nodes) else d$nodes
  if (!length(N)) return("{}")
  kind <- vapply(N, `[[`, "", "k"); rc <- vapply(N, function(n) n$rc %||% "", "")
  w <- vapply(N, function(n) as.numeric(n$w), 0); lab <- vapply(N, function(n) n$l %||% "", "")
  nodes <- .pd.nodes(.pd.wrap(lab, w, 9), ifelse(kind == "c", "Metabolite", ifelse(kind == "p", "Pathway", "Protein")),
                     vapply(N, function(n) as.numeric(n$x), 0), vapply(N, function(n) as.numeric(n$y), 0), w,
                     vapply(N, function(n) as.numeric(n$h), 0), ifelse(kind == "c", "Oval", ifelse(grepl("^Complex", rc), "Rectangle", "RoundedRectangle")),
                     9, lapply(N, function(n) unlist(n$ids) %||% character(0)))
  nid <- vapply(N, `[[`, "", "id"); pt <- function(i) { k <- match(i, nid); if (is.na(k)) NULL else k }
  edges <- list(); sq <- list()
  for (r in rx) {
    p <- c(as.numeric(r$x), as.numeric(r$y)); sq[[length(sq) + 1]] <- p
    add <- function(ids, out, head = NA, dash = FALSE) for (i in unlist(ids)) { k <- pt(i); if (is.null(k)) next
      a <- c(nodes$x[k], nodes$y[k])
      edges[[length(edges) + 1]] <<- if (out) .pd.line(p, a, head = head, bw = nodes$w[k], bh = nodes$h[k]) else .pd.line(a, p, head = head, dash = dash) }
    add(r[["in"]], FALSE); add(r$out, TRUE, "Arrow"); add(r$cat, FALSE, "mim-catalysis")
    add(r$inh, FALSE, "mim-inhibition"); add(r$act, FALSE, "Arrow", TRUE)
  }
  bb <- c(min(nodes$x - nodes$w / 2), max(nodes$x + nodes$w / 2), min(nodes$y - nodes$h / 2), max(nodes$y + nodes$h / 2))
  cm <- Filter(function(c) c$x + c$w / 2 > bb[1] && c$x - c$w / 2 < bb[2] && c$y + c$h / 2 > bb[3] && c$y - c$h / 2 < bb[4], d$compartments)
  clipC <- function(c) { x1 <- max(c$x - c$w / 2, bb[1] - 20); x2 <- min(c$x + c$w / 2, bb[2] + 20); y1 <- max(c$y - c$h / 2, bb[3] - 20); y2 <- min(c$y + c$h / 2, bb[4] + 20)
    data.frame(x = (x1 + x2) / 2, y = (y1 + y2) / 2, w = x2 - x1, h = y2 - y1, shape = "RoundedRectangle", color = "D9C7A8", fill = "FBF7F0",
               lw = 2, rot = 0, double = FALSE, stringsAsFactors = FALSE) }
  shapes <- rbind(do.call(rbind, lapply(cm, clipC)),
                  do.call(rbind, lapply(sq, function(p) data.frame(x = p[1], y = p[2], w = 6, h = 6, shape = "Rectangle", color = "555555",
                                                                   fill = "FFFFFF", lw = 1, rot = 0, double = FALSE))))
  if (is.null(shapes)) shapes <- data.frame(x = numeric(0), y = numeric(0), w = numeric(0), h = numeric(0))
  labels <- if (length(cm)) do.call(rbind, lapply(cm, function(c) { s <- clipC(c)
    data.frame(text = c$l, x = s$x - s$w / 2 + 6 + 4 * nchar(c$l), y = s$y + s$h / 2 - 10, w = 8 * nchar(c$l), h = 14, fs = 12, color = "8A7350", bold = FALSE, align = "Left") }))   # x: its centre
    else data.frame(text = character(0), x = numeric(0), y = numeric(0), w = numeric(0))
  if (db == "microgem") return(.pd.json(id, ent[[2]], "Microbial GEM", "https://www.microbiomenet.com", nodes, shapes, labels, edges, character(0), feats))
  if (db == "metatlas") return(.pd.json(id, ent[[2]], "Human-GEM", paste0("https://metabolicatlas.org/explore/Human-GEM/gem-browser/subsystem/", tolower(id)),
                                        nodes, shapes, labels, edges, character(0), feats))
  .pd.json(id, ent[[2]], "Reactome", paste0("https://reactome.org/PathwayBrowser/#/", id), nodes, shapes, labels, edges, character(0), feats)
}

# the 3D overview: a passing KEGG, Reactome, Human-GEM or microbial GEM set's diagram, by the set's name; "{}" when it has none. feats: what the
# boxes are matched to (data.frame(f, id, key)); the data files' features by default, the stacked knowledge map's genes
# meta: a meta-analysis, the boxes matched to the combined result's features (util_meta_layered.R .meta3d.features)
GetPathwayDiagram <- function(lib, term, feats = NULL, meta = FALSE) {
  if (meta) {
    feats <- .meta3d.features()
    if (!exists("data.org") || is.null(data.org) || is.na(data.org) || data.org == "NA") {   # metabolites, no organism: the human maps
      had <- if (exists("data.org")) data.org else "NA"; data.org <<- "hsa"; on.exit(data.org <<- had)
    }
  } else if (is.null(feats)) feats <- .pd.features()
  if (lib == "kegg") {
    t <- readRDS(.oa.lib.file(paste0(data.org, "/kegg.rds")))$term; id <- names(t)[match(term, t)]
    if (is.na(id) || !file.exists(.oa.lib.file(paste0("kegg_pws/json/ko", sub("^[a-z]+", "", id), ".json")))) return("{}")
    return(.pd.kegg(id, feats))
  }
  if (lib == "microgem") { ix <- jsonlite::fromJSON(.oa.lib.file("microgem_pws/index.json"), simplifyVector = FALSE)   # microbial: any organism
    id <- names(ix)[match(term, vapply(ix, function(z) z[[2]], ""))]
    return(if (is.na(id)) "{}" else .pd.reactome(id, feats, "microgem")) }
  if (!lib %in% c("reactome", "metatlas") || data.org != "hsa") return("{}")
  if (lib == "metatlas") { t <- readRDS(.oa.lib.file("hsa/metatlas.rds"))$term; id <- names(t)[match(term, t)]
    return(if (is.na(id)) "{}" else .pd.reactome(id, feats, "metatlas")) }
  g <- readRDS(.oa.lib.file("hsa/reactome.rds")); id <- names(g$sets)[match(term, g$term)]
  if (is.na(id)) { ix <- jsonlite::fromJSON(.oa.lib.file("reactome_pws/index.json"), simplifyVector = FALSE)
    id <- names(ix)[match(term, vapply(ix, function(z) z[[2]], ""))] }
  if (is.na(id)) return("{}")
  .pd.reactome(id, feats)
}
