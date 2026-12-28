##################################################
## Cellular compartment layout for networks
## Ported from ProteoAnalyst (PrepareLocalizationNetwork / .paPrimaryCompartment):
## each protein is placed in one broad subcellular compartment from the
## <org>_localization.qs table (Main.location terms from UniProt / Human Protein
## Atlas), and the network is laid out as one cluster per compartment.
## Called from the network viewer's Layout menu ("Cellular compartment").
## Sourced on first use (RGraphUtils.updateCompartmentLayout), so it works in both
## the omics.analyst and the omics.net R sessions; uses only ppi.comps,
## current.net.nm, data.org and lib.path.
###################################################

# Compartments in display order, outside of the cell to inside, with colours. The
# last groups hold nodes without a compartment, split by molecule type.
.cl.compartments <- c(
  "Extracellular"                       = "#f781bf",
  "Cell surface & adhesion"             = "#377eb8",
  "Cytosol"                             = "#a65628",
  "Cytoskeleton"                        = "#4daf4a",
  "Endomembrane"                        = "#984ea3",
  "Mitochondria & metabolic organelles" = "#ff7f00",
  "Nucleus"                             = "#e41a1c",
  "Not annotated"                       = "#9e9e9e",
  "Metabolites"                         = "#c9a800",
  "miRNAs"                              = "#00a3b4",
  "Microbes"                            = "#607d8b",
  "SNPs"                                = "#4b0082"
)
.cl.cell.compartments <- names(.cl.compartments)[1:7]

# ---- Compartment assignment, verbatim from ProteoAnalyst graph_utils_general.R (renamed .cl.*) ----

# Map raw Broad.category values to the standard compartment names used in .cl.compartments.
.cl.normalizeBroadCategory <- function(categories) {
  known <- c(
    "Nucleus", "Cell surface & adhesion", "Cytoskeleton", "Endomembrane",
    "Mitochondria & metabolic organelles",
    "Cytosol", "Extracellular", "Unknown"
  )
  sapply(categories, function(cat) {
    if (is.na(cat) || !nzchar(trimws(cat))) return("Unknown")
    if (cat %in% known) return(cat)
    # keyword scan on the raw string (case-insensitive)
    lc <- tolower(cat)
    if (grepl("nucleus|nuclear|chromatin|chromosome|nucleolus|nucleoplasm", lc))
      return("Nucleus")
    if (grepl("cell membrane|plasma membrane|cell surface|cell junction|adherens|focal adhesion|tight junction|gap junction|synapt|postsynaptic|presynaptic", lc))
      return("Cell surface & adhesion")
    if (grepl("cytoskeleton|microtubule|actin|intermediate filament|spindle|centrosome|centriole", lc))
      return("Cytoskeleton")
    if (grepl("endoplasmic reticulum|golgi|lysosome|endosome|phagosome|autophagosom|vesicle|vacuole|peroxisome|melanosome", lc))
      return("Endomembrane")
    if (grepl("mitochondri|chloroplast|plastid|oxidative phosphorylation", lc))
      return("Mitochondria & metabolic organelles")
    if (grepl("secreted|extracellular|basement membrane|collagen|laminin|fibronectin|matrix|blood|serum|plasma protein", lc))
      return("Extracellular")
    if (grepl("cytoplasm|cytosol|cytoplasmic|ribosom|proteasome|stress granule|p-body", lc))
      return("Cytosol")
    return("Unknown")
  }, USE.NAMES = FALSE)
}

.cl.splitCompartmentValues <- function(x) {
  x <- as.character(x)
  if (length(x) == 0 || is.na(x) || !nzchar(trimws(x))) return(character(0))
  vals <- unlist(strsplit(x, "[;,]", perl = TRUE), use.names = FALSE)
  vals <- trimws(vals)
  vals <- vals[!is.na(vals) & nzchar(vals)]
  unique(vals)
}

.cl.primaryCompartment <- function(broad.category = NA_character_, main.location = NA_character_,
                                  cat.freq = NULL) {
  raw.locations <- .cl.splitCompartmentValues(main.location)
  raw.categories <- .cl.splitCompartmentValues(broad.category)
  # Main.location is the authoritative source for compartment membership;
  # Broad.category only fills in when no main location maps to a compartment
  # (e.g. callers that carry a precomputed category but no location strings).
  # term.cats keeps one entry PER raw location term (not unique) so that the
  # number of terms backing each compartment can act as an evidence count.
  term.cats <- .cl.normalizeBroadCategory(raw.locations)
  term.cats <- term.cats[!is.na(term.cats) & term.cats != "Unknown"]
  if (length(term.cats) == 0) {
    term.cats <- .cl.normalizeBroadCategory(raw.categories)
    term.cats <- term.cats[!is.na(term.cats) & term.cats != "Unknown"]
  }
  normalized.raw <- unique(term.cats)

  # Static specificity ladder: last-resort tie-break when no proteome-wide
  # frequency context is available (e.g. one-off calls outside a batch resolve).
  priority <- c(
    "Nucleus",
    "Mitochondria & metabolic organelles",
    "Cell surface & adhesion",
    "Endomembrane",
    "Cytoskeleton",
    "Extracellular",
    "Cytosol"
  )

  if (length(normalized.raw) <= 1) {
    primary <- if (length(normalized.raw) == 1) normalized.raw[1] else "Unknown"
  } else {
    # Two-tier placement heuristic for multi-compartment proteins.
    # Tier 1 (evidence dominance): the compartment backed by the most raw
    # Main.location terms wins, e.g. "nucleoplasm; nucleolus; cytosol"
    # -> Nucleus (2 terms) over Cytosol (1 term).
    # Tier 2 (informativeness): among tied compartments, the one that is
    # rarest across the proteome wins (inverse annotation frequency) --
    # near-ubiquitous annotations such as Cytoplasm/Nucleus carry less
    # positional information than e.g. Mitochondrion or Extracellular.
    # The full membership is preserved in all_categories for pie-node wedges.
    tb <- table(term.cats)
    winners <- names(tb)[tb == max(tb)]
    if (length(winners) == 1) {
      primary <- winners[1]
    } else if (!is.null(cat.freq)) {
      wf <- as.numeric(cat.freq[winners])
      wf[is.na(wf)] <- 0
      primary <- winners[which.min(wf)]
    } else {
      hit <- priority[priority %in% winners]
      primary <- if (length(hit) > 0) hit[1] else winners[1]
    }
  }

  all.categories <- unique(c(primary, normalized.raw))
  all.categories <- all.categories[!is.na(all.categories) & nzchar(all.categories)]
  if (length(all.categories) == 0) all.categories <- "Unknown"

  all.locations <- raw.locations
  if (length(all.locations) == 0) all.locations <- if (!is.na(main.location) && nzchar(as.character(main.location))) as.character(main.location) else "Unknown"

  list(
    primary = primary,
    display = primary,
    all_categories = paste(all.categories, collapse = "; "),
    all_locations = paste(all.locations, collapse = "; "),
    is_multi = length(setdiff(all.categories, "Unknown")) > 1
  )
}

.cl.resolveCompartmentAnnotations <- function(broad.categories, main.locations) {
  n <- max(length(broad.categories), length(main.locations))
  if (length(broad.categories) == 0) broad.categories <- rep(NA_character_, n)
  if (length(main.locations) == 0) main.locations <- rep(NA_character_, n)
  broad.categories <- rep(broad.categories, length.out = n)
  main.locations <- rep(main.locations, length.out = n)

  # Batch-level annotation frequency: how often each broad compartment is backed
  # by a Main.location term across all proteins in this call. Feeds the
  # inverse-frequency tie-break in .cl.primaryCompartment so tied placements go
  # to the less common (more informative) compartment.
  # Both per-element computations are pure functions of their inputs, so they are
  # evaluated once per distinct value / (category, location) pair and expanded
  # back to element order (match() keeps NA distinct from the string "NA").
  loc.uniq <- unique(main.locations)
  loc.cats <- lapply(seq_along(loc.uniq), function(k) {
    cc <- .cl.normalizeBroadCategory(.cl.splitCompartmentValues(loc.uniq[k]))
    cc[!is.na(cc) & cc != "Unknown"]
  })
  loc.code <- match(main.locations, loc.uniq)
  cat.freq <- table(unlist(loc.cats[loc.code], use.names = FALSE))
  if (length(cat.freq) == 0) cat.freq <- NULL

  pair.code <- (as.numeric(match(broad.categories, unique(broad.categories))) - 1) *
    length(loc.uniq) + loc.code
  pair.first <- which(!duplicated(pair.code))
  resolved.uniq <- lapply(pair.first, function(i) {
    .cl.primaryCompartment(broad.categories[i], main.locations[i], cat.freq = cat.freq)
  })
  resolved <- resolved.uniq[match(pair.code, pair.code[pair.first])]

  data.frame(
    primary = vapply(resolved, `[[`, character(1), "primary"),
    display = vapply(resolved, `[[`, character(1), "display"),
    all_categories = vapply(resolved, `[[`, character(1), "all_categories"),
    all_locations = vapply(resolved, `[[`, character(1), "all_locations"),
    is_multi = vapply(resolved, `[[`, logical(1), "is_multi"),
    stringsAsFactors = FALSE
  )
}

# Primary compartment per protein ("Unknown" is shown as "Not annotated").
.cl.primary.compartment <- function(main.location, broad.category) {
  r <- .cl.resolveCompartmentAnnotations(broad.category, main.location)
  p <- r$primary; p[is.na(p) | p == "Unknown"] <- "Not annotated"
  list(primary = p, all = gsub("Unknown", "Not annotated", r$all_categories, fixed = TRUE))
}

# Look up the compartment of every vertex of g: by Entrez ID (vertex name or an
# entrez attribute), else by gene symbol (label).
.cl.annotate <- function(g, org) {
  f <- paste0(org, "/", org, "_localization.qs")
  f <- if (exists(".oa.lib.file", mode = "function")) .oa.lib.file(f) else paste0(lib.path, f)
  n <- igraph::vcount(g)
  res <- list(primary = rep("Not annotated", n), all = rep("", n), location = rep("", n), found = FALSE)
  if (!file.exists(f)) return(res)
  loc <- qs::qread(f)
  ids <- as.character(igraph::V(g)$name)
  if (!is.null(igraph::V(g)$entrez)) {
    ez <- as.character(igraph::V(g)$entrez)
    ids[!is.na(ez) & nzchar(ez)] <- ez[!is.na(ez) & nzchar(ez)]
  }
  hit <- match(ids, as.character(loc$EntrezID))
  lbl <- igraph::V(g)$label
  if (!is.null(lbl)) {
    miss <- is.na(hit)
    hit[miss] <- match(toupper(as.character(lbl[miss])), toupper(as.character(loc$Gene.name)))
  }
  ok <- !is.na(hit)
  if (!any(ok)) return(res)
  pc <- .cl.primary.compartment(as.character(loc$Main.location[hit[ok]]), as.character(loc$Broad.category[hit[ok]]))
  res$primary[ok] <- pc$primary
  res$all[ok] <- pc$all
  res$location[ok] <- as.character(loc$Main.location[hit[ok]])
  res$found <- any(res$primary != "Not annotated")
  res
}

# Nodes without a compartment, grouped by molecule type (net.info of the knowledge
# network); proteins the table does not cover stay "Not annotated".
.cl.type.groups <- function(nms, primary) {
  if (!exists("net.info") || !is.list(net.info)) return(primary)
  na <- primary == "Not annotated"
  ids <- function(...) unlist(lapply(c(...), function(k) as.character(net.info[[k]])))
  primary[na & nms %in% ids("met.ids", "kncmpd.ids", "peak.ids")] <- "Metabolites"
  primary[na & nms %in% ids("mir.ids")] <- "miRNAs"
  primary[na & nms %in% ids("mic.ids")] <- "Microbes"
  primary[na & nms %in% ids("snp.ids")] <- "SNPs"
  primary
}

# Within each group, ProteoAnalyst's weighted Fruchterman-Reingold (temporary
# hub-spoke edges pull a compartment together), scaled to a unit disc.
.cl.local.layout <- function(g, idx, niter) {
  if (length(idx) == 1) return(matrix(0, 1, 2))
  sg <- igraph::induced_subgraph(g, idx)
  el <- igraph::as_edgelist(sg, names = FALSE)
  hub <- which.max(igraph::degree(sg))
  spokes <- cbind(hub, setdiff(seq_along(idx), hub))
  lg <- igraph::add_edges(igraph::make_empty_graph(length(idx), directed = FALSE), t(rbind(el, spokes)))
  set.seed(42)
  l <- igraph::layout_with_fr(lg, weights = c(rep(15, nrow(el)), rep(80, nrow(spokes))), niter = niter,
                              start.temp = sqrt(length(idx)) * 2, grid = "nogrid")
  l <- sweep(l, 2, colMeans(l))
  r <- max(sqrt(rowSums(l^2)))
  if (r > 0) l <- l / r
  l
}

# Group centres: start on a ring in .cl.compartments order (outside of the cell to
# inside), let a weighted FR on the group graph (weight = interactions between two
# groups) pull strongly linked compartments together, then push overlapping
# clusters apart. Radius of a cluster ~ sqrt(its size).
.cl.group.centres <- function(g, comp, groups) {
  k <- length(groups); rad <- sqrt(lengths(groups))
  if (k == 1) return(list(xy = matrix(0, 1, 2), rad = rad))
  ang <- 2 * pi * (seq_len(k) - 1) / k
  start <- cbind(cos(ang), sin(ang)) * sum(rad) / pi
  el <- igraph::as_edgelist(g, names = FALSE)
  ga <- comp[el[, 1]]; gb <- comp[el[, 2]]
  cross <- ga != gb
  xy <- start
  if (any(cross)) {
    pr <- table(paste(pmin(ga[cross], gb[cross]), pmax(ga[cross], gb[cross]), sep = "\r"))
    ends <- do.call(rbind, strsplit(names(pr), "\r", fixed = TRUE))
    gg <- igraph::graph_from_data_frame(data.frame(a = ends[, 1], b = ends[, 2]), directed = FALSE,
                                        vertices = data.frame(name = names(groups)))
    w <- as.numeric(pr) / max(pr)
    set.seed(42)
    l <- igraph::layout_with_fr(gg, coords = start, weights = 1 + 4 * w, niter = 500, grid = "nogrid")
    if (all(is.finite(l))) xy <- l
  }
  # overlap removal: clusters keep a gap of 0.9 x the larger radius (room for the labels)
  for (it in seq_len(500)) {
    moved <- FALSE
    for (i in seq_len(k - 1)) for (j in (i + 1):k) {
      d <- xy[j, ] - xy[i, ]; dist <- sqrt(sum(d^2))
      need <- rad[i] + rad[j] + 0.9 * max(rad[i], rad[j])
      if (dist < need) {
        if (dist < 1e-9) { d <- c(cos(i + j), sin(i + j)); dist <- 1 }
        shift <- (need - dist) / 2 * d / dist
        xy[i, ] <- xy[i, ] - shift; xy[j, ] <- xy[j, ] + shift
        moved <- TRUE
      }
    }
    if (!moved) break
  }
  list(xy = xy, rad = rad)
}

.cl.layout <- function(g, comp, levels = names(.cl.compartments)) {
  n <- igraph::vcount(g)
  xy <- matrix(0, n, 2)
  groups <- split(seq_len(n), factor(comp, levels = levels))
  groups <- groups[lengths(groups) > 0]
  niter <- if (n > 3000) 500 else if (n > 1000) 2000 else 5000
  cen <- .cl.group.centres(g, comp, groups)
  for (k in seq_along(groups)) {
    l <- .cl.local.layout(g, groups[[k]], niter)
    xy[groups[[k]], 1] <- cen$xy[k, 1] + l[, 1] * cen$rad[k]
    xy[groups[[k]], 2] <- cen$xy[k, 2] + l[, 2] * cen$rad[k]
  }
  xy
}

# A protein found in several compartments gets one copy in each of its other
# compartments (as in ProteoAnalyst), so every cluster shows all of its residents.
# Copies are separate vertices of an expanded graph that is laid out instead of g:
# an interaction is drawn in every compartment both partners share (between the
# copies there), or once between the main copies when they share none; "identity"
# links join a protein's main copy to its other copies.
.cl.expand <- function(g, group, comps) {
  n <- igraph::vcount(g)
  inst <- lapply(seq_len(n), function(i) unique(c(group[i], comps[[i]])))
  cp.of <- rep(seq_len(n), lengths(inst) - 1L)
  cp.comp <- unlist(lapply(inst, `[`, -1L))
  if (is.null(cp.comp)) cp.comp <- character(0)
  cp.key <- paste(cp.of, cp.comp, sep = "\r")
  at <- function(i, cp) ifelse(cp == group[i], i, n + match(paste(i, cp, sep = "\r"), cp.key))
  el <- igraph::as_edgelist(g, names = FALSE)
  parts <- lapply(seq_len(nrow(el)), function(r) {
    a <- el[r, 1]; b <- el[r, 2]
    sh <- intersect(inst[[a]], inst[[b]])
    if (length(sh) == 0) cbind(a, b) else cbind(at(a, sh), at(b, sh))
  })
  ex <- do.call(rbind, c(list(matrix(0L, 0, 2)), parts))
  ex <- rbind(ex, cbind(cp.of, n + seq_along(cp.of)))
  G <- igraph::make_empty_graph(n + length(cp.of), directed = FALSE)
  if (nrow(ex) > 0) G <- igraph::add_edges(G, t(ex))
  list(G = G, group = c(group, cp.comp), of = cp.of, comp = cp.comp)
}

#'Lay out the current network by cellular compartment
#'@param filenm JSON file to write: node positions plus each node's compartment(s) and colour,
#'and the positions of the copies of multi-compartment proteins
#'@return filenm, or "NA" when no node could be annotated
UpdateCompartmentLayout <- function(filenm) {
  g <- ppi.comps[[current.net.nm]]
  org <- if (exists("data.org") && !is.null(data.org) && nzchar(data.org)) data.org else "hsa"
  ann <- .cl.annotate(g, org)
  if (!ann$found) {
    current.msg <<- paste0("No subcellular localization is available for these nodes (organism: ", org, ").")
    return("NA")
  }
  nms <- igraph::V(g)$name
  n <- length(nms)
  group <- .cl.type.groups(nms, ann$primary)
  # every cell compartment of each protein, its main one first (pie wedges, copies)
  comps <- lapply(seq_len(n), function(i) {
    all <- if (nzchar(ann$all[i])) strsplit(ann$all[i], "; ", fixed = TRUE)[[1]] else character(0)
    all[all %in% .cl.cell.compartments]
  })
  ex <- .cl.expand(g, group, comps)
  xy <- .cl.layout(ex$G, ex$group)
  # same coordinate span as the viewer's other layouts
  span <- sqrt(34 * n^2)
  xy <- sweep(xy, 2, colMeans(xy))
  m <- max(abs(xy))
  if (m > 0) xy <- xy * span / m
  nodes <- lapply(seq_len(n), function(i) {
    list(id = nms[i], x = xy[i, 1], y = xy[i, 2], compartment = group[i],
         compartments = I(comps[[i]]), location = ann$location[i],
         color = unname(.cl.compartments[group[i]]))
  })
  copies <- lapply(seq_along(ex$of), function(k) {
    list(id = paste0(nms[ex$of[k]], "@@", ex$comp[k]), of = nms[ex$of[k]],
         x = xy[n + k, 1], y = xy[n + k, 2], compartment = ex$comp[k],
         color = unname(.cl.compartments[ex$comp[k]]))
  })
  present <- names(.cl.compartments)[names(.cl.compartments) %in% ex$group]
  legend <- lapply(present, function(cp) list(label = cp, color = unname(.cl.compartments[cp]),
                                              count = sum(group == cp),
                                              count_all = sum(ex$group == cp)))
  jsonlite::write_json(list(nodes = nodes, copies = copies, compartments = legend,
                            palette = as.list(.cl.compartments)),
                       filenm, auto_unbox = TRUE)
  return(filenm)
}

# Module colours, shared by this layout and the module map of the Network modules page (network_modules.js)
.cl.module.colors <- function(k) {
  head(c("#4e79a7", "#f28e2b", "#59a14f", "#e15759", "#76b7b2", "#edc948", "#b07aa1", "#ff9da7", "#9c755f",
         if (k > 9) grDevices::hcl.colors(k - 9, "Dark 3")), k)
}

#'Lay out the current network by network module (Layout menu "Network modules"): one circle per module of the
#'last Network modules run in this R session (.nm.last, util_network_modules.R), in module order, the other nodes
#'in a grey group; same JSON as UpdateCompartmentLayout (no copies: modules do not overlap), drawn by the same view.
#'@return filenm, or "NA" without a module run or when no node of this network is in a module
UpdateModuleLayout <- function(filenm) {
  g <- ppi.comps[[current.net.nm]]
  nms <- igraph::V(g)$name
  if (!exists(".nm.last") || !length(.nm.last$grp) || !any(nms %in% unlist(.nm.last$grp))) {
    current.msg <<- "Find this network's modules on the Network modules page first; they are then laid out here."
    return("NA")
  }
  mods <- names(.nm.last$grp)
  memb <- rep("Not in a module", length(nms))
  for (m in mods) memb[nms %in% .nm.last$grp[[m]]] <- m
  lv <- c(mods, "Not in a module")
  pal <- stats::setNames(c(.cl.module.colors(length(mods)), "#9e9e9e"), lv)
  xy <- .cl.layout(g, memb, lv)
  span <- sqrt(34 * length(nms)^2)   # same coordinate span as the viewer's other layouts
  xy <- sweep(xy, 2, colMeans(xy))
  if (max(abs(xy)) > 0) xy <- xy * span / max(abs(xy))
  desc <- stats::setNames(c(as.character(.nm.last$labels), ""), lv)
  nodes <- lapply(seq_along(nms), function(i) list(id = nms[i], x = xy[i, 1], y = xy[i, 2], compartment = memb[i],
                                                    compartments = I(character(0)), color = unname(pal[memb[i]])))
  present <- lv[lv %in% memb]
  legend <- lapply(present, function(m) list(label = m, desc = substr(desc[[m]], 1, 48), color = unname(pal[m]),
                                             count = sum(memb == m), count_all = sum(memb == m)))
  jsonlite::write_json(list(nodes = nodes, copies = list(), compartments = legend, palette = as.list(pal),
                            title = "Network module", groupWord = "modules",
                            note = "Modules from the Network modules page; label: its top pathway or members."),
                       filenm, auto_unbox = TRUE)
  return(filenm)
}

