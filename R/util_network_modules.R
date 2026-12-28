##################################################
## R script for OmicsAnalyst
## Description: modules of the knowledge network (Secure/omicsnet/NetworkModules.xhtml), summarized like the
##   factors of an integration (util_factor_atlas.R):
##   1. partners: of the database partners the builder added around the seeds, keep the connectors of a prize-collecting
##      Steiner forest joining the seeds, with Omics Integrator 2's hub penalty and specificity (first-order expansion
##      otherwise brings in every hub's neighbourhood); currency metabolites and polyubiquitin dropped;
##   2. modules by Leiden (modularity) on the database edges alone, consensus over runs with 20% of the edges dropped,
##      the resolution that gives the most reproducible modules. The data are kept out of the clustering so that they
##      test the modules (weighting edges by |r| in the data neither raised nor lowered how many modules co-vary: COVID
##      example 22% vs 36% of modules, the unweighted one higher);
##   3. per module: members per layer, seeds vs partners, co-variation of its members in the data (with the comparison,
##      covariates and hidden factors removed, .nm.resid) against degree-matched node sets, a per-sample score
##      (first principal component per layer, averaged over layers) tested against the metadata and the
##      per-sample quality measures, and pathways by over-representation (hypergeometric) against the database
##      neighbourhood of the network, as annotation (a module is a dense part of the network, so pathway-rich by construction).
##   Overall: database links among the features against random measured molecules of the same kind and degrees (.nm.links). A
##   module shows where features sit in the known network, it is not tested as a cluster: tightness against modules
##   found on rewired networks called 12-88% of modules from random features significant (benchmark 2026-11-12).
## Reads the network the builder left in this R session (overall.graph, omics.net, net.info, expr.vec;
## OmicsNetR NetworkUtils.R) and the layers (readDataset); uses the factor atlas helpers (.fa.*).
###################################################

# currency metabolites (Huss & Holme 2007): cofactors and carriers that link most reactions; as in util_sysgen.R plus
# the common cofactors (water, ATP/ADP/AMP, NAD(P)(H), CoA, phosphate, pyrophosphate, CO2, H+, NH3, O2, H2O2, SAM/SAH,
# GTP/GDP, UTP/UDP, FAD(H2)) and generic classes (protein, fatty acid, carboxylic acid, thiol)
.nm.currency <- c("C00001", "C00002", "C00003", "C00004", "C00005", "C00006", "C00007", "C00008", "C00009", "C00010",
                  "C00011", "C00013", "C00014", "C00015", "C00016", "C00017", "C00019", "C00020", "C00021", "C00027",
                  "C00035", "C00044", "C00060", "C00075", "C00080", "C00145", "C00162", "C01352");
# polyubiquitin (UBC, UBB; Entrez): tagged onto thousands of proteins in interaction databases, so it joins unrelated
# proteins into one module (COVID example: UBC carried 62% of the largest module's links); left out like currency metabolites
.nm.promiscuous <- c("7316", "7314");

# Returns 1 when written, 0 without a network. Seeded, so the same network and data give the same modules.
# seedCol: the metadata column of the comparison that chose the seeds (none for other seeds); its link is expected.
# token: the page's id for this run; each step is written to network_modules_progress.txt as "<token> <step>" for the
# page to poll (it reads the file directly, so not blocked by the R lock this request holds).
GenerateNetworkModules <- function(filenm, covs = "", resolution = "auto", seedCol = "", token = ""){
  step <- function(i) if(nzchar(token)) try(writeLines(paste(token, i), "network_modules_progress.txt"), silent = TRUE);
  step(1);
  old <- if(exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL;
  on.exit(if(!is.null(old)) assign(".Random.seed", old, envir = globalenv()), add = TRUE);
  set.seed(1);
  if(!exists("overall.graph") || !inherits(overall.graph, "igraph") || igraph::vcount(overall.graph) < 5) return(0);
  g0 <- igraph::simplify(igraph::as_undirected(overall.graph));
  ids <- igraph::V(g0)$name;
  seeds <- if(exists("expr.vec") && length(names(expr.vec))) intersect(names(expr.vec), ids) else character();
  if(length(seeds) < 3) return(.nm.write(filenm, list(reason = "The network has fewer than 3 of your features (seeds).")));
  type <- .nm.types(ids);
  label <- .nm.labels(ids);

  # 1. currency metabolites out, then partners: the connectors of a Steiner forest joining the seeds;
  #    reused while the network and the seeds are the same (a change of resolution or covariates)
  cur <- ids[(type == "metabolite" & ids %in% .nm.currency) | (type %in% c("gene", "protein", "TF") & ids %in% .nm.promiscuous)];
  # the whole input list: past the top 500 the builder queried, features are in the network only when they touch one of those
  full <- if(exists("dataSet") && length(dataSet$seed)) unique(unlist(lapply(dataSet$seed, rownames))) else seeds;
  key <- paste(igraph::vcount(g0), igraph::ecount(g0), sum(nchar(ids)), paste(sort(seeds), collapse = ","), paste(sort(full), collapse = ","), "nm17");
  cache <- if(file.exists("network_modules_cache.rds")) tryCatch(readRDS("network_modules_cache.rds"), error = function(e) NULL) else NULL;   # step 1: partners
  if(!is.null(cache) && identical(cache$key, key)){
    g <- cache$g; part <- cache$part; bgdeg <- cache$bgdeg; links <- cache$links;
  } else {
    # the builder's network has only the database edges that touch a seed: a partner's degree there is its number of
    # seeds and partner-partner edges are missing. The database's own edges of every node of it give each its true
    # degree; the test runs on that, partners are still the builder's (first-order).
    tp <- c(start = proc.time()[["elapsed"]]);
    bg <- .nm.background(g0); tp["background"] <- proc.time()[["elapsed"]];
    G <- igraph::delete_vertices(bg$g, intersect(cur, igraph::V(bg$g)$name));
    first <- setdiff(ids, cur);
    # prizes: the features' values (log fold changes) over their median; equal when they have none
    v <- abs(suppressWarnings(as.numeric(expr.vec[seeds]))); v[!is.finite(v) | v == 0] <- NA;
    v <- if(all(is.na(v))) rep(1, length(v)) else v / stats::median(v, na.rm = TRUE); v[is.na(v)] <- 1;
    part <- .nm.connectors(G, first, seeds, stats::setNames(v, seeds)); tp["forests"] <- proc.time()[["elapsed"]];
    if(is.null(part)) return(.nm.write(filenm, list(reason = "The Steiner forests failed, so partners could not be chosen; please run it again.")));
    part$background <- list(source = bg$source, nodes = igraph::vcount(G), edges = igraph::ecount(G), dbs = I(bg$dbs));
    keep <- c(intersect(seeds, first), part$kept);
    g <- igraph::induced_subgraph(G, keep);
    g <- igraph::delete_vertices(g, igraph::degree(g) == 0);
    bgdeg <- igraph::degree(G);   # the pathway background: every node of the database neighbourhood, by its true degree
    links <- .nm.links(full); tp["links"] <- proc.time()[["elapsed"]];
    cache <- list(key = key, g = g, part = part, bgdeg = bgdeg, links = links, seconds = as.list(round(diff(tp), 1)));
    saveRDS(cache, "network_modules_cache.rds");
  }
  if(igraph::vcount(g) < 5 || igraph::ecount(g) < 4)
    return(.nm.write(filenm, list(reason = "Too few connected nodes remain once partners that only hubs bring in are left out.")));
  nodes <- igraph::V(g)$name;

  # 2. modules on the database edges; the data (each node's rows in the layers that measure it) only test them
  t0 <- proc.time()[["elapsed"]];
  step(2);
  dat <- .nm.layers(nodes);
  rdt <- tryCatch(.get.rdt.set(), error = function(e) NULL);
  # a request already answered in this R session (the network and features of the key above, the same data, split,
  # covariates and comparison) returns that answer at once: going back from the network viewer
  mkey <- paste(key, resolution, covs, seedCol, .nm.fingerprint(lapply(dat, `[[`, "X"), rdt$dataSet$meta.info));
  if(exists(".nm.memo") && !is.null(.nm.memo[[mkey]])){
    .nm.last <<- c(list(g = g), .nm.memo[[mkey]]$last);
    .nm.export(.nm.memo[[mkey]]$out);
    return(.nm.write(filenm, .nm.memo[[mkey]]$out));
  }
  set.seed(1);
  res <- .nm.resolution(g, resolution, cached = cache$runs);
  if(is.null(cache$runs) || length(res$runs) > length(cache$runs))   # every resolution once computed: a change of resolution needs no Leiden
    saveRDS(utils::modifyList(cache, list(runs = res$runs)), "network_modules_cache.rds");
  memb <- res$membership;

  # 3. modules: 5+ members, at least one seed
  grp <- split(nodes, memb);
  grp <- grp[vapply(grp, function(m) length(m) >= 5 && any(m %in% seeds), TRUE)];
  grp <- grp[order(-lengths(grp))];
  stab <- unname(res$stab[names(grp)]);   # by community id, before the modules are renamed
  if(length(grp) == 0) return(.nm.write(filenm, list(reason = "No module of 5 or more members with one of your features was found.")));
  names(grp) <- paste("Module", seq_along(grp));
  deg <- igraph::degree(g);

  tm <- c(start = t0, modules = proc.time()[["elapsed"]]);
  step(3);
  scores <- .nm.scores(grp, dat);
  meta <- if(is.null(rdt)) NULL else rdt$dataSet$meta.info;
  covsUsed <- if(is.null(meta)) character() else intersect(trimws(strsplit(covs, ",", fixed = TRUE)[[1]]), colnames(meta));
  rcols <- if(is.null(meta)) character() else intersect(c(seedCol, covsUsed), colnames(meta));
  Zl <- lapply(dat, function(d) .nm.resid(d, meta, rdt$dataSet$meta.types, rcols));
  resid <- list(columns = I(rcols), hidden = I(vapply(Zl, attr, 0, "hidden")), layers = I(vapply(dat, `[[`, "", "name")));
  bins <- .nm.bins(deg);
  set.seed(1);   # the draws below do not depend on which earlier steps came from a cache
  coh <- lapply(grp, function(m) .nm.coherence(m, Zl, bins, B = 100, names = vapply(dat, `[[`, "", "name")));
  covary <- .nm.covary(coh);
  coh <- lapply(coh, function(x) if(is.null(x)) x else x[setdiff(names(x), c("obs", "null"))]); tm["coherence"] <- proc.time()[["elapsed"]];
  step(4);
  gsl <- .nm.libs(bgdeg, type);   # one gene set library per kind of node (the card's pickers; ModuleGeneSets for others)
  enr <- .nm.enrich(grp, bgdeg, type, lib = gsl$default); tm["pathways"] <- proc.time()[["elapsed"]];

  # metadata and per-sample quality, as for the factors (covariate-adjusted, BH over all module-by-column tests)
  step(5);
  S <- scores$S;
  assoc <- NULL; qcA <- NULL; metaNames <- character(); sdat <- NULL; person <- NULL; beyond <- character(); ms <- NULL; gsm <- NULL; gsBy <- NULL; signs <- NULL;
  if(!is.null(meta) && ncol(S) > 0 && nrow(S) >= 5){
    smp <- intersect(rownames(S), rownames(meta));
    S <- S[smp, , drop = FALSE];
    person <- .person.of(smp, rdt);   # several samples per individual: mixed-model p (.fa.lmm.p)
    meta <- meta[smp, setdiff(colnames(meta), .id.columns(rdt)), drop = FALSE];
    types <- rdt$dataSet$meta.types[colnames(meta)]; types[is.na(types)] <- "disc";
    # the other columns are tested beyond the comparison that chose the seeds (within its groups): every module of
    # features chosen for COVID vs control differs by COVID, and so by each column that tracks it (severity, CRP)
    beyond <- intersect(seedCol, colnames(meta));
    assoc <- .fa.meta.assoc(S, meta, types, unique(c(covsUsed, beyond)), person);
    qcA <- .fa.qc.assoc(S, lapply(dat, function(d) list(name = d$name, qc = .fa.sample.qc(d$ds, d$fileName, intersect(smp, colnames(d$X))))));
    metaNames <- colnames(meta);
    adj <- unique(c(covsUsed, beyond));
    ms <- .nm.gs(t(S), meta, types, adj);   # the heatmap's signed values, as tested
    # each member against each column in every layer that measures it, adjusted the same way: the heatmap shows the
    # first layer's (gsm); a member measured in two layers also gets both (the map marks a transcript and its protein
    # going opposite ways)
    gsBy <- stats::setNames(lapply(dat, function(d){ x <- intersect(rownames(d$X), unlist(grp));
      if(length(x)) .nm.gs(d$X[x, , drop = FALSE], meta, types, adj) }), vapply(dat, `[[`, "", "name"));
    for(G in gsBy) if(!is.null(G)) gsm <- rbind(gsm, G[setdiff(rownames(G), rownames(gsm)), , drop = FALSE]);
    signs <- attr(ms, "pos");
    # the samples' metadata, for the card's plot of a module's score against a column
    sdat <- list(samples = I(smp), columns = lapply(colnames(meta), function(cn) list(name = cn, type = unname(types[cn]),
      values = I(if(types[cn] == "disc") as.character(meta[[cn]]) else signif(as.numeric(as.character(meta[[cn]])), 4)))));
  }

  fl <- tryCatch(.nm.factor.link(scores$S), error = function(e) NULL);
  modules <- lapply(seq_along(grp), function(i){
    m <- grp[[i]];
    sub <- igraph::induced_subgraph(g, m);
    din <- igraph::degree(sub);
    k <- match(names(grp)[i], colnames(S));
    a <- if(is.null(assoc) || is.na(k)) NULL else assoc[assoc$factor == k, , drop = FALSE];
    q <- if(is.null(qcA) || is.na(k)) NULL else qcA[qcA$factor == k, , drop = FALSE];
    sc <- if(is.na(k)) NULL else S[, k];
    e <- enr[[i]];
    flags <- .nm.flags(m, seeds, din, coh[[i]], q, sc, stab[[i]], igraph::ecount(sub), label, scores$layers[[i]]);
    # the comparison that chose the seeds is linked by design: the strongest other column is the module's link
    sl <- if(is.null(a)) NULL else a[a$meta == seedCol, , drop = FALSE];
    o <- if(is.null(a)) NULL else a[a$meta != seedCol, , drop = FALSE];
    best <- if(!is.null(o) && nrow(o)) o[order(o$p, -o$r2), , drop = FALSE][1, ] else NULL;
    inL <- matrix(vapply(dat, function(d) m %in% rownames(d$X), logical(length(m))), length(m));   # members x layers
    mem <- data.frame(id = m, label = label[m], type = type[m], seed = m %in% seeds, borderline = m %in% part$borderline,
                      degree = unname(din[m]), r = round(scores$r[m], 3),
                      layers = apply(inL, 1, function(v) paste(vapply(dat, `[[`, "", "name")[v], collapse = "; ")), stringsAsFactors = FALSE);
    mem <- mem[order(-mem$seed, -mem$degree), , drop = FALSE];
    two <- m[rowSums(inL) > 1];
    list(name = names(grp)[i], size = length(m), seeds = sum(m %in% seeds), partners = sum(!(m %in% seeds)),
         types = as.list(table(type[m])),
         edges = igraph::ecount(sub), crossEdges = sum(apply(igraph::as_edgelist(sub), 1, function(x) type[x[1]] != type[x[2]])),
         coherence = coh[[i]], stability = stab[[i]],
         layers = scores$layers[[i]],
         meta = if(is.null(a)) list() else lapply(seq_len(nrow(a)), function(j)
           list(name = a$meta[j], r2 = round(a$r2[j], 4), p = signif(a$p[j], 3), fdr = signif(a$fdr[j], 3), detail = a$detail[j], n = a$n[j], chose = a$meta[j] == seedCol,
                sr = if(isTRUE(attr(ms, "signed")[a$meta[j]])) round(ms[names(grp)[i], a$meta[j]], 3) else NULL)),
         link = if(is.null(best) || best$fdr >= 0.05) NULL else list(name = best$meta, r2 = round(best$r2, 3), fdr = signif(best$fdr, 3), detail = best$detail),
         seedLink = if(is.null(sl) || !nrow(sl)) NULL else list(name = sl$meta[1], r2 = round(sl$r2[1], 3), fdr = signif(sl$fdr[1], 3), detail = sl$detail[1]),
         score = if(is.null(sdat) || is.null(sc)) NULL else I(round(unname(sc), 3)),
         pathways = e, flags = flags, factor = fl[[names(grp)[i]]],
         label = .nm.label(Filter(function(x) x$fdr < 0.05, e), mem),
         members = mem,
         gs = if(is.null(gsm)) NULL else unname(round(gsm[match(mem$id, rownames(gsm)), metaNames, drop = FALSE], 3)),   # rows: members; columns: metaNames
         both = if(is.null(gsBy) || !length(two)) NULL else lapply(two, function(id)   # members measured in two or more layers: each layer's values
           list(id = id, g = lapply(Filter(function(G) !is.null(G) && id %in% rownames(G), gsBy), function(G) I(unname(round(G[id, metaNames], 3)))))));
  });

  out <- list(nNodes = length(ids), nSeeds = length(seeds), nKept = length(nodes),
              nSeedsKept = sum(nodes %in% seeds), partnersIn = part$nIn, partnersPicked = part$picked, partnersKept = length(part$kept), background = part$background,
              currency = I(unname(label[cur])), links = links, covary = covary,
              seedsOutside = I(unname(label[setdiff(seeds, unlist(grp))])),
              edges = igraph::ecount(g), seedCol = if(nzchar(seedCol)) seedCol else NULL,
              resolution = res$chosen, resolutions = res$grid, adjustedFor = I(covsUsed), beyond = if(length(beyond)) beyond else NULL, metaBlock = attr(person, "column"), residual = resid, metaNames = I(metaNames), sampleData = sdat,
              signs = if(length(signs)) as.list(signs) else NULL, signedCols = if(is.null(ms)) NULL else I(names(which(attr(ms, "signed")))),
              seconds = as.list(round(diff(c(tm, end = proc.time()[["elapsed"]])), 1)),   # per step, after the cached partner step
              partnerSeconds = cache$seconds,   # the partner step when it ran (cached afterwards)
              geneSets = lapply(gsl$libs, I), geneSet = as.list(gsl$default),   # per kind: gene, metabolite
              map = tryCatch(.nm.map(g, grp), error = function(e){ print(paste("[module map]", conditionMessage(e))); NULL }),
              modules = modules);
  .nm.write(filenm, out);
  .nm.export(out);
  last <- list(grp = grp, seeds = seeds, labels = vapply(modules, `[[`, "", "label"), bgdeg = bgdeg, type = type, geneSets = gsl);
  .nm.last <<- c(list(g = g), last);   # for PrepareModuleNets
  memo <- if(exists(".nm.memo")) .nm.memo else list();
  memo[[mkey]] <- list(out = out, last = last);
  .nm.memo <<- utils::tail(memo, 8);   # the last few splits
  1;
}

# The module map at the top of the page (network_modules.js): the modules' nodes laid out one circle per module, as the
# viewer's "Network modules" layout (.cl.layout, util_compartment_layout.R), in [-1, 1]; the links inside each module
# (node pairs, 0-based) and how many links join two modules. m: each node's module (0-based, the order of grp).
.nm.map <- function(g, grp){
  if(!exists(".cl.module.colors", mode = "function") || !("levels" %in% names(formals(.cl.layout))))
    source("../../rscripts/OmicsAnalystR/R/util_compartment_layout.R");
  h <- igraph::induced_subgraph(g, unique(unlist(grp)));
  vn <- igraph::V(h)$name;
  m <- match(vn, unlist(grp)); m <- rep(seq_along(grp), lengths(grp))[m] - 1;
  xy <- .cl.layout(h, names(grp)[m + 1], names(grp));
  xy <- sweep(xy, 2, colMeans(xy));
  if(nrow(xy) > 2) xy <- stats::prcomp(xy)$x %*% matrix(c(1, 1, -1, 1) / sqrt(2), 2);   # longest extent along the diagonal of the square map
  if(max(abs(xy)) > 0) xy <- xy / max(abs(xy));
  el <- igraph::as_edgelist(h, names = FALSE) - 1;
  ma <- m[el[, 1] + 1]; mb <- m[el[, 2] + 1]; inside <- ma == mb;
  pr <- table(paste(pmin(ma, mb), pmax(ma, mb))[!inside]);
  ends <- if(length(pr)) do.call(rbind, lapply(strsplit(names(pr), " "), as.integer)) else matrix(0L, 0, 2);
  list(id = I(vn), x = I(round(xy[, 1], 4)), y = I(round(xy[, 2], 4)), m = I(m), e = I(as.vector(t(el[inside, , drop = FALSE]))),
       links = lapply(seq_along(pr), function(i) I(c(ends[i, ], as.integer(pr[[i]])))), colors = I(.cl.module.colors(length(grp))));
}

# md5 of R objects with base R only: the data part of a memo key
.nm.fingerprint <- function(...){
  f <- tempfile(tmpdir = "."); on.exit(unlink(f));   # the session folder: a long-running Rserve's own temp folder can be cleared under it
  saveRDS(list(...), f, compress = FALSE);
  unname(tools::md5sum(f));
}

# The last run's modules as networks of the viewer's Network menu, after the builder's subnetworks (an earlier run's
# modules replaced): all modules together ("All modules - 7 modules", the edges between modules too; the viewer lays it
# out by module), then each module: its database edges, partner-partner ones too, with the builder's node attributes.
# Returns the menu name of module `sel` ("Module 3", or "all"), "" without a run in this R session.
PrepareModuleNets <- function(sel){
  if(!exists(".nm.last") || !is.list(ppi.comps) || !is.data.frame(net.stats)) return("");
  x <- .nm.last;
  # names travel in URLs and R commands: letters, digits and simple punctuation only
  nm <- paste(names(x$grp), "-", substr(trimws(gsub("[^A-Za-z0-9 ,()-]", "", x$labels)), 1, 60));
  mine <- "^(Module [0-9]+|All modules) - ";
  comps <- ppi.comps[!grepl(mine, names(ppi.comps))];
  st <- net.stats[!grepl(mine, rownames(net.stats)), , drop = FALSE];
  o <- overall.graph;
  nmAll <- paste("All modules -", length(x$grp), if(length(x$grp) == 1) "module" else "modules");
  grp <- c(stats::setNames(list(unique(unlist(x$grp))), nmAll), stats::setNames(x$grp, nm));
  for(n in names(grp)){
    h <- igraph::induced_subgraph(x$g, grp[[n]]);
    k <- match(igraph::V(h)$name, igraph::V(o)$name);
    for(a in setdiff(igraph::vertex_attr_names(o), "name")) h <- igraph::set_vertex_attr(h, a, value = igraph::vertex_attr(o, a)[k]);
    comps[[n]] <- h;
    st[n, c("Node", "Edge", "Query")] <- c(igraph::vcount(h), igraph::ecount(h), sum(grp[[n]] %in% x$seeds));
  }
  ppi.comps <<- comps;
  net.stats <<- st;
  out <- if(identical(sel, "all")) nmAll else nm[match(sel, names(x$grp))];
  if(is.na(out)) "" else out;
}

# the result shown, as tables for the downloads page and a few numbers for the analysis summary; the whole answer under a
# fixed name for the network viewer's circos plot and module checks (network_utils_v3.3_m.js)
.nm.export <- function(out){
  .nm.write("network_modules_view.json", out);
  try({
    M <- out$modules;
    first <- function(x, f){ x <- Filter(function(p) p$fdr < 0.05, x); if(length(x)) x[[1]][[f]] else NA };
    utils::write.csv(data.frame(module = vapply(M, `[[`, "", "name"), label = vapply(M, `[[`, "", "label"),
                                size = vapply(M, `[[`, 0, "size"), seeds = vapply(M, `[[`, 0, "seeds"), partners = vapply(M, `[[`, 0, "partners"),
                                edges = vapply(M, `[[`, 0, "edges"), crossLayerEdges = vapply(M, `[[`, 0, "crossEdges"),
                                metadataLink = vapply(M, function(m) if(is.null(m$link)) NA_character_ else m$link$name, ""),
                                linkR2 = vapply(M, function(m) if(is.null(m$link)) NA_real_ else m$link$r2, 0),
                                linkFDR = vapply(M, function(m) if(is.null(m$link)) NA_real_ else m$link$fdr, 0),
                                topPathway = vapply(M, function(m) as.character(first(m$pathways, "term")), ""),
                                topPathwayFDR = vapply(M, function(m) as.numeric(first(m$pathways, "fdr")), 0),
                                warnings = vapply(M, function(m) length(m$flags), 0L)),
                     "network_modules.csv", row.names = FALSE);
    utils::write.csv(do.call(rbind, lapply(M, function(m) data.frame(module = m$name, moduleLabel = m$label, m$members))),
                     "network_module_members.csv", row.names = FALSE);
    qs::qsave(list(nNodes = out$nNodes, nSeeds = out$nSeeds, partnersIn = out$partnersIn, partnersKept = out$partnersKept,
                   nModules = length(M), resolution = out$resolution, adjustedFor = out$adjustedFor, links = out$links,
                   nLinked = sum(vapply(M, function(m) !is.null(m$link), TRUE))), "network_modules.qs");
  }, silent = TRUE);
}

# The factor of the session's integration result (MOFA, MCIA ...) that each module's score follows most, at |r| >= 0.5, with
# the factor summary's label of that end when it has run for this result: the module seen from the dimension reduction.
# Descriptive: both scores come from the same data.
.nm.factor.link <- function(S){
  rdt <- .get.rdt.set(); opt <- rdt$reductionOpt; res <- if(is.null(opt)) NULL else rdt[[opt]];
  if(is.null(res$pos.xyz) || is.null(res$loading.pos.xyz) || !ncol(S)) return(NULL);
  F <- as.matrix(res$pos.xyz); F <- F[, seq_len(min(10, ncol(F))), drop = FALSE];
  smp <- intersect(rownames(S), rownames(F));
  if(length(smp) < 10) return(NULL);
  R <- suppressWarnings(stats::cor(S[smp, , drop = FALSE], F[smp, , drop = FALSE], use = "pairwise.complete.obs"));
  if(!exists(".ce.latest", mode = "function")) source("../../rscripts/OmicsAnalystR/R/util_cluster_eval.R");
  atlas <- .ce.latest("factor_atlas_", opt, .fit.key(res));
  out <- list();
  for(mn in rownames(R)){
    k <- which.max(abs(R[mn, ])); r <- R[mn, k];
    if(!length(k) || !is.finite(r) || abs(r) < 0.5) next;
    lab <- if(is.null(atlas)) NULL else atlas$factors[[k]]$label[[if(r > 0) "pos" else "neg"]];
    out[[mn]] <- list(method = toupper(opt), k = unname(k), r = round(r, 2), end = if(r > 0) "high" else "low",
                      label = if(isTRUE(lab$pathway)) lab$text else NULL, geneSet = if(!isTRUE(lab$pathway)) NULL else if(is.null(lab$lib)) atlas$geneSet else lab$lib);   # lib: one per layer since 2026-11-16
  }
  out;
}

# Another gene set library for the modules of the last run (the card's picker): module_sets_<n>.json
ModuleGeneSets <- function(filenm, lib = ""){
  if(!exists(".nm.last") || is.null(.nm.last$bgdeg)) return(0);
  x <- .nm.last;
  want <- strsplit(lib, "|", fixed = TRUE)[[1]][1:2];   # "<genes>|<metabolites>"
  lib <- vapply(c(gene = 1L, metabolite = 2L), function(k) if(isTRUE(want[k] %in% x$geneSets$libs[[k]])) want[k] else x$geneSets$default[[k]], "");
  set.seed(1);
  .nm.write(filenm, list(geneSet = as.list(lib), pathways = .nm.enrich(x$grp, x$bgdeg, x$type, lib = lib)));
}

# Network viewer, "Highlighted nodes" while a module of the last run is in focus: the modules page's earlier gene set
# test on that module - hypergeometric against the database neighbourhood of the network AND against B random modules
# of the same degree mix drawn from it, p the larger, BH over the sets tested (10-500 background members, 2+ hits) -
# on the viewer's own library (OmicsNetR LoadLib), written as PerformEnrichAnalysis writes it so the viewer's table,
# links and highlighting work. 0: no run, not one of its modules, or a library this test does not cover (the viewer
# then runs its ORA).
ModuleViewerEnrich <- function(file.nm, module, fun.type, B = 2000){
  if(!exists(".nm.last") || is.null(.nm.last$bgdeg) || !exists("LoadLib")) return(0);
  if(!tolower(fun.type) %in% c("kegg", "reactome", "bp", "cc", "mf", "panth_mf", "go_bp", "go_cc", "go_mf", "go_panthbp", "go_panthcc", "go_panthmf", "motif")) return(0);
  x <- .nm.last; mm <- x$grp[[module]];
  if(is.null(mm) || identical(LoadLib(fun.type), 0)) return(0);
  nodes <- names(x$bgdeg); ty <- x$type[nodes];
  U <- nodes[(is.na(ty) | ty %in% c("gene", "protein", "TF")) & grepl("^[0-9]+$", nodes)];   # Entrez ids, as .nm.enrich
  mm <- intersect(mm, U);
  if(length(U) < 10 || length(mm) < 3) return(0);
  sets <- lapply(current.geneset, function(s) intersect(as.character(unlist(s)), U));
  sets <- sets[lengths(sets) >= 10 & lengths(sets) <= 500];
  M <- Matrix::sparseMatrix(i = rep(seq_along(sets), lengths(sets)), j = match(unlist(sets), U), x = 1, dims = c(length(sets), length(U)));
  k <- as.numeric(M %*% as.numeric(U %in% mm)); t <- which(k >= 2);
  if(!length(t)) return(0);
  set.seed(1);
  D <- .nm.draw(mm, U, .nm.bins(x$bgdeg), B);
  Rm <- Matrix::sparseMatrix(i = as.vector(D), j = rep(seq_len(B), each = nrow(D)), x = 1, dims = c(length(U), B));
  Rm@x[] <- 1;   # a node drawn twice (bin fallback) counts once
  pe <- (1 + rowSums(as.matrix(M[t, , drop = FALSE] %*% Rm) >= k[t])) / (B + 1);
  ph <- stats::phyper(k[t] - 1, lengths(sets)[t], length(U) - lengths(sets)[t], length(mm), lower.tail = FALSE);
  p <- pmax(pe, ph); fdr <- stats::p.adjust(p, "BH");
  o <- order(p, -k[t]); keep <- if(sum(p <= 0.05) < 10) utils::head(o, 10) else utils::head(o[p[o] <= 0.05], 120);   # as the viewer's ORA
  tt <- t[keep];
  hits <- stats::setNames(lapply(tt, function(j) intersect(sets[[j]], mm)), names(sets)[tt]);
  one <- function(v) if(length(v) == 1) matrix(v) else v;   # RJSONIO: a vector of one as an array
  json <- RJSONIO::toJSON(list(module = module, fun.link = current.setlink[1], fun.anot = hits, fun.ids = one(as.vector(current.setids[names(hits)])),
                              fun.pval = one(signif(p[keep], 3)), fun.padj = one(signif(fdr[keep], 3)), hit.num = one(paste0(k[tt], "/", lengths(sets)[tt]))));
  writeLines(json, paste0(file.nm, ".json"));
  current.msg <<- paste0(module, ": ", length(t), " sets tested against the network's database neighbourhood and ", B, " degree-matched random modules");
  1;
}

# The network viewer's Style > Edges > Tissue / cell type (network_utils_v3.3_m.js linkContexts): which gene-gene links
# of the network shown (ppi.comps[[current.net.nm]]) are in each tissue or cell-type network of the organism
# (.kgdb.ctx.all): human, protein links active in a tissue of TissueNet v.3 (52 GTEx v8 tissues, its 2 cell lines left
# out; both proteins expressed there and the pair among its 10% most tissue-preferential) or a cell type of PINNACLE
# (156 Tabula Sapiens cell types), and genes co-expressed in an iNetModels tissue (46); mouse, genes co-expressed in an
# Immuno-Navigator immune cell type (24). JSON: links = the network's gene-gene links (Entrez id pairs), contexts =
# [{source, label, e: 0-based indices of the links it holds}], those holding none left out; "{}" without a network,
# without the files or without such links.
GetLinkContexts <- function(){
  g <- if(exists("current.net.nm") && exists("ppi.comps") && is.list(ppi.comps)) ppi.comps[[current.net.nm]] else NULL;
  if(is.null(g)) return("{}");
  .link.contexts(unique(igraph::as_edgelist(g)), if(exists("data.org") && !is.null(data.org) && !is.na(data.org)) data.org else "hsa");
}

# The Integration Explorer's Knowledge-driven edges > Biological context (overview3d.js ctxLoad): which of the known protein
# interactions it draws (pairs: JSON [[a, b], ...], Entrez ids as numbers; the page asks about those it draws, not every pair it could:
# 12,000 pairs took minutes) are in each tissue or cell-type network of the organism, as .link.contexts gives them
GetLayeredLinkContexts <- function(pairs){
  P <- jsonlite::fromJSON(pairs);
  if(!length(P)) return("{}");
  if(!is.matrix(P)) P <- matrix(P, ncol = 2, byrow = TRUE);
  .link.contexts(unique(matrix(as.character(P), ncol = 2)), if(exists("data.org") && !is.null(data.org) && !is.na(data.org)) data.org else "hsa");
}

# Which of the gene-gene links E (a two-column matrix of ids; only Entrez id pairs of two genes kept) are in each tissue or
# cell-type network of the organism (.kgdb.ctx.all), matched in either orientation. JSON: links = those kept, contexts =
# [{source, label, e: 0-based indices of the links it holds}], those holding none left out; "{}" without the files or links
.link.contexts <- function(E, org){
  ctx <- .kgdb.ctx.all(org);   # in the knowledge graph (util_kg.R)
  if(is.null(ctx) || !nrow(ctx)) return("{}");
  E <- E[grepl("^[0-9]+$", E[, 1]) & grepl("^[0-9]+$", E[, 2]) & E[, 1] != E[, 2], , drop = FALSE];   # Entrez ids: genes, proteins
  if(!nrow(E)) return("{}");
  ctx <- ctx[order(match(ctx$source, .kgdb.ctx.use[[org]]), ctx$label, method = "radix"), , drop = FALSE];   # the menu's groups, names A-Z
  ctx <- ctx[!(ctx$source == "tissuenet" & grepl("^Cells - ", ctx$label)), , drop = FALSE];   # GTEx's two cell lines are culture, not tissue
  # each context's links among the network's genes, matched to the network's links in either orientation
  L <- do.call(rbind, lapply(split(ctx$source, ctx$at), function(f){ l <- .kgdb.ctx.links(org, unique(c(E)), unique(f)); if(!is.null(l) && nrow(l)) cbind(l, at = .kgdb.at(org, f[1])) }));
  if(is.null(L)) return(as.character(jsonlite::toJSON(list(links = unname(E), contexts = list()), auto_unbox = TRUE)));
  L$i <- rep(seq_len(nrow(E)) - 1L, 2)[match(paste(L$sid, L$did), c(paste(E[, 1], E[, 2]), paste(E[, 2], E[, 1])))];
  L <- L[!is.na(L$i), , drop = FALSE]; lk <- paste(L$at, L$cid);
  hit <- lapply(paste(ctx$at, ctx$cid), function(c) sort(unique(L$i[lk == c])));
  k <- which(lengths(hit) > 0);
  as.character(jsonlite::toJSON(list(links = unname(E), contexts = lapply(k, function(j) list(source = ctx$source[j], label = ctx$label[j], e = I(hit[[j]])))), auto_unbox = TRUE));
}

.nm.write <- function(filenm, x){
  jsonlite::write_json(x, filenm, auto_unbox = TRUE, digits = NA, na = "null", null = "null");
  1;
}

# molecule class per node, from the builder's id lists (net.info); a protein node of a gene id is "protein"
.nm.types <- function(ids){
  out <- stats::setNames(rep("other", length(ids)), ids);
  if(!exists("net.info")) return(out);
  set <- function(f, v){ x <- net.info[[f]]; if(length(x)) out[ids %in% x] <<- v };
  set("mic.ids", "microbe"); set("gene.ids", "gene"); set("protein.ids", "protein");
  set("met.ids", "metabolite"); set("kncmpd.ids", "metabolite"); set("mir.ids", "miRNA"); set("tf.ids", "TF");
  out;
}

.nm.labels <- function(ids){
  out <- stats::setNames(ids, ids);
  if(exists("omics.net") && !is.null(omics.net$node.data)){
    nd <- omics.net$node.data;
    hit <- match(ids, as.character(nd[, 1]));
    out[!is.na(hit)] <- as.character(nd[hit[!is.na(hit)], 2]);
  }
  out;
}

# Degree bins (log scale, about 10) for degree-matched sampling.
.nm.bins <- function(d){
  b <- cut(log1p(d), breaks = unique(stats::quantile(log1p(d), seq(0, 1, 0.1))), include.lowest = TRUE, labels = FALSE);
  stats::setNames(b, names(d));
}
# n random nodes from pool with the same degree-bin mix as 'like'
.nm.matched <- function(like, pool, bins){
  pool[.nm.draw(like, pool, bins, 1)[, 1]];
}
# B draws at once: an index matrix into pool (one column per draw) with the degree-bin mix of 'like'; a bin with
# too few candidates draws from the whole pool
.nm.draw <- function(like, pool, bins, B){
  pb <- bins[pool]; need <- table(bins[like]);
  do.call(rbind, lapply(names(need), function(b){
    cand <- which(pb == as.integer(b));
    if(length(cand) < need[[b]]) cand <- seq_along(pool);
    k <- min(need[[b]], length(cand));
    matrix(cand[vapply(seq_len(B), function(i) sample.int(length(cand), k), integer(k))], nrow = k);
  }));
}
# Network builder "Degree-bias filter": the first-order network keeps every seed and only the partners step 1 of
# GenerateNetworkModules keeps (more links to the seeds than their database degree predicts, 2+ of them);
# currency metabolites and polyubiquitin go unless they are seeds. Same return as FilterBipartiNet (OmicsNetR).
FilterHubPartners <- function(){
  if(!exists("overall.graph") || !inherits(overall.graph, "igraph")) { current.msg <<- "No network to filter."; return(0); }
  g0 <- igraph::simplify(igraph::as_undirected(overall.graph));
  ids <- igraph::V(g0)$name;
  seeds <- if(exists("expr.vec") && length(names(expr.vec))) intersect(names(expr.vec), ids) else character();
  if(length(seeds) < 3) { current.msg <<- "The degree-bias filter needs at least 3 of your features in the network."; return(0); }
  type <- .nm.types(ids);
  cur <- setdiff(ids[(type == "metabolite" & ids %in% .nm.currency) | (type %in% c("gene", "protein", "TF") & ids %in% .nm.promiscuous)], seeds);
  bg <- .nm.background(g0);
  G <- igraph::delete_vertices(bg$g, intersect(cur, igraph::V(bg$g)$name));
  first <- setdiff(ids, cur);
  part <- .nm.partners(G, intersect(seeds, first), setdiff(first, seeds));
  nodes2rm <- setdiff(ids, c(seeds, part$kept));
  g <- igraph::simplify(igraph::delete_vertices(overall.graph, nodes2rm));
  g <- igraph::delete_vertices(g, igraph::degree(g) == 0);
  if(igraph::vcount(g) < 2) { current.msg <<- "Too few connected nodes would remain; the network was left unchanged."; return(0); }
  dataSet <- .get.nSet(NA);
  dataSet <- .decomposeGraph(dataSet, g);
  if(is.null(dataSet$substats)) { current.msg <<- "No connected subnetwork would remain; the network was left unchanged."; return(0); }
  overall.graph <<- g;
  lost <- length(setdiff(seeds, igraph::V(g)$name));   # seeds linked only through the partners that went
  current.msg <<- paste0("Degree-bias filter: kept ", length(part$kept), " of ", part$nIn, " partners specific to your features",
                         if(length(cur)) paste0(" (", length(cur), " currency or promiscuous nodes removed)") else "", ".",
                         if(lost) paste0(" ", lost, " of your features had no other link and are no longer shown.") else "");
  .set.nSet(dataSet);
  c(length(seed.genes), length(seed.proteins), igraph::vcount(overall.graph), igraph::ecount(overall.graph), length(ppi.comps), dataSet$substats);
}

# Partners kept: the connectors of a prize-collecting Steiner forest as in Omics Integrator 2 (Tuncbag et al. 2016;
# github.com/fraenkel-lab/OmicsIntegrator2 src/graph.py, its class defaults w = 5, b = 1, g = 3): on the builder's nodes
# and the database edges that touch a seed (the forest picked no partner-partner bridge on COVID: the same 261
# connectors in 7 s instead of 20 s; the specificity below kept 112-126 of the same partners, as close as two seeds of
# the full network, 108-114), the seeds' prizes, each edge costing 0.5 (the databases share no confidence
# scale) plus OI2's hub penalty 10^g d_a d_b / ((N - d_a - 1)(N - d_b - 1) + d_a d_b) on the database degrees, a root
# joined to the seeds at cost w; solved with XiaLabCppLib's MST-PCSF (the builder's Steiner forest). OI2's specificity:
# the forest again for B random seed sets, each seed's prize moved to a node of similar degree rank (sd 10 ranks); a
# connector is kept when random seeds pick it in at most 10% of the runs (B = 10; the real and random forests run
# together, COVID 25 s instead of 77 s). The penalty alone kept a hub of 2,300
# interactions in both examples (at g = 5 it removed the islet forest whole); specificity drops it. Not a significance
# test: a Steiner forest connects any seed set.
.nm.connectors <- function(G, first, seeds, prize, B = 10){
  hn <- intersect(first, igraph::V(G)$name);
  H <- igraph::induced_subgraph(G, hn); hn <- igraph::V(H)$name;
  deg <- igraph::degree(G); N <- igraph::vcount(G);
  e <- igraph::as_edgelist(H); e <- e[e[, 1] %in% seeds | e[, 2] %in% seeds, , drop = FALSE];
  da <- deg[e[, 1]]; db <- deg[e[, 2]];
  cost <- 0.5 + 10^3 * da * db / ((N - da - 1) * (N - db - 1) + da * db);
  partners <- setdiff(hn, seeds);
  run <- function(pr){   # the non-terminal nodes of the forest for named prizes pr
    p <- stats::setNames(rep(0, length(hn)), hn); p[names(pr)] <- pr;
    out <- tryCatch(XiaLabCppLib::call_sr(c(rep("DUMMY", length(pr)), e[, 1]), c(names(pr), e[, 2]), c(rep(5, length(pr)), cost), hn, unname(p)),
                    error = function(err) NULL);
    if(length(out) < 4) character() else setdiff(out[[4]], c("DUMMY", names(pr)));
  };
  pr <- prize[intersect(names(prize), hn)];
  if(!nrow(e) || !length(pr)) return(list(kept = character(), nIn = length(partners), picked = 0L));
  hr <- hn[order(deg[hn])]; pos <- match(names(pr), hr);
  draws <- lapply(seq_len(B), function(i){ x <- pr; names(x) <- hr[pmin(pmax(round(stats::rnorm(length(pos), pos, 10)), 1), length(hr))]; x[!duplicated(names(x))] });
  jobs <- c(list(pr), draws);   # the real forest first
  rr <- if(.Platform$OS.type == "unix") parallel::mclapply(jobs, run, mc.cores = min(B + 1, max(1, parallel::detectCores() - 1))) else lapply(jobs, run);
  if(!is.character(rr[[1]])) return(NULL);
  sel <- rr[[1]];
  if(!length(sel)) return(list(kept = character(), nIn = length(partners), picked = 0L));
  rr <- Filter(is.character, rr[-1]);   # a forked run that crashed (try-error, NULL) did not skip the connector: left out
  if(!length(rr)) return(NULL);
  spec <- vapply(sel, function(x) mean(vapply(rr, function(r) x %in% r, TRUE)), 0);
  # borderline: kept although random features picked it once (in 2 it would go), so another draw may drop it
  list(kept = sel[spec <= 0.1], borderline = sel[spec > 0 & spec <= 0.1], nIn = length(partners), picked = length(sel));
}

# Partners kept: more links to the seeds than their degree predicts (DIAMOnD's connectivity significance, Ghiassian
# et al. 2015: hypergeometric with N = nodes of the database network, s0 = seeds in it, k = the partner's degree there),
# BH FDR < 0.05 over the partners, and 2+ seed links (one links no features together). One test of every partner, not
# DIAMOnD's node-by-node growth. On random seeds of a 15,000-node power-law network it keeps none (a random walk
# against random seeds kept 101-557, against rewired networks 99-145: the partners were picked for touching the seeds).
.nm.partners <- function(g, seeds, partners){
  nodes <- igraph::V(g)$name;
  partners <- intersect(partners, nodes);
  if(length(partners) == 0) return(list(kept = character(), nIn = 0L));
  A <- igraph::as_adjacency_matrix(g, sparse = TRUE)[partners, , drop = FALSE];
  k <- Matrix::rowSums(A); ks <- as.numeric(A %*% as.numeric(nodes %in% seeds));
  s0 <- sum(nodes %in% seeds);
  fdr <- stats::p.adjust(stats::phyper(ks - 1, s0, length(nodes) - s0, k, lower.tail = FALSE), "BH");
  list(kept = partners[fdr < 0.05 & ks >= 2], nIn = length(partners));
}

# Every database edge of the builder's nodes, from the tables its queries used (oa.net.queries, recorded by
# RGraphUtils.queryNet; only queries still in edgeu.res.list): protein-protein (incl. STRING's score filters and the
# context networks), TF-gene, miRNA-gene and metabolite-protein. Other kinds keep the builder's edges.
.nm.background <- function(g0){
  ids <- igraph::V(g0)$name;
  el <- list(igraph::as_edgelist(g0)); dbs <- character();
  q <- if(exists("oa.net.queries")) oa.net.queries else list();
  live <- if(exists("edgeu.res.list")) lapply(strsplit(names(edgeu.res.list), "_", fixed = TRUE), `[`, c(1, 4)) else list();
  q <- Filter(function(x) any(vapply(live, function(l) identical(l, unname(x[c("type", "input")])), TRUE)), q);
  org <- if(exists("data.org")) data.org else "hsa";
  both <- function(f, cols) unique(rbind(f("direct")[, cols, drop = FALSE], f("inverse")[, cols, drop = FALSE]));
  for(x in q){
    db <- x[["db"]];
    r <- tryCatch(switch(x[["type"]],
      ppi = , gene = , protein = {
        t <- if(grepl(":", db, fixed = TRUE)) QueryContextSQLite(db, ids) else
          QueryPpiSQLite(paste(org, db, sep = "_"), ids, isTRUE(dataSet$require.exp), if(is.null(dataSet$min.score)) 900 else dataSet$min.score);
        t[, c("id1", "id2")] },
      tf = both(function(inv) QueryTFSQLite(paste(org, db, sep = "_"), ids, inv), c("tfid", "entrez")),
      mir = both(function(inv) QueryMirSQLite(org, "mir_id", ids, inv, db), c("mir_id", "entrez")),
      met = both(function(inv) QueryMetSQLiteNet(if(db == "keggp") "keggp" else paste(org, db, sep = "_"), ids, inv), c("kegg", "entrez")),
      NULL), error = function(e) NULL);
    if(is.null(r) || nrow(r) == 0) next;
    el[[length(el) + 1]] <- as.matrix(data.frame(lapply(r, as.character)));
    dbs <- c(dbs, paste(x[["type"]], db));
  }
  E <- do.call(rbind, el);
  E <- E[!is.na(E[, 1]) & !is.na(E[, 2]) & E[, 1] != E[, 2], , drop = FALSE];
  list(g = igraph::simplify(igraph::graph_from_edgelist(E, directed = FALSE)), source = if(length(dbs)) "database" else "builder", dbs = dbs);
}
# Per layer: rows of the network's nodes (ids as in the network: Entrez, KEGG, miRBase names).
.nm.layers <- function(nodes){
  out <- list();
  for(nm in names(mdata.all)[mdata.all == 1]){
    ds <- tryCatch(readDataset(nm), error = function(e) NULL);
    if(is.null(ds)) next;
    X <- as.matrix(.int.data(ds));
    hit <- intersect(nodes, rownames(X));
    if(length(hit) < 3) next;
    pool <- X[unique(round(seq(1, nrow(X), length.out = min(2000, nrow(X))))), , drop = FALSE];   # evenly spaced, for .nm.scores' chance level
    out[[length(out) + 1]] <- list(fileName = nm, ds = ds, name = if(!is.null(ds$readableType)) ds$readableType else ds$type, X = X[hit, , drop = FALSE], pool = pool);
  }
  out;
}
.nm.z <- function(X){ Z <- t(scale(t(X))); Z[!is.finite(Z)] <- 0; Z };
# A layer's network rows with the comparison that chose the seeds, the covariates and hidden factors removed, scaled so
# that a cross-product is the correlation. Features chosen for a group difference co-vary through it in the raw values,
# so the co-variation check would pass by construction. Hidden factors: the top principal components of the whole
# layer's residuals, as many as sva's permutation rule finds ("be", Buja & Eyuboglu 1992); raw residuals correlate in
# 36-58% of random pairs of the examples, 0.4-5% once removed (Parsana et al. 2019). The count (.nm.nsv) uses the 2,000
# most variable features (sva's vfilter); the factors themselves come from all of them. Kept per layer, design and data
# for the session (.nm.rmemo): a new resolution or split reuses them.
.nm.resid <- function(d, meta, types, cols){
  smp <- colnames(d$X); mf <- data.frame(row.names = smp);
  if(length(cols)){
    smp <- intersect(smp, rownames(meta));
    mf <- data.frame(lapply(stats::setNames(cols, cols), function(cn) { x <- meta[smp, cn];
      if(identical(unname(types[cn]), "cont")) as.numeric(as.character(x)) else factor(as.character(x)) }), row.names = smp);
    smp <- smp[stats::complete.cases(mf)]; mf <- droplevels(mf[smp, , drop = FALSE]);
    mf <- mf[, vapply(mf, function(x) length(unique(x)) > 1, TRUE), drop = FALSE];
  }
  mod <- if(ncol(mf)) stats::model.matrix(~ ., mf) else matrix(1, length(smp), 1);
  full <- as.matrix(.int.data(d$ds))[, smp, drop = FALSE];
  key <- .nm.fingerprint(d$fileName, full, mod);
  Q <- if(exists(".nm.rmemo")) .nm.rmemo[[key]] else NULL;
  if(is.null(Q)){
    full <- full[stats::complete.cases(full) & apply(full, 1, stats::sd) > 0, , drop = FALSE];
    top <- full[order(-apply(full, 1, stats::var))[seq_len(min(nrow(full), 2000))], , drop = FALSE];
    k <- tryCatch(.nm.nsv(top - t(qr.fitted(qr(mod), t(top))), mod), error = function(e) 0);
    k <- min(k, length(smp) - ncol(mod) - 3);
    Q <- structure(mod, hidden = max(0, k));
    if(k > 0) Q <- structure(cbind(mod, svd(.nm.z(full - t(qr.fitted(qr(mod), t(full)))), nu = 0, nv = k)$v), hidden = k);
    memo <- if(exists(".nm.rmemo")) .nm.rmemo else list(); memo[[key]] <- Q;
    .nm.rmemo <<- utils::tail(memo, 8);
  }
  k <- attr(Q, "hidden");
  X <- d$X[, smp, drop = FALSE];
  structure(.nm.z(X - t(qr.fitted(qr(Q), t(X)))) / sqrt(length(smp) - 1), hidden = k);
}

# sva::num.sv(method = "be") without the package (loading it takes 6 s, its count 4-25 s): components of the residuals R
# (features x samples) count while their share of the variance beats that of B copies with each row shuffled and the
# design removed again, p <= 0.1 kept monotone. Eigenvalues of the samples' cross-product instead of a full svd, all
# rows shuffled in one sort.
.nm.nsv <- function(R, mod, B = 20, sig = 0.1){
  set.seed(1);
  ndf <- ncol(R) - qr(mod)$rank;
  share <- function(P){ e <- eigen(tcrossprod(P), symmetric = TRUE, only.values = TRUE)$values[seq_len(ndf)]; e / sum(e) };   # P: samples x features
  Rt <- t(R); obs <- share(Rt);
  null <- vapply(seq_len(B), function(b){ P <- matrix(Rt[order(col(Rt), stats::runif(length(Rt)))], nrow(Rt));
    share(P - qr.fitted(qr(mod), P)) }, numeric(ndf));
  sum(cummax(rowMeans(null >= obs)) <= sig);
}

# Consensus Leiden (modularity; Lancichinetti & Fortunato 2012): R runs on the network with a random 20% of its edges
# dropped; each edge weighted by the share of runs that put its two ends together; edges below half dropped and Leiden
# run on what remains. A single run on a protein network is not reproducible (COVID example: median Jaccard about 0.17
# between runs on perturbed copies at every resolution), the consensus keeps what most runs agree on. Nodes left
# without an edge are in no module (NA). co: each edge's co-assignment.
.nm.leiden <- function(h, ww, gam) igraph::membership(igraph::cluster_leiden(h, objective_function = "modularity", weights = ww, resolution = gam, n_iterations = -1));
.nm.consensus <- function(g, gam, R = 20){
  el <- igraph::as_edgelist(g, names = FALSE);
  co <- numeric(nrow(el));
  for(r in seq_len(R)){
    keepE <- sample(nrow(el), round(0.8 * nrow(el)));
    m <- .nm.leiden(igraph::subgraph_from_edges(g, keepE, delete.vertices = FALSE), NULL, gam);
    co <- co + (m[el[, 1]] == m[el[, 2]]);
  }
  co <- co / R;
  keep <- which(co >= 0.5);
  h <- igraph::subgraph_from_edges(g, keep, delete.vertices = FALSE);
  m <- .nm.leiden(h, co[keep], gam);
  m[igraph::degree(h) == 0] <- NA;
  list(membership = stats::setNames(m, igraph::V(g)$name), co = co, el = el);
}

# Module stability = mean co-assignment over its edges. Resolution: given, or the grid's most stable (mean over
# modules of 5+) whose largest module holds at most a quarter of the network (half below 200 nodes), fewer modules on ties.
.nm.resolution <- function(g, resolution = "auto", grid = c(0.5, 0.75, 1, 1.5, 2), R = 20, cached = NULL){
  nodes <- igraph::V(g)$name;
  fixed <- suppressWarnings(as.numeric(resolution));
  if(!is.na(fixed)) grid <- fixed;
  runs <- lapply(grid, function(gam){
    hit <- Filter(function(x) isTRUE(all.equal(x$gamma, gam)), cached);
    if(length(hit)) return(hit[[1]]);
    cs <- .nm.consensus(g, gam, R); m <- cs$membership; el <- cs$el;
    grp <- split(nodes, m); big <- grp[lengths(grp) >= 5];
    st <- vapply(big, function(x){ i <- el[, 1] %in% match(x, nodes) & el[, 2] %in% match(x, nodes); mean(cs$co[i]) }, 0);
    list(gamma = gam, membership = m, stab = round(st, 3), score = if(length(big)) mean(st) else 0, n = length(big),
         giant = max(c(0, lengths(big))) / length(nodes));
  });
  cap <- if(length(nodes) >= 200) 0.25 else 0.5;   # a module with a quarter of a large network is too broad to read (COVID PPI at 0.5: 826 of 2,297)
  sc <- vapply(runs, function(x) if(x$giant > cap) -1 + x$score else x$score, 0);
  best <- which(sc >= max(sc) - 0.02); best <- best[which.min(vapply(runs[best], `[[`, 0, "n"))];   # near-ties: fewer modules
  rb <- runs[[best]];
  all <- c(runs, Filter(function(x) !any(vapply(runs, function(y) isTRUE(all.equal(x$gamma, y$gamma)), TRUE)), cached));
  list(membership = rb$membership, stab = rb$stab, chosen = rb$gamma, runs = all[order(vapply(all, `[[`, 0, "gamma"))],
       grid = lapply(all[order(vapply(all, `[[`, 0, "gamma"))], function(x) list(resolution = x$gamma, stability = round(x$score, 3), modules = x$n, largest = round(x$giant, 3))));
}

# Do the features link to each other more than chance? Database interactions among them against B sets of measured
# molecules with the same mix of kinds (the layer measuring them) and database degrees (STRING's PPI enrichment, the null
# drawn from what was measured: a platform sees well-studied molecules, which have more links). seeds: the whole input
# list, whether or not in the network. Every database edge of the measured molecules is loaded, so links among random
# ones are complete. NULL without a database to query or data layers (feature lists).
.nm.links <- function(seeds, B = 1000){
  mt <- unlist(lapply(names(mdata.all)[mdata.all == 1], function(nm){
    ds <- tryCatch(readDataset(nm), error = function(e) NULL); if(is.null(ds)) return(NULL);
    ii <- rownames(.int.data(ds)); stats::setNames(rep(if(is.null(ds$type)) nm else as.character(ds$type)[1], length(ii)), ii) }));
  mt <- mt[!duplicated(names(mt))];   # a gene measured as transcript and protein: the first layer's kind
  meas <- setdiff(names(mt), c(.nm.currency, .nm.promiscuous));
  if(sum(seeds %in% meas) < 3 || length(meas) < 2 * sum(seeds %in% meas)) return(NULL);
  bg <- tryCatch(.nm.background(igraph::make_empty_graph(0, directed = FALSE) + igraph::vertices(meas)), error = function(e) NULL);
  if(is.null(bg) || bg$source != "database") return(NULL);
  g <- igraph::delete_vertices(bg$g, intersect(c(.nm.currency, .nm.promiscuous), igraph::V(bg$g)$name));
  pool <- intersect(meas, igraph::V(g)$name); f <- intersect(seeds, pool);   # molecules with a database interaction
  if(length(f) < 3) return(NULL);
  A <- igraph::as_adjacency_matrix(igraph::induced_subgraph(g, pool), sparse = TRUE)[pool, pool];
  ne <- function(i) sum(A[i, i]) / 2;
  obs <- ne(match(f, pool));
  bins <- stats::setNames(as.integer(factor(paste(mt[pool], .nm.bins(igraph::degree(g)[pool])))), pool);   # kind x degree bin
  null <- apply(.nm.draw(f, pool, bins, B), 2, ne);
  list(features = length(f), measured = length(pool), edges = obs, expected = round(mean(null), 1),
       lo = stats::quantile(null, 0.05, names = FALSE), hi = stats::quantile(null, 0.95, names = FALSE), p = signif((1 + sum(null >= obs)) / (B + 1), 3), pMin = signif(1 / (B + 1), 3));
}

# Module score per sample: first principal component of the members' z-scores in each layer with 3+ members
# (sign: up with the members' mean), scaled, averaged over the layers that measure the sample, each layer weighted by
# its members (every member one vote, as in one component over all members: COVID Module 1's 5 proteins counted as
# much as its 176 transcripts when layers weighed the same). Also each member's r with its layer's component and the
# component's share of the members' variance.
.nm.scores <- function(grp, dat){
  set.seed(1);   # the chance draws
  share <- function(Z){ d2 <- svd(Z, 0, 0)$d^2; d2[1] / sum(d2) };
  chance <- list();   # by layer and size: the share PC1 takes of as many of the layer's measured features, drawn at random
  smp <- unique(unlist(lapply(dat, function(d) colnames(d$X))));
  S <- matrix(NA, length(smp), 0, dimnames = list(smp, NULL));
  r <- numeric(0); layers <- list();
  for(i in seq_along(grp)){
    m <- grp[[i]];
    acc <- matrix(0, length(smp), 1, dimnames = list(smp, NULL)); cnt <- acc;
    ly <- list();
    for(d in dat){
      hit <- intersect(m, rownames(d$X));
      if(length(hit) < 3) { if(length(hit)) ly[[length(ly) + 1]] <- list(name = d$name, measured = length(hit)); next }
      Z <- .nm.z(d$X[hit, , drop = FALSE]);
      sv <- svd(Z, nu = 1, nv = 1);
      v <- sv$v[, 1]; if(stats::cor(v, colMeans(Z)) < 0) v <- -v;
      v <- as.numeric(scale(v));
      acc[colnames(Z), 1] <- acc[colnames(Z), 1] + length(hit) * v; cnt[colnames(Z), 1] <- cnt[colnames(Z), 1] + length(hit);
      rr <- stats::setNames(as.numeric(stats::cor(t(Z), v)), hit);
      new <- setdiff(hit, names(r)); r[new] <- rr[new];   # a gene measured as transcript and protein: the first layer's r
      key <- paste(d$name, length(hit));
      if(is.null(chance[[key]]) && !is.null(d$pool) && nrow(d$pool) > length(hit))
        chance[[key]] <- replicate(50, share(.nm.z(d$pool[sample(nrow(d$pool), length(hit)), , drop = FALSE])));
      ch <- chance[[key]];
      ly[[length(ly) + 1]] <- list(name = d$name, measured = length(hit), varExp = round(sv$d[1]^2 / sum(Z^2), 3),
                                   chance = if(is.null(ch)) NULL else round(mean(ch), 3), chance95 = if(is.null(ch)) NULL else round(stats::quantile(ch, 0.95, names = FALSE), 3));
    }
    layers[[i]] <- ly;
    if(any(cnt > 0)){
      s <- ifelse(cnt > 0, acc / pmax(cnt, 1), NA);
      S <- cbind(S, s); colnames(S)[ncol(S)] <- names(grp)[i];
    }
  }
  allm <- unlist(grp); rv <- stats::setNames(rep(NA_real_, length(allm)), allm); rv[names(r)] <- r;
  list(S = S, r = rv, layers = layers);
}

# Mean |r| between members of the same layer (pairs pooled over layers with 3+ members; 150 random members of a larger
# module) against B degree-matched node sets from the network nodes each layer measures. A module measured in two or more
# layers also gets each layer's own check (layers): the same members co-varying in transcripts and in proteins is a
# replication in a second kind of measurement. lo/hi: the null's 5th and 95th percentiles (the overview's band).
.nm.coherence <- function(m, Zl, bins, B = 100, names = NULL){
  part <- function(sets) vapply(seq_along(sets), function(j){ x <- sets[[j]]; if(length(x) < 3) return(c(0, 0));   # per layer: sum of |r| over member pairs, pairs
      C <- abs(tcrossprod(Zl[[j]][x, , drop = FALSE])); u <- C[upper.tri(C)]; c(sum(u), length(u)) }, numeric(2));
  sets <- lapply(Zl, function(Z){ x <- intersect(m, rownames(Z)); if(length(x) > 150) sample(x, 150) else x });   # pairs of 150 estimate a large module's mean well
  P <- part(sets);
  if(sum(P[2, ]) == 0) return(NULL);
  draws <- lapply(seq_along(Zl), function(j) if(length(sets[[j]]) < 3) NULL else .nm.draw(sets[[j]], rownames(Zl[[j]]), bins, B));
  N <- lapply(seq_len(B), function(b) part(lapply(seq_along(Zl), function(j)
    if(is.null(draws[[j]])) sets[[j]] else rownames(Zl[[j]])[draws[[j]][, b]])));
  test <- function(obs, null) list(meanAbsR = round(obs, 3), nullMean = round(mean(null, na.rm = TRUE), 3),
    lo = round(stats::quantile(null, 0.05, na.rm = TRUE, names = FALSE), 3), hi = round(stats::quantile(null, 0.95, na.rm = TRUE, names = FALSE), 3),
    p = signif((1 + sum(null >= obs, na.rm = TRUE)) / (B + 1), 3));
  on <- which(P[2, ] > 0);
  obs <- sum(P[1, ]) / sum(P[2, ]); null <- vapply(N, function(Q) sum(Q[1, ]) / sum(Q[2, ]), 0);
  c(test(obs, null),
    list(pMin = signif(1 / (B + 1), 3), measured = sum(lengths(sets)), obs = obs, null = null,   # obs, null: for .nm.covary, not written out
         layers = if(length(on) > 1) lapply(on, function(j) c(list(name = if(is.null(names)) j else names[[j]], measured = length(sets[[j]])),
           test(P[1, j] / P[2, j], vapply(N, function(Q) Q[1, j] / Q[2, j], 0))))));
}
# All modules at once: does the split co-vary more than random sets as a whole? Each module's co-variation and its B
# random sets in standard deviations of the B + 1 (so the two are exchangeable), summed over the modules, against the
# sum over the b-th random set of every module (draws are independent between modules). One or two strong modules
# count, which a count of modules at p < 0.05 loses (COVID, 10 modules: 2 at the 1/101 floor, a count p of 0.09).
# NULL with fewer than 2 modules checked.
.nm.covary <- function(coh){
  ok <- Filter(Negate(is.null), coh);
  if(length(ok) < 2) return(NULL);
  B <- length(ok[[1]]$null);
  Z <- vapply(ok, function(x){ v <- c(x$obs, x$null); s <- stats::sd(v, na.rm = TRUE);
    if(!is.finite(s) || s == 0) numeric(B + 1) else (v - mean(v, na.rm = TRUE)) / s }, numeric(B + 1));
  Z[!is.finite(Z)] <- 0;
  T <- rowSums(Z);
  list(modules = length(ok), p = signif((1 + sum(T[-1] >= T[1])) / (B + 1), 3), pMin = signif(1 / (B + 1), 3));
}
# Pathways: members against the database neighbourhood of the network (every node the databases link to its nodes;
# deg = their degrees there) of the same class (genes, proteins and TFs by Entrez id; metabolites by KEGG id),
# over-representation (hypergeometric); BH over all modules and pathways. Annotation, not evidence: a module is a dense
# connected part of the known network, whose members share pathways by construction. Sets with 10+ background nodes (5+ for metabolites) and 2+ members. Not the network's own nodes:
# a network of a few hundred nodes leaves no power (islet example, 159 nodes: best FDR 0.39 of 1,249 tests).
# The gene set libraries the modules can be tested with, per kind of node (genes and proteins; metabolites), only those
# the organism has for it and only for a kind with 10 or more nodes, as the factor summary offers each layer what its
# features match; defaults GO BP and KEGG
.nm.libs <- function(deg, type){
  org <- if(exists("data.org") && !is.null(data.org) && !is.na(data.org)) data.org else "hsa";
  nodes <- names(deg); ty <- type[nodes];
  has <- function(f) file.exists(.oa.lib.file(paste0(org, "/", f, ".rds")));
  genes <- if(sum((is.na(ty) | ty %in% c("gene", "protein", "TF")) & grepl("^[0-9]+$", nodes)) < 10) character() else
    c(if(!is.null(.fa.cell.sets(org))) "Cell types", if(!is.null(.fa.tf.sets(org))) "TF regulons", c("KEGG", "Reactome", "GO BP")[vapply(c("kegg", "reactome", "go_bp"), has, TRUE)]);
  mets <- if(sum(ty %in% "metabolite" | (is.na(ty) & grepl("^C[0-9]{5}$", nodes))) < 10) character() else
    c(c("KEGG", "Reactome", "WikiPathways")[vapply(c("keggm", "reactomem", "wikipathwaysm"), has, TRUE)], names(.fa.msea.lib()));   # + MetaboAnalyst's
  list(libs = list(gene = genes, metabolite = mets),
       default = c(gene = if("GO BP" %in% genes) "GO BP" else if(length(genes)) genes[1] else "", metabolite = if(length(mets)) mets[1] else ""));
}
# lib: per kind, c(gene = , metabolite = ); one name for both kinds
.nm.enrich <- function(grp, deg, type, lib = c(gene = "GO BP", metabolite = "KEGG")){
  if(is.null(names(lib))) lib <- c(gene = lib[1], metabolite = lib[1]);
  org <- if(exists("data.org") && !is.null(data.org) && !is.na(data.org)) data.org else "hsa";
  nodes <- names(deg); ty <- type[nodes];   # NA: a database node outside the network, classed by its id
  # minSize: sets of fewer background nodes are all-or-nothing (5 of 5) and top every list on fold. One library at a
  # time; "Cell types" = the factor summary's Human Protein Atlas cell type groups (.fa.cell.sets, util_factor_atlas.R)
  gl <- c(KEGG = "kegg", Reactome = "reactome", "GO BP" = "go_bp", "Cell types" = "cells", "TF regulons" = "tf");
  ml <- c(KEGG = "keggm", Reactome = "reactomem", WikiPathways = "wikipathwaysm", stats::setNames(rep("msea", length(.fa.msea.lib())), names(.fa.msea.lib())));
  cls <- list(gene = list(ids = nodes[(is.na(ty) | ty %in% c("gene", "protein", "TF")) & grepl("^[0-9]+$", nodes)], minSize = 10,
                          libs = gl[names(gl) == lib[["gene"]]]),
              metabolite = list(ids = nodes[ty %in% "metabolite" | (is.na(ty) & grepl("^C[0-9]{5}$", nodes))], minSize = 5, libs = ml[names(ml) == lib[["metabolite"]]]));
  rows <- list();
  for(cl in cls){
    U <- cl$ids;
    if(length(U) < 10) next;
    libs <- list();
    for(ln in names(cl$libs)){
      sets <- switch(cl$libs[[ln]], cells = .fa.cell.sets(org), tf = lapply(.fa.tf.sets(org), names), msea = .fa.msea.lib()[[ln]],
                     .fa.read.lib(org, cl$libs[[ln]]));   # module members: targets, unsigned
      sets <- lapply(sets, intersect, U);
      sets <- sets[lengths(sets) >= cl$minSize & lengths(sets) <= (if(ln %in% c("Cell types", "TF regulons")) Inf else 500)];   # a cell type's genes are many
      if(length(sets)) libs[[ln]] <- list(sets = sets, M = Matrix::sparseMatrix(i = rep(seq_along(sets), lengths(sets)), j = match(unlist(sets), U), x = 1, dims = c(length(sets), length(U))));
    }
    for(i in seq_along(grp)){
      mm <- intersect(grp[[i]], U);
      if(length(mm) < 3 || !length(libs)) next;
      for(ln in names(libs)){
        sets <- libs[[ln]]$sets; M <- libs[[ln]]$M;
        k <- as.numeric(M %*% as.numeric(U %in% mm));
        t <- which(k >= 2);
        if(!length(t)) next;
        ph <- stats::phyper(k[t] - 1, lengths(sets)[t], length(U) - lengths(sets)[t], length(mm), lower.tail = FALSE);
        rows[[length(rows) + 1]] <- data.frame(module = i, lib = ln, term = names(sets)[t], hits = k[t], size = lengths(sets)[t],
                                               p = ph, fold = k[t] / (lengths(sets)[t] * length(mm) / length(U)),
                                               ids = vapply(t, function(j) paste(intersect(sets[[j]], mm), collapse = ";"), ""),
                                               stringsAsFactors = FALSE);
      }
    }
  }
  out <- lapply(seq_along(grp), function(i) list());
  if(!length(rows)) return(out);
  e <- do.call(rbind, rows);
  e$fdr <- stats::p.adjust(e$p, "BH");
  lab <- .nm.labels(unique(unlist(grp)));
  for(i in seq_along(grp)){
    x <- e[e$module == i, , drop = FALSE];
    # the 10 best, significant or not (the card greys those at FDR >= 0.05; the label and the export use the significant
    # ones); ties: the most enriched first, not the largest
    x <- x[order(x$p, -x$fold), , drop = FALSE][seq_len(min(10, nrow(x))), , drop = FALSE];
    out[[i]] <- lapply(seq_len(nrow(x)), function(j) list(lib = x$lib[j], term = x$term[j], hits = x$hits[j], size = x$size[j], fold = round(x$fold[j], 2),
                                                          p = signif(x$p[j], 3), fdr = signif(x$fdr[j], 3),
                                                          members = I(unname(lab[strsplit(x$ids[j], ";", fixed = TRUE)[[1]]]))));
  }
  out;
}

# Each row of X (features x samples: module members, or the module scores) against each metadata column, adjusted as the
# module tests are (.fa.meta.assoc: the comparison that chose the features and the covariates, not the column itself):
# the partial r, signed for a number or two groups (positive: higher in the level attr "pos" names), else the partial
# R2. A linear model also with repeated samples: it describes, the
# p values are .fa.meta.assoc's.
.nm.gs <- function(X, meta, types, adj){
  smp <- intersect(colnames(X), rownames(meta));
  pos <- character();
  colOf <- function(cn){
    v <- meta[smp, cn];
    if(types[[cn]] == "cont") return(suppressWarnings(as.numeric(as.character(v))));
    v <- as.character(v); v[v %in% c("", "NA")] <- NA; f <- factor(v);
    if(nlevels(f) == 2){ f <- stats::relevel(f, .nm.ref(levels(f))); pos[cn] <<- levels(f)[2] }
    f;
  };
  usable <- function(v) if(is.numeric(v)) length(v) > 2 && stats::sd(v) > 0 else nlevels(v) > 1;
  out <- matrix(NA_real_, nrow(X), ncol(meta), dimnames = list(rownames(X), colnames(meta)));
  signed <- stats::setNames(rep(FALSE, ncol(meta)), colnames(meta));
  for(cn in colnames(meta)){
    C <- setdiff(adj, cn);
    df <- as.data.frame(lapply(stats::setNames(c(C, cn), c(C, cn)), colOf), check.names = FALSE);
    Y <- t(X[, smp, drop = FALSE]);
    ok <- stats::complete.cases(df) & stats::complete.cases(Y);
    if(sum(ok) < 5) next;
    df <- droplevels(df[ok, , drop = FALSE]); Y <- Y[ok, , drop = FALSE];
    if(!usable(df[[cn]])) next;
    C <- Filter(function(c) usable(df[[c]]), C);
    A <- if(length(C)) stats::model.matrix(~ ., df[, C, drop = FALSE]) else matrix(1, nrow(df), 1);
    F <- cbind(A, stats::model.matrix(~ x, data.frame(x = df[[cn]]))[, -1, drop = FALSE]);
    qa <- qr(A); qf <- qr(F);
    if(qf$rank <= qa$rank) next;
    rA <- colSums(qr.resid(qa, Y)^2); rF <- colSums(qr.resid(qf, Y)^2);
    r2 <- ifelse(rA > 0, pmax(0, 1 - rF / rA), NA);
    signed[cn] <- ncol(F) - ncol(A) == 1;
    out[, cn] <- if(signed[cn]) sign(qr.coef(qf, Y)[ncol(F), ]) * sqrt(r2) else r2;
  }
  structure(out, signed = signed, pos = pos);
}
# the reference of two groups: the control-like level (Control, nonICU, NotVentilated, healthy), else the first
.nm.ref <- function(lv){
  neg <- grepl("^(non|no|not|un|control|ctrl|healthy|normal|neg|wt|wild|placebo|baseline)", lv, ignore.case = TRUE);
  if(sum(neg) == 1) lv[neg] else lv[1];
}

.nm.flags <- function(m, seeds, din, coh, q, sc, stab, nE, label, layers = NULL){
  f <- list();
  add <- function(type, text) f[[length(f) + 1]] <<- list(type = type, text = text);
  ns <- sum(m %in% seeds);
  if(length(m) - ns > 2 * ns) add("partners", sprintf("%d of %d members are database partners, not your features", length(m) - ns, length(m)));
  if(length(m) >= 10 && nE > 0 && max(din) / nE >= 0.5) add("hub", sprintf("%s carries %d%% of its connections", label[[names(which.max(din))]], round(100 * max(din) / nE)));
  if(is.null(coh)) add("unmeasured", "fewer than 3 members measured in one layer, so it cannot be checked in your data")
  if(!is.null(q) && nrow(q) && length(sc) >= 100){
    t <- q[q$r2 >= 0.3 & q$fdr < 0.05, , drop = FALSE];
    if(nrow(t)) add("technical", sprintf("its score follows %s %s (R² %.2f)", t$layer[1], t$what[1], t$r2[1]));
  }
  if(!is.null(sc)){ few <- .fa.few(sc); if(few$flag) add("few", sprintf("%d%% of its score's spread comes from 3 samples", round(100 * few$share))) }
  ly <- Filter(function(l) !is.null(l$chance95), layers);
  if(length(ly)){ l <- ly[[which.max(vapply(ly, `[[`, 0, "measured"))]];   # the layer most of the score comes from
    if(l$varExp <= l$chance95) add("loose", sprintf("one score captures %d%% of its members' variation in %s, within what random sets of as many measured features take (%d%% on average), so its metadata links describe only part of it",
      round(100 * l$varExp), l$name, round(100 * l$chance))) }
  if(!is.null(stab) && !is.na(stab) && stab < 0.6) add("unstable", sprintf("its members are together in only %d%% of the runs on networks with 20%% of the edges dropped", round(100 * stab)));
  f;
}

# the significant pathway that best matches the module as a whole (Jaccard: shared / union), not the most enriched one,
# which is often a small set fully inside a large module (COVID: 12 of 526 members); else the two best-connected seeds
# KEGG disease maps share their genes with the process they act through (MHC class II: "Autoimmune thyroid disease",
# "Allograft rejection"), so a process within half of the best match names the module instead
.nm.disease <- "disease|infection|cancer|carcinoma|leukemia|lymphoma|melanoma|glioma|diabetes|asthma|rejection|arthritis|lupus|cardiomyopathy|sclerosis|hepatitis|tuberculosis|influenza|measles|malaria|toxoplasmosis|leishmaniasis|shigellosis|salmonella|pertussis|legionellosis|addiction|alcoholism|syndrome|dystrophy|atherosclerosis|carcinogenesis";
.nm.label <- function(e, mem){
  if(length(e)){
    j <- vapply(e, function(x) x$hits / (x$size + nrow(mem) - x$hits), 0);
    ok <- which(!grepl(.nm.disease, vapply(e, `[[`, "", "term"), ignore.case = TRUE) & j >= max(j) / 2);
    return(e[[if(length(ok)) ok[which.max(j[ok])] else which.max(j)]]$term);
  }
  s <- mem$label[mem$seed];
  paste(utils::head(s, 2), collapse = ", ");
}
