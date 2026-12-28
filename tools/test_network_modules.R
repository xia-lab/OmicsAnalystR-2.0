## Self-check of GenerateNetworkModules (util_network_modules.R) on a planted network: 3 dense modules of 20 genes
## (12 seeds each) wired into a 3,000-gene power-law network, a hub linked to 150 random genes, 20 random seeds (seeds
## are 2% of the network, as in a real interactome). Partners are the connectors of a Steiner forest (.nm.connectors):
## it joins seeds, it does not complete modules, so a planted module is its seeds (they link directly), and random
## seeds can be bridged in. The hub must be left out, each planted module found (10+ of its seeds) and stable, the one
## with no shared signal not co-varying, and the group-driven one tied to the group
## (reported apart when the group is the comparison that chose the seeds). The builder's Degree-bias Filter
## (.nm.partners) must keep no partner for random seeds. Without a recorded database query the builder's network is
## the background, and the overall links test (.nm.links) needs a database: run with the planted network as one, the
## seeds must link more than random measured genes and random seeds must not.
## Rscript tools/test_network_modules.R (from OmicsAnalystR/)
suppressMessages({ library(igraph); library(Matrix) })
source("R/util_kg.R"); source("R/util_factor_atlas.R"); source("R/util_network_modules.R"); source("R/metadata_utils.R"); source("R/util_compartment_layout.R")
.oa.lib.file <- local({ d <- normalizePath("../../data"); function(rel) file.path(d, rel) })   # the libraries the menus offer (.nm.libs)
od <- setwd(tempdir()); on.exit(setwd(od)); unlink("network_modules_cache.rds")
set.seed(7)
nb <- 3000; bg <- as.character(1001:(1000 + nb))
g <- sample_fitness_pl(nb, 15000, exponent.out = 2.3); V(g)$name <- bg
mods <- lapply(0:2, function(i) as.character(5001 + 20 * i + 0:19)); hub <- "6001"
el <- do.call(rbind, lapply(mods, function(m) t(combn(m, 2))[runif(190) < 0.3, ]))
el <- rbind(as_edgelist(g), el, cbind(unlist(mods), sample(bg, 60)), cbind(hub, sample(bg, 150)))   # each planted gene has 1 link out
overall.graph <- simplify(graph_from_edgelist(el, directed = FALSE))
ids <- V(overall.graph)$name; n <- length(ids)
seeds <- c(mods[[1]][1:12], mods[[2]][1:12], mods[[3]][1:12], sample(bg, 20))
expr.vec <- setNames(rnorm(length(seeds)), seeds)
net.info <- list(gene.ids = ids); omics.net <- list(node.data = data.frame(Id = ids, Label = paste0("G", ids)))
ns <- 120; grp <- factor(rep(c("A", "B"), each = ns / 2)); smp <- paste0("S", 1:ns)
X <- matrix(rnorm(n * ns), n, ns, dimnames = list(ids, smp))
X[mods[[1]], ] <- X[mods[[1]], ] + matrix(rnorm(ns) + 1.5 * (grp == "B"), 20, ns, byrow = TRUE)   # tied to the group
X[mods[[2]], ] <- X[mods[[2]], ] + matrix(rnorm(ns), 20, ns, byrow = TRUE)                       # co-varies, no group
mdata.all <- c(rna = 1); ds <- list(type = "rna_b", readableType = "Transcriptomics", data.proc = X)
readDataset <- function(nm) ds; .int.data <- function(ds) ds$data.proc; readDataQs <- function(...) stop("none")
age <- rnorm(ns)
.get.rdt.set <- function() list(dataSet = list(meta.info = data.frame(Group = grp, Age = age, row.names = smp),
                                               meta.types = c(Group = "disc", Age = "cont"), id.cols = character()))
.fa.read.lib <- function(org, nm) if(nm %in% c("kegg", "go_bp")) list("Path one" = c(mods[[1]][1:15], sample(bg, 5)), "Path two" = c(mods[[2]][5:18], sample(bg, 5)),
                                                    "Random" = sample(ids, 30)) else list()

stopifnot(GenerateNetworkModules("nm.json", covs = "Age") == 1)
x <- jsonlite::fromJSON("nm.json", simplifyVector = FALSE)
mem <- lapply(x$modules, function(m) vapply(m$members, `[[`, "", "id"))
stopifnot(length(mem) >= 3, !(hub %in% unlist(mem)), x$partnersKept <= x$partnersPicked)
held <- vapply(mods, function(m) max(vapply(mem, function(y) length(intersect(m[1:12], y)), 0)), 0)
# borderline marks only partners
stopifnot(!any(unlist(lapply(x$modules, function(m) vapply(m$members, function(z) z$borderline && z$seed, TRUE)))))
stopifnot(all(held >= 10))
# the page's module map: every module's nodes, each in its module; links inside a module join two of its nodes
mp <- x$map; mm <- unlist(mp$m); ee <- matrix(unlist(mp$e), 2) + 1
stopifnot(setequal(unlist(mp$id), unlist(mem)), all(unlist(mp$id)[mm == 0] %in% mem[[1]]), length(mp$colors) == length(mem),
          all(mm[ee[1, ]] == mm[ee[2, ]]), all(abs(unlist(mp$x)) <= 1), all(vapply(mp$links, function(l) l[[1]] < l[[2]] && l[[3]] > 0, TRUE)))
mod <- function(k) x$modules[[which.max(vapply(mem, function(y) length(intersect(mods[[k]], y)), 0))]]
stopifnot(mod(1)$link$name == "Group", mod(1)$pathways[[1]]$term == "Path one", mod(1)$coherence$p < 0.05)
stopifnot(mod(3)$coherence$p >= 0.05, is.null(mod(3)$link), mod(1)$label == "Path one")
stopifnot(length(mod(1)$score) == length(x$sampleData$samples), length(x$sampleData$columns) == 2)
stopifnot(all(vapply(1:3, function(k) mod(k)$stability > 0.9, TRUE)), is.null(x$links))
# the overview's band: the null's 5th to 95th percentiles around its mean; one layer, so no per-layer checks
stopifnot(with(mod(1)$coherence, lo <= nullMean && nullMean <= hi && meanAbsR > hi), is.null(mod(1)$coherence$layers))
# a module measured in two layers, co-varying in the first only: each layer checked on its own, pooled in between
Zc <- function(shared) { Z <- matrix(rnorm(400 * ns), 400, ns, dimnames = list(c(mods[[1]], setdiff(ids, unlist(mods))[1:380]), smp))
  if(shared) Z[mods[[1]], ] <- Z[mods[[1]], ] + matrix(rnorm(ns), 20, ns, byrow = TRUE); .nm.z(Z) / sqrt(ns - 1) }
cl <- .nm.coherence(mods[[1]], list(Zc(TRUE), Zc(FALSE)), .nm.bins(degree(overall.graph)), names = c("RNA", "Protein"))
stopifnot(vapply(cl$layers, `[[`, "", "name") == c("RNA", "Protein"), cl$layers[[1]]$p < 0.05, cl$layers[[2]]$p >= 0.05,
          cl$layers[[2]]$meanAbsR < cl$meanAbsR, cl$meanAbsR < cl$layers[[1]]$meanAbsR)
# all modules at once: the planted split co-varies as a whole (two of three modules share a signal), modules of random
# genes do not; the draws behind it are not written out
stopifnot(x$covary$p <= x$covary$pMin, x$covary$modules == length(mem), is.null(mod(1)$coherence[["null"]]))   # [[ ]]: $null would match nullMean
Zr <- list(Zc(FALSE)); br <- .nm.bins(degree(overall.graph))
rnd <- vapply(1:20, function(i) .nm.covary(lapply(1:5, function(k) .nm.coherence(sample(rownames(Zr[[1]]), 15), Zr, br)))$p, 0)
stopifnot(mean(rnd < 0.05) <= 0.15)

# the same request again is answered from memory (identical file, nothing added); other data are computed afresh
n0 <- length(.nm.memo)
stopifnot(GenerateNetworkModules("nm_again.json", covs = "Age") == 1, identical(readLines("nm.json"), readLines("nm_again.json")), length(.nm.memo) == n0)
ds$data.proc[mods[[1]][1], 1] <- ds$data.proc[mods[[1]][1], 1] + 1   # a value of a network node
stopifnot(GenerateNetworkModules("nm_again.json", covs = "Age") == 1, length(.nm.memo) == n0 + 1)
ds$data.proc[mods[[1]][1], 1] <- ds$data.proc[mods[[1]][1], 1] - 1

# the modules as networks of the viewer's menu, after the builder's subnetworks, with its node attributes; called again,
# they replace themselves
V(overall.graph)$abundance <- seq_len(vcount(overall.graph))
ppi.comps <- list(subnetwork1 = overall.graph)
net.stats <- data.frame(Node = vcount(overall.graph), Edge = ecount(overall.graph), Query = length(seeds), row.names = "subnetwork1")
v <- PrepareModuleNets("Module 1"); invisible(PrepareModuleNets("Module 2"))
h <- ppi.comps[[v]]
stopifnot(v == paste("Module 1 -", x$modules[[1]]$label), identical(names(ppi.comps), rownames(net.stats)),
          length(ppi.comps) == 2 + length(x$modules), setequal(V(h)$name, mem[[1]]),   # + "All modules - k modules"
          setequal(V(ppi.comps[[PrepareModuleNets("all")]])$name, unlist(mem)), net.stats[v, "Node"] == length(mem[[1]]),
          all(V(h)$abundance == match(V(h)$name, V(overall.graph)$name)), PrepareModuleNets("Module 99") == "")

# the group as the comparison that chose the seeds: reported as such, not as the module's link; a column that only
# echoes the group (as severity echoes COVID vs control) is tested beyond the group, so it is no link
unlink("network_modules_cache.rds")
echo <- as.numeric(grp == "B") + rnorm(ns, sd = 0.1); rdt0 <- .get.rdt.set
.get.rdt.set <- function() { r <- rdt0(); r$dataSet$meta.info$Echo <- echo; r$dataSet$meta.types <- c(r$dataSet$meta.types, Echo = "cont"); r }
stopifnot(GenerateNetworkModules("nm2.json", covs = "Age", seedCol = "Group") == 1)
y <- jsonlite::fromJSON("nm2.json", simplifyVector = FALSE)
m1 <- y$modules[[which.max(vapply(y$modules, function(m) length(intersect(mods[[1]], vapply(m$members, `[[`, "", "id"))), 0))]]
echoFdr <- function(m) Filter(function(a) a$name == "Echo", m$meta)[[1]]$fdr
stopifnot(m1$seedLink$name == "Group", is.null(m1$link) || m1$link$name != "Group", y$beyond == "Group", echoFdr(m1) >= 0.05)
stopifnot(GenerateNetworkModules("nm3.json", covs = "Age") == 1)   # without a chosen comparison the echo is linked
y3 <- jsonlite::fromJSON("nm3.json", simplifyVector = FALSE)
m3 <- y3$modules[[which.max(vapply(y3$modules, function(m) length(intersect(mods[[1]], vapply(m$members, `[[`, "", "id"))), 0))]]
stopifnot(is.null(y3$beyond), echoFdr(m3) < 0.05)
.get.rdt.set <- rdt0
# co-variation beyond the group: module 1 also shares a within-group signal, so it still co-varies
stopifnot(identical(unlist(y$residual$columns), c("Group", "Age")), m1$coherence$p < 0.05)
# rows that differ only by the group correlate in the raw values, not once the group is removed
Xg <- matrix(rnorm(20 * ns), 20, ns, dimnames = list(paste0("g", 1:20), smp)) + matrix(3 * (grp == "B"), 20, ns, byrow = TRUE)
mr <- function(Z) mean(abs(tcrossprod(Z)[upper.tri(diag(20))]))
Zg <- .nm.resid(list(ds = list(data.proc = rbind(X, Xg)), X = Xg), .get.rdt.set()$dataSet$meta.info, c(Group = "disc"), "Group")
stopifnot(mr(.nm.z(Xg) / sqrt(ns - 1)) > 0.5, mr(Zg) < 0.15)
# the hidden-factor count (sva's "be" rule): 2 planted factors over noise
Fx <- matrix(rnorm(1000), 500) %*% matrix(rnorm(2 * ns), 2) + matrix(rnorm(500 * ns), 500)
stopifnot(.nm.nsv(Fx - rowMeans(Fx), matrix(1, ns, 1)) == 2)

# the builder's Degree-bias Filter: random seeds keep no partner (the old random-walk filter kept 101-557 on a 15,000-node network)
r <- vapply(1:5, function(i) length(.nm.partners(overall.graph, sample(ids, 60), setdiff(ids, seeds))$kept), 0)
stopifnot(all(r <= 1))

# the overall links test, with the planted network standing in for the database
nb0 <- .nm.background; .nm.background <- function(g0) list(g = overall.graph, source = "database", dbs = "test")
lk <- .nm.links(seeds); rk <- .nm.links(sample(bg, length(seeds))); .nm.background <- nb0
stopifnot(lk$p <= lk$pMin, lk$edges > 2 * lk$expected, rk$p >= 0.05, lk$lo <= lk$expected, lk$expected <= lk$hi, lk$edges > lk$hi)
cat("ok\n")

# labels: a process pathway close to the best match names the module rather than a disease map sharing its genes
e <- list(list(term = "Autoimmune thyroid disease", hits = 7, size = 10), list(term = "Antigen processing and presentation", hits = 9, size = 19))
stopifnot(.nm.label(e, data.frame(id = 1:14)) == "Antigen processing and presentation")
cat("labels ok\n")

# module score over layers: each layer weighted by its members, so 3 proteins do not count as much as 40 transcripts
p <- rnorm(80); q <- rnorm(80); sm <- paste0("S", 1:80)
lyA <- list(name = "Transcriptomics", X = matrix(rep(p, each = 40) + rnorm(3200, sd = 0.5), 40, 80, dimnames = list(paste0("g", 1:40), sm)))
lyB <- list(name = "Proteomics", X = matrix(rep(q, each = 3) + rnorm(240, sd = 0.5), 3, 80, dimnames = list(paste0("p", 1:3), sm)))
sc <- .nm.scores(list(M = c(paste0("g", 1:40), paste0("p", 1:3))), list(lyA, lyB))$S[, 1]
stopifnot(cor(sc, p) > 0.95, abs(cor(sc, q)) < 0.3)
cat("layer weights ok\n")

# the share one score captures, against random sets of as many measured features: a planted module above, noise within
pool <- matrix(rnorm(500 * 80), 500, 80, dimnames = list(paste0("n", 1:500), sm))
lyA$pool <- pool; lyN <- list(name = "Noise", X = pool[1:30, ], pool = pool)
l1 <- .nm.scores(list(M = paste0("g", 1:40)), list(lyA))$layers[[1]][[1]]
l2 <- .nm.scores(list(M = paste0("n", 1:30)), list(lyN))$layers[[1]][[1]]
stopifnot(l1$varExp > 0.6, l1$chance95 < 0.2, l2$varExp <= l2$chance95 * 1.2)
fl <- .nm.flags(paste0("n", 1:30), paste0("n", 1:30), setNames(rep(1, 30), paste0("n", 1:30)), list(), NULL, NULL, NULL, 30, list(), list(l2))
stopifnot(l2$varExp > l2$chance95 || "loose" %in% vapply(fl, `[[`, "", "type"))
cat("captured share ok\n")

# each member against each column, as the module tests (beyond the group): signed partial r, Control the reference;
# three groups give the partial R2
grp2 <- rep(c("COVID", "Control"), 40); sev <- rnorm(80); site <- rep(c("a", "b", "c", "d"), 20)
meta <- data.frame(Condition = grp2, SOFA = sev, Site = site, row.names = sm)
X <- rbind(up = (grp2 == "COVID") * 2 + rnorm(80, sd = 0.3), sev = (grp2 == "COVID") * 3 + sev + rnorm(80, sd = 0.3), noise = rnorm(80))
colnames(X) <- sm
gs <- .nm.gs(X, meta, c(Condition = "disc", SOFA = "cont", Site = "disc"), "Condition")
stopifnot(gs["up", "Condition"] > 0.9, gs["sev", "SOFA"] > 0.9, abs(gs["noise", "SOFA"]) < 0.3,
          attr(gs, "pos")[["Condition"]] == "COVID", attr(gs, "signed")[["SOFA"]], !attr(gs, "signed")[["Site"]], all(gs[, "Site"] >= 0))
stopifnot(.nm.ref(c("ICU", "nonICU")) == "nonICU", .nm.ref(c("NotVentilated", "Ventilated")) == "NotVentilated", .nm.ref(c("F", "M")) == "F")
cat("gene significance ok\n")
# the viewer's tissue / cell-type links (GetLinkContexts): a tissue's own links found under their 0-based index, a pair
# it lacks and a metabolite's link not
f <- file.path(Sys.getenv("OA_SQLITE", "/home/zgy/sqlite"), "contextNet.sqlite")
if(file.exists(f)){
  .oa.sqlite.file <- function(nm) f
  con <- DBI::dbConnect(RSQLite::SQLite(), f); L <- DBI::dbGetQuery(con, "SELECT id1, id2 FROM t_36 LIMIT 3"); DBI::dbDisconnect(con)
  ppi.comps <- list(n = igraph::graph_from_edgelist(rbind(c("C00031", L$id1[1]), as.matrix(L), c("999999990", "999999991")), directed = FALSE))
  current.net.nm <- "n"; data.org <- "hsa"
  x <- jsonlite::fromJSON(GetLinkContexts(), simplifyVector = FALSE)
  li <- Filter(function(c) c$label == "Liver", x$contexts)
  stopifnot(length(x$links) == 4, length(li) == 1, identical(unlist(li[[1]]$e), 0:2), !any(grepl("^Cells - ", vapply(x$contexts, `[[`, "", "label"))))
  data.org <- "mmu"; stopifnot(GetLinkContexts() == "{}")
  cat("link contexts ok\n")
}
