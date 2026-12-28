## Self-check of the network viewer's "Network modules" layout (UpdateModuleLayout, util_compartment_layout.R): one
## circle per module of the last Network modules run, apart from each other, the other nodes in a grey group;
## without a run it says so. The modules page's View network opens "All modules" (PrepareModuleNets("all"),
## util_network_modules.R): every module's nodes, no grey group; a second run replaces the module networks. Rscript tools/test_module_layout.R (from OmicsAnalystR/)
source("R/util_kg.R"); source("R/util_compartment_layout.R"); source("R/util_network_modules.R")
set.seed(3)
mods <- lapply(1:3, function(m) paste0("m", m, "_", 1:(6 + 4 * m)))
loose <- paste0("x", 1:12)
el <- do.call(rbind, c(lapply(mods, function(v) t(utils::combn(v, 2))[sample(choose(length(v), 2), 2 * length(v)), ]),
                       list(cbind(loose, sample(unlist(mods), 12)), c(mods[[1]][1], mods[[2]][1]), c(mods[[2]][2], mods[[3]][2]))))
g <- igraph::graph_from_edgelist(el, directed = FALSE)
ppi.comps <- list(net = g); current.net.nm <- "net"; current.msg <- ""
f <- tempfile(fileext = ".json")
stopifnot(UpdateModuleLayout(f) == "NA", grepl("Network modules", current.msg))   # no run yet
.nm.last <- list(grp = stats::setNames(mods, paste("Module", 1:3)), labels = c("cell cycle", "immune response", "lipid metabolism"))
stopifnot(UpdateModuleLayout(f) == f)
d <- jsonlite::fromJSON(f)
stopifnot(nrow(d$nodes) == igraph::vcount(g), identical(d$compartments$label, c("Module 1", "Module 2", "Module 3", "Not in a module")),
          identical(d$compartments$count, c(10L, 14L, 18L, 12L)), d$compartments$desc[2] == "immune response", length(d$copies) == 0)
# each module's circle (centre, radius from its nodes) clear of the others
cir <- lapply(paste("Module", 1:3), function(m){ p <- as.matrix(d$nodes[d$nodes$compartment == m, c("x", "y")]); c0 <- colMeans(p)
  list(c = c0, r = max(sqrt(rowSums(sweep(p, 2, c0)^2)))) })
gap <- combn(3, 2, function(ij){ a <- cir[[ij[1]]]; b <- cir[[ij[2]]]; sqrt(sum((a$c - b$c)^2)) - a$r - b$r })
stopifnot(all(gap > 0))
# View network: all modules as one network of the Network menu, laid out with no grey group
.nm.last$g <- g; .nm.last$seeds <- c(mods[[1]][1:3], mods[[3]][1])
overall.graph <- igraph::set_vertex_attr(g, "label", value = igraph::V(g)$name)
ppi.comps <- list(subnetwork1 = g); net.stats <- data.frame(Node = igraph::vcount(g), Edge = igraph::ecount(g), Query = 4, row.names = "subnetwork1")
for (run in 1:2) all <- PrepareModuleNets("all")
stopifnot(all == "All modules - 3 modules", length(ppi.comps) == 5, identical(names(ppi.comps)[1:2], c("subnetwork1", all)),
          setequal(igraph::V(ppi.comps[[all]])$name, unlist(mods)), net.stats[all, "Query"] == 4,
          grepl("^Module 2 - immune response$", PrepareModuleNets("Module 2")), !is.null(igraph::V(ppi.comps[[all]])$label))
current.net.nm <- all; d2 <- jsonlite::fromJSON(UpdateModuleLayout(f))
stopifnot(identical(d2$compartments$label, paste("Module", 1:3)))
cat("module circles apart, smallest gap", round(min(gap) / max(vapply(cir, `[[`, 0, "r")), 2), "x the largest radius\nok\n")
