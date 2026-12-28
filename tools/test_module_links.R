## .nm.links on the whole input list (not its network members) with a null by kind x degree bin
suppressMessages(library(igraph))
src <- "R/util_network_modules.R"
for (e in parse(src)) if (is.call(e) && identical(e[[1]], as.name("<-")) &&
    as.character(e[[2]]) %in% c(".nm.links", ".nm.bins", ".nm.draw", ".nm.currency", ".nm.promiscuous")) eval(e, globalenv())
set.seed(3)
genes <- as.character(1:4000); mets <- sprintf("C%05d", 100:1099)
# genes: sparse PPI; metabolites: dense hubs (many links each)
E <- rbind(cbind(sample(genes, 12000, TRUE), sample(genes, 12000, TRUE)),
           cbind(sample(mets, 8000, TRUE), sample(genes, 8000, TRUE)))
Gdb <- simplify(graph_from_edgelist(E, directed = FALSE))
DS <- list(rna = list(type = "rna_b", X = matrix(0, 4000, 2, dimnames = list(genes, NULL))),
           met = list(type = "met_t", X = matrix(0, 1000, 2, dimnames = list(mets, NULL))))
mdata.all <- list(rna = 1, met = 1); readDataset <- function(nm) DS[[nm]]; .int.data <- function(ds) ds$X
.nm.background <- function(g0) list(g = induced_subgraph(Gdb, intersect(V(g0)$name, V(Gdb)$name)), source = "database", dbs = "ppi")

# 1. a random list (no real linkage): the whole list is not linked more than chance
ps <- replicate(20, .nm.links(c(sample(genes, 300), sample(mets, 100)), B = 200)$p)
cat("random lists, p:", round(ps, 2), "\n")
stopifnot(mean(ps < 0.05) <= 0.15)
# the old way: only the list's members in a network built from its top 100 (first-order) -> biased upwards
full <- c(sample(genes, 1200), sample(mets, 100)); top <- full[1:100]
net <- unique(c(top, unlist(lapply(top, function(v) neighbors(Gdb, v)$name))))
nb <- unique(unlist(lapply(top, function(v) neighbors(Gdb, v)$name)))
old <- .nm.links(intersect(full, net), B = 200); new <- .nm.links(full, B = 200)
cat("network members only: obs", old$edges, "exp", old$expected, "p", old$p, " | whole list: obs", new$edges, "exp", new$expected, "p", new$p, "\n")
stopifnot(new$p > 0.05, old$p < 0.01)

# 2. kind x degree: a list of mostly metabolites (hubs here) vs genes of the same degree are not interchangeable
L <- c(sample(mets, 200), sample(genes, 50))
r <- .nm.links(L, B = 200); cat("metabolite-rich random list p", r$p, "\n")
stopifnot(r$p > 0.05, r$features <= 250, r$features > 200)

# 3. a truly linked list is found
cl <- largest_component(induced_subgraph(Gdb, intersect(genes, V(Gdb)$name)))
h <- names(sort(degree(cl), decreasing = TRUE))[1]
lk <- unique(c(h, neighbors(cl, h)$name))[1:40]; lk2 <- unique(unlist(lapply(lk[2:10], function(v) neighbors(cl, v)$name)))
rl <- .nm.links(unique(c(lk, lk2, sample(genes, 50))), B = 200); cat("linked list p", rl$p, "\n")
stopifnot(rl$p < 0.01)
cat("test_links: OK\n")
