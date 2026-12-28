## Self-check of util_cluster_eval.R: three real groups pass the continuum test and their samples are confidently labelled; one elongated
## Gaussian (which K-means still splits in three) does not pass. Rscript tools/test_cluster_eval.R (from OmicsAnalystR/)
source("R/util_cluster_eval.R"); source("R/util_factor_atlas.R"); source("R/clustering_utils.R"); source("R/util_diffnet.R")   # .snf.k, .snf.affinity; .dn.shuffler
set.seed(3); n <- 90
layer <- function(mu, p) matrix(stats::rnorm(p * n), p) + outer(rnorm(p), mu)
g <- rep(1:3, each = n / 3); mu <- c(-1.5, 0, 1.5)[g]
grp <- list(layer(mu, 200), layer(mu, 50))
Z <- .ce.balanced(grp); cl <- kmeans(Z, 3, nstart = 10)$cluster
ct <- .ce.continuum(Z, cl, B = 100); P <- .ce.post(Z, cl); own <- P[cbind(1:n, cl)]
stopifnot(ct$groups, dim(P) == c(n, 3), median(own) > 0.9)
t <- rnorm(n); cont <- list(layer(2 * t, 200), layer(2 * t, 50))       # a gradient, no groups
Z0 <- .ce.balanced(cont); c0 <- kmeans(Z0, 3, nstart = 10)$cluster
c0t <- .ce.continuum(Z0, c0, B = 100)
stopifnot(!c0t$groups)
# a sample moved to the wrong cluster is unlikely to belong there; a one-sample cluster gives NA, not an error
w <- cl; w[1] <- setdiff(1:3, cl[1])[1]; stopifnot(.ce.post(Z, w)[1, w[1]] < 0.5)
w <- cl; w[1] <- 4; stopifnot(dim(.ce.post(Z, w)) == c(n, 4))
# SNF: labels judged in its own network, which is drawn with each edge's strongest layer; two rings (no linear split)
th <- runif(n, 0, 2 * pi); rg <- rep(1:2, each = n / 2); lat <- cbind(c(1, 2.2)[rg] * cos(th), c(1, 2.2)[rg] * sin(th))
rings <- lapply(c(200, 50), function(p) matrix(rnorm(p * 2), p) %*% t(lat) + matrix(rnorm(p * n, sd = 0.3), p))
K <- .snf.k(n); W <- SNFtool::SNF(lapply(rings, function(x) .snf.affinity(t(x), K)), K, 10)
rc <- SNFtool::spectralClustering(W, 2)
rdt <- list(clustType = "SNF", clustDistMat = W); W1 <- .ce.network(rdt, paste0("s", 1:n))
S <- .ce.share(W1, rc); own <- S[cbind(1:n, rc)]
stopifnot(abs(rowSums(S) - 1) < 1e-9, sum(S[cbind(1:n, 3 - rc)] > own) <= 3)    # rings: few uncertain labels
nv <- .ce.netview(W1, .ce.nb(W1), rc, rings, list(list(type = "a"), list(type = "b")), "SNF")
stopifnot(length(nv$x) == n, all(nv$layer %in% 1:2), abs(sum(nv$share[[1]]) - 1) < 0.01)
stopifnot(is.null(.ce.network(list(clustType = "K-means", clustDistMat = W), paste0("s", 1:n))))   # left over from SNF
# silhouette in the space the method clustered: a network of two cliques gives 1; the rings in SNF's network and the
# three groups in the joined layers are mostly well placed
Wb <- outer(rep(1:2, each = 5), rep(1:2, each = 5), "==") * 1; diag(Wb) <- 0
stopifnot(all(.ce.sil(rep(1:2, each = 5), Wb, NULL) == 1), mean(.ce.sil(rc, W1, rings) > 0) > 0.9, median(.ce.sil(cl, NULL, grp)) > 0.2)
# the data-driven K names a runner-up only when it scores within 85% of the pick; SNF's eigengaps come back for it
stopifnot(grepl("K = 2 scores 90%", .k.close(3, c(`2` = 0.9, `3` = 1, `4` = 0.2))), .k.close(3, c(`2` = 0.5, `3` = 1)) == "",
          { source("R/misc_utils.R"); length(estimateClusters(W, 2:10)$gaps) == 9 })
# layers: three layers built on the same groups agree; samples 1 and 46 (different groups) swapped in layer 3 are
# flagged, layer 3 named and each found as the other's partner; a few others may be flagged too (over 30 simulated
# datasets both were always flagged, with 0-2 of the 88 others)
set.seed(5); three <- c(grp, list(layer(mu, 80))); three[[3]][, c(1, 46)] <- three[[3]][, c(46, 1)]
la <- .ce.layers(three, c("A", "B", "C"))
stopifnot(la$informative, all(la$flag[c(1, 46)]), sum(la$flag) <= 4, la$suspect[c(1, 46)] == "C", la$partner[c(1, 46)] == c(46, 1))
stopifnot(!.ce.layers(list(matrix(rnorm(50 * n), 50), matrix(rnorm(40 * n), 40)), c("A", "B"))$informative)   # unrelated layers
stopifnot(is.null(.ce.layers(grp[1], "A")))
# factor labels from a rerun with the same method are not used
d <- tempfile(); dir.create(d); old <- setwd(d)
jsonlite::write_json(list(method = "MCIA", fit = 1.5), "factor_atlas_1.json", auto_unbox = TRUE, digits = NA)
stopifnot(!is.null(.ce.latest("factor_atlas_", "mcia", 1.5)), is.null(.ce.latest("factor_atlas_", "mcia", 2.5)))
setwd(old)
# gene sets per cluster (GO BP by default): with cell types, a cluster with raised T-cell marker genes names T-cells; K-means clusters of
# noise name nothing (sets judged against random sets of the same size, not against shuffled labels)
source("R/util_factor_atlas.R"); lib.path <- "../../data/"; .oa.lib.file <- function(rel) paste0(lib.path, rel); data.org <- "hsa"
cs <- readRDS(.oa.lib.file("hsa/cell_type_groups.rds"))$sets
ids <- unique(c(sample(cs[["T-cells"]], 40), sample(unlist(cs), 1500)))
G <- matrix(rnorm(length(ids) * n), length(ids), dimnames = list(ids, paste0("s", 1:n)))
G[ids %in% cs[["T-cells"]], g == 1] <- G[ids %in% cs[["T-cells"]], g == 1] + 1.5
stopifnot(.ce.sets(list(G), list(list(type = "rna")), g)$lib == "GO BP")
gs <- .ce.sets(list(G), list(list(type = "rna")), g, "Cell types")
stopifnot(gs$lib == "Cell types", gs$clusters[[1]]$pos[[1]]$term == "T-cells", length(gs$clusters[[2]]$pos) == 0)
t1 <- gs$clusters[[1]]$pos[[1]]   # the panel's table: hits of the set's measured features, p, FDR
stopifnot(t1$size >= 20, t1$nLe > 0, t1$nLe <= t1$size, t1$p <= t1$fdr, t1$fdr < 0.05, length(t1$ids) > 0, all(t1$ids %in% rownames(G)))
N <- matrix(rnorm(length(ids) * n), length(ids), dimnames = dimnames(G))
gn <- .ce.sets(list(N), list(list(type = "rna")), kmeans(t(N), 3, nstart = 5)$cluster, "Cell types")
stopifnot(sum(vapply(gn$clusters, function(x) length(x$pos) + length(x$neg), 0)) == 0)
# T-cell genes moving together for a reason unrelated to the labels: random sets alone (independent genes) would call
# them in a random cluster; shuffled labels keep it out
Cg <- N; tci <- ids %in% cs[["T-cells"]]; Cg[tci, ] <- Cg[tci, ] + outer(rep(1, sum(tci)), rnorm(n))
gc <- .ce.sets(list(Cg), list(list(type = "rna")), sample(rep(1:3, length.out = n)), "Cell types")
stopifnot(!any(unlist(lapply(gc$clusters, function(x) vapply(c(x$pos, x$neg), `[[`, "", "term"))) == "T-cells"))
stopifnot(.ce.sets(grp, list(list(type = "a"), list(type = "b")), g)$lib == "")   # no gene ids: no library
# one library per layer: each its own pick; a layer without gene ids gets none, whatever was asked
g2 <- .ce.sets(list(G, grp[[1]]), list(list(type = "rna"), list(type = "a")), g, "Cell types|GO BP")
stopifnot(identical(as.character(g2$lib), c("Cell types", "")), length(g2$libs[[2]]) == 0, g2$clusters[[1]]$pos[[1]]$term == "T-cells")
# metadata against the clusters: a grouping column is found and describes its cluster; numbers typed as categories are tested
# as numbers; an identifier is skipped. Repeated samples: clusters that follow individuals make any trait of the individuals
# look linked to them when samples count as independent; shuffles of whole individuals keep the false positives near 5%
owd <- setwd(tempdir())   # .ce.char writes cluster_characterization.csv
md <- data.frame(grp = c("a", "b", "c")[g], age = as.character(round(40 + 10 * rnorm(n))), id = paste0("s", 1:n))
cc <- .ce.char(md, c(grp = "disc", age = "disc", id = "disc"), g)
stopifnot(identical(cc$rows$name, c("grp", "age")), cc$rows$effect[1] > 0.9, cc$rows$test[2] == "Kruskal-Wallis",
          grepl("^grp: 100% a", cc$profile[[1]][1]), is.null(cc$person))
# agreement with a category column: the same partition gives an adjusted Rand index of 1 (none for numbers), and its counts for the flow diagram
stopifnot(cc$rows$ari[1] == 1, is.na(cc$rows$ari[2]), all(cc$flows$grp$n == diag(30, 3)), is.null(cc$flows$age))
# the summary's table: grp at FDR < 0.05, each cluster all one level (share 1 or 0), every sample's value, its levels
k1 <- cc$key[[1]]
stopifnot(k1$name == "grp", all(k1$by %in% c(0, 1)), sum(k1$by) == 1, length(k1$values) == n, length(k1$levels) == 3)
fp <- t(replicate(40, {
  pid <- rep(1:20, each = 4); clp <- sample(1:2, 20, TRUE)[pid]; while(length(unique(clp)) < 2) clp <- sample(1:2, 20, TRUE)[pid]
  trait <- rnorm(20)[pid]; per <- structure(as.character(pid), column = "Subject")
  c(indep = .ce.char(data.frame(t = trait), c(t = "cont"), clp)$rows$p, shuffled = .ce.char(data.frame(t = trait), c(t = "cont"), clp, per, B = 199)$rows$p)
}))
pc <- .ce.char(data.frame(t = rnorm(80)), c(t = "cont"), rep(1:2, 40), structure(as.character(rep(1:20, each = 4)), column = "Subject"), B = 99)
stopifnot(mean(fp[, "shuffled"] < 0.05) <= 0.15, mean(fp[, "indep"] < 0.05) > mean(fp[, "shuffled"] < 0.05),
          pc$person$n == 20, grepl("within individuals", pc$rows$test))
setwd(owd)
cat("trait linked to clusters at p < 0.05: samples independent", mean(fp[, "indep"] < 0.05), "| individuals shuffled", mean(fp[, "shuffled"] < 0.05), "\n")
cat("groups p", ct$p, "| gradient p", c0t$p, "\nok\n")
