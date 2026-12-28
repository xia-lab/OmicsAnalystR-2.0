#!/usr/bin/env Rscript
# Self-check for the Integration Explorer's set tests besides the sample shuffles (util_factor_atlas.R .fa.ora.sets,
# .fa.gsea.sets; util_factor_atlas.R .sets.combined): ORA's p is phyper's and an empty end is not tested; GSEA finds a set placed at
# the top of the ranking and not a random one; multiGSEA is Stouffer's z over the layers, signed by each NES (independent here:
# under 10 pathways the layers' correlation is not estimated).
#   Rscript tools/test_set_tests.R      (from rscripts/OmicsAnalystR)
grab <- function(f, nm){ l <- readLines(f); i <- which(startsWith(l, paste0(nm, " <- "))); j <- i - 1 + which(l[i:length(l)] == "}")[1]; eval(parse(text = l[i:j]), globalenv()) }
grab("R/util_factor_atlas.R", ".fa.ora.sets"); grab("R/util_factor_atlas.R", ".fa.gsea.sets"); grab("R/util_factor_atlas.R", ".sets.combined")
grab("R/gsea_utils.R", ".mgsea.z"); grab("R/gsea_utils.R", ".mgsea.combine")   # multiGSEA's combination, as the page
set.seed(2)
feats <- paste0("g", 1:300); A <- feats[1:20]; Bs <- feats[101:125]
v <- setNames(rep(0, 300), feats); v[c(A[1:15], feats[201:215])] <- 1   # up: 15 of A and 15 others
o <- .fa.ora.sets(v, list("L\tA" = A, "L\tB" = Bs), minSize = 15)$res
stopifnot(nrow(o) == 2, all(o$side == "pos"), isTRUE(all.equal(o$p[o$term == "A"], phyper(14, 20, 280, 30, lower.tail = FALSE))), o$nLe[o$term == "A"] == 15)
r <- setNames(rnorm(300), feats); r[A] <- r[A] + 3
g <- .fa.gsea.sets(r, list("L\tA" = A, "L\tB" = Bs), minSize = 15)$res
stopifnot(g$side[g$term == "A"] == "pos", g$p[g$term == "A"] < 0.001, g$p[g$term == "B"] > 0.01, g$nLe[g$term == "A"] > 0)
runs <- list(list(res = data.frame(term = "Glycolysis", lib = "KEGG", size = 20, d = 1.5, p = 0.04, nLe = 5, leIds = "a\tb")),
             list(res = data.frame(term = "glycolysis ", lib = "KEGG", size = 10, d = 1.2, p = 0.06, nLe = 3, leIds = "c")))
cb <- .sets.combined(runs, list(list(fileName = "rna"), list(fileName = "met")))
z <- (qnorm(0.02, lower.tail = FALSE) + qnorm(0.03, lower.tail = FALSE)) / sqrt(2)
stopifnot(length(cb) == 1, length(cb[[1]]$layers) == 2, isTRUE(all.equal(cb[[1]]$p, signif(2 * pnorm(-z), 3))), cb[[1]]$dir == "pos")
# one-sided tests (ORA, the sample shuffles): each end combined on its own, a one-sided p; an end tested in one layer keeps its own z
ra <- list(list(res = data.frame(term = c("Glycolysis", "Glycolysis"), lib = "KEGG", size = 20, side = c("pos", "neg"), d = 2, p = c(0.01, 0.9), nLe = 5, leIds = "a")),
           list(res = data.frame(term = "Glycolysis", lib = "KEGG", size = 10, side = "pos", d = 2, p = 0.02, nLe = 3, leIds = "c")))
cs <- .sets.combined(ra, list(list(fileName = "rna"), list(fileName = "met")), sided = TRUE)
up <- cs[[which(vapply(cs, `[[`, "", "dir") == "pos")]]; dn <- cs[[which(vapply(cs, `[[`, "", "dir") == "neg")]]
stopifnot(length(cs) == 2, isTRUE(all.equal(up$p, signif(pnorm(-(qnorm(0.01, lower.tail = FALSE) + qnorm(0.02, lower.tail = FALSE)) / sqrt(2)), 3))),
          length(up$layers) == 2, isTRUE(all.equal(dn$p, 0.9)), length(dn$layers) == 1)
# the explorer's library per layer ("|"-separated, "" a layer's default): the trailing defaults kept, one name for every layer
eval(parse(text = grep("^\\.fa\\.lib\\.split <- ", readLines("R/util_factor_atlas.R"), value = TRUE)))
stopifnot(identical(.fa.lib.split("Reactome|Reactome|", 3), c("Reactome", "Reactome", "")), identical(.fa.lib.split("GO BP", 2), c("GO BP", "GO BP")), identical(.fa.lib.split("", 2), c("", "")))
cat("ok: ORA p", signif(o$p[o$term == "A"], 3), "| GSEA p", signif(g$p[g$term == "A"], 3), "| combined p", cb[[1]]$p, "from 0.04 and 0.06\n")
