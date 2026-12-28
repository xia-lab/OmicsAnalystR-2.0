#!/usr/bin/env Rscript
# Self-check for the meta-analysis in the Integration Explorer (util_meta_layered.R GenerateMetaLayeredJson): a plane per study
# with its own limma test and its own samples, the combined result on top, the combined p recomputed exactly (its BH equals
# the meta-analysis page's FDR for every method), the same features on every plane and links between neighbouring planes.
#   Rscript tools/test_meta_layered.R      (from rscripts/OmicsAnalystR; the helminth example, files in a temp folder)
R <- normalizePath("R"); d <- normalizePath("../../data/test/meta_helminth")
setwd(tempdir()); unlink(list.files(pattern = "\\.(qs|json|csv)$"))
for (f in c("data_utils.R", "util_meta_horizontal.R", "util_meta_stats.R", "util_layered.R", "util_meta_layered.R", "util_factor_atlas.R", "gsea_utils.R")) source(file.path(R, f))
lib.path <- paste0(normalizePath(file.path(R, "../../../data")), "/")   # the set libraries (.oa.lib.file)
for (f in c("E-GEOD-25713.txt", "E-GEOD-59276.txt", "GSE69588.txt")) stopifnot(MetaAddStudy("", file.path(d, f), "") == 1)
stopifnot(MetaAnnotate("rna_b", "NA", "NA") == 1)
ms <- .meta.get(); ms$settings$org <- "mmu"; .meta.put(ms)   # mouse Entrez ids, not mapped here: the feature sets' organism
stopifnot(MetaSuggestContrast() == 1, MetaPerStudyAnalysis("ps.json") == 1)
stopifnot(GenerateMetaLayeredJson("none.json") == 0)   # no result yet
for (m in names(.meta3d.labels)) {
  stopifnot(PerformMetaAnalysis(m, 0.05, "res.json") >= 0)
  r <- qs::qread(.meta.res.file); prep <- .meta.prep.cached(.meta.get())
  p <- .meta3d.p(r, prep); q <- r$tab$fdr[match(r$features, r$tab$id)]
  ok <- q > min(q) & q < 1   # stouffer and fisher floor a 0 FDR; both cap at 1
  stopifnot(max(abs(p.adjust(p, "BH")[ok] - q[ok])) < 1e-8)
}
stopifnot(PerformMetaAnalysis("rem", 0.05, "res.json") > 0, GenerateMetaLayeredJson("m.json", top = 50) == 1)
j <- jsonlite::fromJSON("m.json", simplifyVector = FALSE)
r <- qs::qread(.meta.res.file); k <- length(r$nms)
stopifnot(j$kind == "meta", length(j$omics) == k + 1, j$omics[[k + 1]]$type == "meta", length(j$factorScores[[1]]) == length(j$samples))
idx <- unlist(lapply(j$omics[1:k], function(o) unlist(o$sampleIdx)))
stopifnot(identical(sort(idx), seq_along(j$samples) - 1L))   # each sample on one study's plane
for (i in seq_len(k)) {
  o <- j$omics[[i]]
  stopifnot(o$name == r$nms[i], o$de$nSig == sum(r$sfdr[, i] <= 0.05),
            all(vapply(o$matrix, length, 1L) == length(o$sampleIdx)), length(o$features) + length(o$cloud$id) == min(5000, length(r$features)))
}
lp <- j$layerPca$layers   # the PCA view: a study's own samples alone, the combined plane every sample
stopifnot(length(lp) == k + 1, vapply(lp, function(l) l$fileName, "") == c(r$nms, "meta"),
          all(vapply(seq_len(k), function(i) identical(which(!vapply(lp[[i]]$x, is.null, TRUE)) - 1L, unlist(j$omics[[i]]$sampleIdx)), TRUE)),
          !any(vapply(lp[[k + 1]]$x, is.null, TRUE)))
top <- j$omics[[k + 1]]
stopifnot(top$de$nSig == j$metaAnalysis$nSig, j$metaAnalysis$nSig == sum(r$tab$fdr <= 0.05), all(vapply(top$matrix, length, 1L) == length(j$samples)))
ids <- lapply(j$omics, function(o) vapply(o$features, function(f) f$id, ""))
stopifnot(all(vapply(ids, identical, TRUE, ids[[1]])), length(j$links) == k * length(ids[[1]]), j$links[[1]]$db == "same ID")
best <- r$tab$id[1]   # the most significant combined feature: sent in full, its mean log2FC on top
f <- top$features[[match(best, ids[[1]])]]
stopifnot(abs(f$de$logFC - mean(r$lfc[best, ])) < 1e-3, abs(f$de$fdr - r$tab$fdr[1]) / r$tab$fdr[1] < 1e-3)
ma <- j$metaAnalysis
stopifnot(length(ma$agreement$r) == k, all(abs(vapply(seq_len(k), function(i) ma$agreement$r[[i]][[i]], 0) - 1) < 1e-9),
          sum(unlist(ma$overlap$count)) == length(r$features), sum(unlist(ma$overlap$combined)) == ma$nSig,
          ma$overlap$count[[1]] == length(r$features) - length(unique(unlist(lapply(seq_len(k), function(i) which(r$sfdr[, i] <= 0.05))))))
# Feature sets (GenerateMetaDeSets): a plane per study and the combined one, each with its own significant count; ORA reports
# down-regulated sets too; All layers (combined) is over the studies only
stopifnot(GenerateMetaDeSets("sets.json", "", "ora") == 1)
s <- jsonlite::fromJSON("sets.json", simplifyVector = FALSE)
stopifnot(vapply(s$layers, function(l) l$fileName, "") == c(r$nms, "meta"), s$layers[[k + 1]]$nPass == j$metaAnalysis$nSig,
          all(vapply(s$layers, function(l) l$lib, "") == "KEGG"), any(vapply(s$layers[[k + 1]]$neg, function(t) isTRUE(t$pass), TRUE)),
          length(s$combined) > 0, all(unlist(lapply(s$combined, function(t) vapply(t$layers, function(x) x$fileName, ""))) %in% r$nms))
stopifnot(GenerateMetaDeSets("sets_g.json", "", "gsea") == 1, jsonlite::fromJSON("sets_g.json")$test == "gsea")
# The Pathway plane: a set's diagram matched to the combined result's features, each with its mean log2FC and FDR
for (f in c("proc_utils.R", "util_pathway_maps.R", "util_wikipathways.R")) source(file.path(R, f))
fe <- .meta3d.features()
stopifnot(identical(fe$id, r$features), abs(fe$fc[match(best, fe$id)] - mean(r$lfc[best, ])) < 1e-3)
pw <- jsonlite::fromJSON(GetPathwayDiagram("kegg", "Chemokine signaling pathway", meta = TRUE), simplifyVector = FALSE)
hit <- unlist(lapply(pw$nodes, `[[`, "m"), recursive = FALSE)
stopifnot(length(hit) > 10, all(vapply(hit, function(m) m$f == "meta" && m$id %in% r$features && is.numeric(m$fc) && is.finite(as.numeric(m$fdr)), TRUE)))
wp <- .wp.match(data.frame(type = c("GeneProduct", "Metabolite"), db = c("Entrez Gene", NA), xid = c(best, NA), label = c("x", "nothing"), stringsAsFactors = FALSE), "mmu", fe)
stopifnot(wp[[1]]$id == best, nrow(wp[[2]]) == 0)
# Known interactions inside the combined plane: the databases' pairs (a stand-in here), each with its r within study and group
two <- ids[[1]][1:3]
QueryKnowledgeDatabases <- function(...) data.frame(id1 = two[1:2], id2 = two[2:3], db = c("string", "intact"), stringsAsFactors = FALSE)
.layered.signs <- function(a, b, org) NULL; .is.clin <- function(...) FALSE
stopifnot(GenerateMetaLayeredJson("k.json", top = 50) == 1)
kj <- jsonlite::fromJSON("k.json", simplifyVector = FALSE)$links
kn <- Filter(function(l) l$db != "same ID", kj)
stopifnot(length(kn) == 2, length(kj) == length(j$links) + 2, all(vapply(kn, function(l) l$la == k && l$lb == k && abs(l$r) <= 1, TRUE)))
E <- do.call(cbind, lapply(prep$fits, function(f) f$E[two[1:2], ])); cl <- paste(rep(r$nms, vapply(prep$fits, function(f) ncol(f$E), 1L)), unlist(lapply(prep$fits, function(f) as.character(f$grp))))
rs <- apply(E, 1, function(x) stats::residuals(stats::lm(x ~ cl)))
one <- Filter(function(l) setequal(c(l$a, l$b), two[1:2]), kn)[[1]]
stopifnot(abs(one$r - stats::cor(rs[, 1], rs[, 2])) < 0.002)   # as the two genes' residuals from a model of study and group
cat(sprintf("test_meta_layered: OK (%d studies, %d samples, %d features in full, %.0f KB)\n", k, length(j$samples), length(ids[[1]]), file.size("m.json") / 1024))
