## Self-check of PlatCheck (util_platforms.R) on two planted platforms of the same 60 samples. A group-driven signal f
## is measured by both; A also has a group signal of its own; B's own variation is a strong axis unrelated to the group.
## The group lies on A's sample map and the merged table, an unrelated numeric column on neither; a column the merged
## table follows well beyond the first is named as a possible batch. Same-name rows report the group difference on each platform.
## Rscript tools/test_platforms.R (from OmicsAnalystR/)
suppressMessages(library(data.table))
source("R/util_platforms.R"); source("R/util_harmonize_norm.R"); source("R/metadata_utils.R"); source("R/util_diffnet.R"); source("R/multi_omics.R")   # .meta.all
od <- setwd(tempdir()); on.exit(setwd(od)); .plat.file <- "plat_met.qs"; unlink(.plat.file)   # one kind's state, as PlatformBean sets it
set.seed(3)
n <- 60; smp <- sprintf("S%02d", 1:n); g <- rep(c("ctrl", "case"), each = n / 2); b <- (g == "case") * 1.2
f <- b + rnorm(n); h <- 2 * b + rnorm(n); u <- 3 * rnorm(n)
noise <- function(p) matrix(rnorm(p * n), p, n)
A <- rbind(outer(rep(1, 15), f) + noise(15), outer(rep(1, 15), h) + noise(15), noise(70))
B <- rbind(outer(rep(1, 15), f) + noise(15), outer(rep(1, 40), u) + noise(40), noise(65))
up <- b + rnorm(n, sd = 0.7)                                   # one feature in both, same group difference
A <- rbind(A, up + rnorm(n, sd = 0.3), b + rnorm(n, sd = 0.7)); B <- rbind(B, up + rnorm(n, sd = 0.3), -b + rnorm(n, sd = 0.7))
rownames(A) <- c(paste("Cmpd", 1:100), "Shared up", "Shared flip"); rownames(B) <- c(paste("Band", 1001:1120), "Shared up", "Shared flip")
w <- function(X, f) fwrite(data.frame(`#NAME` = rownames(X), `colnames<-`(X, smp), check.names = FALSE), f)
w(A, "a.csv"); w(B, "b.csv")
age <- rnorm(n)
.get.rdt.set <- function() list(dataSet = list(meta.info = data.frame(Group = g, Age = age, Id = smp, row.names = smp),
                                               meta.types = c(Group = "disc", Age = "cont", Id = "disc"), id.cols = "Id"))
stopifnot(PlatAdd("a.csv", "A", "compound", "name") == 1, PlatAdd("b.csv", "B", "spectral") == 1)
stopifnot(PlatCheck("check.json") == 1)
x <- jsonlite::fromJSON("check.json", simplifyVector = FALSE)
s <- x$sees; rw <- setNames(s$rows, vapply(s$rows, `[[`, "", "name"))
stopifnot(identical(names(rw), c("Group", "Age")))
stopifnot(rw$Group$merged$p < 0.05, rw$Age$merged$p >= 0.05, is.null(rw$Group$parts), is.null(rw$Group$predict), !length(s$notes))
stopifnot(x$prep$A == "already scaled: used as uploaded", x$prep$B == "spectra, used as uploaded")   # z-score-like values: left as they are
# a possible batch: a group column the merged table follows over 1.25 times as much as the first column
bn <- .plat.batch.note(list(list(name = "Dx", type = "disc", merged = list(r2 = 0.05, p = 0.001)),
                            list(name = "Site", type = "disc", merged = list(r2 = 0.08, p = 0.001)),
                            list(name = "Sex", type = "disc", merged = list(r2 = 0.055, p = 0.001)),
                            list(name = "Age", type = "cont", merged = list(r2 = 0.2, p = 0.001))))
stopifnot(length(bn) == 1, grepl("^The samples differ more by Site than by Dx \\(8% vs 5%", bn))
bn <- .plat.batch.note(list(list(name = "HIV_TB", type = "disc", merged = list(r2 = 0.14, p = 0.001)),   # a batch column per platform: one note
                            list(name = "Batch_serumGC", type = "disc", merged = list(r2 = 0.26, p = 0.001)),
                            list(name = "Batch_urineGC", type = "disc", merged = list(r2 = 0.26, p = 0.001))))
stopifnot(identical(bn, "The samples differ more by Batch_serumGC (26%) and Batch_urineGC (26%) than by HIV_TB (14% of the merged table's variation): if these are batches or studies, remove their effects under Settings, Batch correction, on the Harmonization page."))
stopifnot(x$primary$name == "Group", x$primary$ref == "case", x$primary$alt == "ctrl")
# a batch column the merged table follows more than the study's own: the maps still colour by the study's (first, primary)
# column; with that one unusable (one value), by the best-seen column that is not a batch
rdt0 <- .get.rdt.set; bat <- as.character(cut(u, stats::quantile(u, 0:4 / 4), include.lowest = TRUE, labels = paste0("b", 1:4)))   # B's own strong axis
pick <- function(first) {
  m <- data.frame(First = first, Batch = bat, Group = g, Id = smp, row.names = smp)
  .get.rdt.set <<- function() list(dataSet = list(meta.info = m, meta.types = c(First = "disc", Batch = "disc", Group = "disc", Id = "disc"), id.cols = "Id"))
  stopifnot(PlatCheck("checkb.json") == 1); jsonlite::fromJSON("checkb.json", simplifyVector = FALSE)
}
xb <- pick(g); rb <- setNames(xb$sees$rows, vapply(xb$sees$rows, `[[`, "", "name"))
stopifnot(rb$Batch$merged$r2 > rb$First$merged$r2, xb$primary$name == "First")
stopifnot(pick("x")$primary$name == "Group")
.get.rdt.set <- rdt0; stopifnot(PlatCheck("check.json") == 1)   # the maps kept for the first metadata again (the re-check below)
# overview maps: one per platform and the merged one; the group lies on A's first axes, while B's first axis is its own
# unrelated signal
mp <- setNames(s$maps$panels, vapply(s$maps$panels, `[[`, "", "name"))
stopifnot(identical(names(mp), c("A", "B", "merged")), length(s$maps$samples) == n, length(mp$A$x) == n, length(rw$Group$values) == n)
stopifnot(rw$Group$map$A$p < 0.05, rw$Group$map$A$r2 > rw$Group$map$B$r2, rw$Age$map$A$p >= 0.05)
# every metadata column of every sample for the click detail, in the maps' order
stopifnot(identical(unlist(x$sampleMeta$Group), g), identical(unlist(x$sampleMeta$Id), unlist(s$maps$samples)))
# the spectral platform's spectra for the click detail: the 120 bands by position ("Shared up/flip" left out), every sample
sp <- x$spectra$B
stopifnot(identical(names(x$spectra), "B"), sp$byPosition, isTRUE(all(unlist(sp$x) == 1001:1120)), length(sp$y) == n,
          all.equal(unlist(sp$y[[5]]), signif(B[1:120, 5], 4), check.attributes = FALSE),
          all.equal(unlist(sp$med), signif(apply(B[1:120, ], 1, median), 4), check.attributes = FALSE),
          all(unlist(sp$lo) <= unlist(sp$med)), all(unlist(sp$med) <= unlist(sp$hi)))

# the analysis summary names the platforms and how they were combined
source(file.path(od, "R/report_summary.R"))
stopifnot(PlatMerge("merged.csv") > 0)
sec <- .oa_platform_section()
stopifnot(any(grepl("A \\(102 compounds\\), B \\(122 spectral bands\\)", sec)), any(grepl("Samples in every table: +60", sec)),
          any(grepl("Block weighting: +MFA", sec)))
invisible(PlatWriteLayers()); stopifnot(any(grepl("separate layers", .oa_platform_section())))

# a re-check with another threshold reuses the result (the platforms and the metadata are unchanged)
sees0 <- .plat.sees; .plat.sees <- function(...) stop("recomputed")
stopifnot(PlatCheck("check2.json", rThresh = 0.3) == 1)
.plat.sees <- sees0
# no usable metadata column: the maps and the shared variation are still reported
rdt0 <- .get.rdt.set; .get.rdt.set <- function() list(dataSet = list(meta.info = NULL))
stopifnot(PlatCheck("check0.json") == 1); x0 <- jsonlite::fromJSON("check0.json", simplifyVector = FALSE)

# another kind (two gene or protein tables, PlatFromLayers): matched by the given key (Entrez), shown by the first table's
# name, worded as features; a feature with no key in the other table is not shared
PlatReset()
Fx <- A[1:30, ]; Fy <- Fx + matrix(rnorm(30 * n, sd = 0.2), 30); colnames(Fx) <- colnames(Fy) <- smp
stopifnot(.plat.store("P1", "p1.csv", "feature", "NA", paste0("G", 1:30), Fx, key = as.character(1:30)) == 1,
          .plat.store("P2", "p2.csv", "feature", "NA", paste0("g", 1:30), Fy, key = c(as.character(1:29), "x")) == 1)
stopifnot(PlatCheck("checkf.json") == 1); xf <- jsonlite::fromJSON("checkf.json", simplifyVector = FALSE)
stopifnot(length(xf$overlap) == 29, xf$noun == "feature", xf$overlap[[1]]$name %in% paste0("G", 1:29),
          all(vapply(xf$overlap, `[[`, "", "status") == "agree"), grepl("features", xf$why))
stopifnot(!length(x0$sees$rows), length(x0$sees$maps$panels) == 3, !length(x0$primary))
.get.rdt.set <- rdt0

# permutation p: a clear group difference is tested with 999 shuffles (p 0.001, impossible with 199); noise keeps 199
xs <- factor(rep(c("a", "b"), 30)); Ys <- matrix(rnorm(300), 60) + 2 * (xs == "b")
stopifnot(.plat.r2.test(Ys, xs, 199)$p == 0.001)
set.seed(11); q <- .plat.r2.test(matrix(rnorm(300), 60), xs, 199)$p; stopifnot(q >= 0.1, abs(q * 200 - round(q * 200)) < 1e-6)

# agreement: no verdict under 10 jointly observed samples; the 95% interval holds rho
q <- .plat.rho(c(1:9, NA), c(2:10, 5)); stopifnot(is.na(q[["r"]]), q[["n"]] == 9)
q <- .plat.rho(f[1:30], f[1:30] + rnorm(30, sd = 0.5)); stopifnot(q[["n"]] == 30, q[["lo"]] < q[["r"]], q[["r"]] < q[["hi"]], q[["hi"]] <= 1)

# block weights on the data: autoscaled blocks of 10 and 40 features -> equal total variance 2:1, equal sum of SDs 4:1
Z1 <- .plat.z(noise(10)); Z2 <- .plat.z(noise(40))
wt <- .plat.weights(list(a = Z1, b = Z2), "sqrtp"); stopifnot(abs(wt[["a"]] / wt[["b"]] - 2) < 1e-6)
wt <- .plat.weights(list(a = Z1, b = Z2), "equalsd"); stopifnot(abs(wt[["a"]] / wt[["b"]] - 4) < 1e-6)

# each platform cleaned on its own: raw intensities with a dilution factor per sample and values below detection
dil <- exp(rnorm(n, sd = 0.6))
R <- exp(matrix(rnorm(80 * n, mean = 8, sd = 1), 80, n) + outer(rep(1, 80), b))      # group signal in every feature
R <- sweep(R, 2, dil, "*"); R[sample(length(R), 0.08 * length(R))] <- NA
rownames(R) <- paste("Peak", 1:80); colnames(R) <- smp
pp <- .plat.prep(R, "peaks", g)
stopifnot(pp$state == "raw", pp$tag == "pqn_log", !anyNA(pp$X), anyNA(pp$obs), max(pp$X) < 30)   # log2 scale, imputed
stopifnot(abs(cor(colMeans(log2(R), na.rm = TRUE), log(dil))) > 0.5, abs(cor(colMeans(pp$obs, na.rm = TRUE) - b, log(dil))) < 0.3)  # dilution removed
stopifnot(grepl("^raw intensities: .*PQN, log2, .*imputed \\(QRILC\\)", .plat.prep.note(pp)))

# the merge and the separate layers carry the cleaned values; an agreeing compound becomes one row by default
w(R, "r.csv"); unlink(.plat.file)
stopifnot(PlatAdd("a.csv", "A", "compound", "name") == 1, PlatAdd("r.csv", "R", "peaks") == 1, PlatCheck("check3.json") == 1)
ps <- .plat.get(); ps$check$over <- list(list(status = "agree", platforms = I(c("A", "R")), features = I(c("Cmpd 1", "Peak 1")))); .plat.put(ps)
stopifnot(identical(PlatOverlapSummary(), c(2, 1, 1, 1)))                           # Harmonization's line: the check's result
stopifnot(PlatMerge("merged2.csv") == 102 + 80 - 1)                                  # average: one row for the pair
mg <- data.table::fread("merged2.csv", data.table = FALSE)
stopifnot(!anyNA(mg[, -1]), max(mg[grepl("^Peak", mg[[1]]), -1]) < 30)              # the peaks enter logged and imputed
s <- (function() { ps <- .plat.get(); ps$check <- NULL; .plat.put(ps); PlatOverlapSummary() })()   # no check run: shared compounds only
stopifnot(identical(s, c(2, 0, 0, 0)))                                                # the faked pair above shares no name
stopifnot(PlatCheck("check3.json") == 1)
# separate layers carry the uploaded values on all of the platform's samples: Harmonization cleans each layer
lf <- PlatWriteLayers(); lr <- data.table::fread(lf[2], data.table = FALSE)
stopifnot(max(lr[, -1], na.rm = TRUE) > 30, ncol(lr) - 1 == ncol(.plat.get()$platforms$R$data))
# only the platform that was normalized here is marked so for Harmonization (the scaled one keeps its own state check)
regd <- list(); readDataset <- function(n) list(name = n); RegisterData <- function(ds) regd[[ds$name]] <<- ds
invisible(PlatLabelLayer(lf[1], "A")); invisible(PlatLabelLayer(lf[2], "R"))
stopifnot(is.null(regd[[lf[1]]]$declared.state), regd[[lf[2]]]$declared.state == "normalized")

# the check states how many shared compounds agree, with no suggestion (the route is the user's); of two peaks of one
# compound on one platform the most complete is compared, the other stays a row of its own (keys stubbed: no compound
# library here)
keys0 <- .plat.keys
.plat.keys <- function(p) { f <- rownames(p$data); data.frame(feature = f, key = ifelse(grepl("^Mol", f), sub(" [ab]$", "", f), NA), level = NA_character_, stringsAsFactors = FALSE) }
mk <- function(nAgree, nOwn = 5) {
  base <- noise(5)
  G <- rbind(base, base[1, ] + rnorm(n, sd = 0.3), noise(nOwn)); G[6, 1:20] <- NA      # "Mol1 a": the less complete peak
  rownames(G) <- c("Mol1 b", paste0("Mol", 2:5), "Mol1 a", paste("G", seq_len(nOwn)))
  L <- rbind(base[seq_len(nAgree), , drop = FALSE] + rnorm(nAgree * n, sd = 0.3), noise(5 - nAgree), noise(nOwn))
  rownames(L) <- c(paste0("Mol", 1:5), paste("L", seq_len(nOwn)))
  w(G, "g.csv"); w(L, "l.csv"); unlink(.plat.file)
  stopifnot(PlatAdd("g.csv", "G", "compound", "name") == 1, PlatAdd("l.csv", "L", "compound", "name") == 1, PlatCheck("check4.json") == 1)
  jsonlite::fromJSON("check4.json", simplifyVector = FALSE)
}
x <- mk(2); m1 <- Filter(function(o) o$key == "Mol1", x$overlap)[[1]]
stopifnot(is.null(x$recommend), grepl("^2 of the 5 compounds compared across platforms agree; the other \\d+ features are measured by one platform each", x$why), length(x$overlap) == 5,
          identical(unlist(m1$features), c("Mol1 b", "Mol1")), identical(unlist(m1$unpaired), "Mol1 a"), m1$status == "agree")
x <- mk(3); stopifnot(grepl("^3 of the 5", x$why))
stopifnot(PlatMerge("merged4.csv") == 11 + 10 - 3, "Mol1 a" %in% data.table::fread("merged4.csv", data.table = FALSE)[[1]])
# three platforms, the third on 12 of the 60 samples: a compound on the first two is compared on the 60 they share, not on the
# 12 all three have; the check counts each pair's samples
base <- noise(3); k12 <- smp[c(1:6, 31:36)]
G <- rbind(base, noise(3)); rownames(G) <- c(paste0("Mol", 1:3), paste("G", 1:3))
L <- rbind(base + rnorm(3 * n, sd = 0.3), noise(3)); rownames(L) <- c(paste0("Mol", 1:3), paste("L", 1:3))
K <- noise(4)[, match(k12, smp)]; rownames(K) <- c("Mol9", paste("K", 1:3))
w(G, "g.csv"); w(L, "l.csv"); fwrite(data.frame(`#NAME` = rownames(K), `colnames<-`(K, k12), check.names = FALSE), "k.csv"); unlink(.plat.file)
stopifnot(PlatAdd("g.csv", "G", "compound", "name") == 1, PlatAdd("l.csv", "L", "compound", "name") == 1, PlatAdd("k.csv", "K", "compound", "name") == 1,
          PlatCheck("check5.json") == 1)
x <- jsonlite::fromJSON("check5.json", simplifyVector = FALSE); m1 <- Filter(function(o) o$key == "Mol1", x$overlap)[[1]]
stopifnot(x$samples$shared == 12, m1$n == 60, m1$status == "agree",
          identical(vapply(x$samples$pairs, function(q) q$n, 0), c(60, 12, 12)))
stopifnot(identical(PlatOverlapSummary()[1:2], c(3, 3)))
# a serum table and two urine tables (sample types read from the names): a compound is compared only between the urine ones,
# serum and urine of one compound being two quantities
L2 <- L + rnorm(length(L), sd = 0.3); w(L2, "l2.csv"); unlink(.plat.file)
stopifnot(PlatAdd("g.csv", "serum_G", "compound", "name") == 1, PlatAdd("l.csv", "urine L", "compound", "name") == 1,
          PlatAdd("l2.csv", "Urine_L2", "compound", "name") == 1, PlatCheck("check6.json") == 1)
x <- jsonlite::fromJSON("check6.json", simplifyVector = FALSE); m1 <- Filter(function(o) o$key == "Mol1", x$overlap)
stopifnot(length(m1) == 1, setequal(unlist(m1[[1]]$platforms), c("urine L", "Urine_L2")), m1[[1]]$status == "agree",
          grepl("serum (serum_G) and urine (urine L, Urine_L2)", x$why, fixed = TRUE), grepl("(3 measured in both are kept apart)", x$why, fixed = TRUE))
ps3 <- function(...) unname(.plat.samples(lapply(list(...), function(f) list(name = "", file = f))))
stopifnot(identical(ps3("serum_gc.csv", "urine-nmr.csv", "lcms.csv"), c("serum", "urine", "?")),   # one unnamed among named: compared with none
          identical(ps3("a.csv", "plasma_lc.csv"), c("", "")), identical(ps3("Fecal_C8.csv", "stool_hilic.csv"), c("", "")))   # one type: as before
.plat.keys <- keys0

# several samples per individual: 12 individuals x 5 samples, each individual its own profile, and a column fixed per
# individual that has nothing to do with the data. Free shuffles call it captured; shuffles of whole individuals do not
ind <- rep(sprintf("P%02d", 1:12), each = 5)
rm1 <- function(s) {
  set.seed(s); prof <- matrix(rnorm(12 * 40, sd = 2), 40)[, rep(1:12, each = 5)] + noise(40)
  lab <- factor(rep(sample(rep(c("a", "b"), 6)), each = 5)); list(Y = t(prof), lab = lab)
}
pf <- vapply(1:40, function(s) { d <- rm1(s); c(.plat.r2.test(d$Y, d$lab, 199)$p, .plat.r2.test(d$Y, d$lab, 199, ind)$p) }, numeric(2))
stopifnot(mean(pf[1, ] < 0.05) > 0.8, mean(pf[2, ] < 0.05) <= 0.15)
cat(sprintf("free FP %.2f restricted FP %.2f\n", mean(pf[1, ] < 0.05), mean(pf[2, ] < 0.05))); cat("ok\n")
# the Broad's class-last lipid names give the same keys as the usual class-first ones
source(file.path(od, "R/util_sysgen.R"))   # the check ran in a temporary folder
stopifnot(identical(.sg.lipid.key(c("C18:1 LPC", "C34:1 PC plasmalogen-A", "C16:0 SM", "C16:0 ceramide (d18:1)", "C52:2 TAG", "C18:0e MAG")),
                    c("LPC_18:1", "PC.O_34:1", "SM_34:1", "Cer_34:1", "TAG_52:2", "MAG_18:0")),
          identical(.sg.lipid.key(c("LPC 18:1", "SM d18:1/16:0", "MGDG 34:1")), c("LPC_18:1", "SM_34:1", NA)))
cat("lipid names: ok\n")
