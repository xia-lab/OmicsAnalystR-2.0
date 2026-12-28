## multiGSEA combination: signed z cancel across layers, correlation-adjusted Stouffer, unsigned with 3+ groups
suppressMessages(library(fgsea))
src <- "R/gsea_utils.R"
ex <- parse(src); env <- globalenv()
for (e in ex) if (is.call(e) && identical(e[[1]], as.name("<-")) && as.character(e[[2]]) %in%
                  c("PerformMultiGSEA", ".mgsea.z", ".mgsea.combine")) eval(e, env)
setwd(tempdir()); data.org <- "hsa"; fast.write <- function(x, file) write.csv(x, file)
set.seed(1)
genes <- paste0("g", 1:3000)
sets <- c(list(UP_BOTH = genes[1:40], OPPOSITE = genes[41:80], NULLSET = genes[81:120]),
          setNames(lapply(1:60, function(i) sample(genes[121:3000], 30)), paste0("rand", 1:60)))
.loadEnrichLib <- function(lib, org) list(current.geneset = sets)
mk <- function(shift, type, signed = TRUE, base = NULL) {
  t <- if (is.null(base)) rnorm(3000) else base + rnorm(3000, sd = 0.6)
  t[1:40] <- t[1:40] + 2.5; t[41:80] <- t[41:80] + shift
  p <- 2 * pnorm(-abs(t))
  data.frame(id = genes, coef = t, pval = p, type = type, signed = signed, stringsAsFactors = FALSE)
}
run <- function(full) { .PathwayFullLayers <<- function() full; stopifnot(PerformMultiGSEA("mg") == 1)
  r <- read.csv("mg.csv", check.names = FALSE, row.names = 1); rownames(r) <- r$Name; r }

# 1. two layers: OPPOSITE is up in one, down in the other -> cancels; UP_BOTH up in both
r <- suppressWarnings(run(list(rna = mk(2.5, "rna_b"), prot = mk(-2.5, "prot"))))
print(r[c("UP_BOTH", "OPPOSITE", "NULLSET"), ])
stopifnot(r["UP_BOTH", "FDR"] < 0.01, r["UP_BOTH", "Direction"] == "up",
          r["OPPOSITE", "rna"] < 0.01, r["OPPOSITE", "prot"] < 0.01, r["OPPOSITE", "Combined_P"] > 0.05)
stopifnot(identical(pathway.res.mat$Id[match("UP_BOTH", pathway.res.mat$Name)], "up"))

# 2. correlation-adjusted: perfectly correlated z -> combined z equals the single-layer z (no doubling of evidence)
z <- cbind(a = rnorm(50), b = NA); z[, "b"] <- z[, "a"]
stopifnot(all.equal(.mgsea.combine(z), z[, "a"]))
z2 <- cbind(a = rnorm(50), b = rnorm(50)); z2[1:5, "b"] <- NA      # independent, some missing
zc <- .mgsea.combine(z2)
stopifnot(all.equal(zc[1:5], z2[1:5, "a"], check.attributes = FALSE),
          abs(sd(zc[-(1:5)]) - 1) < 0.35)
# correlated layers (shared samples): combined z under the null stays ~N(0,1); naive Stouffer would inflate
zz <- MASS::mvrnorm(5000, c(0, 0), matrix(c(1, .7, .7, 1), 2)); colnames(zz) <- c("a", "b")
cat("sd adjusted", sd(.mgsea.combine(zz)), " naive", sd(rowSums(zz) / sqrt(2)), "\n")
stopifnot(abs(sd(.mgsea.combine(zz)) - 1) < 0.05)

# 3. one layer: plain GSEA (combined p == the layer's p)
r1 <- suppressWarnings(run(list(rna = mk(2.5, "rna_b"))))
stopifnot(isTRUE(all.equal(r1$Combined_P, r1$rna)))

# 4. 3+ groups (signed = FALSE): ranked by -log10 p, one-sided; OPPOSITE (strong change) is found, no Direction column
r3 <- suppressWarnings(run(list(rna = mk(2.5, "rna_b", FALSE), prot = mk(-2.5, "prot", FALSE))))
print(r3[c("UP_BOTH", "OPPOSITE", "NULLSET"), ])
stopifnot(r3["OPPOSITE", "FDR"] < 0.01, r3["UP_BOTH", "FDR"] < 0.01, r3["NULLSET", "Combined_P"] > 0.01,
          !"Direction" %in% colnames(r3), all(pathway.res.mat$Id == ""))
cat("test_mgsea: OK\n")
