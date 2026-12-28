# Run with Rscript tools/test_factor_agreement.R from OmicsAnalystR/.
source("R/util_factor_atlas.R")
source("R/util_cluster_eval.R")
source("R/clustering_utils.R")
source("R/misc_utils.R")
source("R/data_utils.R")

tmp <- tempfile(); dir.create(tmp); old <- setwd(tmp)
set.seed(8)
ids <- sprintf("%03d", 1:48)
x <- matrix(rnorm(48 * 3), nrow = 48, dimnames = list(ids, NULL))
y <- cbind(x[, 1] + rnorm(48), x[, 3])
fit <- function(x) list(pos.xyz = x)
rdt <- list(mcia = fit(x), mofa = fit(y[48:10, ]), diablo = fit(-7 * x[, 3:1] + 4))
rdt$mofa$pos.xyz[1, 1] <- Inf
rdt$mofa$pos.xyz[2, 1] <- NA_real_
a <- .fa.agreement(rdt)
shared <- 10:46
ref <- ade4::RV.rtest(as.data.frame(x[shared, ]), as.data.frame(y[shared, ]), nrepet = 0)
stopifnot(length(a$rv) == 3, a$rv[[1]]$n == 37, a$rv[[1]]$value == round(ref, 6),
          a$rv[[2]]$value == 1, a$rv[[3]]$value == a$rv[[1]]$value, is.null(a$ari),
          is.null(.fa.agreement(list(mcia = fit(x)))),
          .fa.agree.pair(x[, 1, drop = FALSE], y[, 1, drop = FALSE])$value == round(cor(x[, 1], y[, 1])^2, 6))
bad <- x
rownames(bad)[1] <- ids[2]
stopifnot(is.na(.fa.agree.pair(x, bad)$value), is.na(.fa.agree.pair(x, unname(y))$value),
          is.na(.fa.agree.pair(x, x * 0)$value), is.na(.fa.agree.pair(x, y[1:2, ])$value))
# Replacing the latest result for one method must update the one pair, without accumulating runs.
rdt$mofa <- fit(x)
stopifnot(.fa.agreement(rdt)$rv[[1]]$value == 1)

u <- setNames(c(1, 1, 2, 2), ids[1:4])
v <- setNames(c(1, 2, 1, 2), ids[1:4])
cl <- function(u, v) .fa.agreement(list(clusterAssignments = list(snf = u, nemo = v)))$ari
stopifnot(cl(u, v)$value == -0.5, cl(u, rev(3 - u))$value == 1,
          cl(u, c(rev(v), extra = 3))$n == 4L, is.na(cl(u, u * 0 + 1)$value),
          is.na(cl(u, v[1:2])$value), is.null(.fa.agreement(list(snf = fit(x)))))
# The actual SNF/NEMO writers share one active clustering but retain both labelled partitions.
.on.public.web <- FALSE
mdata.all <- c(a = 1, b = 1)
group <- rep(1:3, each = 16)
layers <- lapply(mdata.all, function(i) {
  mat <- matrix(rnorm(20 * length(ids)), 20, dimnames = list(NULL, ids))
  list(X = mat + outer(rnorm(20), group), cls = group)
})
readDataset <- function(n) layers[[n]]
.int.data <- function(ds) ds$X
.partial.overlap <- function(rdt) FALSE
rdt$dataSet <- list(meta.info = data.frame(Group = group, row.names = ids), meta.types = "disc")
stopifnot(.set.rdt.set(rdt) == 1)
stopifnot(ComputeSNF("1", "3") == 1, ComputeNEMO("2") == 1)
saved <- .get.rdt.set()
a <- .fa.agreement(saved)
stopifnot(saved$clustType == "NEMO", a$ari$n == 48L, a$ari$value == round(.ce.ari(table(
  saved$clusterAssignments$snf, saved$clusterAssignments$nemo)), 6))
# A pre-upgrade session only has the two CSVs. Leading zeroes in sample IDs must survive.
saved$clusterAssignments <- NULL
stopifnot(identical(.fa.agreement(saved)$ari, a$ari), identical(names(.fa.partition(saved, "snf")), ids))
js <- jsonlite::toJSON(a, auto_unbox = TRUE, null = "null", digits = NA)
stopifnot(!grepl('"001"', js), length(jsonlite::fromJSON(js, simplifyVector = FALSE)$rv) == 3L)
# Exercise the summary endpoint against the saved session without requiring any enrichment library.
.meta.all <- function(rdt) rdt$dataSet$meta.info
.person.of <- function(...) NULL
.id.columns <- function(...) character()
.is.clin <- function(...) FALSE
.fa.libs.avail <- function(layers, org) list(perLayer = lapply(layers, function(ly)
  list(libs = character(), default = "", kind = "gene")))
GetLayerFactorR2 <- function() cbind(RNA = c(.23, .14, .05), Protein = c(.18, .23, .17))
L <- matrix(rnorm(60), 20, dimnames = list(paste0("F", 1:20), paste0("Loading", 1:3)))
.fa.layers <- function(...) lapply(c("RNA", "Protein"), function(nm)
  list(name = nm, type = nm, fileName = nm, L = L, labels = rownames(L), ids = rownames(L), qc = list()))
saved$reductionOpt <- "mcia"
saved$mcia$loading.pos.xyz <- L
saved$dataSet$meta.types <- c(Group = "disc")
stopifnot(.set.rdt.set(saved) == 1, GenerateFactorAtlas("summary.json", "mcia") == 1)
out <- jsonlite::read_json("summary.json")
stopifnot(length(out$agreement$rv) == 3L, out$agreement$ari$value == a$ari$value,
          out$agreement$rv[[1]]$value == 1, out$agreement$rv[[1]]$n == length(ids))
setwd(old)
cat("Factor agreement tests passed\n")
