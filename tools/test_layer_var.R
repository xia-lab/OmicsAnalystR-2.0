# The Integration Explorer's Variance view (R/util_layer_var.R): each feature's variance split among the metadata columns
# (adjusted R^2 shared by Shapley values over every order of the columns)
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_layer_var.R
source("R/util_layer_var.R")
set.seed(4)
n <- 36; grp <- factor(rep(c("ctrl", "case"), 18)); batch <- factor(rep(c("b1", "b2", "b3"), each = 12))
Y <- t(sapply(1:60, function(i) rnorm(n) + (grp == "case") * runif(1, 0, 2) + as.integer(batch) * runif(1, 0, 1)))
r2a <- function(y, f) { s <- summary(lm(f)); s$adj.r.squared }

# 1. the shares add up to the full model's adjusted R^2 (none clipped here), and order does not matter
V <- .lv.shapley(Y, data.frame(Group = grp, Batch = batch))
full <- apply(Y, 1, function(y) r2a(y, y ~ grp + batch))
ok <- rowSums(V) > 0 & V[, 1] > 0 & V[, 2] > 0
stopifnot(max(abs(rowSums(V)[ok] - full[ok])) < 1e-10, max(abs(.lv.shapley(Y, data.frame(Batch = batch, Group = grp))[, 2:1] - V)) < 1e-12)
# two columns that are the same groups share equally
V2 <- .lv.shapley(Y[1:5, ], data.frame(Group = grp, Copy = factor(paste0("x", grp))))
stopifnot(max(abs(V2[, 1] - V2[, 2])) < 1e-12)

# 2. a paired design: 12 individuals, each before and after; noise gets no individual share by chance (adjusted), real effects do
id <- factor(rep(sprintf("P%02d", 1:12), each = 2)); g2 <- factor(rep(c("ctrl", "case"), each = 12)); n2 <- 24; tm <- factor(rep(c("t0", "t1"), 12))
noise <- t(replicate(400, rnorm(n2)))
V0 <- .lv.shapley(noise, data.frame(Group = g2, Person = id, Time = tm))
cat(sprintf("noise: median share Group %.3f, Person %.3f, Time %.3f\n", median(V0[, 1]), median(V0[, 2]), median(V0[, 3])))
stopifnot(all(apply(V0, 2, median) < 0.03))
pid <- rnorm(12)[as.integer(id)] * 3
Vs <- .lv.shapley(rbind(rnorm(n2, sd = 0.3) + (tm == "t1") * 2, rnorm(n2, sd = 0.3) + pid), data.frame(Group = g2, Person = id, Time = tm))
stopifnot(Vs[1, "Time"] > 0.8, Vs[2, "Person"] > 0.8, Vs[1, "Person"] < 0.1)

# 3. GenerateLayerVar on two layers: the comparison first, the individual's column in although it is an ID column, shares per feature
smp <- sprintf("S%02d", 1:n2)
meta <- data.frame(Group = as.character(g2), Person = as.character(id), Time = as.character(tm), Code = smp, Age = as.character(round(rnorm(n2, 50, 9))), row.names = smp)
meta$Time[3] <- "NA"   # left out: no value
L1 <- rbind(noise[1:30, ], t(replicate(20, rnorm(n2, sd = 0.3) + pid))); dimnames(L1) <- list(paste0("g", 1:50), smp)
L2 <- t(replicate(40, rnorm(n2) + (tm == "t1") * 2)); dimnames(L2) <- list(paste0("m", 1:40), smp)
mdata.all <- list(rna = 1, met = 1, off = 0)
.get.rdt.set <- function() list(dataSet = list(meta.types = c(Group = "disc", Person = "disc", Time = "disc", Code = "disc", Age = "cont")))
.meta.all <- function(rdt) meta
readDataset <- function(nm) list(rna = list(analysis.var = "Time", comp.res = 1, X = L1), met = list(analysis.var = "Time", comp.res = 1, X = L2))[[nm]]
.layer.data <- function(d, rdt, scaled) d$X
.person.of <- function(s, rdt) structure(meta[s, "Person"], column = "Person")
.id.columns <- function(rdt) c("Person", "Code")
f <- tempfile(fileext = ".json")
stopifnot(GenerateLayerVar(f) == 1)
j <- jsonlite::fromJSON(f, simplifyVector = FALSE)
cols <- unlist(j$columns); print(cols); print(unlist(j$layers[[1]]$median))
S1 <- do.call(rbind, lapply(j$layers[[1]]$shares, unlist)); S2 <- do.call(rbind, lapply(j$layers[[2]]$shares, unlist))
stopifnot(identical(cols, c("Time", "Group", "Person", "Age")), j$n == 23, length(j$layers[[1]]$ids) == 50, ncol(S1) == 4,
          median(S1[31:50, 3]) > 0.7, median(S2[, 1]) > 0.3, unlist(j$layers[[2]]$median)[1] > 0.3)
cat("test_layer_var: ok\n")
