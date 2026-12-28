#!/usr/bin/env Rscript
# Self-check for the Integration Explorer's correlation network (util_dimreduction.R .dr.corrnet): planted modules found
# (one spanning two layers), links bounded and all |r| >= 0.5, a group difference alone making no link once the group is
# removed, a clinical layer left out, and too few samples refused.
#   Rscript tools/test_corrnet.R      (from rscripts/OmicsAnalystR)
set.seed(7)
n <- 30; smp <- paste0("s", seq_len(n)); grp <- rep(c("Ctrl", "Case"), each = n / 2)
f1 <- rnorm(n); f2 <- rnorm(n); f3 <- rnorm(n)
mk <- function(drv, k, pre) { m <- outer(rep(1, k), drv) + matrix(rnorm(k * n, sd = 0.5), k, n); rownames(m) <- paste0(pre, seq_len(k)); m }
noise <- function(k, pre) { m <- matrix(rnorm(k * n), k, n); rownames(m) <- paste0(pre, seq_len(k)); m }
shift <- function(k, pre) { m <- outer(rep(1, k), 3 * (grp == "Case")) + matrix(rnorm(k * n, sd = 0.5), k, n); rownames(m) <- paste0(pre, seq_len(k)); m }
L <- list(rna_b = rbind(mk(f1, 8, "a"), mk(f2, 8, "b"), shift(4, "g"), noise(60, "rn")),   # g: a group difference, nothing else shared
          prot  = rbind(mk(f1, 6, "c"), mk(f3, 6, "d"), shift(4, "h"), noise(60, "pn")),
          met_t = rbind(mk(f3, 6, "e"), noise(60, "mn")),
          clin  = noise(5, "cl"))
L <- lapply(L, function(m) { colnames(m) <- smp; m })
# the significant features test: the planted and shifted features first, the noise after
comp <- lapply(L, function(m) data.frame(P.Value = ifelse(grepl("^(rn|pn|mn)", rownames(m)), 0.5, 0.001), row.names = rownames(m)))
ds <- list(meta.info = data.frame(Group = grp, row.names = smp), meta.types = c(Group = "disc"))

.is.clin <- function(type) grepl("^clin[0-9]*$", as.character(type))   # proc_utils.R's
msg.vec <- character(0)
source(file.path("R", "correlation_utils.R"))
source(file.path("R", "util_dimreduction.R"))
ok <- function(cond, what) { cat(if(cond) "PASS" else "FAIL", what, "\n"); if(!cond) quit(status = 1) }

S <- .dr.corrnet(L, comp, ds, "Group", nPer = 30)
ok(is.matrix(S) && nrow(S) == n && ncol(S) >= 3 && all(colnames(S) == paste0("Factor", seq_len(ncol(S)))), "a score per module, samples x modules")
M <- attr(S, "modules"); E <- M$edges; ft <- M$features
ok(!any(ft$type == "clin") && !any(c(E$ta, E$tb) == "clin"), "the clinical layer left out")
ok(all(abs(E$r[E$ta == E$tb]) >= 0.7) && all(abs(E$r[E$ta != E$tb]) >= 0.4), "links inside a layer |r| >= 0.7, between layers >= 0.4")
ok(sum(E$ta == E$tb) <= 150 && sum(E$ta != E$tb) <= 150, "150 links at most of each kind")
modOf <- function(t, pre) ft$module[ft$type == t & grepl(paste0("^", pre, "[0-9]"), ft$ids)]
m1 <- c(modOf("rna_b", "a"), modOf("prot", "c"))
ok(length(m1) >= 12 && mean(m1 == m1[1]) >= 0.9 && m1[1] > 0, "the planted module across RNA and protein is one module")
ok(modOf("rna_b", "b")[1] > 0 && modOf("rna_b", "b")[1] != m1[1], "the RNA-only module apart from it")
ok(any(E$ta != E$tb & ((E$ta == "rna_b" & grepl("^a", E$a)) | (E$tb == "rna_b" & grepl("^a", E$b)))), "links between the layers drawn")
gLinked <- function(E) any(grepl("^[gh][0-9]", E$a) & grepl("^[gh][0-9]", E$b))
ok(!gLinked(E), "a group difference alone makes no link once the group is removed")
S0 <- .dr.corrnet(L, comp, ds, character(0), nPer = 30)
ok(gLinked(attr(S0, "modules")$edges), "... and does without the adjustment")
ok(cor(S[, m1[1]], f1) > 0.9, "the module's eigengene follows its driver, signed with its members")
ok(is.character(.dr.corrnet(lapply(L, function(m) m[, 1:8]), comp, ds, "Group")), "fewer than 10 samples refused with a message")
# the method card's settings: between layers only, Spearman, the most variable features, a stricter cut
Sb <- .dr.corrnet(L, comp, ds, "Group", nPer = 30, between = TRUE)
ok(is.matrix(Sb) && all(attr(Sb, "modules")$edges$ta != attr(Sb, "modules")$edges$tb), "between layers only: no link inside a layer")
Ss <- .dr.corrnet(L, comp, ds, "Group", nPer = 30, method = "spearman")
ok(is.matrix(Ss) && identical(attr(Ss, "modules")$pars$cor, "spearman"), "Spearman runs and says so")
Sv <- .dr.corrnet(L, comp, ds, "Group", nPer = 20, sel = "var")
ok(is.matrix(Sv) || is.character(Sv), "the most variable features: a network or a message")
Sr <- .dr.corrnet(L, comp, ds, "Group", nPer = 30, rMinW = 0.8, rMinB = 0.6, kTop = 1)
Er <- if(is.matrix(Sr)) attr(Sr, "modules")$edges else NULL
ok(is.null(Er) || (all(abs(Er$r[Er$ta == Er$tb]) >= 0.8) && all(abs(Er$r[Er$ta != Er$tb]) >= 0.6)), "each kind kept at its own cut")
ok(identical(attr(S, "modules")$pars[c("n", "rw", "rb", "k", "kind")], list(n = 30, rw = 0.7, rb = 0.4, k = 2, kind = "both")), "the settings run kept with the modules")
cat("all passed\n")
