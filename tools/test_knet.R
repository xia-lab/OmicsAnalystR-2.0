#!/usr/bin/env Rscript
# Self-check for the Integration Explorer's knowledge network (util_dimreduction.R .dr.knet): three programs of real genes and
# metabolites (p53, interferon, glycolysis) found as modules from the interaction databases alone, features no database links
# left out, edges inside and between layers with their databases (STRING at 900), a clinical layer left out, too few links refused, and the
# genes' compartments for the cell layout (.kg.compartments). Needs the sqlite folder (OA_SQLITE, default /home/zgy/sqlite).
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_knet.R
sqlite.path <- Sys.getenv("OA_SQLITE", "/home/zgy/sqlite/"); .on.public.web <- TRUE
if(!file.exists(file.path(sqlite.path, "kg_hsa.sqlite"))){ cat("Not run: no kg_hsa.sqlite in", sqlite.path, "- set OA_SQLITE to the folder with the interaction databases\n"); quit(status = 2) }
.oa.sqlite.file <- function(nm) file.path(sqlite.path, nm)
.oa.lib.file <- function(rel) paste0("../../data/", rel)
.is.clin <- function(type) grepl("^clin[0-9]*$", as.character(type))   # proc_utils.R's
`%||%` <- function(a, b) if(is.null(a)) b else a
msg.vec <- character(0)
source("R/util_kg.R"); source("R/util_causal_discovery.R"); source("R/util_layered.R"); source("R/util_dimreduction.R")
ok <- function(cond, what) { cat(if(cond) "PASS" else "FAIL", what, "\n"); if(!cond) quit(status = 1) }

set.seed(3)
n <- 24; smp <- paste0("s", seq_len(n))
p53 <- c("7157", "4193", "1026", "581", "4194", "5366")           # TP53 MDM2 CDKN1A BAX MDM4 PMAIP1
ifn <- c("6772", "6773", "10379", "9636", "3434", "4599")          # STAT1 STAT2 IRF9 ISG15 IFIT1 MX1
gly <- c("3098", "5213", "5315", "3939", "2023", "7167")           # HK1 PFKM PKM LDHA ENO1 TPI1
met <- c("C00031", "C00022", "C00186", "C00111", "C00074")         # glucose pyruvate lactate DHAP PEP
drv <- list(rnorm(n), rnorm(n), rnorm(n))
mk <- function(ids, d) { m <- outer(rep(1, length(ids)), d) + matrix(rnorm(length(ids) * n, sd = 0.6), length(ids), n); dimnames(m) <- list(ids, smp); m }
noise <- function(k, pre) { m <- matrix(rnorm(k * n), k, n); dimnames(m) <- list(paste0(pre, seq_len(k)), smp); m }
L <- list(rna_b = rbind(mk(p53, drv[[1]]), mk(ifn, drv[[2]]), noise(10, "rn")),
          prot  = rbind(mk(gly, drv[[3]]), mk(ifn[1:3], drv[[2]]), noise(10, "pn")),
          met_t = rbind(mk(met, drv[[3]]), noise(5, "mn")),
          clin  = noise(4, "cl"))
comp <- lapply(L, function(m) data.frame(P.Value = ifelse(grepl("^(rn|pn|mn)", rownames(m)), 0.5, 0.001), row.names = rownames(m)))
lab <- c(`7157` = "TP53", `6772` = "STAT1", `3098` = "HK1")

# All sig. uses saved hits, even beyond the old top 100 or when just one passes in a layer.
wide <- list(rna_b = noise(130, "x"), prot = L$prot, met_t = L$met_t, other = L$clin)
ids <- list(rna_b = paste0("x", 6:130), prot = ifn[1], met_t = character())
hits <- .dr.net.feats(wide, NULL, smp, "all", "sig", ids)
ok(identical(rownames(hits$rna_b), ids$rna_b) && identical(rownames(hits$prot), ids$prot), "all passing IDs, no top-N truncation or padding")
ok(identical(names(hits), c("rna_b", "prot")), "no variance fallback for empty or untested layers")
ok(grepl("No significant features", .dr.knet(L, comp, lab, sigIds = list())), "empty selection explained")
passing <- lapply(comp, function(p) rownames(p)[p$P.Value < 0.05])
invisible(capture.output(A <- .dr.knet(L, comp, lab, sigIds = passing)))
am <- attr(A, "modules")
ok(identical(am$pars, list(n = "all", sel = "sig")) && identical(am$nFeat, lengths(passing[1:3])), "default network uses the significant features in each molecular layer")

invisible(capture.output(S <- .dr.knet(L, comp, lab, "hsa", nPer = 40)))
if(is.character(S)) cat(S, "\n")
ok(is.matrix(S) && nrow(S) == n && ncol(S) >= 3 && all(colnames(S) == paste0("Factor", seq_len(ncol(S)))), "a score per module, samples x modules")
M <- attr(S, "modules"); E <- M$edges; ft <- M$features
ok(!any(ft$type == "clin") && !any(c(E$ta, E$tb) == "clin"), "the clinical layer left out")
ok(!any(grepl("^(rn|pn|mn)", ft$ids)), "features no database links left out")
ok(all(c("ta", "a", "tb", "b", "r", "db") %in% names(E)) && all(nzchar(E$db)) && all(abs(E$r) <= 1), "edges carry their databases and r")
ok(any(E$ta == E$tb) && any(E$ta != E$tb), "edges inside a layer and between layers")
ge <- unique(c(E$a, E$b)); s9 <- .kgdb.edges("hsa", "string", ge[grepl("^[0-9]+$", ge)], "both", where = "e.score >= 900 AND e.flag = 1")
ok(all(paste(E$a, E$b)[grepl("STRING", E$db)] %in% c(paste(s9$sid, s9$did), paste(s9$did, s9$sid))), "STRING edges only at score >= 900 with experimental evidence (the 3D Knowledge Explorer's)")
ok(any(E$ta == "rna_b" & E$tb == "prot" & E$a == E$b & grepl("same ID", E$db)), "a gene's transcript and protein joined")
ok(any((E$ta == "prot" & E$tb == "met_t") | (E$ta == "met_t" & E$tb == "prot")), "enzymes joined to their metabolites")
modOf <- function(ids) { m <- ft$module[ft$ids %in% ids]; as.integer(names(which.max(table(m)))) }
ok(length(unique(c(modOf(p53), modOf(ifn), modOf(c(gly, met))))) == 3 && all(c(modOf(p53), modOf(ifn), modOf(c(gly, met))) > 0), "the three programs are three modules")
ok(abs(cor(S[, modOf(ifn)], drv[[2]])) > 0.9, "the interferon module's eigengene follows its driver")
ok(identical(M$pars, list(n = 40, sel = "sig")), "the settings run kept with the modules")
few <- lapply(L, function(m) m[grepl("^(rn|pn|mn|cl)", rownames(m)), , drop = FALSE])
invisible(capture.output(F <- .dr.knet(few, comp, lab, "hsa", nPer = 40)))
ok(is.character(F), "no known links: refused with a message")
ok(is.character(.dr.knet(lapply(L, function(m) m[, 1:8]), comp, lab, "hsa")), "fewer than 10 samples refused with a message")
source("R/util_list_tests.R")
cp <- .kg.compartments(c("7157", "6772", "3098", "nope"), c("TP53", "STAT1", "HK1", "nope"), "hsa")$all
ok(cp[["6772"]][1] == "Nucleus" && length(cp[["7157"]]) > 1 && "Mitochondria & metabolic organelles" %in% cp[["3098"]] && cp[["nope"]] == "Not annotated", "compartments for the cell layout, main first")
cat("all passed\n")
