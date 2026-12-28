## Self-check of the taxon set libraries on the factor summary, clusters, lasso and 2D Enrichment (.fa.set.libs ->
## .fa.taxon.keys / .fa.taxon.libs, util_factor_atlas.R; library from tools/build_taxon_sets.R): microbiome names are read
## at their rank (GTDB / SILVA variants as the genus, a bare epithet with its genus); a genus, species or strain layer is
## tested at its rank and falls back to a coarser level for a library without one; a layer of mixed ranks gets the mixed
## libraries; a factor that the members of one set follow names that set; a random score names none; a metabolite or KO
## layer gets no taxon library; with one library per layer, a layer without one is left out of the test. Rscript tools/test_taxon_sets.R (from OmicsAnalystR/)
source("R/util_factor_atlas.R")
lib.path <- "../../data/"; .oa.lib.file <- function(rel) paste0(lib.path, rel)
L <- .fa.taxon.lib(); stopifnot(all(c("genus", "species", "strain", "mixed") %in% names(L)), length(L$mixed) == 10)
mm <- "Microbiome-metabolite taxon sets"; hi <- "Host-intrinsic taxon sets"

# names and ranks
k <- .fa.taxon.keys(c("d__Bacteria;p__Firmicutes_A;c__Clostridia;o__Lachnospirales;f__Lachnospiraceae;g__Blautia_A",
                      "Firmicutes;Clostridia;Clostridiales;Clostridiaceae;Clostridium_sensu_stricto_1",
                      "Bacteroidota;Bacteroidia;Bacteroidales;Bacteroidaceae;Bacteroides", "Bifidobacterium", "Blautia", "Not Assigned", "UMGS1071"))
stopifnot(attr(k, "rank") == "genus", identical(attr(k, "taxa")$genus[1:5], c("Blautia", "Clostridium", "Bacteroides", "Bifidobacterium", "Blautia")),
          !anyNA(k[1:5]), is.na(k[6:7]))
k <- .fa.taxon.keys(c("g__Bacteroides;s__fragilis", "Escherichia_coli", "Faecalibacterium prausnitzii", "s__Blautia_A obeum"))
stopifnot(attr(k, "rank") == "species", identical(attr(k, "taxa")$species[1:3], c("Bacteroides fragilis", "Escherichia coli", "Faecalibacterium prausnitzii")),
          identical(attr(k, "taxa")$genus[c(1, 4)], c("Bacteroides", "Blautia")))
stopifnot(identical(.fa.taxon.rank(c("Prevotella 9", "Lachnospiraceae", "Eubacterium sp. CAG 180", "Escherichia coli K-12")), c("genus", "higher", "species", "strain")))

# levels: a species layer is tested at species level, and with the genus-level sets where the library has no species
# level (microbiome-metabolite), each set holding the measured species of its genera; strain likewise; mixed ranks -> mixed
set.seed(2)
sp <- sample(L$voc$species[grepl("^[A-Z][a-z]+ [a-z]+$", L$voc$species)], 300)
s1 <- .fa.taxon.libs(.fa.taxon.keys(sp))
stopifnot(s1$rank == "species", hi %in% names(s1$libs), mm %in% names(s1$libs))
g <- names(which.max(lengths(L$genus[[mm]])))   # a genus-level microbiome-metabolite set
stopifnot(setequal(s1$libs[[mm]][[g]], sp[sub(" .*", "", sp) %in% L$genus[[mm]][[g]]]))
st <- sample(L$voc$strain[lengths(strsplit(L$voc$strain, " ")) >= 3], 200)
s2 <- .fa.taxon.libs(.fa.taxon.keys(st))
stopifnot(s2$rank == "strain", length(s2$libs) > 0)
mix <- c(sample(L$voc$genus, 100), sp[1:100])
s3 <- .fa.taxon.libs(.fa.taxon.keys(mix))
stopifnot(s3$rank == "mixed", hi %in% names(s3$libs), all(unlist(s3$libs[[hi]]) %in% mix))

# a genus layer (the library's own genera), one set planted along the score
set.seed(1); n <- 60; s <- rnorm(n)
sets <- L$genus[[hi]]
tgt <- names(sets)[which(lengths(sets) >= 12 & lengths(sets) <= 30)[1]]
ids <- unique(c(sets[[tgt]], sample(L$voc$genus, 250)))
X <- matrix(rnorm(length(ids) * n), length(ids), dimnames = list(paste0("Firmicutes;Clostridia;x;y;", gsub(" ", "_", ids)), paste0("s", 1:n)))
hit <- ids %in% sets[[tgt]]; X[hit, ] <- X[hit, ] + outer(rep(0.8, sum(hit)), s)
ly <- function(X) list(name = "Microbiome", ids = rownames(X), labels = sub("^.*;", "", rownames(X)), X = X, L = matrix(rnorm(nrow(X)), nrow(X)))
taxa <- function(X, z, lib = hi) .fa.enrich.factor(list(ly(X)), 1, NA, matrix(z, dimnames = list(colnames(X), NULL)), lib, B = 200, nRows = Inf)[[1]]   # every set: sets sharing its genera pass too
r <- taxa(X, s)
e <- r$pos[[which(vapply(r$pos, `[[`, "", "term") == tgt)]]   # sets sharing its genera pass too (ordered by effect); it has the smallest FDR
stopifnot(e$pass, e$fdr == min(vapply(r$pos, `[[`, 0, "fdr")), length(e$ids) > 0, all(e$ids %in% rownames(X)))   # ids back to the layer's own
r0 <- taxa(X, rnorm(n))
stopifnot(sum(vapply(c(r0$pos, r0$neg), `[[`, TRUE, "pass")) <= 1)       # random score: at most a stray set
av <- .fa.libs.avail(list(ly(X)), NA)
stopifnot(hi %in% av$libs, !("Host genetics taxon sets" %in% av$libs), av$default == setdiff(av$libs, "Microbial GEM")[1], av$default != "Microbial GEM")   # Microbial GEM: offered, not the default (its sets hold most genera)
# one library per layer (factor summary): a layer nothing matches gets none and no test; a layer's earlier test is reused
ko <- list(name = "KO", ids = sprintf("K%05d", 1:200), labels = sprintf("K%05d", 1:200), L = matrix(rnorm(200), 200),
           X = matrix(rnorm(200 * n), 200, dimnames = list(sprintf("K%05d", 1:200), colnames(X))))
pl <- .fa.libs.avail(list(ly(X), ko), NA)$perLayer
stopifnot(pl[[1]]$default == setdiff(pl[[1]]$libs, "Microbial GEM")[1], hi %in% pl[[1]]$libs, length(pl[[2]]$libs) == 0, pl[[2]]$default == "")
S <- matrix(s, dimnames = list(colnames(X), NULL))
e2 <- .fa.enrich.factor(list(ly(X), ko), 1, NA, S, c(hi, ""), B = 200)
stopifnot(is.null(e2[[2]]), e2[[1]]$lib == hi, identical(e2[[1]]$nSig, r$nSig), length(attr(e2, "runs")) == 2)
stopifnot(isTRUE(.fa.enrich.factor(list(ly(X), ko), 1, NA, S, c(hi, ""), done = list(list(na = TRUE)))[[1]]$na))
lab <- .fa.label(list(list(r2 = 1, enrich = e2[[1]], top = list(pos = list(list(label = "a")), neg = list(list(label = "b")))), list(r2 = 0, enrich = NULL, top = list(pos = list(list(label = "a")), neg = list(list(label = "b"))))), data.frame(), c(hi, ""))
stopifnot(lab$pos$pathway, lab$pos$lib == hi)
# not taxa: KEGG orthologs, metabolites
stopifnot(length(.fa.set.libs(sprintf("K%05d", 1:200), "hsa")$libs) == 0)
stopifnot(!any(grepl("taxon", names(.fa.set.libs(c("C00186", "C00022", "C00583", "C01019", "C00114", "C00031", "C00024", "C00163", "C00246", "C00042", "C00122"), "hsa")$libs))))
cat("planted set:", tgt, "d", e$d, "fdr", e$fdr, "| passing", r$nSig$pos, "+", r$nSig$neg, "| random:", r0$nSig$pos, "+", r0$nSig$neg,
    "| species layer libs", length(s1$libs), "| strain", length(s2$libs), "| mixed", length(s3$libs), "\nok\n")
