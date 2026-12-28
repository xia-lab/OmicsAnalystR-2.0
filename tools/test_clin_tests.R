# Clinical tests and the molecules they measure (util_clin_tests.R, built from OBA by tools/build_clin_tests.R) and their
# links in the 3D overview (.layered.assay, util_layered.R): every test has its OBA or EFO term, every gene ID matches its
# symbol in org.Hs.eg.db, each chemical test has a compound compound_db.rds knows, names match through the app's renames,
# and a lab CRP / glucose joins the measured CRP protein and glucose, nothing else, named by its ontology.
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_clin_tests.R
source("R/util_clin_tests.R"); source("R/proc_utils.R"); source("R/data_utils.R"); source("R/util_factor_atlas.R"); source("R/util_layered.R")
lib.path <- paste0(normalizePath("../../data"), "/")
T <- .clin.tests
stopifnot(nrow(T) >= 50, !anyDuplicated(T$test), all(nzchar(T$entrez) | nzchar(T$kegg)), all(grepl("^(OBA|EFO):", T$src)),
          lengths(strsplit(T$sym, ";")) == lengths(strsplit(T$entrez, ";")))
# no name means two different tests
syn <- strsplit(T$syn, "|", fixed = TRUE); k <- .clin.norm(unlist(syn)); r <- rep(seq_along(syn), lengths(syn))
stopifnot(all(tapply(r, k, function(v) length(unique(v))) == 1))
# gene IDs = their symbols
if (requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
  g <- T[nzchar(T$entrez), ]; s <- unlist(strsplit(g$sym, ";")); e <- unlist(strsplit(g$entrez, ";"))
  m <- suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, s, "ENTREZID", "SYMBOL"))
  stopifnot(identical(unname(m), e))
}
# compounds in the app's compound database
cmp <- .fa.cmpd()   # OBA's generic glucose (C00293) is not in it, its D-glucose (C00031) is
stopifnot(all(vapply(strsplit(T$kegg[nzchar(T$kegg)], ";"), function(k) any(k %in% cmp$key), TRUE)))
# names as the app shows them
t1 <- .clin.test.of(c("CRP_log2", "hs-CRP", "-Ferritin, CRP", "Statin: yes", "IL-6", "Leukocytes", "HbA1c", "DDimer"))
stopifnot(T$test[t1[[1]]] == "C-reactive protein", T$test[t1[[2]]] == "C-reactive protein",
          setequal(T$test[t1[[3]]], c("Ferritin", "C-reactive protein")), length(t1[[4]]) == 0,
          T$test[t1[[5]]] == "Interleukin 6", length(t1[[6]]) == 0, length(t1[[7]]) == 0, length(t1[[8]]) == 0)   # D-dimer: no OBA molecule (a fibrin fragment)
# links: a clinical layer (0), proteins by Entrez (1), transcripts by symbol (2), metabolites by KEGG ID or by name (3)
feat <- data.frame(l = c(0, 0, 0, 1, 1, 2, 3, 3, 3), id = c("CRP_log2", "Glucose", "BMI", "1401", "2512", "CRP", "C00031", "HMDB0000190", "X1"),
                   label = c("CRP_log2", "Glucose", "BMI", "CRP", "FTL", "CRP", "D-Glucose", "L-Lactic acid", "Unknown"), stringsAsFactors = FALSE)
x <- .layered.assay(feat, c("clin2", "prot", "rna_b", "met_t"))
stopifnot(nrow(x) == 3, setequal(paste(x$id1, x$id2), c("CRP_log2 1401", "CRP_log2 CRP", "Glucose C00031")),
          all(x$db == "OBA"), all(x$la == 0))
h <- .layered.assay.hit(c("1401", "C00186", "HMDB0000190", "Hexose (H1)", "PC aa C34:3"), c("CRP", "x", "L-Lactic acid", "Hexose (H1)", "PC aa C34:3"),
                       c("prot", "met_t", "met_t", "met_t", "met_t"))
stopifnot(T$test[h[[1]]] == "C-reactive protein", T$test[h[[2]]] == "Lactate", T$test[h[[3]]] == "Lactate", T$test[h[[4]]] == "Glucose", length(h[[5]]) == 0)
cat("clinical tests: ok\n")
