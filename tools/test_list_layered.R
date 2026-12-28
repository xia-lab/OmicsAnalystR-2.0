# The Integration Explorer's Feature lists mode (ListLayeredJson): a plane per list, the database links among the lists.
# Glycolysis' enzymes as a gene list, three of them again as a protein list, its compounds as a metabolite list and two of
# the enzymes' validated miRNAs: the enzymes link to their compounds, the shared genes to themselves, the miRNAs to targets.
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_list_layered.R
source("R/util_kg.R"); source("R/data_utils.R"); source("R/util_omicsnet_net.R"); source("R/util_list_tests.R")
lib.path <- paste0(normalizePath("../../data"), "/"); .init.sqlite.path(); data.org <- "hsa"
src <- normalizePath("R/util_compartment_layout.R"); setwd(tempdir()); source(src)
genes <- c("3098", "2821", "5211", "226", "7167", "2597", "5230", "5223", "2023", "5315")   # HK1 GPI PFKL ALDOA TPI1 GAPDH PGK1 PGAM1 ENO1 PKM
prot <- c("3098", "5315", "7157")   # HK1, PKM, TP53
mets <- c("C00031", "C00668", "C05345", "C00118", "C00197", "C00074", "C00022")
mir <- .lt.pairs("mir"); mirs <- head(unique(mir$xl[mir$g %in% c("5315", "2023")]), 2)
stopifnot(ListLayeredJson("ll", c("mrna", "protein", "met", "mir"), c("Genes", "Proteins", "Metabolites", "miRNAs"),
                          c(paste(genes, collapse = "\t"), paste(prot, collapse = "\t"), paste(mets, collapse = "\t"), paste(mirs, collapse = "\t"))) == 1)
j <- jsonlite::fromJSON("ll.json")
L <- j$links; print(table(paste(L$la, L$lb, L$db)))
stopifnot(identical(j$lists$labels[[1]][c(1, 10)], c("HK1", "PKM")), length(j$lists$comps[[1]]) == 10,
          sum(L$db == "same ID" & L$la == 0 & L$lb == 1) == 2,   # HK1 and PKM in both
          any(L$la == 0 & L$lb == 2 & grepl("KEGG", L$db)),        # enzymes to their compounds
          any(L$la == 3 & L$lb == 0 & grepl("miRTarBase", L$db)),  # the miRNAs to their targets
          any(L$la == 0 & L$lb == 0 & grepl("STRING", L$db)),      # interactions among the enzymes
          !any(duplicated(paste(pmin(paste(L$la, L$a), paste(L$lb, L$b)), pmax(paste(L$la, L$a), paste(L$lb, L$b))))))   # each pair once
# the feature sets plane (ListLayeredSetsJson): a miRNA list has none (said), a microbe list its first taxon library, in the lists' order
source(sub("util_compartment_layout.R$", "util_factor_atlas.R", src))
mic <- c("Faecalibacterium_prausnitzii", "Bacteroides_uniformis", "Eubacterium_rectale", "Alistipes_putredinis", "Escherichia_coli", "Bacteroides_vulgatus",
         "Klebsiella_pneumoniae", "Alistipes_shahii", "Roseburia_inulinivorans", "Bacteroides_thetaiotaomicron", "Coprococcus_comes", "Parabacteroides_distasonis")
stopifnot(ListLayeredSetsJson("ls", c("mir", "mic"), c(paste(mirs, collapse = "\t"), paste(mic, collapse = "\t"))) == 1)
s <- jsonlite::fromJSON("ls.json", simplifyVector = FALSE)
stopifnot(s$lists[[1]]$key == "mir", grepl("no feature sets", s$lists[[1]]$message), s$lists[[2]]$key == "mic", length(s$lists[[2]]$rows) > 0)
# another taxon library for the microbes (mic.lib), one the list's libs name
stopifnot(ListLayeredSetsJson("ls2", "mic", paste(mic, collapse = "\t"), mic.lib = "Host-intrinsic taxon sets") == 1)
s2 <- jsonlite::fromJSON("ls2.json", simplifyVector = FALSE)$lists[[1]]
stopifnot(s2$lib == "Host-intrinsic taxon sets", "Host-intrinsic taxon sets" %in% unlist(s2$libs), length(s2$rows) > 0)
# the Partners view (ListLayeredPartnersJson): the gene and protein lists together against each kind, the miRNA and metabolite
# lists their targets and enzymes; glycolysis' enzymes reach its intermediates, the miRNAs their targets
stopifnot(ListLayeredPartnersJson("lp", c("mrna", "protein", "met", "mir"), c(paste(genes, collapse = "\t"), paste(prot, collapse = "\t"), paste(mets, collapse = "\t"), paste(mirs, collapse = "\t"))) == 1)
p <- jsonlite::fromJSON("lp.json", simplifyVector = FALSE)$partners
kinds <- vapply(p, function(x) paste(x$list, x$kind), ""); print(kinds)
stopifnot(identical(kinds, c("gene tf", "gene mir", "gene met", "gene ppi", "gene drug", "met met", "mir mir")))
pm <- p[[which(kinds == "gene met")]]$rows; print(vapply(pm[1:3], function(r) paste(r$name, r$k, signif(r$fdr, 2)), ""))
stopifnot(pm[[1]]$name == "Glyceraldehyde 3-phosphate", pm[[1]]$fdr < 0.05, pm[[1]]$k >= 3, length(p[[which(kinds == "mir mir")]]$rows) > 0)   # a glycolysis intermediate first
# a miRNA list's names in lower case (an upload can lower them): its links and targets found all the same, on the list's own IDs
low <- tolower(mirs)
stopifnot(ListLayeredJson("lm", c("mrna", "mir"), c("Genes", "miRNAs"), c(paste(genes, collapse = "\t"), paste(low, collapse = "\t"))) == 1)
Lm <- jsonlite::fromJSON("lm.json")$links
stopifnot(any(Lm$la == 1 & grepl("miRTarBase", Lm$db)), all(Lm$a[Lm$la == 1] %in% low))
stopifnot(ListPartnersJson("lmp", "mir", "mir", low) == 1, length(jsonlite::fromJSON("lmp.json", simplifyVector = FALSE)$rows) > 0)
cat("test_list_layered: ok\n")
