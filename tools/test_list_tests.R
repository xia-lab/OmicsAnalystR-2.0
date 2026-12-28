# Lists only (the Integration Explorer's lists mode): the partner test, the folding of overlapping gene sets, and the tests across lists.
# A list built around let-7b's validated targets must put let-7b first;
# glycolysis' own genes and compounds must top the side-by-side pathways and be linked far more than random lists;
# random lists must not.
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_list_tests.R
source("R/util_kg.R"); source("R/data_utils.R"); source("R/util_omicsnet_net.R"); source("R/util_list_tests.R"); source("R/util_factor_atlas.R"); source("R/util_network_modules.R"); source("R/util_sysgen.R")
lib.path <- paste0(normalizePath("../../data"), "/"); .init.sqlite.path(); data.org <- "hsa"
setwd(tempdir())
rj <- function(f) jsonlite::fromJSON(paste0(f, ".json"), simplifyVector = FALSE)

# folding: the second set's hits are all in the first's; the fourth shares half with each
stopifnot(identical(.lt.group(list(c("a", "b", "c", "d"), c("a", "b", "c"), c("x", "y"), c("a", "x"))), c(1L, 1L, 3L, 4L)))

# activity z, bias-corrected (a miRNA represses its targets): balanced list, 6 targets down -> 6 / sqrt(6); all-up list ->
# no call (every target was bound to go against it); 16 up / 4 down, 4 of 6 targets down -> (2 + 3.6) / sqrt(6 * 0.64)
g20 <- paste0("g", 1:20); act <- function(fc, m) .kg.activity(list(list(id = "mir", members = as.list(m))), "mir", setNames(fc, g20), setNames(g20, g20), g20, "hsa")[[1]]$act
a <- act(rep(c(1, -1), each = 10), g20[11:16]); stopifnot(a$z == 2.45, a$agree == 6, a$expect == 3)
a <- act(rep(1, 20), g20[1:6]); stopifnot(a$z == 0, a$agree == 0, a$expect == 0)
a <- act(rep(c(1, -1), c(16, 4)), g20[c(17:20, 1:2)]); stopifnot(a$z == 2.86, a$agree == 4, a$expect == 1.2)

# partners: 15 validated let-7b targets and 15 random genes
mir <- .lt.pairs("mir")
set.seed(3); U <- unique(mir$g)
let7 <- sample(mir$g[mir$xl == "hsa-let-7b-5p"], 15); genes <- c(let7, sample(setdiff(U, let7), 15))
stopifnot(ListPartnersJson("pm", "gene", "mir", genes) == 1)
pm <- rj("pm"); top <- pm$rows[[1]]
cat("top miRNA:", top$name, top$k, "of", pm$n, "FDR", top$fdr, "\n")
stopifnot(grepl("^hsa-let-7", top$name), top$fdr < 0.01, file.exists("pm.csv"))
for(p in c("tf", "met", "ppi", "drug")) cat(p, ListPartnersJson(paste0("p", p), "gene", p, genes), "\n")

# glycolysis: its genes (as two lists) and compounds
lib <- readRDS(.oa.lib.file("hsa/integ.rds"))
pw <- grep("^Glycolysis", names(lib), value = TRUE)[1]
s <- lib[[pw]]; g <- s[grepl("^[0-9]+$", s)]; mets <- head(s[grepl("^C[0-9]{5}$", s)], 10)
stopifnot(ListAcrossJson("ac", head(g, 10), g[6:15], mets, character(), B = 300) == 1)
ac <- rj("ac"); h <- ac$heat
cat("first pathway:", h$rows[[1]]$name, "joint FDR", h$rows[[1]]$joint$fdr, "\n")
stopifnot(is.null(names(h$rows)), h$rows[[1]]$name == pw, h$rows[[1]]$joint$fdr < 1e-6, length(h$cols) == 3, h$rows[[1]]$lists == 3,
          ac$overlap$both == 5, ac$links[[1]]$p < 0.01, length(ac$links[[1]]$pairs) > 0, ac$links[[1]]$pairs[[1]]$lb == "met")
stopifnot(ListAcrossJson("ar2", head(g, 10), g[6:15], mets, character(), lib.nm = "reactome_integ", B = 50) == 1,
          rj("ar2")$heat$lib == "reactome_integ",   # Reactome's glycolysis/gluconeogenesis near the top (ethanol oxidation: KEGG's ADHs)
          any(grepl("lycoly|luconeo", vapply(head(rj("ar2")$heat$rows, 5), `[[`, "", "name"))))
stopifnot(ListPartnersJson("pe", "met", "", mets) == 1, rj("pe")$rows[[1]]$fdr < 0.01)   # a metabolite list's enzymes

set.seed(2); U <- unique(unlist(lib))
rg <- sample(U[grepl("^[0-9]+$", U)], 15); rm <- sample(U[grepl("^C[0-9]{5}$", U)], 10)
stopifnot(ListAcrossJson("ar", rg, character(), rm, character(), B = 300) == 1)
stopifnot(rj("ar")$links[[1]]$p > 0.01)                        # random lists: not linked beyond chance
mi <- c("MIMAT0000062", "MIMAT0000063", "MIMAT0000064", "MIMAT0000065")   # let-7 family
stopifnot(ListAcrossJson("am", c("5925", "4609", "6774"), character(), character(), mi, B = 300) == 1)   # RB1, MYC, STAT3
stopifnot(ListPartnersJson("pt", "mir", "", c("hsa-let-7a-5p", "MIMAT0000063")) == 1)   # a miRNA list's targets, by name or accession

# a microbe list (taxon names as uploaded): its taxon libraries, the microbial GEM first, each with the page's menu, and the
# metabolites its models make (AGORA)
mic <- c("Faecalibacterium_prausnitzii", "Bacteroides_uniformis", "Eubacterium_rectale", "Alistipes_putredinis", "Escherichia_coli",
         "Bacteroides_vulgatus", "Clostridium_clostridioforme", "Klebsiella_pneumoniae", "Alistipes_shahii", "Ruminococcus_obeum",
         "Roseburia_inulinivorans", "Bacteroides_thetaiotaomicron", "Coprococcus_comes", "Odoribacter_splanchnicus", "Parabacteroides_distasonis")
stopifnot(ListSetsJson("ms", "", mic, "mic") == 1, ListSetsJson("mh", "Host-intrinsic taxon sets", mic, "mic") == 1, ListPartnersJson("mp", "mic", "", mic) == 1)
ms <- rj("ms"); mp <- rj("mp")
cat("microbes:", ms$rows[[1]]$name, ms$rows[[1]]$fdr, "| made by them:", mp$rows[[1]]$name, mp$rows[[1]]$k, "of", mp$n, "\n")
stopifnot(ms$lib == "Microbial GEM", "Host-intrinsic taxon sets" %in% unlist(ms$libs), rj("mh")$lib == "Host-intrinsic taxon sets", file.exists("ms.csv"),
          all(unlist(ms$rows[[1]]$members) %in% gsub("_", " ", mic)), mp$kind == "mic", mp$n >= 10, length(mp$rows) > 0, file.exists("mp.csv"))
# tissue and cell-type networks (.kg.tnet, GetLinkContexts): liver plasma proteins pass in a liver network of all three
# human sources; mouse T-cell genes get Immuno-Navigator's immune cells; Systems genetics' tissues all match TissueNet
liv <- c("213", "335", "338", "2243", "2244", "2266", "7018", "3240", "5265", "1576", "350", "197", "7276", "2147", "5340", "1356", "3263", "5950", "259", "3697")
h <- .kg.tnet(liv, setNames(liv, liv), "hsa"); pass <- Filter(function(r) r$fdr < 0.05, h$rows)
stopifnot(setequal(names(h$M), c("tissuenet", "pinnacle", "tcoex")), all(c("tissuenet", "tcoex") %in% vapply(Filter(function(r) grepl("^Liver$", r$name), pass), function(r) r$src, "")),
          "Hepatocyte" %in% vapply(pass, function(r) r$name, ""))
tc <- c("12501", "12502", "12503", "12504", "12525", "16818", "22637", "12487", "16184", "20371", "12477", "21947", "16183", "15978", "21939", "12478", "12518")
m <- .kg.tnet(tc, setNames(tc, tc), "mmu")
stopifnot(names(m$M) == "ccoex", m$rows[[1]]$fdr < 0.05, grepl("T cells$", m$rows[[1]]$name))
ppi.comps <- list(a = igraph::graph_from_edgelist(matrix(c("2243", "2244", "2244", "2266", "213", "335"), ncol = 2, byrow = TRUE), directed = FALSE)); current.net.nm <- "a"
data.org <- "hsa"; lc <- jsonlite::fromJSON(GetLinkContexts())
stopifnot(all(c("tissuenet", "tcoex") %in% lc$contexts$source), "Liver" %in% lc$contexts$label[lc$contexts$source == "tcoex"], !any(grepl("^Cells - ", lc$contexts$label)))
data.org <- "mmu"; ppi.comps$a <- igraph::graph_from_edgelist(matrix(c("12501", "12504", "16818", "22637"), ncol = 2, byrow = TRUE), directed = FALSE)
stopifnot(identical(unique(jsonlite::fromJSON(GetLinkContexts())$contexts$source), "ccoex")); data.org <- "hsa"
tl <- .kgdb.ctx("hsa", "tissuenet")$label
stopifnot(all(vapply(Filter(function(t) nzchar(t$ppi), .sg.tissues), function(t) any(grepl(t$ppi, tl)), TRUE)))
cat("tissue networks: liver", length(pass), "pass; mouse", m$rows[[1]]$name, "\n")
cat("ok\n")
