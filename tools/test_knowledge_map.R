# The stacked knowledge map's signaling plane and tissue networks (util_list_tests.R ListKnowledgeJson): on the e2e
# list of four programs with fold changes (interferon and glycolysis up, cholesterol and collagen down) the proteins that
# process SREBP (SCAP, MBTPS1/2) act on SREBF1/2 and come out inhibited, RNF139 (which degrades it) activated; the
# collagen program's links are fibroblasts'; a liver list's links are the liver's and the hepatocytes'.
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_knowledge_map.R
source("R/util_kg.R"); source("R/data_utils.R"); source("R/util_omicsnet_net.R"); source("R/util_list_tests.R")
for (f in c("util_network_modules", "util_regulators", "util_compartment_layout")) source(paste0("R/", f, ".R"))   # the app sources them from its session folder
lib.path <- paste0(normalizePath("../../data"), "/"); .init.sqlite.path(); data.org <- "hsa"
L <- read.delim("../../../../../../e2e/fixtures/knowledge_signed_list.txt", comment.char = "", check.names = FALSE)
oa <- getwd(); setwd(tempdir())

t0 <- Sys.time()
stopifnot(ListKnowledgeJson("kg", as.character(L[[1]]), "hsa", "kegg", fc = L[[2]]) == 1)
cat("map in", format(Sys.time() - t0), "\n")
kg <- jsonlite::fromJSON("kg.json", simplifyVector = FALSE)
sig <- kg$planes$sig; rs <- sig$rows
z <- function(nm){ r <- Filter(function(x) x$name == nm, rs)[[1]]; r$act$z }
cat("signaling:", vapply(head(rs, 8), function(x) paste0(x$name, " ", signif(x$fdr, 2), " z ", if(is.null(x$act)) "-" else x$act$z), ""), sep = "\n  ")
stopifnot(grepl("^SIGNOR", sig$db), z("SCAP") <= -2, z("MBTPS1") <= -2, z("RNF139") >= 2,
          any(vapply(Filter(function(x) x$name == "SCAP", rs)[[1]]$via, function(v) v[[1]], "") == "6720"),   # SCAP -> SREBF1, an arrow on the map
          all(vapply(rs, function(x) nzchar(x$fam), TRUE)))
tn <- kg$tnet$rows
cat("tissue networks:", vapply(head(tn, 4), function(x) paste0(x$name, " (", x$src, ") ", x$k, " links, FDR ", signif(x$fdr, 2)), ""), sep = "\n  ")
stopifnot(grepl("fibroblast", tn[[1]]$name, ignore.case = TRUE), tn[[1]]$fdr < 1e-6, length(tn[[1]]$links) == tn[[1]]$k,
          all(unlist(tn[[1]]$links) %in% unlist(tn[[1]]$members)))

liver <- c("213", "335", "336", "338", "345", "350", "2243", "2244", "2266", "3240", "5004", "5005", "6906", "1576", "1571",
           "3053", "2147", "2153", "710", "462", "5340", "1356", "3263", "3818", "5265", "2335", "1361", "2919", "2920")
tl <- .kg.tnet(liver, stats::setNames(.lt.labels(liver, "gene"), liver), "hsa")$rows
top <- vapply(head(tl, 5), `[[`, "", "name"); cat("liver list:", top, sep = "\n  ")
stopifnot("Liver" %in% top, "Hepatocyte" %in% top, is.null(.kg.tnet(liver, NULL, "mmu")))

# the Databases menus: the defaults named, every human database offered (no human iRefIndex table), another database's planes (UniProt-keyed
# Rolland mapped to Entrez), an unknown name falling back to the default
stopifnot(identical(unlist(kg$db), c(ppi = "string", tf = "collectri", mir = "mirtarbase", met = "kegg")),
          identical(names(kg$dbs$ppi), setdiff(names(.lt.dbs$ppi), "irefinx")), identical(names(kg$dbs$met), c("kegg", "recon3")),
          !"recon3" %in% names(.lt.db.avail("mmu")$met), .lt.db("tf", "mmu", "nope") == "trrust")
t0 <- Sys.time()
stopifnot(ListKnowledgeJson("kg2", as.character(L[[1]]), "hsa", "kegg", fc = L[[2]], db = c(ppi = "rolland", tf = "encode", mir = "tarbase", met = "recon3")) == 1)
cat("other databases in", format(Sys.time() - t0), "\n")
k2 <- jsonlite::fromJSON("kg2.json", simplifyVector = FALSE)
cat("  ", unlist(k2$dbName), sep = "\n  ")
stopifnot(k2$dbName$tf == "ENCODE", length(k2$ppi$rows) > 0, all(grepl("^[0-9]+$", vapply(k2$ppi$rows, `[[`, "", "id"))),
          length(k2$planes$tf$rows) > 0, length(k2$planes$met$rows) > 0, grepl("^SIGNOR", k2$planes$sig$db))

# a metabolite list (kind met): its own libraries, the microbial GEM among them (MicrobiomeNet's maps, any organism), the
# TCA cycle passing there and drawn as a diagram on the list; citrate synthase above as an enzyme; ATP left out of that test
source(file.path(oa, "R/util_factor_atlas.R"))
mets <- c("C00158", "C00311", "C00026", "C00042", "C00122", "C00149", "C00036", "C00022", "C00024", "C00091",
          "C00031", "C00085", "C00354", "C00118", "C00197", "C00074", "C00163", "C00246", "C00033", "C00002")
stopifnot(ListKnowledgeJson("kgm", mets, "hsa", "Microbial GEM", kind = "met") == 1)
km <- jsonlite::fromJSON("kgm.json", simplifyVector = FALSE)
nm <- function(rs) vapply(rs, `[[`, "", "name")
cat("metabolites:", head(nm(km$sets$rows), 3), "| enzymes:", head(nm(km$planes$enz$rows), 4), "\n")
stopifnot(km$kind == "met", km$lib == "Microbial GEM", all(c("KEGG", "Microbial GEM") %in% unlist(km$libs)), nm(km$sets$rows)[1] == "Citric acid cycle",
          "Citrate" %in% unlist(km$sets$rows[[1]]$members), "CS" %in% nm(km$planes$enz$rows), is.null(km$tissue),
          !any(vapply(km$planes$enz$rows, function(r) "ATP" %in% unlist(r$members), TRUE)))
source <- function(f, ...) if (grepl("util_pathway_maps", f)) invisible() else base::source(f, ...)   # the app sources it from its session folder
base::source(file.path(oa, "R/util_pathway_maps.R"))
stopifnot(KnowledgePathwayJson("kgp", "microgem", "Citric acid cycle") == 1)
pw <- jsonlite::fromJSON("kgp.json", simplifyVector = FALSE)
stopifnot(pw$src == "Microbial GEM", "C00158" %in% unlist(lapply(pw$nodes, function(n) vapply(n$m, `[[`, "", "id"))))
rm(source)
# a miRNA list (kind mir): miRNA function sets, its validated targets above
mirs <- c("hsa-miR-21-5p", "hsa-miR-155-5p", "hsa-miR-146a-5p", "hsa-miR-17-5p", "hsa-miR-20a-5p", "hsa-miR-19a-3p",
          "hsa-miR-92a-3p", "hsa-miR-18a-5p", "hsa-let-7a-5p", "hsa-miR-34a-5p")
stopifnot(ListKnowledgeJson("kgr", mirs, "hsa", "", kind = "mir") == 1)
kr <- jsonlite::fromJSON("kgr.json", simplifyVector = FALSE)
cat("miRNAs:", head(nm(kr$sets$rows), 3), "| targets:", head(nm(kr$planes$tgt$rows), 4), "\n")
stopifnot(kr$lib == "miRNA function", length(kr$sets$rows) > 0, length(kr$planes$tgt$rows) > 0, identical(names(kr$dbs), "mir"),
          all(unlist(kr$planes$tgt$rows[[1]]$members) %in% mirs))
# a microbe list (kind mic, taxon names as uploaded): the microbial GEM's maps by the taxa whose models carry them (gut
# microbes: the host glycans they degrade), MicrobiomeAnalyst's taxon sets, the metabolites their models make (AGORA)
# above; a map's diagram fills the boxes they make
mic <- c("Faecalibacterium_prausnitzii", "Bacteroides_uniformis", "Eubacterium_rectale", "Alistipes_putredinis", "Escherichia_coli",
         "Bacteroides_vulgatus", "Clostridium_clostridioforme", "Klebsiella_pneumoniae", "Clostridium_hathewayi", "Alistipes_shahii",
         "Ruminococcus_obeum", "Roseburia_inulinivorans", "Bacteroides_thetaiotaomicron", "Coprococcus_comes",
         "Sutterella_wadsworthensis", "Odoribacter_splanchnicus", "Parabacteroides_distasonis")
stopifnot(ListKnowledgeJson("kgb", mic, "microbiome", "", kind = "mic") == 1)
kb <- jsonlite::fromJSON("kgb.json", simplifyVector = FALSE)
pass <- Filter(function(r) r$fdr < 0.05 && r$k >= 2, kb$sets$rows)
cat("microbes:", head(nm(pass), 3), "| made by them:", head(nm(kb$planes$mmet$rows), 3), "\n")
stopifnot(kb$kind == "mic", kb$lib == "Microbial GEM", "Host-intrinsic taxon sets" %in% unlist(kb$libs), "O-glycan degradation" %in% nm(pass),
          all(unlist(lapply(pass, `[[`, "members")) %in% gsub("_", " ", mic)), length(kb$planes$mmet$rows) > 0, length(kb$made) > 0,
          identical(names(kb$dbs$mic), c("agora", "embl")), kb$db$mic == "agora", startsWith(kb$dbName$mic, "AGORA"))
# the microbe plane on EMBL's GEMs (its Databases menu)
stopifnot(ListKnowledgeJson("kge", mic, "microbiome", "", db = c(mic = "embl"), kind = "mic") == 1)
ke <- jsonlite::fromJSON("kge.json", simplifyVector = FALSE)
cat("EMBL GEMs: made by them:", head(nm(ke$planes$mmet$rows), 3), "\n")
stopifnot(ke$db$mic == "embl", startsWith(ke$dbName$mic, "EMBL"), length(ke$planes$mmet$rows) > 0, !identical(ke$made, kb$made))
# a microbiome layer's factor tests: the microbial GEM among its taxon libraries (each set the measured taxa it names)
gl <- paste0("k__Bacteria;g__", c("Akkermansia", "Bacteroides", "Prevotella", "Methanobrevibacter", "Faecalibacterium", "Roseburia",
                                   "Alistipes", "Blautia", "Ruminococcus", "Escherichia", "Klebsiella", "Veillonella"))
tl <- .fa.set.libs(gl, "hsa")
stopifnot(tl$kind == "taxon", "Microbial GEM" %in% names(tl$libs), "k__Bacteria;g__Methanobrevibacter" %in% tl$libs[["Microbial GEM"]][["Methane metabolism"]],
          sum(.fa.libs.avail(list(list(ids = gl)), "hsa")$perLayer[[1]]$libs == "Microbial GEM") == 1)
source <- function(f, ...) if (grepl("util_pathway_maps", f)) invisible() else base::source(f, ...)
stopifnot(KnowledgePathwayJson("kgq", "microgem", "O-glycan degradation") == 1)
pq <- jsonlite::fromJSON("kgq.json", simplifyVector = FALSE)
stopifnot(any(vapply(pq$nodes, function(n) length(n$m) > 0, TRUE)))
rm(source)
cat("ok\n")
