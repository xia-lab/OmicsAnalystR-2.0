# .layered.links (util_layered.R): the 3D overview's known links between layers. The same gene in two layers, protein
# interactions (STRING ...), metabolite-enzyme links (KEGG / Recon3D) and microbe-metabolite links replicated across stool
# studies (Muller 2022, .layered.micmet; GTDB genus names and rank prefixes reduced to the genus, a metabolite by KEGG id,
# HMDB id or name); one row per pair, from the lower layer, databases joined; none within a layer. Needs the sqlite folder
# (OA_SQLITE, default /home/zgy/sqlite).
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_layered_links.R
sqlite.path <- Sys.getenv("OA_SQLITE", "/home/zgy/sqlite/"); .on.public.web <- TRUE
.oa.sqlite.file <- function(nm) file.path(sqlite.path, nm)
.oa.lib.file <- function(rel) paste0("../../data/", rel)
source("R/util_kg.R"); source("R/util_causal_discovery.R"); source("R/util_layered.R")
lay <- function(type, ids) list(type = type, features = lapply(ids, function(i) list(id = i)))
# TP53 (7157) and MDM2 (4193) interact; HK1 (3098) acts on D-glucose (C00031); Blautia (GTDB Blautia_A) and L-leucine
# (C00123), Bifidobacterium and inosine (C00294): replicated in 10 and 4 stool studies
om <- list(lay("rna_b", c("7157", "3098")), lay("prot", c("4193", "7157")), lay("met_t", c("C00031", "C00186", "C00123", "C00294")),
           lay("mic_m", c("Actinobacteriota;Actinomycetia;Bifidobacteriales;Bifidobacteriaceae;g__Bifidobacterium", "Firmicutes_A;Clostridia;Lachnospirales;Lachnospiraceae;Blautia_A")))
invisible(capture.output(L <- .layered.links(om, "hsa")))
print(L)
has <- function(la, a, lb, b) any(L$la == la & L$a == a & L$lb == lb & L$b == b)
stopifnot(all(L$la < L$lb),                                            # from the lower layer, never within one
          has(0, "7157", 1, "7157"), grepl("same ID", L$db[L$a == "7157" & L$b == "7157"]),
          has(0, "7157", 1, "4193"), grepl("STRING", L$db[L$a == "7157" & L$b == "4193"]),   # hsa_string -> STRING
          has(0, "3098", 2, "C00031"), !anyDuplicated(paste(L$la, L$a, L$lb, L$b)),
          any(L$la == 2 & L$lb == 3 & L$a == "C00123" & grepl("Blautia_A$", L$b) & L$db == "Muller 2022"),
          any(L$la == 2 & L$lb == 3 & L$a == "C00294" & grepl("Bifidobacterium$", L$b)),
          !any(L$la == 2 & L$lb == 3 & L$a == "C00031"))   # no replicated tie to glucose (AGORA linked both genera)
stopifnot(is.null(.layered.links(list(lay("rna_b", "7157"), lay("met_t", "C99999")))))   # nothing known: NULL
# every feature the layers could show (.layered.kb): their links read once, then subset; the same as asking for those shown
uni <- c(unlist(lapply(om, function(o) vapply(o$features, `[[`, "", "id"))), "1956", "2064", "C00022")   # EGFR, ERBB2, pyruvate
invisible(capture.output({ L2 <- .layered.links(om[1:2], "hsa"); U <- .layered.links(om, "hsa", uni) }))
stopifnot(identical(U, L))
QueryKnowledgeDatabases <- function(...) stop("queried again")   # another pair, the same universe: kept links only
invisible(capture.output(U2 <- .layered.links(om[1:2], "hsa", uni)))
stopifnot(identical(U2, L2)); rm(QueryKnowledgeDatabases)
# the matcher alone: a metabolite by KEGG id, HMDB id or a name (Taurocholate: a synonym), a genus by its GTDB lineage
source("R/util_factor_atlas.R")
feat <- data.frame(l = c(0, 0, 0, 1, 1, 1, 1),
                   id = c("d__Bacteria;p__Proteobacteria;g__Klebsiella", "g__Ruminococcus_D", "Bifidobacterium", "C05984", "HMDB0000036", "m_tauro", "C00031"),
                   label = c("Klebsiella", "Ruminococcus_D", "Bifidobacterium", "2-Hydroxybutyrate", "Taurocholic acid", "Taurocholate", "Glucose"),
                   stringsAsFactors = FALSE)
x <- .layered.micmet(feat, c("mic_t", "met_t"))
stopifnot(identical(sort(paste(sub(".*g__", "", x$id1), x$id2)), c("Klebsiella C05984", "Ruminococcus_D HMDB0000036", "Ruminococcus_D m_tauro")),
          is.null(.layered.micmet(feat[feat$l == 1, ], c("mic_t", "met_t"))))   # no microbes: none
cat("layered links: ok\n")
