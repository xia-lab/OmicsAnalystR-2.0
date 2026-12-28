# The knowledge graph's builder and reader (tools/build_kg.R, R/util_kg.R) on tiny source files: an edge per source row
# in its order, the row's own label where it differs from the node's, seeds by id or by label at either end, the
# flags (STRING experimental, mir2gene's databases + complete row), a row without an id, a tissue network's links with their scores, and a
# whole source read from its eid range; the directions (sign: TF Direction, OmniPath, SIGNOR) and evidence, UniProt rows
# and drug targets on the genes' nodes (the rows' own ids still returned and searchable), the coexpression networks in
# kg_hsa_ctx.sqlite; a miRNA row without an accession on its name's accession, KEGG glycan / drug ids on their compound's
# node (only one compound). Needs no reference data.
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_kg.R
suppressMessages(library(RSQLite));
src <- tempfile("kgsrc"); dir.create(src);
w <- function(f, t, d){ con <- dbConnect(SQLite(), file.path(src, f)); dbWriteTable(con, t, d, overwrite = TRUE); dbDisconnect(con) };
w("ppi.sqlite", "hsa_string", data.frame(id1 = c("1", "1", "2", "3"), id2 = c("2", "3", "3", "4"), name1 = c("A", "A", "B", "C"),
                                         name2 = c("B", "C", "B2", "D"), row_id = 1:4, experimental = c(1, 0, 3, 0), combined_score = c(950, 990, 400, 910)));
w("mir2gene.sqlite", "hsa", data.frame(mir_acc = c("MIMAT1", "MIMAT1", "MIMAT2", NA, NA), mir_id = c("hsa-miR-1", "hsa-miR-1a", "hsa-miR-2", "hsa-miR-2", "hsa-miR-9"),
                                       entrez = c("1", "2", "3", "4", "4"), symbol = c("A", "B", "C", "D", "D"), experiment = c("Luciferase", "qPCR", NA, "x", "x"),
                                       mirtarbase = c(1, 0, 1, 1, 1), tarbase = c(0, 1, 1, 0, 0), mirecords = 0));   # rows 4, 5: no accession
w("omicsnet_met.sqlite", "hsa_kegg", data.frame(entrez = c("1", "2", "3", "1"), kegg = c("C00001", "G00001", "G00002", "D00001"), symbol = c("A", "B", "C", "A"),
                                                met = c("Water", "Glycan 1", "Glycan 2", "Water (drug)")));
writeLines(c("gl:G00001\tcpd:C00001", "gl:G00002\tcpd:C00002", "gl:G00002\tcpd:C00003", "dr:D00001\tcpd:C00001"), file.path(src, "kegg_same_as.tsv"));   # G00002: two compounds
w("tf2gene.sqlite", "hsa_collectri", data.frame(tfid = c(NA, "1"), entrez = c("2", "3"), tfname = c("AP1", "A"), symbol = c("B", "C"), mor = c(1, -1)));   # AP1: no TF id
w("tf2gene.sqlite", "hsa_trrust", data.frame(tfid = "1", entrez = c("2", "3", "4", "2"), tfname = "A", symbol = c("B", "C", "D", "B"), Direction = c("Activation", "Repression", "Unknown", NA)));
w("omnipath_tf2gene.sqlite", "hsa", data.frame(tfid = "1", entrez = c("2", "3", "4", "2"), tfname = "A", symbol = c("B", "C", "D", "B"),
                                                consensus_stimulation = c(1, 0, 1, 0), consensus_inhibition = c(0, 1, 1, 0), sources = c("CollecTRI;x", "y", "z", "w")));
w("signor.sqlite", "hsa", data.frame(TYPEA = "protein", TYPEB = "protein", id1 = "1", id2 = c("2", "3", "4"), name1 = "A", name2 = c("B", "C", "D"),
                                     EFFECT = c("up-regulates activity", "down-regulates", "form complex"), MECHANISM = c("phosphorylation", NA, "binding")));
w("ppi.sqlite", "hsa_rolland", data.frame(id1 = c("P1", "P1"), id2 = c("P2", "P9"), name1 = "A", name2 = c("B", "X")));   # P9: no gene
w("drug.sqlite", "human", data.frame(dbid = "DB1", dbname = "Drug1", symbol = c("A", "ZZZ"), upid = c("P1", "P8")));
w("hsa_genes.sqlite", "entrez", data.frame(gene_id = c("1", "2"), symbol = c("A", "B"), name = ""));
w("hsa_genes.sqlite", "entrez_uniprot", data.frame(gene_id = c("1", "2", "3"), accession = c("P1", "P2", "P2")));   # P2: the first match, 2
w("tissueCoex.sqlite", "hsa_1", data.frame(id1 = c("1", "2"), id2 = c("2", "3"), name1 = c("A", "B"), name2 = c("B", "C"), correlation = c(0.9, 0.8)));
con <- dbConnect(SQLite(), file.path(src, "contextNet.sqlite"));
dbWriteTable(con, "contexts", data.frame(source = "tissuenet", tbl = c("t_1", "t_2"), label = c("Liver", "Lung"), edges = c(2, 1)));
dbWriteTable(con, "sources", data.frame(source = "tissuenet", edges = 2));
dbWriteTable(con, "t_1", data.frame(id1 = c("1", "2"), id2 = c("2", "3"), name1 = c("A", "B"), name2 = c("B", "C")));
dbWriteTable(con, "t_2", data.frame(id1 = "1", id2 = "2", name1 = "A", name2 = "B")); dbDisconnect(con);
stopifnot(system2("Rscript", c("tools/build_kg.R", src, "hsa"), stdout = FALSE) == 0, file.exists(file.path(src, "kg_hsa.sqlite")));

source("R/util_kg.R"); .oa.sqlite.file <- function(nm) file.path(src, nm);
e <- .kgdb.edges("hsa", "string");
stopifnot(identical(e$sid, c("1", "1", "2", "3")), identical(e$dname, c("B", "C", "B2", "D")),   # B2: that row's own label for gene 2
          identical(e$flag, c(1L, 0L, 1L, 0L)), identical(e$score, c(950, 990, 400, 910)));
stopifnot(nrow(.kgdb.edges("hsa", "string", where = "e.score >= 900 AND e.flag = 1")) == 1,
          identical(.kgdb.edges("hsa", "string", "3", "either")$sid, c("1", "2", "3")),
          identical(.kgdb.edges("hsa", "string", c("1", "2"), "both")$did, "2"),
          identical(.kgdb.edges("hsa", "string", "B2", "dst", "name")$sid, "2"));   # by the row's label, not the node's
m <- .kgdb.edges("hsa", "mir2gene", "hsa-miR-1a", "src", "name");
stopifnot(identical(m$sid, "MIMAT1"), identical(m$did, "2"),
          identical(.kgdb.edges("hsa", "mir2gene", where = "(e.flag & 2) > 0")$did, c("2", "3")),   # TarBase
          identical(.kgdb.edges("hsa", "mir2gene", where = "(e.flag & 8) > 0")$did, c("1", "2")),   # the row without an experiment is incomplete
          identical(.kgdb.edges("hsa", "mir2gene", "MIMAT2", "src")$did, c("3", "4")),   # hsa-miR-2's row without an accession on MIMAT2
          identical(.kgdb.edges("hsa", "mir2gene")$sid, c("MIMAT1", "MIMAT1", "MIMAT2", "MIMAT2", NA)));   # hsa-miR-9: none known
kg <- .kgdb.edges("hsa", "kegg");
stopifnot(identical(kg$did, c("C00001", "C00001", "G00002", "C00001")), identical(kg$dname, c("Water", "Glycan 1", "Glycan 2", "Water (drug)")),   # the rows' own names
          identical(.kgdb.edges("hsa", "kegg", "C00001", "dst")$sid, c("1", "2", "1")));
s <- .kgdb.sources("hsa");
stopifnot(s$n_edges[s$source == "string"] == 4, s$n_edges[s$source == "tarbase"] == 2, s$hi[s$source == "string"] - s$lo[s$source == "string"] == 3);
cx <- .kgdb.ctx("hsa", "tissuenet"); L <- .kgdb.ctx.links("hsa", c("1", "2", "3"), "tissuenet");
stopifnot(identical(cx$label, c("Liver", "Lung")), .kgdb.ctx.sources("hsa")$edges == 2,
          identical(L$cid, c(cx$cid[1], cx$cid[1], cx$cid[2])), identical(paste(L$sid, L$did), c("1 2", "2 3", "1 2")),   # one edge, in both networks
          nrow(.kgdb.edges("hsa", "tissuenet", "3", ctx = cx$cid[2])) == 0);
tf <- .kgdb.edges("hsa", "collectri");
stopifnot(identical(tf$sid, c(NA, "1")), identical(tf$sname, c("AP1", "A")), identical(tf$sign, c(1L, -1L)));   # a row without an id kept, its id NA
stopifnot(identical(.kgdb.edges("hsa", "trrust")$sign, c(1L, -1L, 0L, NA)),   # Activation, Repression, Unknown, none
          identical(.kgdb.edges("hsa", "omnipath")$sign, c(1L, -1L, 0L, 0L)), identical(.kgdb.edges("hsa", "omnipath", where = "e.evidence LIKE '%CollecTRI%'")$did, "2"),
          identical(.kgdb.edges("hsa", "signor")$sign, c(1L, -1L, 0L)), identical(.kgdb.edges("hsa", "signor")$evidence, c("phosphorylation", NA, "binding")),
          identical(m$evidence, "qPCR"));
ro <- .kgdb.edges("hsa", "rolland");
stopifnot(identical(ro$sid, c("P1", "P1")), identical(ro$did, c("P2", "P9")), identical(ro$dtype, c("gene", "protein")),   # the rows' own ids
          identical(.kgdb.edges("hsa", "rolland", key = "node")$did, c("2", "P9")),   # P2's gene: its first match
          nrow(.kgdb.edges("hsa", "rolland", "P2", "dst")) == 1, nrow(.kgdb.edges("hsa", "rolland", "2", "dst")) == 0,   # sought by the row's id, as before
          identical(.kgdb.edges("hsa", "string", "1", "src")$did, c("2", "3")));   # gene 1's other rows unchanged
dr <- .kgdb.edges("hsa", "drug");
stopifnot(identical(dr$did, c("A", "ZZZ")), identical(dr$dtype, c("gene", "symbol")), identical(dr$info, c("P1", "P8")), identical(.kgdb.edges("hsa", "drug", key = "node")$did, c("1", "ZZZ")));
cx <- .kgdb.ctx("hsa", "tcoex");
stopifnot(file.exists(file.path(src, "kg_hsa_ctx.sqlite")), nrow(cx) == 1, "tcoex" %in% .kgdb.sources("hsa")$source,
          identical(.kgdb.edges("hsa", "tcoex", "2", ctx = cx$cid)$cscore, c(0.9, 0.8)),
          .kgdb.query("hsa", "SELECT count(*) n FROM edge WHERE source = 'tcoex'")$n == 0);   # not in the main file
cat("ok\n");
