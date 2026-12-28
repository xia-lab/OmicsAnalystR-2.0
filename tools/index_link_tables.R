# Indexes on the link tables' ID columns (ppi, tf2gene, mir2gene, omicsnet_met and the tissue and cell-type networks of
# contextNet .sqlite). Without them a known-links query
# (QueryKnowledgeDatabases: WHERE a IN (...) AND b IN (...)) scans whole tables: TCGA's 823 genes took 0.97 s on STRING and
# 0.98 s on the miRNA targets, 0.10 and 0.09 s indexed, the same rows; the knowledge map's 210 tissue and cell-type
# networks 1.42 -> 0.26 s for 100 genes (.kg.tnet). Each file is indexed on a copy that then replaces it
# by a rename, so a session reading it keeps the old file until it reconnects and none is locked out. Run once per server
# (and after a database is rebuilt); an index already there is kept:
#   Rscript tools/index_link_tables.R [sqlite folder, default /home/zgy/sqlite]
library(RSQLite)
dir <- commandArgs(TRUE)[1]; if (is.na(dir)) dir <- "/home/zgy/sqlite"
# not id2: STRING's rows are stored by id1 and SQLite, given both, picks id2 and reads scattered pages (0.55 s for those 823
# genes, 2.2 s for COVID's 5315 against 0.48 s)
cols <- c("id1", "tfid", "entrez", "mir_id", "kegg")
first <- function(con, tb) vapply(dbGetQuery(con, sprintf('PRAGMA index_list("%s")', tb))$name,   # each index's first column
                                  function(ix) dbGetQuery(con, sprintf('PRAGMA index_info("%s")', ix))$name[1], "")
for (f in c("ppi.sqlite", "tf2gene.sqlite", "mir2gene.sqlite", "omicsnet_met.sqlite", "contextNet.sqlite")) {
  p <- file.path(dir, f)
  if (!file.exists(p)) { cat(f, "not found\n"); next }
  con <- dbConnect(SQLite(), p, flags = SQLITE_RO)
  todo <- do.call(rbind, lapply(dbListTables(con), function(tb) {
    cl <- setdiff(intersect(cols, dbListFields(con, tb)), first(con, tb))
    if (length(cl)) data.frame(tb = tb, cl = cl)
  }))
  dbDisconnect(con)
  if (is.null(todo)) { cat(f, ": indexed\n", sep = ""); next }
  tmp <- paste0(p, ".indexing")
  stopifnot(file.copy(p, tmp, overwrite = TRUE, copy.mode = TRUE))
  con <- dbConnect(SQLite(), tmp)
  for (i in seq_len(nrow(todo))) dbExecute(con, sprintf('CREATE INDEX "%s_%s" ON "%s" ("%s")', todo$tb[i], todo$cl[i], todo$tb[i], todo$cl[i]))
  dbDisconnect(con)
  stopifnot(file.rename(tmp, p))
  cat(sprintf("%s: %d indexes added, %.0f MB\n", f, nrow(todo), file.size(p) / 1e6))
}
