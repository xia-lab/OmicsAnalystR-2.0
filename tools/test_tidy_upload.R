# TidyUploadFile (proc_utils.R): files as people save them are read as one table, and files with nothing to repair are not
# touched. Run from this folder: Rscript test_tidy_upload.R
src <- function(f, names) { e <- parse(file.path("../R", f)); for (x in e) if (is.call(x) && as.character(x[[1]]) == "<-" && as.character(x[[2]])[1] %in% names) eval(x, globalenv()) }
src("proc_utils.R", c(".tidy.notes", ".tidy.note", ".tidy.add", ".some", "TidyUploadFile", ".annot.re", ".annot.cols", ".dup.samples", ".uniprot.re"))
src("metadata_utils.R", c(".grp.names", ".clean.smpl.nms"))
ok <- function(what, cond) { cat(if (isTRUE(cond)) "ok   " else "FAIL ", what, "\n"); if (!isTRUE(cond)) assign("bad", TRUE, globalenv()) }
bad <- FALSE; dir <- tempfile(); dir.create(dir)
put <- function(x, name = "t.csv") { f <- file.path(dir, name); if (is.raw(x)) writeBin(x, f) else writeBin(charToRaw(enc2utf8(x)), f); .tidy.notes <<- list(); f }
rd <- function(f) data.table::fread(f, header = TRUE, data.table = FALSE, check.names = FALSE)
try1 <- function(x, name = "t.csv") { f <- put(x, name); w <- TidyUploadFile(f); list(why = w, d = if (!nzchar(w)) rd(f), note = paste(.tidy.note(f), collapse = "; "), same = identical(readBin(f, "raw", 1e6), if (is.raw(x)) x else charToRaw(enc2utf8(x)))) }
base <- "ID,S1,S2,S3,S4\nTP53,8.1,9.2,7.3,6.4\nEGFR,5.1,6.2,7.3,8.4\nMYC,1.5,2.5,3.5,4.5\n"
want <- { f <- put(base); rd(f) }

r <- try1(base); ok("a clean file is not touched", r$same && !nzchar(r$note))
r <- try1(gsub("\n", "\r\n", base)); ok("Windows line ends: not touched", r$same)
r <- try1(gsub(",", ";", base)); ok("semicolons", identical(r$d, want))
r <- try1(gsub(",", ";", gsub(".", "@", base, fixed = TRUE))|>gsub(pattern = "@", replacement = ",")); ok("semicolons and decimal commas", identical(r$d, want) && grepl("decimal points", r$note))
r <- try1(gsub("@", ",", gsub(",", "\t", gsub(".", "@", base, fixed = TRUE)))); ok("tabs and decimal commas", identical(r$d, want))
r <- try1("ID;S1;S2\nA;1.234,5;12\nB;999,1;3.456,7\n"); ok("1.234,5", identical(r$d$S1, c(1234.5, 999.1)) && r$d$S2[2] == 3456.7)
r <- try1("ID,S1,S2,S3\nA,\"1,234\",\"12,345\",15\nB,\"1,234,567\",900,\"2,000\"\n"); ok("thousands separators", identical(r$d$S1, c(1234L, 1234567L)) && r$d$S2[1] == 12345 && grepl("thousands", r$note))
r <- try1(iconv(paste0("\ufeff", gsub(",", "\t", base)), "UTF-8", "UTF-16LE", toRaw = TRUE)[[1]]); ok("UTF-16", identical(r$d, want))
r <- try1(iconv("ID,S1,S2\nα,1,2\n" |> sub(pattern = "α", replacement = "caféine"), "UTF-8", "CP1252", toRaw = TRUE)[[1]]); ok("Windows accents", r$d$ID == "caféine")
r <- try1("ID,S1,S2,S3,S4\nTP53,8.1,9.2,7.3,6.4\nEGFR,5.1\nMYC,1.5,2.5,3.5,4.5\nJUN,1,2,3,4\n"); ok("a short row: every row kept", nrow(r$d) == 4 && is.na(r$d$S4[2]) && grepl("1 row shorter", r$note))
r <- try1("ID,S1,S2,S3\nTP53,8.1,9.2,7.3\n2,3-butanediol,5.1,6.2,7.3\nMYC,1.5,2.5,3.5\n"); ok("an unquoted comma in a name: refused", grepl("^1 row has more cells", r$why))
r <- try1("ID,S1,S2,S3,,\nTP53,8.1,9.2,7.3,,\nMYC,1.5,2.5,3.5,,\n,,,,,\n"); ok("empty columns and rows at the end", identical(names(r$d), c("ID", "S1", "S2", "S3")) && nrow(r$d) == 2 && !nzchar(r$note))
r <- try1("ID,S1,S2,S3,S4\nTP53,8.1,,7.3,6.4\nMYC,1.5,,3.5,4.5\n"); ok("a sample without values: left out and said", !"S2" %in% names(r$d) && grepl("S2: no values", r$note))
r <- try1("#NAME,S1,S2,S3,S4\n#CLASS,A,B,A,B\nTP53,8.1,,7.3,6.4\nMYC,1.5,,3.5,4.5\n"); ok("a study's sample without values", !"S2" %in% names(r$d) && r$d[1, 2] == "A" && grepl("S2", r$note))
r <- try1("Exported from LabX\nProject: a, b\n\nID,S1,S2,S3\nTP53,8.1,9.2,7.3\nMYC,1.5,2.5,3.5\n"); ok("note lines above the header", identical(names(r$d), c("ID", "S1", "S2", "S3")) && nrow(r$d) == 2)
r <- try1("S1,S2,S3\nTP53,8.1,9.2,7.3\nMYC,1.5,2.5,3.5\n"); ok("R's row names: samples not moved", all(r$d[1, -1] == c(8.1, 9.2, 7.3)) && identical(names(r$d)[-1], c("S1", "S2", "S3")))
r <- try1("ID,\"S\n1\",S2,S3\nTP53,8.1,9.2,7.3\nMYC,1.5,2.5,3.5\n"); ok("a line break inside a cell", names(r$d)[2] == "S 1" && nrow(r$d) == 2)
r <- try1(as.raw(c(0x50, 0x4b, 3, 4, rep(0, 50)))); ok("a workbook: refused, with what to do", grepl("Excel workbook", r$why))
r <- try1("TP53\nEGFR\nMYC\n"); ok("a list: not touched", r$same)
r <- try1("P12345;Q67890\nP04637\nP00533;P04626\nP01106\n"); ok("a list of protein groups: not a table", r$same)
r <- try1("ID,S1,S2,S3\nk__Bacteria;p__Firmicutes;c__Bacilli,1,2,3\nk__Bacteria;p__Bacteroidota;c__Bacteroidia,4,5,6\n"); ok("taxonomy names keep their semicolons", r$same)
r <- try1("ID,S1,S2,S3\n\"1,3-dimethylurate\",1,2,3\n\"2,3-butanediol\",4,5,6\n"); ok("compound names keep their commas", r$same)
r <- try1("Sample;Condition;Age\nS1;A;31,5\nS2;B;40\n"); ok("metadata with semicolons", identical(r$d$Age, c(31.5, 40)))

d <- data.frame(ID = LETTERS[1:4], Description = c("a b", "c", "d", "e"), Chromosome = c("chr1", "chr2", "chrX", "chr4"), S1 = 1:4, S2 = 2:5, S3 = 3:6)
ok("description columns are found", identical(.annot.cols(d), 2:3)); names(d)[2:3] <- c("Condition", "Sex"); d$ID <- paste0("P", 1:4)
ok("groups are not taken for descriptions", !length(.annot.cols(d))); ok("nor with the metadata read", identical(.annot.cols(d, c("S1", "S2", "S3")), 2:3))
g <- .grp.names(c("CD4+", "CD4-", "<5", ">5", "Drug (10 \u00b5M) + IL-6", "Wild-type", "Control", "0", "Wild-type"))
cat("     ", g, "\n"); ok("group names stay different and readable", length(unique(g)) == 8 && all(g == make.names(g)) && g[1] == "CD4.pos" && g[2] == "CD4.neg" && g[6] == "Wild.type" && g[7] == "Control")

# the example files: same table before and after
ex <- list.files("../../../data/test", "\\.(csv|txt)$", recursive = TRUE, full.names = TRUE); ex <- ex[!grepl("SOURCE|README", ex)]; n <- 0; changed <- character(0)
for (f in ex) { t <- file.path(dir, basename(f)); file.copy(f, t, overwrite = TRUE); .tidy.notes <- list(); before <- tryCatch(rd(t), error = function(e) NULL, warning = function(w) NULL); why <- TidyUploadFile(t); after <- tryCatch(rd(t), error = function(e) NULL, warning = function(w) NULL); n <- n + 1
  if (nzchar(why) || length(.tidy.note(t)) || !isTRUE(all.equal(before, after))) changed <- c(changed, paste(f, why, paste(.tidy.note(t), collapse = ";"))) }
cat("     ", n, "example files\n"); if (length(changed)) print(changed); ok("the example files read as before", !length(changed))
big <- file.path(dir, "big.csv"); set.seed(1); m <- matrix(round(rnorm(20000 * 150, 8), 3), 20000); data.table::fwrite(data.frame(ID = paste0("g", 1:20000), m), big)
cat("     20,000 x 150, nothing to repair:", round(system.time(TidyUploadFile(big))[3], 2), "s\n"); x <- readLines(big); writeLines(gsub(",", ";", x), big); cat("     with semicolons:", round(system.time(TidyUploadFile(big))[3], 2), "s\n")
if (bad) quit(status = 1)
