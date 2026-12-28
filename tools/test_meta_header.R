# Every example metadata file through ReadMetaDataFile (the reader of the upload page and Multi-platform fusion):
# as shipped (#NAME), and as users save them: another first header, an empty one (R write.csv), tab-delimited with a
# BOM (Excel), quoted. Each variant must give the same metadata table, column types and return value as the original.
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_meta_header.R
R <- normalizePath("R"); D <- paste0(normalizePath("../../data/test"), "/")
setwd(tempdir())
.on.public.web <- FALSE
suppressMessages(suppressWarnings(for (f in list.files(R, "[.]R$", full.names = TRUE)) try(source(f), silent = TRUE)))
invisible(capture.output(suppressMessages(Init.Data())))
files <- c("tcga_metafile.csv", "covid_metadata.csv", "brca_metadata.csv", "hi1st_meta.csv", "ik_metadata.csv", "ipop_meta.csv",
           "mfgm_meta.csv", "preg_meta.csv", "t2d_metadata.csv", "wl_meta.csv", "platforms/metadata_IBD.csv")
read1 <- function(path) {
  msg.vec <<- NULL
  r <- ReadMetaDataFile(path); ds <- .get.rdt.set()$dataSet
  list(ret = r, meta = ds$meta.info, disc = ds$disc.inx, cont = ds$cont.inx, msg = paste(msg.vec, collapse = " "))
}
variants <- list(
  "Sample header"     = function(l) { l[1] <- sub("^\"?#NAME\"?", "Sample", l[1]); l },
  "empty header"      = function(l) { l[1] <- sub("^\"?#NAME\"?", "", l[1]); l },
  "tab + BOM, SampleID" = function(l) { l <- gsub(",", "\t", l); l[1] <- paste0("﻿", sub("^\"?#NAME\"?", "SampleID", l[1])); l },
  "quoted \"id\""     = function(l) { l[1] <- sub("^\"?#NAME\"?", "\"id\"", l[1]); l })
bad <- 0
for (f in files) {
  lines <- readChar(paste0(D, f), file.size(paste0(D, f)), useBytes = TRUE)   # whole text: keeps its line endings
  ref <- read1(paste0(D, f))
  out <- sprintf("%-34s #NAME: ret %d, %d x %d", f, ref$ret, nrow(ref$meta), ncol(ref$meta))
  for (v in names(variants)) {
    p <- file.path(getwd(), paste0("v_", basename(f), if (grepl("tab", v)) ".txt" else ""))
    writeChar(enc2utf8(variants[[v]](lines)), p, eos = NULL, useBytes = TRUE)
    got <- read1(p)
    ok <- identical(got[c("ret", "meta", "disc", "cont")], ref[c("ret", "meta", "disc", "cont")])
    if (!ok) { bad <- bad + 1; out <- paste0(out, sprintf("\n   DIFF %s: ret %s %s", v, got$ret, got$msg)) }
  }
  cat(out, if (!grepl("DIFF", out)) " | 4 variants identical", "\n")
}
# what a wrong file now says
writeLines(c("Condition,#NAME", paste0(c("A", "A", "B"), ",s", 1:3)), "swapped.csv")
writeLines(c("#NAME,s1,s2,s3", "Condition,A,A,B"), "transposed.csv")
for (p in c("swapped.csv", "transposed.csv")) cat(sprintf("%-15s ret %d: %s\n", p, (g <- read1(p))$ret, g$msg))
# an ID column (different text for every sample) right after the names: left out, so Condition stays the primary factor
tc <- data.table::fread(paste0(D, "tcga_metafile.csv"), data.table = FALSE)
data.table::fwrite(data.frame(Sample = tc[[1]], Barcode = paste0("BC-", seq_len(nrow(tc))), Condition = tc[[2]]), "with_id.csv")
data.table::fwrite(data.frame(Sample = tc[[1]], Barcode = paste0("BC-", seq_len(nrow(tc)))), "only_id.csv")
# a numeric patient number (left out), a lab value below a detection limit (half of it, the note escaped), a group seen once
# next to a numeric column (kept as a factor: it used to be dropped)
n <- nrow(tc); age <- round(seq(20, 80, length.out = n), 2)
data.table::fwrite(data.frame(Sample = tc[[1]], PatientID = 1000 + seq_len(n), Condition = c(tc[[2]][-n], "Rare"),
                              CRP = c("<0.1", seq_len(n - 1) / 10), Age = age), "mixed.csv")
mx <- read1("mixed.csv")
cat(sprintf("%-15s ret %d, columns %s (cont: %s): %s\n", "mixed.csv", mx$ret, paste(colnames(mx$meta), collapse = ","),
            paste(names(which(mx$cont)), collapse = ","), mx$msg))
stopifnot(identical(colnames(mx$meta), c("Condition", "CRP", "Age")), mx$disc[["Condition"]], mx$cont[["CRP"]],
          sum(mx$meta$Condition == "Rare") == 1, as.character(mx$meta$CRP[1]) == "0.05", grepl("&lt;0.1", mx$msg))
# one factor column whose values change under make.names: they used to become NA and the read crashed
writeLines(c("#NAME,Group", paste0("s", 1:12, ",", rep(c("Wild-type", "KO"), 6))), "onefac.csv")
stopifnot(identical(as.character(read1("onefac.csv")$meta$Group), rep(c("Wild.type", "KO"), 6)))
id <- read1("with_id.csv"); only <- read1("only_id.csv"); ref <- read1(paste0(D, "tcga_metafile.csv"))
cat(sprintf("%-15s ret %d, columns %s: %s\n", "with_id.csv", id$ret, paste(colnames(id$meta), collapse = ","), id$msg))
stopifnot(bad == 0, read1("swapped.csv")$ret == 0, read1("transposed.csv")$ret == 0,
          identical(id$meta, ref$meta), id$ret == 2, grepl("Barcode</b> has a different value for every sample", id$msg),
          colnames(only$meta) == "Barcode")   # nothing else to keep: as before
cat("ok\n")
