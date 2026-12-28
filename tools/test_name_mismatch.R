# Upload data check: why data columns have no metadata row (.name.mismatch.hint), one case per cause.
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_name_mismatch.R
source("R/misc_utils.R"); source("R/proc_utils.R")
meta <- function(rows, cols = "Group") data.frame(matrix("a", length(rows), length(cols), dimnames = list(rows, cols)), check.names = FALSE)
s <- paste0("TCGA-A1-", 101:110)
hint <- function(smpl, m) { h <- .name.mismatch.hint(smpl, m); cat(sprintf("%-14s %s\n", deparse(substitute(m))[1], h)); h }
stopifnot(
  hint(s, meta(s)) == "",
  grepl("upper/lower case", hint(s, meta(tolower(s)))),
  grepl("separators", hint(s, meta(gsub("-", ".", s)))),
  grepl("an X before", hint(paste0("X", 101:110), meta(as.character(101:110)))),
  grepl("different lengths", hint(paste0(s, "-01A"), meta(s))),
  grepl("transposed", hint(s, meta("Group", s))),
  grepl("Add metadata rows", hint(s, meta(s[1:6]))),
  grepl("first column must hold", hint(s, meta(paste0("P", 1:10)))))
cat("ok\n")
