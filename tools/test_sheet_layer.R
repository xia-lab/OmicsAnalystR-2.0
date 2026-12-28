# WriteSheetLayer (util_sheet_layer.R): the clinical/phenotype layer leaves out a column missing in more than half the
# samples (sheet.dropped) and fills the other gaps from similar samples (kNN), not the median.
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_sheet_layer.R
source("R/util_sheet_layer.R")
set.seed(2)
n <- 40; a <- rnorm(n)
meta <- data.frame(A = a, B = a + rnorm(n, sd = 0.1), C = rnorm(n), Sparse = c(rnorm(15), rep(NA, 25)), Flat = rep(1:2, n / 2) * 0 + 5,
                   row.names = paste0("S", 1:n))
meta$B[1:5] <- NA                                   # B follows A: its gaps should come back near A, not at B's median
.get.rdt.set <- function() list(dataSet = list(meta.info = meta)); msg.vec <- character(0); AddErrMsg <- function(m) msg.vec <<- c(msg.vec, m)
f <- tempfile(fileext = ".csv")
stopifnot(WriteSheetLayer(c("A", "B", "C", "Sparse", "Flat"), f) == 3, identical(sheet.dropped, "Sparse"))
x <- read.csv(f, check.names = FALSE, row.names = 1)
stopifnot(identical(rownames(x), c("A", "B", "C")), !anyNA(x),
          cor(unlist(x["A", 1:5]), unlist(x["B", 1:5])) > 0.9,   # filled from the samples alike on A and C
          max(abs(rowMeans(x[, 6:n]))) < 0.5)
stopifnot(WriteSheetLayer(c("A", "Sparse"), f) == 0, length(msg.vec) == 1)   # one usable column left
cat("sheet layer: ok\n")
