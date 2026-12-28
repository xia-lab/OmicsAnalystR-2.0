# Harmonization's metadata table: each column's closely related columns (GetMetaColumnSheet related: |adjusted association|
# of at least 0.7, strongest first, by the column's shown name; ID columns left out)
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_meta_related.R
source("R/metadata_utils.R"); source("R/util_sheet_layer.R"); source("R/multi_omics.R")   # .meta.all
set.seed(3); n <- 40; bmi <- rnorm(n, 27, 4)
raw <- data.frame(Group = rep(c("ctrl", "case"), 20), BMI = bmi, Waist = bmi * 3 + rnorm(n), Weight = bmi * 2.5 + rnorm(n, sd = 3),
                  Age = rnorm(n, 50, 9), Subject = sprintf("P%02d", 1:n), row.names = sprintf("S%02d", 1:n))
info <- raw; info$Waist_log2 <- log2(info$Waist); info$Waist <- NULL; info <- info[, c("Group", "BMI", "Waist_log2", "Weight", "Age", "Subject")]
ds <- list(meta.info = info, meta.raw = raw, meta.types = c("disc", "cont", "cont", "cont", "cont", "disc"), meta.log = "Waist", id.cols = "Subject")
.get.rdt.set <- function() list(dataSet = ds)
rows <- jsonlite::fromJSON(GetMetaColumnSheet(), simplifyVector = FALSE)
rel <- setNames(lapply(rows, function(r) vapply(r$related, function(x) x$name, "")), vapply(rows, function(r) r$name, ""))
print(rel)
stopifnot(identical(rel$BMI[1:2], c("Waist", "Weight")) || identical(rel$BMI[1:2], c("Weight", "Waist")),   # by the shown name, not Waist_log2
          "BMI" %in% rel$Waist_log2, length(rel$Age) == 0, length(rel$Group) == 0, length(rel$Subject) == 0,   # the ID column: none
          !any(vapply(rel, function(x) "Subject" %in% x, TRUE)),
          all(vapply(rows, function(r) { v <- abs(vapply(r$related, function(x) x$r, 0)); all(v >= 0.7) && !is.unsorted(rev(v)) }, TRUE)))
cat("test_meta_related: ok\n")
