# The metadata reader's numbers (metadata_utils.R): entries as people type them (.meta.num.parse), group codes vs
# measurements (.meta.codes), skewed values to log2 (.meta.skewed) and the column list's rebuild (.meta.set.col).
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_meta_columns.R
source("R/metadata_utils.R"); source("R/misc_utils.R")
p <- .meta.num.parse(c("<0.5", "1.2", "NA", "3", ">100", "7"), "CRP")
stopifnot(identical(p$x, c("0.25", "1.2", "NA", "3", "100", "7")), grepl("1 below a detection limit \\(such as <0.5\\)", p$note), grepl("1 above one", p$note))
p <- .meta.num.parse(c("12 mg/L", "3.5 mg/L", "0.8mg/L", "NA"), "CRP")
stopifnot(identical(p$x, c("12", "3.5", "0.8", "NA")), grepl("unit mg/L removed", p$note))
stopifnot(identical(.meta.num.parse(c("1,5", "2,25", "10"), "Glucose")$x, c("1.5", "2.25", "10")),
          identical(.meta.num.parse(c("1,250", "12,000", "980"), "Platelets")$x, c("1250", "12000", "980")))
stopifnot(is.null(.meta.num.parse(c("1.2", "3", "4"), "A")),               # already numbers
          is.null(.meta.num.parse(c("12 mg/L", "3 g/L", "1 mg/L"), "A")),  # two units
          is.null(.meta.num.parse(c("Control", "COVID", "COVID"), "A")),
          is.null(.meta.num.parse(c("2020-01-05", "2020-02-01"), "A")),
          is.null(.meta.num.parse(c("0 weeks", "12 weeks", "0 weeks", "12 weeks"), "Visit")))   # group codes stay as written
# codes vs measurements
stopifnot(.meta.codes(c("1", "2", "1", "2"), "Sex"), .meta.codes(c(0, 3, 12, 0, 3, 12), "Timepoint"),
          !.meta.codes(c(28.2, 28.2, 31.5, 31.5), "BMI"),                                   # decimals: a measurement
          !.meta.codes(rep(20:40, each = 3), "Age"), .meta.codes(rep(1:30, each = 3), "SubjectID"))   # many values: by name
stopifnot(.meta.skewed(c(rep(1, 20), 50)), !.meta.skewed(c(rep(1, 20), 50) - 5), !.meta.skewed(rnorm(30, 10)), !.meta.skewed(c(1, 100)))
# a column rebuilt from its entries as read: log2 and back, groups and back
raw <- data.frame(Group = c("A", "A", "B", "B"), CRP = c("1", "2", "NA", "64"), row.names = paste0("S", 1:4))
ds <- list(meta.info = data.frame(Group = factor(raw$Group), CRP = factor(raw$CRP), row.names = rownames(raw)), meta.raw = raw,
           meta.types = c(Group = "disc", CRP = "cont"), cont.inx = c(Group = FALSE, CRP = TRUE), disc.inx = c(Group = TRUE, CRP = FALSE), meta.log = character(0))
d2 <- .meta.set.col(ds, "CRP", "cont", TRUE)
stopifnot(identical(colnames(d2$meta.info), c("Group", "CRP_log2")), identical(as.character(d2$meta.info$CRP_log2), c("0", "1", "NA", "6")),
          identical(names(d2$meta.types), c("Group", "CRP_log2")), d2$meta.log == "CRP")
d3 <- .meta.set.col(d2, "CRP_log2", "cont", FALSE)
stopifnot(identical(colnames(d3$meta.info), c("Group", "CRP")), identical(as.character(d3$meta.info$CRP), c("1", "2", "NA", "64")), length(d3$meta.log) == 0)
d4 <- .meta.set.col(ds, "Group", "cont", FALSE); stopifnot(is.character(d4))         # letters are no numbers
d5 <- .meta.set.col(ds, "CRP", "disc"); stopifnot(is.character(d5))                   # every value different: no groups
sh <- .meta.sheet(d2); stopifnot(sh[[2]]$log, sh[[2]]$orig == "CRP", sh[[2]]$missing == 1, sh[[2]]$canLog, !sh[[1]]$canNum)
cat("meta columns: ok\n")
