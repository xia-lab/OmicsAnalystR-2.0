# .layered.clin and .layered.within (util_layered.R): the 3D overview's clinical metadata plane (the number columns, each
# at its correlation with the factors) and the design its observed links are within (a feature minus its projection on Q
# is its residual on the group and the individual, as lm would give; df = n - rank - 1).
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_layered_within.R
source("R/util_layered.R")
set.seed(1)
n <- 24; smp <- paste0("S", seq_len(n))
person <- rep(paste0("P", 1:8), each = 3); grp <- rep(c("A", "B"), each = 12)   # individuals nested in the groups
meta <- data.frame(Group = grp, Age = as.character(round(runif(n, 20, 70))), Sex = rep(c("M", "F"), 12),
                   Dose = rep(c("1", "2"), 12), CRP = c(NA, as.character(round(rexp(n - 1), 2))), row.names = smp, stringsAsFactors = FALSE)
scores <- matrix(rnorm(2 * n), n, 2, dimnames = list(smp, NULL))
cl <- .layered.clin(meta, scores)
ids <- vapply(cl$features, `[[`, "", "id")
stopifnot(identical(ids, c("Age", "CRP")),                         # numbers with 3+ values: not Sex, not Dose (two values)
          cl$supp, identical(cl$type, "clin"), cl$nTotal == 2,
          abs(unclass(cl$features[[1]]$loading)[1] - cor(as.numeric(meta$Age), scores[, 1])) < 1e-4,
          is.na(cl$matrix[[2]][1]), abs(mean(cl$matrix[[1]])) < 1e-3)   # z-scored, a missing value kept missing
stopifnot(is.null(.layered.clin(meta[, c("Group", "Sex")], scores)))
# columns that move together are one point: a waist that follows BMI (r > 0.8), a negated copy of BMI, and an unrelated column
bmi <- rnorm(n, 28, 4); m2 <- data.frame(BMI = bmi, Waist = bmi * 3 + rnorm(n), Neg = -bmi + rnorm(n, sd = 0.5), Age = runif(n, 20, 70), row.names = smp)
stopifnot(identical(.clin.groups(as.matrix(m2)), list(c("BMI", "Waist", "Neg"), "Age")),
          identical(.clin.groups(as.matrix(m2[1:8, ])), as.list(names(m2))))   # under 10 samples in common: not merged
cl2 <- .layered.clin(m2, scores); f1 <- cl2$features[[1]]
avg <- rowMeans(scale(cbind(m2$BMI, m2$Waist, -m2$Neg)))
stopifnot(cl2$nTotal == 2, identical(f1$id, "BMI, Waist, -Neg"), identical(as.character(f1$members), c("BMI", "Waist", "Neg")),
          is.null(cl2$features[[2]]$members), abs(unclass(f1$loading)[1] - cor(avg, scores[, 1])) < 1e-4)

ds <- list(meta.info = cbind(meta, Person = person), meta.types = c(Group = "disc", Age = "cont", Person = "disc"))
w <- .layered.within(ds, smp, c("Group", "Person"))
Q <- do.call(cbind, w$Q); x <- rnorm(n); y <- x + rnorm(n)
res <- function(v) v - Q %*% crossprod(Q, v)
stopifnot(identical(as.character(w$cols), c("Group", "Person")), length(w$idx) == n, ncol(Q) == 8, w$df == n - 8 - 1,
          max(abs(crossprod(Q) - diag(8))) < 1e-5,                     # orthonormal
          max(abs(res(x) - resid(lm(x ~ grp + person)))) < 1e-5)      # the residual lm gives
# a number column: removed linearly; a sample without it left out
ds$meta.info$Age[3] <- NA
w2 <- .layered.within(ds, smp, "Age")
stopifnot(length(w2$idx) == n - 1, !(2L %in% w2$idx), w2$df == n - 1 - 2 - 1)
# nothing that varies, or too few samples left: the intercept alone, all samples
w3 <- .layered.within(ds, smp, c("Sex2", "Missing"))
stopifnot(length(w3$Q) == 1, length(w3$cols) == 0, w3$df == n - 2)
w4 <- .layered.within(ds, smp[1:9], c("Group", "Person"))             # 9 samples, rank 3: 6 left
stopifnot(length(w4$Q) == 3)
w5 <- .layered.within(ds, smp[1:7], c("Group", "Person"))             # 7 samples, rank 3: under 5 left
stopifnot(length(w5$Q) == 1, w5$df == 7 - 2)
# a clinical or phenome layer written filled (.sheet.write): its gaps back as missing from <file>.na.qs
old <- setwd(tempdir())
X <- matrix(c(1, 2, 3, 4, 5, 6), 2, dimnames = list(c("BMI", "Waist"), c("S1", "S2", "S3")))
qs::qsave(matrix(c(FALSE, FALSE, TRUE, FALSE, FALSE, TRUE), 2, dimnames = dimnames(X)), "body.csv.na.qs")
readDataset <- function(nm) list(type = "clin2", data.proc = X); .int.data <- function(ds) ds$data.proc
v <- .layered.clin.vals("body.csv", c("S3", "S1", "S2"))
stopifnot(identical(colnames(v), c("S3", "S1", "S2")), is.na(v["Waist", "S3"]), is.na(v["BMI", "S2"]), sum(is.na(v)) == 2, v["BMI", "S1"] == 1)
stopifnot(sum(is.na(.layered.clin.vals("nomask.csv", c("S1", "S2")))) == 0)   # no mask file: as written
setwd(old)
cat("layered within: ok\n")
