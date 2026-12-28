## Self-check of the regulators' competitive p (.reg.null.p, util_regulators.R): when a broad group effect moves many gene
## programs, the plain test calls most target sets, the p against random sets does not; a regulator whose targets move
## more than random sets reaches a p below 1/(R + 1), which counting random sets could not, and is called.
## Rscript tools/test_reg_null.R (from OmicsAnalystR/)
suppressMessages({ library(Matrix); library(limma) })
source("R/util_kg.R"); source("R/util_regulators.R")
set.seed(1); n <- 40; g <- 3000; grp <- rep(c("A", "B"), each = n / 2)
z <- matrix(rnorm(g * n), g, dimnames = list(paste0("g", 1:g), paste0("s", 1:n)))
prog <- split(sample(g), rep(1:30, length.out = g))                   # 30 programs of co-moving genes
for (pr in prog) z[pr, grp == "B"] <- z[pr, grp == "B"] + rnorm(1, 0, 0.6) + matrix(rnorm(length(pr) * n / 2, 0, 0.2), length(pr))
z[1:30, grp == "B"] <- z[1:30, grp == "B"] + 1.2                      # regulator 1's targets move more than any program
sets <- c(list(1:30), lapply(1:199, function(i) sample(g, 30)))        # regulator 1 and 199 with random targets
W <- sparseMatrix(i = unlist(sets), j = rep(seq_along(sets), lengths(sets)), x = 1, dims = c(g, length(sets)),
                  dimnames = list(rownames(z), paste0("r", seq_along(sets))))
A <- t(as.matrix(.reg.ulm.fast(z, W)))   # regulators x samples
if (nrow(A) != length(sets)) A <- t(A)
fit <- .reg.fit(A, data.frame(G = grp, row.names = colnames(z)), "G", character(0), "NA")
p <- .reg.null.p(z, fit, lengths(sets), 10, R = 500)
plain <- mean(fit$p[-1] < 0.05); comp <- mean(p[-1] < 0.05)
stopifnot(plain > 0.3, comp < 0.1,                                    # the broad effect fools the plain test only
          p[1] < 1 / 501, p.adjust(fit$p, "BH")[1] < 0.05)          # below the counting floor, and called
cat(sprintf("OK: random-target regulators called by the plain test %.0f%%, against random sets %.0f%%; planted p %.1e (counting floor %.1e)\n",
            100 * plain, 100 * comp, p[1], 1 / 501))
