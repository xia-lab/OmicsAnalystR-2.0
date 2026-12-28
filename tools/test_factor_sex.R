# .fa.by.sex (util_factor_atlas.R): a factor x metadata link at FDR < 0.05 is also measured in each sex (R2 per sex, the
# column x sex interaction p); a link only in one sex shows a small interaction p, one in both does not.
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_factor_sex.R
source("R/util_factor_atlas.R")
set.seed(3)
n <- 80; sex <- rep(c("F", "M"), each = 40); grp <- rep(rep(c("A", "B"), each = 20), 2); age <- runif(n, 20, 70)
s1 <- ifelse(sex == "F", (grp == "B") * 2, 0) + rnorm(n)          # group B high in women only
s2 <- (grp == "B") * 2 + rnorm(n)                                    # in both
s3 <- scale(age)[, 1] * (sex == "F") + rnorm(n, sd = 0.5)            # age, women only
scores <- cbind(s1, s2, s3)
meta <- data.frame(Group = factor(grp), Sex = factor(sex), Age = factor(round(age, 1)))
types <- c(Group = "disc", Sex = "disc", Age = "cont")
a <- .fa.by.sex(.fa.meta.assoc(scores, meta, types), scores, meta, types)
g1 <- a[a$meta == "Group" & a$factor == 1, ]; g2 <- a[a$meta == "Group" & a$factor == 2, ]; a3 <- a[a$meta == "Age" & a$factor == 3, ]
stopifnot(identical(attr(a, "sex")$lv, c("F", "M")), g1$sexP < 0.001, g1$sexR2a > 0.4, g1$sexR2b < 0.1,
          g2$sexP > 0.05, g2$sexR2a > 0.3, g2$sexR2b > 0.3, a3$sexP < 0.001,
          all(is.na(a$sexP[a$meta == "Sex"])), all(is.na(a$sexP[a$fdr >= 0.05])))
cell <- .fa.sex.cell(g1, 1, attr(a, "sex")); stopifnot(identical(cell$name, "Sex"), length(cell$r2) == 2, is.null(.fa.sex.cell(g1, 1, NULL)))
# repeated samples: the individual as random intercept
pid <- rep(paste0("P", 1:40), 2); a2 <- .fa.by.sex(.fa.meta.assoc(scores, meta, types, person = pid), scores, meta, types, pid)
stopifnot(a2$sexP[a2$meta == "Group" & a2$factor == 1] < 0.01)
# no Sex column, or a level under 10 samples: nothing checked
stopifnot(all(is.na(.fa.by.sex(a[, 1:9], scores, meta[, c("Group", "Age")], types)$sexP)))
m4 <- meta; m4$Sex <- factor(c(rep("F", 75), rep("M", 5))); stopifnot(all(is.na(.fa.by.sex(a[, 1:9], scores, m4, types)$sexP)))
cat("factor by sex: ok\n")
