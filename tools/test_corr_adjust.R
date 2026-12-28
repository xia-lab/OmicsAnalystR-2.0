# Correlation network, "Remove effects of" (.cor.residualize + .r.to.p in correlation_utils.R): two features that differ
# between groups but are unrelated within them correlate strongly unless the group is removed; with several samples per
# individual and no coupling, removing the individual and time point must give p < 0.05 in about 5% of runs; a coupling
# within individuals must still be found.
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_corr_adjust.R
src <- readLines("R/correlation_utils.R")
for (fn in c(".cor.residualize", ".r.to.p")) {   # just the two helpers (the file needs the app to source)
  i <- grep(paste0("^\\", fn, " <- function"), src); j <- i + which(src[(i + 1):length(src)] == "}")[1]
  eval(parse(text = src[i:j]), envir = globalenv())
}
set.seed(1)
sim <- function(n.id = 60, per = 3, couple = 0){
  id <- rep(sprintf("P%02d", seq_len(n.id)), each = per); tp <- rep(paste0("T", seq_len(per)), n.id)
  grp <- rep(sample(rep(c("A", "B"), length.out = n.id)), each = per); smp <- paste0(id, "_", tp)
  k <- match(id, unique(id)); shift <- 2 * (grp == "B")
  w <- rnorm(length(id), sd = 0.6)                                   # the genus's within-individual variation
  g <- rnorm(n.id)[k] + shift + w                                    # genus: own individual level + diet shift
  m <- rnorm(n.id)[k] + shift + couple * w + rnorm(length(id), sd = 0.6)   # metabolite: own level + the same shift
  ds <- list(meta.info = data.frame(Subject = id, Timepoint = tp, Diet = grp, row.names = smp),
             meta.types = c(Subject = "disc", Timepoint = "disc", Diet = "disc"))
  list(ds = ds, dats = list(mic = matrix(g, 1, dimnames = list("g", smp)), met = matrix(m, 1, dimnames = list("m", smp))))
}
pfun <- function(x, adjust){ a <- .cor.residualize(x$dats, x$ds, adjust); d <- if (is.null(a)) x$dats else a$dats
  r <- cor(d$mic[1, ], d$met[1, ]); df <- if (is.null(a)) ncol(x$dats$mic) - 2 else a$n - a$rank - 1
  c(r = r, p = .r.to.p(matrix(c(1, r, r, 1), 2), df)[1, 2]) }
x <- sim()
raw <- pfun(x, ""); adj <- pfun(x, "Diet")
print(round(rbind(raw, adj), 3))
stopifnot(raw["r"] > 0.3, abs(adj["r"]) < 0.15)    # the shared diet difference makes the link; removing diet removes it
null <- replicate(300, pfun(sim(), "Subject,Timepoint")["p"])
cat("within-individual null, p < 0.05:", mean(null < 0.05), "\n")
stopifnot(mean(null < 0.05) > 0.02, mean(null < 0.05) < 0.09)
stopifnot(pfun(sim(couple = 0.8), "Subject,Timepoint")["p"] < 1e-4)   # a within-individual coupling is found
stopifnot(is.null(.cor.residualize(x$dats, x$ds, "")), is.null(.cor.residualize(x$dats, x$ds, "NotAColumn")))
cat("ok\n")
