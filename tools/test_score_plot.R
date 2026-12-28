## Self-check of the factor page's score plot (PlotDimredScatter, util_dimreduction.R): a categorical and a numeric
## column both draw and return the number of factors and the PERMANOVA as text; a group planted on factor 1 is found,
## a random number column is not; a missing column gives "0".
## Rscript tools/test_score_plot.R (from OmicsAnalystR/)
suppressMessages({library(ggplot2); library(Cairo)})
source("R/util_variation.R")
src <- readLines("R/util_dimreduction.R"); a <- grep("^PlotDimredScatter <- function", src); b <- which(src == "}" & seq_along(src) > a)[1]
eval(parse(text = src[a:b]))
set.seed(1); n <- 60; g <- rep(c("A", "B", "C"), each = 20)
pos <- cbind(rnorm(n) + (g == "B") * 2, rnorm(n), rnorm(n)); rownames(pos) <- paste0("s", 1:n)
meta <- data.frame(Group = g, Age = round(runif(n, 20, 70)), row.names = rownames(pos))
rdt <- list(reductionOpt = "mcia", mcia = list(pos.xyz = pos), meta = meta, dataSet = list(meta.types = c(Group = "disc", Age = "cont")))
.get.rdt.set <- function() rdt; readSet <- function(...) list(imgSet = list()); saveSet <- function(...) 1
load_cairo <- function() NULL; load_ggplot <- function() NULL; .person.of <- function(s, r) NULL
setwd(if(nzchar(Sys.getenv("OUT"))) Sys.getenv("OUT") else tempdir())
r1 <- PlotDimredScatter("Group", 1, 2, "sc_d", 72, "png", TRUE, TRUE)
r2 <- PlotDimredScatter("Age", 1, 3, "sc_c", 72, "png", FALSE, FALSE)
p <- function(r) as.numeric(sub(".* p = ([0-9.e-]+) .*", "\\1", r[2]))
stopifnot(r1[1] == "3", file.exists("sc_ddpi72.png"), grepl("^PERMANOVA of Group on Factor 1 and Factor 2: R", r1[2]), p(r1) <= 0.002,
          r2[1] == "3", file.exists("sc_cdpi72.png"), grepl("Age on Factor 1 and Factor 3", r2[2]), p(r2) > 0.01,
          PlotDimredScatter("Group", 1, 2, "sc_o", 72, "png", FALSE, FALSE, TRUE, TRUE)[1] == "3", file.exists("sc_odpi72.png"),   # outlined
          PlotDimredScatter("Group", 1, 2, "sc_n", 72, "png", TRUE, FALSE, FALSE)[1] == "3", file.exists("sc_ndpi72.png"),           # no densities
          PlotDimredScatter("Nope", 1, 2, "sc_x", 72, "png") == "0", !file.exists("sc_xdpi72.png"))
cat("OK:", r1[2], "|", r2[2], "\n")
