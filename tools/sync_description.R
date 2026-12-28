#!/usr/bin/env Rscript
# =============================================================================
# Keep DESCRIPTION's package list in step with the code in R/.
#
# Scans every R/*.R file for packages the code uses (pkg::fn, pkg:::fn,
# library(pkg), require(pkg), requireNamespace("pkg"), loadNamespace("pkg");
# comments are ignored because the files are parsed, not grepped), then
# rewrites the Imports and Suggests fields of DESCRIPTION:
#   - a package available from CRAN or Bioconductor goes to Imports, so
#     installing OmicsAnalystR installs it;
#   - a package that is not (archived from CRAN, GitHub-only) goes to Suggests,
#     with its source from REMOTES below written to the Remotes field, which
#     remotes/devtools follow when they install the package;
#   - a package the code no longer uses is dropped.
#
# Run it after adding or removing a package in R/ (from the package directory):
#   Rscript tools/sync_description.R          # update DESCRIPTION
#   Rscript tools/sync_description.R --check  # only report; exit 1 if out of date
# =============================================================================

args  <- commandArgs(trailingOnly = TRUE)
check <- "--check" %in% args

pkg.dir <- if (file.exists("DESCRIPTION")) "." else
           normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))), ".."))
desc.file <- file.path(pkg.dir, "DESCRIPTION")

# Packages always loaded by the package itself (NAMESPACE import / S4 code).
ALWAYS <- c("methods", "compiler")
# Where to get packages that are not in CRAN or Bioconductor (remotes syntax).
REMOTES <- c(ADPclust = "url::https://cran.r-project.org/src/contrib/Archive/ADPclust/ADPclust_0.7.tar.gz",
             pryr     = "url::https://cran.r-project.org/src/contrib/Archive/pryr/pryr_0.1.6.tar.gz",
             qs       = "url::https://cran.r-project.org/src/contrib/Archive/qs/qs_0.27.3.tar.gz")

used.packages <- function(files) {
  pk <- character()
  walk <- function(e) {
    if (!is.call(e)) return(invisible())
    h <- e[[1]]
    if (identical(h, as.name("::")) || identical(h, as.name(":::"))) {
      pk <<- c(pk, as.character(e[[2]]))
      return(invisible())
    }
    if (is.name(h) && as.character(h) %in% c("library", "require", "requireNamespace", "loadNamespace") &&
        length(e) >= 2 && !isTRUE(e[["character.only"]])) {
      a <- e[[2]]
      if (is.name(a) || is.character(a)) pk <<- c(pk, as.character(a))
    }
    for (i in seq_along(e)) {
      a <- e[[i]]
      if (!missing(a)) walk(a)
    }
  }
  for (f in files) for (e in parse(f, keep.source = FALSE)) walk(e)
  sort(unique(pk))
}

field.pkgs <- function(d, field) {
  if (!field %in% colnames(d) || is.na(d[1, field])) return(character())
  x <- trimws(strsplit(gsub("\\s+", " ", d[1, field]), ",")[[1]])
  sort(unique(sub("\\s*\\(.*$", "", x[nzchar(x)])))
}

files <- list.files(file.path(pkg.dir, "R"), pattern = "\\.R$", full.names = TRUE)
pk <- setdiff(union(used.packages(files), ALWAYS), c("base", "OmicsAnalystR"))

base.pk <- rownames(installed.packages(priority = "base"))
suppressMessages(options(repos = BiocManager::repositories()))
avail <- tryCatch(rownames(available.packages()), error = function(e) NULL)
if (is.null(avail)) stop("Could not reach CRAN/Bioconductor to tell Imports from Suggests; try again online.")

imports  <- sort(pk[pk %in% c(avail, base.pk)])
suggests <- sort(setdiff(pk, imports))

d <- read.dcf(desc.file, keep.white = c("Description", "Imports", "Suggests", "Remotes"))
old.imp <- field.pkgs(d, "Imports"); old.sug <- field.pkgs(d, "Suggests")
report <- function(label, x) if (length(x)) cat(label, paste(x, collapse = ", "), "\n")
report("Added to Imports:   ", setdiff(imports, old.imp))
report("Added to Suggests:  ", setdiff(suggests, old.sug))
report("Removed (unused):   ", setdiff(c(old.imp, old.sug), pk))
report("Moved to Suggests:  ", intersect(old.imp, suggests))
report("Not in CRAN/Bioconductor and no source in REMOTES (add one in tools/sync_description.R):",
       setdiff(suggests, names(REMOTES)))
remotes <- unname(REMOTES[intersect(suggests, names(REMOTES))])
old.rem <- if ("Remotes" %in% colnames(d)) field.pkgs(d, "Remotes") else character()

uptodate <- identical(old.imp, imports) && identical(old.sug, suggests) && identical(old.rem, sort(remotes))
if (uptodate) { cat("DESCRIPTION is up to date (", length(imports), " Imports, ", length(suggests), " Suggests).\n", sep = ""); quit(status = 0) }
if (check) { cat("DESCRIPTION is out of date: run Rscript tools/sync_description.R\n"); quit(status = 1) }

fmt <- function(x) if (length(x)) paste0("\n    ", paste(x, collapse = ",\n    ")) else NA
d <- d[, setdiff(colnames(d), c("Imports", "Suggests", "Remotes")), drop = FALSE]
d <- cbind(d, Imports = fmt(imports), Suggests = fmt(suggests), Remotes = fmt(sort(remotes)))
d <- d[, !is.na(d[1, ]), drop = FALSE]
write.dcf(d, desc.file, keep.white = c("Description", "Imports", "Suggests", "Remotes"), width = 200)
cat("DESCRIPTION updated (", length(imports), " Imports, ", length(suggests), " Suggests).\n", sep = "")
