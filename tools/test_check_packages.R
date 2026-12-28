# Self-check of CheckRPackages (misc_utils.R): Rscript test_check_packages.R, from any folder.
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]));
.on.public.web <- TRUE;
ex <- parse(file.path(here, "..", "R", "misc_utils.R"));
for(e in ex) if(is.call(e) && length(e) == 3 && as.character(e[[2]])[1] %in% c("AddErrMsg", "CheckRPackages")) eval(e, globalenv());
msg.vec <- "an older message";
stopifnot(CheckRPackages(c("stats", "utils"), "X"), identical(msg.vec, "an older message"));   # all there: nothing said
out <- capture.output(ok <- CheckRPackages(c("stats", "noSuchPkgA"), "The score plot"));
stopifnot(!ok, identical(msg.vec, "The score plot needs the R package noSuchPkgA, which is not installed on the server."),
          any(grepl(msg.vec, out, fixed = TRUE)), any(grepl("BiocManager::install(c('noSuchPkgA'))", out, fixed = TRUE)));
capture.output(ok <- CheckRPackages(c("noSuchPkgA", "noSuchPkgB")));
stopifnot(!ok, identical(msg.vec, "This step needs the R packages noSuchPkgA, noSuchPkgB, which are not installed on the server."));
cat("CheckRPackages: all passed\n");
