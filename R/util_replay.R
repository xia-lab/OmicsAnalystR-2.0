##################################################
## R scripts for OmicsAnalyst
## Description: run the R commands of an OmicsAnalyst analysis again with the installed package
##################################################

#' Run an OmicsAnalyst analysis again
#'
#' Runs the R commands of an analysis one at a time and says which fail. With a session file, every result the
#' Integration Explorer was sent is then compared, value by value, with the one made here (numbers to a relative 1e-6).
#' Run it in a folder that holds the files as they were uploaded: the commands use their names, and write their results there.
#' @param file Rhistory.R, or a session file saved from the Integration Explorer (History, Save session:
#'   omicsanalyst_session.json.gz)
#' @return Invisibly, a list: ok (nothing failed, differed or was missing), failed (the commands that failed), differ (the
#'   results that are not the same), missing (reference files that could not be downloaded)
#' @examples
#' \dontrun{
#' setwd("folder/with/the/uploaded/files")
#' ReplayHistory("omicsanalyst_session.json.gz")
#' }
#' @export
ReplayHistory <- function(file){
  if(!file.exists(file)) stop("There is no file ", file, " in ", getwd(), ".");
  ses <- NULL; cmds <- file;
  if(grepl("\\.json(\\.gz)?$", file)){
    con <- gzfile(file); on.exit(close(con));
    ses <- jsonlite::fromJSON(paste(readLines(con, warn = FALSE), collapse = "\n"), simplifyVector = FALSE);
    if(is.null(ses$r$commands) || is.null(ses$io$files)) stop("This file holds no R commands: save it again with Save session.");
    for(f in grep("^[[:alnum:]_]+\\.(csv|json)$", names(ses$io$inputs), value = TRUE)) if(!file.exists(f)) writeLines(ses$io$inputs[[f]], f);   # made in the browser: the modules, the 2D views' data
    cmds <- tempfile(fileext = ".R"); writeLines(unlist(ses$r$commands), cmds);
  }
  ex <- parse(cmds, keep.source = TRUE); src <- attr(ex, "srcref");
  rm(list = ls(.oa.missing), envir = .oa.missing);
  assign(".on.public.web", FALSE, envir = globalenv());
  if(!length(ex) || !identical(ex[[1]], quote(Init.Data()))) Init.Data();

  failed <- character();
  for(i in seq_along(ex)){
    line <- paste(as.character(src[[i]]), collapse = " "); t0 <- Sys.time(); had <- ls(.oa.missing);
    r <- tryCatch(withCallingHandlers(eval(ex[[i]], globalenv()), warning = function(w) invokeRestart("muffleWarning")),
                  error = function(e) structure(conditionMessage(e), class = "replay_error"));
    if(grepl("^Read(OmicsData|MetaData)", line) && identical(suppressWarnings(as.numeric(r)[1]), 0)) r <- structure("the file could not be read", class = "replay_error");
    # without the organism's gene table or network database an analysis goes on and finds nothing: said as a failure. The
    # other files are only looked for (coexpression networks, microbes): named at the end
    net <- grep("^(kg_[a-z]{3}|[a-z]{3}_genes)\\.sqlite$", setdiff(ls(.oa.missing), had), value = TRUE);
    if(!inherits(r, "replay_error") && length(net)) r <- structure(paste("needs", paste(net, collapse = ", "), "which could not be downloaded"), class = "replay_error");
    if(inherits(r, "replay_error")){
      failed <- c(failed, line);
      cat(sprintf("FAIL %3d %s\n         -> %s\n", i, substr(line, 1, 100), r));
    }else cat(sprintf("ok   %3d [%6.1fs] %s\n", i, as.numeric(difftime(Sys.time(), t0, units = "secs")), substr(line, 1, 100)));
  }
  cat(sprintf("%d of %d commands ran without error\n", length(ex) - length(failed), length(ex)));

  differ <- character();
  if(!is.null(ses)){
    flat <- function(txt) unlist(jsonlite::fromJSON(txt, simplifyVector = FALSE, bigint_as_char = TRUE));
    for(f in names(ses$io$files)){
      if(!file.exists(f)){ differ <- c(differ, f); cat("MISSING ", f, "\n"); next }
      a <- flat(ses$io$files[[f]]); b <- flat(paste(readLines(f, warn = FALSE), collapse = "\n"));
      if(length(a) != length(b) || !identical(names(a), names(b))){
        differ <- c(differ, f); cat(sprintf("DIFFERS  %s: another shape (%d and %d values)\n", f, length(a), length(b))); next }
      x <- suppressWarnings(as.numeric(a)); y <- suppressWarnings(as.numeric(b));
      same <- a == b | (!is.na(x) & !is.na(y) & abs(x - y) <= 1e-6 * pmax(abs(x), abs(y), 1e-6)); same[is.na(same)] <- FALSE;
      if(!all(same)) differ <- c(differ, f);
      cat(sprintf("%s %s: %d of %d values the same\n", if(all(same)) "same    " else "DIFFERS ", f, sum(same), length(same)));
    }
    cat(sprintf("%d of %d results the same as in the session\n", length(ses$io$files) - length(differ), length(ses$io$files)));
  }
  missing <- ls(.oa.missing);
  if(length(missing)) cat("\nReference files that could not be downloaded, so results that need them can be missing or different:\n",
                          paste0("  ", missing, "  (put it at ", unlist(mget(missing, envir = .oa.missing)), ")\n"), sep = "");
  invisible(list(ok = !length(failed) && !length(differ), failed = failed, differ = differ, missing = missing))
}
