#!/usr/bin/env Rscript
# ReplayHistory() (R/util_replay.R) from the command line, in the folder that holds the files as they were uploaded:
#   Rscript path/to/tools/replay_history.R Rhistory.R|omicsanalyst_session.json.gz [lib]
# lib: a library folder that holds OmicsAnalystR. Exit status 1 if a command fails, a value differs or a network database is missing.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("usage: Rscript replay_history.R Rhistory.R|session.json.gz [lib]")
if (length(args) > 1) .libPaths(c(args[2], .libPaths()))
suppressPackageStartupMessages(library(OmicsAnalystR))
quit(status = as.integer(!ReplayHistory(args[1])$ok))
