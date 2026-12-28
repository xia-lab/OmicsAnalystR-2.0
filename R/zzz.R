# Package hooks. Used only when OmicsAnalystR is installed as a package; the web server
# sources the files in R/ (see _script_loader.R) and never runs these.

.onLoad <- function(libname, pkgname) {
    # The functions read .on.public.web from the global environment; the web server sets
    # it to TRUE in _script_loader.R. Default to the local (non-server) mode here.
    if (!exists(".on.public.web", envir = .GlobalEnv, inherits = FALSE))
        assign(".on.public.web", FALSE, envir = .GlobalEnv)
}

# The code uses data.table syntax (dt[, j, by]) without importing data.table in NAMESPACE.
# Without this flag data.table treats calls from this namespace as data.frame code.
.datatable.aware <- TRUE
