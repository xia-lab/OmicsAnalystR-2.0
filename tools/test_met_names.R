# Metabolite names on upload: CleanNames keeps ":" and brackets (lipid notation), and lipid species that map to one
# compound id (their class: every PC on C00157) keep their own names instead of being averaged into one row.
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_met_names.R
source("R/misc_utils.R"); source("R/proc_utils.R")
.oa.lib.file <- function(f) file.path("../../data", f)
q <- CleanNames(c("PC aa C34:1", "PC aa C36:2", "PC(16:0/18:1)", "Alanine", "C3-DC (C4-OH)", "a|b;c"), "var_name")
stopifnot(identical(q, c("PC aa C34:1", "PC aa C36:2", "PC(16:0/18:1)", "Alanine", "C3-DC (C4-OH)", "abc")))
ds <- MetaboliteMappingExact(list(), q, "name")
print(data.frame(query = q, matched = ds$name.map$match.state, id = unname(ds$enrich_ids)))
stopifnot(all(ds$name.map$match.state[1:4] == 1),                # the lipids still count as matched
          identical(unname(ds$enrich_ids[1:3]), q[1:3]),          # but keep their names: they share C00157
          unname(ds$enrich_ids[4]) == "C00041", !anyDuplicated(ds$enrich_ids))
cat("ok\n")
