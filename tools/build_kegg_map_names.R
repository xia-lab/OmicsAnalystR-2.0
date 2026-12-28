#!/usr/bin/env Rscript
# Compound names for the KEGG maps of the pathway map viewer (kegg_network_full_viewer_cytoscape.js reads
# resources/data/kegg_compound_id_name_map.tsv; without it a compound shows its id, C00033): the compounds drawn on the
# maps in data/kegg_pws/json, named as compound_db.rds names them.
# Usage (from resources/data):  Rscript ../rscripts/OmicsAnalystR/tools/build_kegg_map_names.R
ids <- unique(unlist(lapply(list.files("kegg_pws/json", full.names = TRUE), function(f)
  regmatches(readLines(f, warn = FALSE), gregexpr("cpd:C[0-9]{5}", readLines(f, warn = FALSE))))))
ids <- sort(unique(sub("^cpd:", "", ids)))
cmp <- readRDS("compound_db.rds"); nm <- as.character(cmp$name)[match(ids, cmp$kegg_id)]
ok <- !is.na(nm) & nzchar(nm)
write.table(data.frame(compound_id = ids[ok], name = gsub("[\t\r\n]", " ", nm[ok])), "kegg_compound_id_name_map.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)
stopifnot(nm[ids == "C00031"] == "D-Glucose")
cat(sum(ok), "of", length(ids), "map compounds named -> kegg_compound_id_name_map.tsv\n")
