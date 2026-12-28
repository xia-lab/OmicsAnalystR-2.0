# Upload page drop zone: metadata vs data table, omics type and ID type guessed from the example files
# (expected = what each example loader sets), and a metadata file without "meta" in its name.
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_upload_guess.R
source("R/misc_utils.R"); source("R/proc_utils.R")
.get.rdt.set <- function() list(dataSet = list())   # no metadata read yet
d <- paste0(tempfile("ex"), "/"); dir.create(d); invisible(file.copy(list.files("../../data/test", full.names = TRUE), d, recursive = TRUE))   # copies: a file is rewritten in place
exp <- list(tcga_metafile.csv = c("meta", "", ""), tcga_gene.csv = c("table", "rna_b", "entrez"),
            tcga_mirna.csv = c("table", "mirna", "mir_id"), covid_prot.csv = c("table", "prot", "uniprot"),
            covid_met.csv = c("table", "met_t", "name"), covid_rna.csv = c("table", "rna_b", "symbol"),
            ipop_rnaseq_normalized.csv = c("table", "rna_b", "embl_gene"), hi1st_proc_prot.csv = c("table", "prot", "entrez"),
            mfgm_mic.csv = c("table", "mic_m", "taxa"), mfgm_met.csv = c("table", "met_t", "name"),
            preg_prot.csv = c("table", "prot", "symbol"), ik_rna.csv = c("table", "rna_b", "entrez"),
            `qmdiab/GC_MS.csv` = c("table", "met_t", "name"), `qmdiab/LC_MS_pos.csv` = c("table", "met_t", "name"),
            `qmdiab/LC_MS_neg.csv` = c("table", "met_t", "name"), `qmdiab/NMR.csv` = c("table", "met_t", "name"))
got <- lapply(names(exp), function(f) GuessUploadFile(paste0(d, f)))
print(cbind(file = names(exp), do.call(rbind, got)))
stopifnot(identical(unname(got), unname(exp)))
tmp <- file.path(tempdir(), "sheet1.csv"); file.copy(paste0(d, "wl_meta.csv"), tmp, overwrite = TRUE)
stopifnot(GuessUploadFile(tmp)[1] == "meta",                                   # labels in its columns, no name hint
          all(sapply(paste0(d, list.files(d, "_list_example")), function(f) GuessUploadFile(f)[1]) == "list"),   # IDs or names, one per line
          .guess.omics.type(c("Glucose", "Alanine", "Citrate")) == "met_t",    # compound names without spaces, by their endings
          .guess.omics.type(c("Actb", "Stimate", "Pate2", "Trp53", "Gapdh")) == "other")   # mouse genes: the user picks
fc <- tempfile(fileext = ".txt"); writeLines(c("#Entrez\tlogFC", "4495\t61.1", "4496\t51.0", "6279\t12.0"), fc)
stopifnot(GuessUploadFile(fc)[1] == "list")                                    # IDs and fold changes: a list, not a 1-sample table
cat("ok\n")
