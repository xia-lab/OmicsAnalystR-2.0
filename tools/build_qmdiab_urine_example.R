#!/usr/bin/env Rscript
# Builds the "Urine on four platforms" example (resources/data/test/qmdiab/) from the Qatar Metabolomics Study on
# Diabetes (QMDiab): urine of the same participants by GC-MS, LC-MS positive, LC-MS negative (Metabolon) and NMR (Chenomx).
# Both sources are on figshare under CC BY 4.0:
#   QMDiab_multiomics.rda            doi:10.6084/m9.figshare.25957681  values (ratios to creatinine, not log) and phenotypes
#   QMDiab_metabolomics_OrigScale.xlsx  doi:10.6084/m9.figshare.5904022  which Metabolon platform measured each compound
# Run from the repository root:
#   Rscript src/main/webapp/resources/rscripts/OmicsAnalystR/tools/build_qmdiab_urine_example.R <folder with the two files>
# Each platform is a table of its own with its named compounds (unnamed "X - ..." features and creatinine, the divisor,
# left out, as are compounds found in 5 participants or fewer), values as published (raw: Harmonization's Auto
# normalization applies PQN + log2 and fills the gaps).
suppressMessages({library(SummarizedExperiment); library(readxl)})
args <- commandArgs(TRUE)
src <- if (length(args)) args[1] else "qmdiab"
web <- "src/main/webapp/resources"
out <- file.path(web, "data/test/qmdiab")

# the app's own compound name lookup, so the names written are ones it recognises
lib.path <- TRUE
.oa.lib.file <- function(rel) file.path(web, "data", rel)
source(file.path(web, "rscripts/OmicsAnalystR/R/util_sysgen.R"))
known <- function(x) !is.na(.sg.name2hmdb(x, loose = TRUE))

# A name the app does not know, respelled as the same compound: without the bracketed abbreviation, as the acid
# ("lactate" -> "lactic acid"), as the L- form. Never taken from a database ID: those name other compounds now and then
# (a conjugate's parent, the D- form).
respell <- function(x) {
  base <- ifelse(grepl("\\+[^()]*\\)$", x), x, sub("\\s+\\([^()]*\\)$", "", x))      # "(SDMA + ADMA)": a mixture, kept
  acid <- sub("ate$", "ic acid", base)
  forms <- list(base, acid, paste0("L-", acid), paste0("L-", base))
  for (f in forms) { use <- !known(x) & f != x & known(f); x[use] <- f[use] }
  x
}

load(file.path(src, "QMDiab_multiomics.rda"))                     # MultiOmics, phenotype, ...
ann <- as.data.frame(read_excel(file.path(src, "QMDiab_metabolomics_OrigScale.xlsx"), "urine annotations"))
um <- MultiOmics$UM; cm <- MultiOmics$CM

# participants: without diabetes or with type 2 diabetes (undiagnosed and prediabetes left out), on both instruments
ph <- as.data.frame(phenotype)
# one participant per column, in the same order on both instruments and in the phenotype table
stopifnot(identical(colnames(um), colnames(cm)), identical(as.character(ph$FID), colnames(um)))
X <- list(um = as.matrix(assay(um)), cm = as.matrix(assay(cm)))
keep <- ph$DIAB_CAT %in% c("Non-T2D", "T2D") & colMeans(!is.na(X$um)) > 0.5 & colMeans(!is.na(X$cm)) > 0.5
smp <- sprintf("P%03d", as.integer(colnames(um)))[keep]

write_table <- function(M, names, file) {
  names <- trimws(gsub("\\*+$", "", sub("\\s*\\[(urine|NMR)\\]\\s*$", "", names)))
  named <- !grepl("^X ?- ?[0-9]", names) & !grepl("^creatinine$", names, ignore.case = TRUE)
  M <- M[named, keep, drop = FALSE]; names <- names[named]
  new <- respell(names)
  use <- new != names & !tolower(new) %in% tolower(names) & !(duplicated(tolower(new)) | duplicated(tolower(new), fromLast = TRUE))
  names[use] <- new[use]
  seen <- rowSums(!is.na(M) & M > 0) > 5       # found in 5 people or fewer (mostly drugs): left out, so no one stands out
  M <- M[seen, , drop = FALSE]; names <- names[seen]; use <- use[seen]
  stopifnot(!anyDuplicated(tolower(names)))
  o <- order(tolower(names))
  d <- data.frame(names[o], signif(M[o, , drop = FALSE], 5), check.names = FALSE)
  colnames(d) <- c("#NAME", smp)
  data.table::fwrite(d, file.path(out, file), na = "NA", quote = "auto")
  cat(file, nrow(d), "compounds;", sum(known(d[[1]])), "recognised by name;", sum(use), "respelled\n")
}

dir.create(out, showWarnings = FALSE, recursive = TRUE)
i <- match(sub("^UM", "", rownames(um)), as.character(ann$COMP_ID))
stopifnot(!anyNA(i))
for (p in list(c("GC/MS", "GC_MS.csv"), c("LC/MS Pos", "LC_MS_pos.csv"), c("LC/MS Neg", "LC_MS_neg.csv"))) {
  s <- ann$PLATFORM[i] == p[1]
  write_table(X$um[s, , drop = FALSE], rowData(um)$name[s], p[2])
}
write_table(X$cm, rowData(cm)$name, "NMR.csv")

meta <- data.frame("#NAME" = smp, Diabetes = ifelse(ph$DIAB_CAT[keep] == "T2D", "T2D", "Control"),
                   Age = round(ph$AGE_YEARS[keep], 1), Sex = ph$SEX[keep], BMI = round(ph$BMI[keep], 1), check.names = FALSE)
data.table::fwrite(meta, file.path(out, "metadata_QMDiab.csv"), na = "NA", quote = FALSE)
cat("metadata", nrow(meta), "samples:", paste(names(table(meta$Diabetes)), table(meta$Diabetes), collapse = ", "),
    "| mean age", paste(round(tapply(meta$Age, meta$Diabetes, mean), 1), collapse = " / "), "\n")
