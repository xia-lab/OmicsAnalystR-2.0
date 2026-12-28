#!/usr/bin/env Rscript
# Builds the "Metabolomics platforms" example (resources/data/test/platforms/) from Franzosa et al. 2019 (Nat Microbiol
# 4:293, doi:10.1038/s41564-018-0306-4; Metabolomics Workbench PR000677): stool of 220 people with Crohn's disease,
# ulcerative colitis or neither (PRISM and the Dutch validation cohort), each measured by four LC-MS methods.
#   Rscript build_ibd_platforms_example.R <folder with 41564_2018_306_MOESM3_ESM.xlsx, 41564_2018_306_MOESM4_ESM.xlsx>
# (Supplementary Datasets 1 and 2: feature annotations; relative abundances with the metadata rows on top.)
# Each method is a table of its own, its compounds named by the exact match to a standard (the unnamed clusters left out),
# as published (raw: Harmonization's Auto normalization applies PQN + log2 and fills the zeros).
suppressMessages(library(readxl))
args <- commandArgs(TRUE)
src <- if (length(args)) args[1] else "franzosa"
out <- if (length(args) > 1) args[2] else "src/main/webapp/resources/data/test/platforms"

ann <- as.data.frame(read_excel(file.path(src, "41564_2018_306_MOESM3_ESM.xlsx"), skip = 1, .name_repair = "minimal"))
ab <- as.data.frame(read_excel(file.path(src, "41564_2018_306_MOESM4_ESM.xlsx"), skip = 1, col_names = FALSE, .name_repair = "minimal"))

# samples: PRISM|7122, Validation|UMCGIBD00238
smp <- sub("|", "_", unlist(ab[1, -1]), fixed = TRUE)
stopifnot(!anyDuplicated(smp), length(smp) == 220)
md <- setNames(as.data.frame(t(ab[2:8, -1])), ab[2:8, 1])
# Diagnosis first: the default comparison; Cohort, the two studies (a batch column to try)
meta <- data.frame("#NAME" = smp, Diagnosis = md$Diagnosis, Cohort = sub("_.*", "", smp),
                   Age = as.numeric(md$Age), Calprotectin = round(as.numeric(md$Fecal.Calprotectin), 1),
                   Antibiotic = md$antibiotic, Immunosuppressant = md$immunosuppressant,
                   Mesalamine = md$mesalamine, Steroids = md$steroids, check.names = FALSE)
stopifnot(setequal(meta$Diagnosis, c("CD", "UC", "Control")), !anyNA(meta$Age))

x <- ab[-(1:8), ]
val <- apply(as.matrix(x[, -1]), 2, as.numeric)
rownames(val) <- x[[1]]; colnames(val) <- smp
stopifnot(!anyNA(val))

# named features; "*" marks an isomer family (the name stands for the family), dropped so the name lookup finds the compound
nm <- setNames(trimws(gsub("\\*$|\\s+(?=\\s)", "", ann[[6]], perl = TRUE)), ann[[1]])
nm <- nm[!is.na(nm) & names(nm) %in% rownames(val)]
meth <- sub("_Cluster.*", "", names(nm))
dir.create(out, showWarnings = FALSE, recursive = TRUE)
for (m in c("C18-neg", "C8-pos", "HILIC-neg", "HILIC-pos")) {
  f <- names(nm)[meth == m]
  v <- val[f, , drop = FALSE]
  # a compound found in several clusters (adducts, in-source fragments): its most abundant one
  keep <- f[order(-rowMeans(v))]
  keep <- keep[!duplicated(tolower(nm[keep]))]
  v <- v[keep, , drop = FALSE]
  rownames(v) <- nm[keep]
  v <- v[order(rownames(v)), ]
  stopifnot(!anyDuplicated(rownames(v)))
  data.table::fwrite(data.frame("#NAME" = rownames(v), v, check.names = FALSE), file.path(out, paste0(sub("-", "_", m), ".csv")))
  cat(m, nrow(v), "compounds\n")
}
data.table::fwrite(meta, file.path(out, "metadata_IBD.csv"), na = "NA", quote = FALSE)
cat("metadata", nrow(meta), "samples\n")
