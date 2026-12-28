#!/usr/bin/env Rscript
# Builds the "Weight loss" example (resources/data/test/wl_{meta,mic,met}.csv) from the tables of Seethaler et al.
# 2026 (Microbiome 14:207, doi:10.1186/s40168-026-02501-x; NCT01344525): 50 adults with obesity in a one-year
# structured lifestyle program, stool and serum at baseline, 6 and 12 months.
#   Rscript build_weightloss_example.R <folder with ASV-table.tsv, taxonomy.tsv, LAB.BARRIER.BOLOMIC.150.csv>
# Microbiome: QIIME2 ASV counts summed per SILVA genus (raw counts; Harmonization's Auto normalization applies CLR).
# Metabolome: Biocrates AbsoluteIDQ p180 concentrations (uM) as published, named so the compound database maps them.
# Metadata: the design plus the clinical and gut-barrier measures (numeric columns; the Analysis Overview offers them
# as a clinical layer).
args <- commandArgs(TRUE)
src <- if (length(args)) args[1] else "weightloss"
out <- if (length(args) > 1) args[2] else "src/main/webapp/resources/data/test"

x <- read.csv(file.path(src, "LAB.BARRIER.BOLOMIC.150.csv"), check.names = FALSE)[, -1]
a <- read.delim(file.path(src, "ASV-table.tsv"), skip = 1, check.names = FALSE)
tx <- read.delim(file.path(src, "taxonomy.tsv"), check.names = FALSE)

# samples: AS113_t0 (weeks 0, 26, 51); the ASV columns carry the sequencing run (AS113.t0_S1.1_L001)
smp <- x$Short.ID
key <- sub("\\.", "_", sub("[._]S[0-9]+.*$", "", colnames(a)[-1]))
stopifnot(setequal(key, smp), !anyDuplicated(key), !anyDuplicated(smp))

tp <- c(BL = "Baseline", "6M" = "Month_6", "12M" = "Month_12")[x$Times]
# Timepoint first: the default comparison (what changes as people lose weight); Major/Minor = the study's groups
meta <- data.frame("#NAME" = smp, Timepoint = tp, Weight_loss = x$BMI_Loss_suc, Subject = x$Subject,
                   Sex = c(f = "Female", m = "Male")[x$sex], Age = x$age,
                   BMI = x$BMI, Body_fat = x$Fat_perc, Waist = x$waist_circ, RMR = x$RMR, Phase_angle = x$PHAS,
                   Glucose = x$bglucose, HbA1c = x$HBA1C, Cholesterol = x$CHOL, HDL = x$HDL, LDL = x$LDL,
                   CRP = x$CRP, GGT = x$GGT, GPT = x$GPT, Leukocytes = x$LEU, IL10 = x$IL10, LBP = x$LBP,
                   Zonulin = x$Zonulin, check.names = FALSE)
stopifnot(!anyNA(meta), all(table(meta$Subject) == 3))

# genera: the lineage down to the genus (or the deepest rank SILVA gave), counts summed over its ASVs
lin <- gsub(" ", "", tx$Taxon[match(a[[1]], tx[[1]])])
lin <- sub(";s__.*$", "", lin)
stopifnot(!anyNA(lin))
cnt <- as.matrix(a[, -1]); colnames(cnt) <- key
g <- rowsum(cnt, lin)
g <- g[grepl("^d__Bacteria;p__|^d__Archaea;p__", rownames(g)) & rowSums(g > 0) > 0, smp]
stopifnot(!anyDuplicated(gsub("[a-z]__", "", rownames(g))))   # AnnotateMicrobiomeData keys rows by the stripped lineage

# metabolites: the compound's name, else Biocrates notation (PC aa C34:1, lysoPC a C16:0, C14:1-OH, C3-DC (C4-OH))
fixed <- c(C0 = "Carnitine", C2 = "Acetylcarnitine", C3 = "Propionylcarnitine", C4 = "Butyrylcarnitine",
           C5 = "Valerylcarnitine", C8 = "Octanoylcarnitine", C10 = "Decanoylcarnitine", C12 = "Dodecanoylcarnitine",
           C14 = "Tetradecanoylcarnitine", C16 = "Palmitoylcarnitine", C18 = "Stearoylcarnitine", C18_1 = "Oleoylcarnitine",
           Ala = "Alanine", Arg = "Arginine", Asn = "Asparagine", Asp = "Aspartic acid", Cit = "Citrulline",
           Gln = "Glutamine", Glu = "Glutamic acid", Gly = "Glycine", His = "Histidine", Ile = "Isoleucine",
           Leu = "Leucine", Lys = "Lysine", Met = "Methionine", Orn = "Ornithine", Phe = "Phenylalanine",
           Pro = "Proline", Ser = "Serine", Thr = "Threonine", Trp = "Tryptophan", Tyr = "Tyrosine", Val = "Valine",
           ADMA = "Asymmetric dimethylarginine", alpha_AAA = "alpha-Aminoadipic acid", Creatinine = "Creatinine",
           Kynurenine = "Kynurenine", Met_SO = "Methionine sulfoxide", Nitro_Tyr = "Nitrotyrosine",
           Putrescine = "Putrescine", Sarcosine = "Sarcosine", SDMA = "Symmetric dimethylarginine",
           Serotonin = "Serotonin", Spermidine = "Spermidine", t4_OH_Pro = "Hydroxyproline", Taurine = "Taurine",
           H1 = "Hexose (H1)")   # H1 is mostly glucose; "Hexose" alone maps to galactose
acyl <- function(s) {   # C5_DC__C6_OH -> C5-DC (C6-OH); C3_DC_C4_OH -> C3-DC (C4-OH); C14_1_OH -> C14:1-OH
  one <- function(p) sub("^(C[0-9]+)(_([0-9]+))?", "\\1:\\3", p) |> sub(pattern = ":(_|$)", replacement = "\\1") |> gsub(pattern = "_", replacement = "-")
  p <- strsplit(sub("^(C3_DC)_(C4_OH)$", "\\1__\\2", s), "__")[[1]]
  if (length(p) == 1) one(p) else paste0(one(p[1]), " (", one(p[2]), ")")
}
lipid <- function(s) {   # PC_aa_C34_1 -> PC aa C34:1; SM__OH__C14_1 -> SM (OH) C14:1; lysoPC_a_C16 -> lysoPC a C16:0
  s <- sub("^SM__OH__", "SM (OH) ", s)
  s <- sub("^(lysoPC|PC)_(a|aa|ae)_", "\\1 \\2 ", sub("^SM_", "SM ", s))
  if (grepl("_[0-9]+$", s)) sub("_([0-9]+)$", ":\\1", s) else paste0(s, ":0")
}
mc <- colnames(x)[match("C0", colnames(x)):ncol(x)]
nm <- vapply(mc, function(s) if (!is.na(fixed[s])) fixed[[s]] else if (grepl("^(lysoPC|PC|SM)_", s)) lipid(s) else acyl(s), "")
stopifnot(!anyDuplicated(nm))
met <- t(as.matrix(x[, mc])); rownames(met) <- nm; colnames(met) <- smp

wr <- function(mat, f) data.table::fwrite(data.frame("#NAME" = rownames(mat), mat, check.names = FALSE), file.path(out, f))
write.csv(meta, file.path(out, "wl_meta.csv"), row.names = FALSE, quote = FALSE)
wr(g, "wl_mic.csv"); wr(met, "wl_met.csv")
cat("samples", ncol(g), "| people", length(unique(meta$Subject)), "| genera", nrow(g), "of", nrow(a), "ASVs | metabolites", nrow(met), "\n")
print(table(meta$Weight_loss, meta$Timepoint))
