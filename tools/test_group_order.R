# The app's group order (.ctrl.first, metadata_utils.R): control-like groups first, the others kept in their order.
# The viewers' ctrlFirst (scatter2d.js, mogsa_heat.js, network_modules.js, factor_circos.js, factor_atlas.js) use the same
# regular expression. Rscript tools/test_group_order.R (from rscripts/OmicsAnalystR)
source("R/metadata_utils.R")
cases <- list(
  list(c("COVID", "Control"), c("Control", "COVID")), list(c("Tumor", "Normal"), c("Normal", "Tumor")),
  list(c("Abnormal", "Normal"), c("Normal", "Abnormal")), list(c("KO", "WT"), c("WT", "KO")),
  list(c("Mutant", "Wild.type"), c("Wild.type", "Mutant")), list(c("Disease", "Healthy.control"), c("Healthy.control", "Disease")),
  list(c("Drug", "Placebo"), c("Placebo", "Drug")), list(c("Controlled", "Uncontrolled"), c("Controlled", "Uncontrolled")),
  list(c("B", "A", "C"), c("B", "A", "C")), list(c("Sepsis", "HC", "Mock"), c("HC", "Mock", "Sepsis")),
  list(c("Type2", "None"), c("None", "Type2")), list(c("Post", "Pre"), c("Pre", "Post")),
  list(c("Prediabetes", "T2D"), c("Prediabetes", "T2D")), list(c("Day_7", "Day_0", "Day_10"), c("Day_0", "Day_7", "Day_10")),
  list(c("T01", "T02"), c("T01", "T02")), list(c("T1", "T0"), c("T0", "T1")),
  list(c("Nonresponder", "Responder"), c("Nonresponder", "Responder")), list(character(0), character(0)))
for (k in cases) {
  got <- .ctrl.first(k[[1]])
  if (!identical(got, k[[2]])) stop(paste(k[[1]], collapse = ","), " -> ", paste(got, collapse = ","), ", expected ", paste(k[[2]], collapse = ","))
}
f <- factor(c("COVID", "Control", "COVID"), levels = c("COVID", "Control"))
stopifnot(identical(levels(factor(f, levels = .ctrl.first(levels(f)))), c("Control", "COVID")))
cat("group order: all", length(cases), "cases pass\n")
