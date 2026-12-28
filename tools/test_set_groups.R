## Self-check of the regions of the gene set maps (.fa.set.groups, util_factor_atlas.R; go_bp_slim.csv, kegg_classes.csv,
## reactome_classes.csv). GO BP: mitotic nuclear division and G2/M share "mitotic cell cycle", inside "cell cycle" with the
## checkpoint (not "response to stimulus" with hypoxia, which it also shares); DNA replication and hypoxia stay alone (a
## region of one set is dropped). KEGG: carbohydrate and lipid metabolism inside Metabolism (two regions under one class);
## Ribosome shares nothing. Reactome: innate immunity and cytokine signalling inside Immune System.
## Rscript tools/test_set_groups.R (from OmicsAnalystR/)
source("R/util_factor_atlas.R")
.oa.lib.file <- function(rel) paste0("../../data/", rel)
check <- function(terms, lib, want) {
  g <- .fa.set.groups(terms, lib)
  print(data.frame(terms, region = vapply(g, paste, "", collapse = " > ")))
  stopifnot(identical(g, want))
}
cc <- c("cell cycle", "mitotic cell cycle")
check(c("mitotic nuclear division", "G2/M transition of mitotic cell cycle", "cell cycle checkpoint signaling", "lipid biosynthetic process",
        "fatty acid metabolic process", "DNA replication", "response to hypoxia"), "GO BP",
      list(cc, cc, "cell cycle", "lipid metabolic process", "lipid metabolic process", character(), character()))
carb <- c("Metabolism", "Carbohydrate metabolism"); lip <- c("Metabolism", "Lipid metabolism")
check(c("Glycolysis / Gluconeogenesis", "Citrate cycle (TCA cycle)", "Fatty acid degradation", "Fatty acid biosynthesis", "Cell cycle", "Apoptosis", "Ribosome"),
      "KEGG", list(carb, carb, lip, lip, "Cell growth and death", "Cell growth and death", character()))
inn <- c("Immune System", "Innate Immune System"); cyt <- c("Immune System", "Cytokine Signaling in Immune system")
check(c("Toll-like Receptor Cascades", "Neutrophil degranulation", "Antigen processing-Cross presentation", "Interferon Signaling", "Signaling by Interleukins",
        "Mitotic G1 phase and G1/S transition", "Cell Cycle Checkpoints"), "Reactome",
      list(inn, inn, "Immune System", cyt, cyt, "Cell Cycle", "Cell Cycle"))
stopifnot(identical(.fa.set.groups(c("DNA replication", "response to hypoxia")), list(character(), character())),
          identical(.fa.set.groups(character(), "KEGG"), list()))
cat("test_set_groups: OK\n")
