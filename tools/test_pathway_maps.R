## Self-check of the pathway map rows and colours (R/util_pathway_maps.R): KEGG and Reactome results keep the pathways
## that have a map (Reactome sub-pathways too, and metabolite-only sets by name: 18 of 485 graphite titles differ from
## Reactome's, e.g. "Bloch pathway", and have none), and the measured features' changes
## carry the ids the maps use (Entrez, KEGG compound, KO). Rscript tools/test_pathway_maps.R (from OmicsAnalystR/)
source("R/util_pathway_maps.R")
.oa.lib.file <- function(rel) paste0("../../data/", rel)
data.org <- "hsa"
.PathwayFullLayers <- function() list(
  rna = data.frame(id = c("2645", "5230", "999999"), coef = c(1.5, -0.7, 0.2), type = "rna_b"),
  met = data.frame(id = c("C00074", "C00022"), coef = c(-2, 0.4), type = "met_t"))
doEntrez2SymbolMapping <- function(x) c("2645" = "GCK", "5230" = "PGK1", "999999" = "999999")[x]
pathway.res.mat <- data.frame(Name = c("Glycolysis", "Not a pathway", "Glucose metabolism", "Hydrolysis of LPE"),
                              Hits = 2, Pval = c(1e-4, 0.01, 0.02, 0.03), Padj = c(0.001, 0.05, 0.05, 0.06))
pathway.res.db <- "reactome"
r <- RJSONIO::fromJSON(PathwayMapRows())
ids <- vapply(r$rows, `[[`, "", "pathwayId")
stopifnot(r$source == "reactome", identical(ids[1:2], c("R-HSA-70171", "R-HSA-70326")),   # unknown name dropped
          ids[3] == "R-HSA-1483152", r$nodeFc[["C00074"]] == -2, r$nodeLabel[["2645"]] == "GCK", r$nodeLabel[["C00074"]] == "Phosphoenolpyruvic acid", r$nodeFc[["2645"]] == 1.5, !"K12407" %in% names(r$nodeFc))
pathway.res.mat$Name <- c("Glycolysis / Gluconeogenesis", "Not a pathway", "Citrate cycle (TCA cycle)", "Hydrolysis of LPE")
pathway.res.db <- "kegg"
r <- RJSONIO::fromJSON(PathwayMapRows())
stopifnot(identical(vapply(r$rows, `[[`, "", "pathwayId"), c("hsa00010", "hsa00020")),
          r$nodeFc[["K12407"]] == 1.5,          # GCK's orthology (glucokinase): a box on the glycolysis map
          r$nodeFc[["C00022"]] == 0.4)
m <- RJSONIO::fromJSON(PathwayMapMatches())
stopifnot(m$compounds[["C00074"]] == -2, m$enzymes[["K12407"]][["fc"]] == 1.5, !"2645" %in% names(m$compounds))
stopifnot(identical(PathwayMapIds(), c("hsa00010", "", "hsa00020", "")))   # the result pages' links
pathway.res.db <- "go_bp"; stopifnot(PathwayMapRows() == "", identical(PathwayMapIds(), rep("", 4)))
# Human-GEM maps (tools/build_metatlas_maps.R): each set's map by its name, drawing pyruvate and PDHA1 (Entrez 5160)
pathway.res.mat$Name <- c("Pyruvate metabolism", "Not a pathway", "Tricarboxylic acid cycle and glyoxylate/dicarboxylate metabolism", "x")
pathway.res.db <- "metatlas"
r <- RJSONIO::fromJSON(PathwayMapRows())
stopifnot(r$source == "metatlas", r$nodeFc[["C00022"]] == 0.4,
          identical(PathwayMapIds(), c("Pyruvate_metabolism", "", "Tricarboxylic_acid_cycle_and_glyoxylatedicarboxylate_metabolism", "")))
pm <- jsonlite::fromJSON("../../data/metatlas_pws/Pyruvate_metabolism.json", simplifyVector = FALSE)
stopifnot(all(c("C00022", "5160") %in% unlist(lapply(pm$nodes, `[[`, "ids"))), length(pm$rx) > 20)
data.org <- "mmu"; stopifnot(identical(PathwayMapIds(), rep("", 4))); data.org <- "hsa"   # human maps only

# the 3D overview's Pathway plane: KEGG and Reactome diagrams in the WikiPathways format, boxes matched to the layers
mdata.all <- list(rna = 1, met = 1)
readDataset <- function(nm) if (nm == "rna") list(type = "rna_b", data.proc = matrix(0, 2, 2, dimnames = list(c("2645", "5230"), NULL))) else
  list(type = "met_t", data.proc = matrix(0, 2, 2, dimnames = list(c("PEP", "pyruvate"), NULL)), enrich_ids = c(PEP = "C00074", pyruvate = "C00022"))
doGeneIDMapping <- function(q, org, type) c(GCK = "2645", PGK1 = "5230")[q]
for (lib in c("kegg", "reactome")) {
  pw <- jsonlite::fromJSON(GetPathwayDiagram(lib, if (lib == "kegg") "Glycolysis / Gluconeogenesis" else "Glycolysis"), simplifyVector = FALSE)
  hit <- Filter(function(n) length(n$m) > 0, pw$nodes)
  got <- unique(unlist(lapply(hit, function(n) vapply(n$m, function(m) m$id, ""))))
  stopifnot(pw$src == c(kegg = "KEGG", reactome = "Reactome")[lib], pw$w > 100, length(pw$edges) > 10,
            all(c("PEP", "pyruvate", "2645") %in% got),                      # a metabolite by its KEGG id, a gene by Entrez
            all(vapply(pw$edges, function(e) length(unlist(e$pts)) >= 4, TRUE)),
            setequal(names(pathway.member.ids), c("rna", "met")))
  cat(lib, ":", length(pw$nodes), "boxes,", length(hit), "in the data,", length(pw$edges), "lines\n")
}
# a KEGG map without compounds (Ribosome, the top COVID set): drawn, its labels table empty (was an R error, so no plane)
rb <- jsonlite::fromJSON(GetPathwayDiagram("kegg", "Ribosome"), simplifyVector = FALSE)
stopifnot(identical(rb$id, "hsa03010"), length(rb$nodes) > 50, !any(vapply(rb$nodes, function(n) identical(n$type, "Metabolite"), TRUE)))
# a KEGG compound's name starts right of its circle (a label's x is its centre; the drawing starts a left-aligned one at
# x - w / 2 + 2): hsa00190, Oxidative phosphorylation, had every name over its circle
ox <- jsonlite::fromJSON(GetPathwayDiagram("kegg", "Oxidative phosphorylation"), simplifyVector = TRUE)
cp <- ox$nodes[ox$nodes$type == "Metabolite", ]; lb <- ox$labels[seq_len(nrow(cp)), ]   # written in the compounds' order
gap <- (lb$x - lb$w / 2 + 2) - (cp$x + cp$w / 2)
stopifnot(nrow(cp) > 0, identical(lb$text, cp$label), all(gap >= 0 & gap < 6))   # just beside it
cat("hsa00190:", nrow(cp), "compound names beside their circles\n")
# every label inside the diagram: hsa04110's title box starts left of its nodes, and was cut off at the edge
cc <- jsonlite::fromJSON(GetPathwayDiagram("kegg", "Cell cycle"), simplifyVector = TRUE)
stopifnot(cc$labels$text[1] == "Cell cycle", all(cc$labels$x - cc$labels$w / 2 >= 0), all(cc$labels$x + cc$labels$w / 2 <= cc$w))
# a Human-GEM map (the Reactome reader on metatlas_pws): pyruvate matched by its KEGG id, the link to Metabolic Atlas
hg <- jsonlite::fromJSON(GetPathwayDiagram("metatlas", "Pyruvate metabolism"), simplifyVector = FALSE)
got <- unique(unlist(lapply(hg$nodes, function(n) vapply(n$m, function(m) m$id, ""))))
stopifnot(hg$src == "Human-GEM", identical(hg$id, "Pyruvate_metabolism"), "pyruvate" %in% got, length(hg$edges) > 50,
          endsWith(hg$link, "/subsystem/pyruvate_metabolism"), GetPathwayDiagram("metatlas", "Not a pathway") == "{}")
cat("Human-GEM:", length(hg$nodes), "boxes,", length(hg$edges), "lines\n")
# a microbial GEM map (MicrobiomeNet, the Reactome reader on microgem_pws), for any organism: pyruvate matched by its KEGG id
data.org <- "mmu"
mg <- jsonlite::fromJSON(GetPathwayDiagram("microgem", "Pyruvate metabolism"), simplifyVector = FALSE)
got <- unique(unlist(lapply(mg$nodes, function(n) vapply(n$m, function(m) m$id, ""))))
stopifnot(mg$src == "Microbial GEM", grepl("^subsys[0-9]+$", mg$id), "pyruvate" %in% got, length(mg$edges) > 50,
          GetPathwayDiagram("microgem", "Not a pathway") == "{}")
data.org <- "hsa"
cat("Microbial GEM:", length(mg$nodes), "boxes,", length(mg$edges), "lines\n")
stopifnot(GetPathwayDiagram("reactome", "Not a pathway") == "{}", GetPathwayDiagram("go_bp", "x") == "{}")
cat("test_pathway_maps: OK\n")
