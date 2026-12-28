# util_wikipathways.R: the 3D overview's Pathway plane. A small GPML 2013a diagram is parsed (boxes, a compartment, a
# label, an elbow arrow, a complex) and its boxes matched to the layers' features: a gene by its NCBI Gene ID, another by
# its name (no Xref), a metabolite through the compound table (HMDB -> KEGG), one by its name in a layer named by
# compounds; a microbiome layer gets nothing. No network: the GPML is written here, the data sets are stand-ins.
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_wikipathways.R
source("R/util_wikipathways.R")
.oa.lib.file <- function(rel) file.path(Sys.getenv("OA_LIB", "../../data"), rel)
data.org <- "hsa"
doGeneIDMapping <- function(q, org, type) unname(c(HK1 = "3098", GCK = "2645")[q])   # the symbol table, for two genes
f <- tempfile(fileext = ".gpml")
writeLines('<?xml version="1.0" encoding="UTF-8"?>
<Pathway xmlns="http://pathvisio.org/GPML/2013a" Name="Test" Organism="Homo sapiens">
  <Graphics BoardWidth="400.0" BoardHeight="300.0" />
  <DataNode TextLabel="Glucose" GraphId="a" Type="Metabolite"><Graphics CenterX="100" CenterY="40" Width="80" Height="20" Color="0000ff" /><Xref Database="HMDB" ID="HMDB0000122" /></DataNode>
  <DataNode TextLabel="Lactate" GraphId="b" Type="Metabolite"><Graphics CenterX="100" CenterY="200" Width="80" Height="20" /><Xref Database="" ID="" /></DataNode>
  <DataNode TextLabel="HK1" GraphId="c" Type="GeneProduct" GroupRef="g1"><Graphics CenterX="220" CenterY="100" Width="60" Height="20" /><Xref Database="Entrez Gene" ID="3098" /></DataNode>
  <DataNode TextLabel="GCK" GraphId="d" Type="GeneProduct" GroupRef="g1"><Graphics CenterX="220" CenterY="120" Width="60" Height="20" /><Xref Database="" ID="" /></DataNode>
  <DataNode TextLabel="TCA cycle" GraphId="e" Type="Pathway"><Graphics CenterX="300" CenterY="250" Width="90" Height="25" ShapeType="RoundedRectangle" Color="14961e" /><Xref Database="WikiPathways" ID="WP78" /></DataNode>
  <Interaction GraphId="i1"><Graphics LineThickness="1.0" ConnectorType="Elbow"><Point X="100" Y="50" GraphRef="a" RelX="0.0" RelY="1.0" /><Point X="100" Y="190" GraphRef="b" RelX="0.0" RelY="-1.0" ArrowHead="mim-conversion" /></Graphics><Xref Database="" ID="" /></Interaction>
  <Label TextLabel="Cytosol" GraphId="l1"><Graphics CenterX="350" CenterY="20" Width="80" Height="20" FontWeight="Bold" FontSize="14" Color="999999" /></Label>
  <Shape GraphId="s1"><Attribute Key="org.pathvisio.DoubleLineProperty" Value="Double" /><Graphics CenterX="200" CenterY="150" Width="380" Height="280" ShapeType="RoundedRectangle" LineThickness="3.0" Color="c0c0c0" Rotation="0.0" /></Shape>
  <Group GroupId="g1" GraphId="gg" Style="Complex" />
</Pathway>', f)
p <- .wp.parse(f)
stopifnot(p$w == 400, nrow(p$nodes) == 5, identical(p$nodes$type[3], "GeneProduct"), p$nodes$x[1] == 100,
          nrow(p$shapes) == 1, p$shapes$double, identical(p$labels$text, "Cytosol"), p$labels$bold,
          length(p$edges) == 1, p$edges[[1]]$elbow, identical(p$edges[[1]]$head, "mim-conversion"), !p$edges[[1]]$h0,
          identical(p$complexes, "g1"), identical(p$nodes$g[3], "g1"))
# three data sets: genes by Entrez, metabolites by KEGG ID or by name (Lactate), and a microbiome layer
mdata.all <- c(rna.csv = 1, met.csv = 1, mic.csv = 1, off.csv = 0)
sets <- list(rna.csv = list(type = "rna_b", ids = c("3098", "2645", "7157")), met.csv = list(type = "met_t", ids = c("C00031", "lactate")),
             mic.csv = list(type = "mic_m", ids = c("Blautia", "3098")))
readDataset <- function(nm) list(type = sets[[nm]]$type, data.proc = matrix(0, length(sets[[nm]]$ids), 2, dimnames = list(sets[[nm]]$ids, NULL)))
m <- .wp.match(p$nodes)
print(m)
stopifnot(identical(m[[1]]$id, "C00031"), identical(m[[1]]$f, "met.csv"),     # HMDB0000122 -> C00031 (compound table)
          identical(m[[2]]$id, "lactate"),                                     # no Xref: by its name, case aside
          identical(m[[3]]$id, "3098"), identical(m[[3]]$f, "rna.csv"),        # NCBI Gene, not in the microbiome layer
          identical(m[[4]]$id, "2645"),                                        # no Xref: its name as a symbol
          nrow(m[[5]]) == 0)                                                    # a pathway box: nothing
cat("wikipathways ok\n")
