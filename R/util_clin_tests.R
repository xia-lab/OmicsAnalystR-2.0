##################################################
## R scripts for OmicsAnalyst
## Description: common clinical tests and the molecule each one measures, from the Ontology of Biological Attributes (OBA,
##   CC0; Stefancsik et al. 2023, Mamm Genome 34:364): the test's "amount of <molecule> in blood / blood serum / blood
##   plasma" term, its molecule a protein (PR, as genes: Entrez, human) or a chemical (ChEBI, as KEGG compounds); a test OBA
##   has no term for: EFO's "<test> measurement" when it is about one molecule. The 3D overview joins a clinical variable to
##   the omics features that are its molecule (.layered.assay, util_layered.R), so a lab CRP can be checked against the
##   measured CRP protein. Built by tools/build_clin_tests.R (do not edit the table by hand), checked by tools/test_clin_tests.R.
###################################################

# test: the name shown; syn: names as people write them ("|"-separated, compared after .clin.norm; ours); src: the OBA (or
# EFO) terms the molecule comes from; sym/entrez: its genes, ";"-separated; kegg: its compounds.
.clin.tests <- utils::read.table(sep = "\t", header = TRUE, quote = "", stringsAsFactors = FALSE, colClasses = "character", text = "
test\tsyn\tsrc\tsym\tentrez\tkegg
C-reactive protein\tcrp|hscrp|hs-crp|c-reactive protein|creactive protein\tOBA:2100406\tCRP\t1401\t
Ferritin\tferritin|ferr|serum ferritin\tOBA:2108926;OBA:2108928\tFTH1;FTL\t2495;2512\t
Fibrinogen\tfibrinogen|fib|fbg\tOBA:2051404;OBA:2100150\tFGA;FGB\t2243;2244\t
Procalcitonin\tprocalcitonin|pct\tOBA:2051872\tCALCA\t796\t
Albumin\talbumin|alb|serum albumin\tOBA:VT0000199\tALB\t213\t
Insulin\tinsulin|ins|fasting insulin\tOBA:VT0001560\tINS\t3630\t
Leptin\tleptin|lep\tOBA:VT0005667\tLEP\t3952\t
Adiponectin\tadiponectin|adipoq\tOBA:VT0010545\tADIPOQ\t9370\t
Interleukin 6\til6|il-6|interleukin 6|interleukin-6\tOBA:VT0008595\tIL6\t3569\t
Interleukin 10\til10|il-10|interleukin 10|interleukin-10\tOBA:VT0008590\tIL10\t3586\t
Interleukin 1 beta\til1b|il-1b|il1beta|il-1beta|interleukin 1 beta\tOBA:VT0008640\tIL1B\t3553\t
Interleukin 8\til8|il-8|cxcl8|interleukin 8\tOBA:2052935\tCXCL8\t3576\t
TNF alpha\ttnf|tnfa|tnf-a|tnf alpha|tnf-alpha\tOBA:2100413;OBA:2051979\tTNF\t7124\t
Interferon gamma\tifng|ifn-g|ifngamma|interferon gamma\tEFO:0008165\tIFNG\t3458\t
MCP-1\tmcp1|mcp-1|ccl2\tOBA:2100412;OBA:2052436\tCCL2\t6347\t
Soluble IL-2 receptor\tsil2r|sil-2r|il2ra|scd25\tOBA:2052365\tIL2RA\t3559\t
LPS-binding protein\tlbp|lps binding protein\tOBA:2052891\tLBP\t3929\t
Soluble CD14\tscd14|cd14\tOBA:2051158\tCD14\t929\t
Zonulin (pre-haptoglobin 2)\tzonulin\tOBA:2109163\tHP\t3240\t
Haptoglobin\thaptoglobin|hapt\tOBA:2109163\tHP\t3240\t
Troponin T\ttroponin t|tnt|hs-tnt|hstnt|ctnt\tOBA:2110809\tTNNT2\t7139\t
Troponin\ttroponin\tOBA:2110809\tTNNT2\t7139\t
BNP / NT-proBNP\tbnp|nt-probnp|ntprobnp|probnp\tOBA:2100274\tNPPB\t4879\t
Transferrin\ttransferrin|trf\tOBA:VT0010514\tTF\t7018\t
Soluble transferrin receptor\tstfr|soluble transferrin receptor\tOBA:2111678;OBA:2052911\tTFRC\t7037\t
Hepcidin\thepcidin\tOBA:2107793\tHAMP\t57817\t
Ceruloplasmin\tceruloplasmin\tOBA:2107788\tCP\t1356\t
Apolipoprotein A1\tapoa1|apo a1|apoa-1|apolipoprotein a1\tOBA:2108102\tAPOA1\t335\t
Apolipoprotein B\tapob|apo b|apolipoprotein b\tOBA:2051222\tAPOB\t338\t
Lipoprotein(a)\tlpa|lp(a)|lipoprotein a\tOBA:2051965\tLPA\t4018\t
Cystatin C\tcystatin c|cysc|cystatinc\tOBA:2100407\tCST3\t1471\t
Haemoglobin\themoglobin|haemoglobin|hb|hgb\tOBA:VT0001588\t\t\tC01708;C05781
GGT\tggt|gamma-gt|gammagt|gamma glutamyl transferase\tOBA:2051149;OBA:2052189\tGGT1\t2678\t
LDH\tldh|lactate dehydrogenase\tOBA:2109379\tLDHA\t3939\t
Amylase\tamylase|amy\tOBA:2051218\tAMY2A\t279\t
Lipase\tlipase\tOBA:2050828\tPNLIP\t5406\t
Calprotectin\tcalprotectin\tOBA:2110375;OBA:2110376\tS100A8;S100A9\t6279;6280\t
Myoglobin\tmyoglobin\tOBA:2052204\tMB\t4151\t
PSA\tpsa|prostate specific antigen\tOBA:2107953\tKLK3\t354\t
TSH\ttsh|thyrotropin\tOBA:2051084\tTSHB\t7252\t
Erythropoietin\tepo|erythropoietin\tOBA:2052445\tEPO\t2056\t
Complement C4\tc4|complement c4\tOBA:2108294;OBA:2108295\tC4A;C4B\t720;721\t
Serum amyloid A\tsaa|serum amyloid a\tOBA:2100155;OBA:2107792\tSAA2;SAA1\t6289;6288\t
Alpha-1 antitrypsin\ta1at|aat|alpha-1 antitrypsin|alpha1 antitrypsin\tOBA:2107789\tSERPINA1\t5265\t
Prealbumin\tprealbumin|transthyretin|ttr\tOBA:2051821\tTTR\t7276\t
IGF-1\tigf1|igf-1\tOBA:2109284\tIGF1\t3479\t
SHBG\tshbg\tOBA:2100410\tSHBG\t6462\t
GDF-15\tgdf15|gdf-15\tOBA:2051094\tGDF15\t9518\t
FGF-21\tfgf21|fgf-21\tOBA:2052593\tFGF21\t26291\t
HDL cholesterol\thdl|hdl-c|hdlc|hdl cholesterol\tOBA:VT0000180;OBA:2108102\tAPOA1\t335\tC00187
LDL cholesterol\tldl|ldl-c|ldlc|ldl cholesterol\tOBA:VT0000180;OBA:2051222\tAPOB\t338\tC00187
Glucose\tglucose|glu|fasting glucose|blood glucose|fpg|hexose|hexoses|h1\tOBA:VT0000188\t\t\tC00031;C00293
Creatinine\tcreatinine|crea|creat\tOBA:VT0005328\t\t\tC00791
Lactate\tlactate|lactic acid|l-lactate\tOBA:VT0010616\t\t\tC00256;C00186;C01432
Cholesterol\tcholesterol|total cholesterol|tc|chol\tOBA:VT0000180\t\t\tC00187
Urea\turea|bun|blood urea nitrogen\tOBA:VT0005265\t\t\tC00086
Uric acid\turic acid|urate|ua\tOBA:VT0010302\t\t\tC00366
Bilirubin\tbilirubin|total bilirubin|tbil|bili\tOBA:VT0001569\t\t\tC00486
Calcium\tcalcium|ca\tOBA:VT0001562\t\t\tC00076
Sodium\tsodium|na\tOBA:VT0001776\t\t\tC01330
Potassium\tpotassium|k\tOBA:VT0002668\t\t\tC00238
Magnesium\tmagnesium|mg\tOBA:VT0001771\t\t\tC00305
Bicarbonate\tbicarbonate|hco3\tOBA:VT0003015\t\t\tC00288
Homocysteine\thomocysteine|hcy\tOBA:VT0006076\t\t\tC05330;C00155
Ammonia\tammonia|nh3\tOBA:VT0005308\t\t\tC00014
Cortisol\tcortisol\tOBA:VT1000670\t\t\tC00735
Testosterone\ttestosterone\tOBA:VT0005180\t\t\tC00535
Estradiol\testradiol|e2\tOBA:VT0005183\t\t\tC00951;C02537
Progesterone\tprogesterone\tOBA:VT0005184\t\t\tC00410
Thyroxine\tt4|ft4|free t4|thyroxine\tOBA:VT0005475\t\t\tC01829
Triiodothyronine\tt3|ft3|free t3|triiodothyronine\tOBA:VT0005476\t\t\tC02465
Iron\tiron|serum iron|fe\tOBA:VT0004152\t\t\tC00023
");

# A name as compared: lower case, letters and digits only ("hs-CRP" -> "hscrp", "IL-6" -> "il6").
.clin.norm <- function(x) gsub("[^a-z0-9]", "", tolower(x));

# The tests a clinical variable is, by its name as the app may show it: "CRP_log2" (log2 by the reader), "BMI, -Waist"
# (merged columns of the 3D overview's clinical plane, a member negated), "Statin: yes" (a 0/1 column of a phenome file).
# A list with, per name, the matching rows of .clin.tests (integer(0) for none).
.clin.test.of <- function(nms){
  syn <- strsplit(.clin.tests$syn, "|", fixed = TRUE);
  key <- stats::setNames(rep(seq_along(syn), lengths(syn)), .clin.norm(unlist(syn)));
  key <- key[!duplicated(names(key))];
  lapply(as.character(nms), function(nm){
    parts <- sub(":.*$", "", sub("_log2$", "", sub("^-", "", trimws(strsplit(nm, ",", fixed = TRUE)[[1]]))));
    unique(unname(stats::na.omit(key[.clin.norm(parts)])));
  });
}
