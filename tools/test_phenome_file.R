# Phenome layer files (util_sheet_layer.R ReadPhenomeFile): samples or people in rows, numbers as typed, yes/no and
# categories as 0/1 columns, text/dates/IDs left out with a reason, the layer written as features x samples.
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_phenome_file.R
source("R/metadata_utils.R"); source("R/misc_utils.R"); source("R/util_sheet_layer.R"); source("R/multi_omics.R")   # .meta.all
.name.mismatch.hint <- function(...) ""
msg.vec <- character(0); AddErrMsg <- function(m) msg.vec <<- c(msg.vec, m)
set.seed(1)
smpl <- sprintf("S%02d_%s", rep(1:10, each = 2), c("BL", "6M"))
meta <- data.frame(Visit = factor(rep(c("BL", "6M"), 10)), Subject = factor(sprintf("P%02d", rep(1:10, each = 2))), row.names = smpl)
.get.rdt.set <- function() list(dataSet = list(meta.info = meta))
dir <- tempfile(); dir.create(dir); setwd(dir)
# per sample: labs as typed (one "<0.5", a unit, decimal commas), yes/no, 3 categories, an ID column, a date, mostly-missing
crp <- as.character(round(exp(rnorm(20, 1, 1)), 2)); crp[3] <- "<0.5"
labs <- data.frame(Sample = smpl, CRP = crp, Glucose = paste(rep(c(80, 95, 110, 125), 5), "mg/dL"),   # whole and repeated: still numbers
                   HbA1c = sub(".", ",", as.character(round(rnorm(20, 5.6, 0.3), 1)), fixed = TRUE),
                   Statin = rep(c("no", "yes"), 10), Diet = rep(c("omnivore", "vegetarian", "vegan", "omnivore"), 5),
                   Lab_ID = paste0("L", 1:20), Drawn = rep("2024-01-05", 20), Rare = c("1.2", rep("NA", 19)), check.names = FALSE)
write.csv(labs[c(20:1), ], "labs.csv", row.names = FALSE)   # row order differs from the metadata
stopifnot(ReadPhenomeFile("labs.csv", "labs_layer.csv") == 7)   # CRP, Glucose, HbA1c, Statin, 3 diet columns
out <- read.csv("labs_layer.csv", check.names = FALSE, row.names = 1)
stopifnot(identical(colnames(out), smpl), setequal(rownames(out), c("CRP", "Glucose", "HbA1c", "Statin", "Diet: omnivore", "Diet: vegetarian", "Diet: vegan")),
          !anyNA(out), abs(mean(unlist(out["Glucose", ]))) < 1e-8)
note <- setNames(vapply(phenome.report, `[[`, "", "note"), vapply(phenome.report, `[[`, "", "name"))
stopifnot(grepl("below a detection limit", note["CRP"]), grepl("unit mg/dL", note["Glucose"]), phenome.report[[2]]$kind == "number", grepl("decimal commas", note["HbA1c"]),
          note["Statin"] == "1 = yes", grepl("left out: a different entry", note["Lab_ID"]), grepl("^left out: give the days", note["Drawn"]),
          grepl("missing in more than half", note["Rare"]), identical(phenome.samples, c(20L, 20L)))
# per person, variables in rows: each sample of a person gets the person's answers; one person missing
q <- data.frame(Question = c("Exercise_h_week", "Smoker"), t(data.frame(row.names = sprintf("P%02d", 1:9), a = round(runif(9, 0, 10), 1), b = rep(c("never", "current", "never"), 3))), check.names = FALSE)
write.csv(q, "lifestyle.csv", row.names = FALSE)
stopifnot(ReadPhenomeFile("lifestyle.csv", "life_layer.csv") == 2)
out <- read.csv("life_layer.csv", check.names = FALSE, row.names = 1)
stopifnot(ncol(out) == 18, identical(unname(unlist(out[, "S01_BL"])), unname(unlist(out[, "S01_6M"]))), rownames(out)[2] == "Smoker: current")
# names that match nothing: a message, no layer
write.csv(data.frame(id = paste0("X", 1:5), v = 1:5), "bad.csv", row.names = FALSE)
stopifnot(ReadPhenomeFile("bad.csv", "bad_layer.csv") == 0, grepl("does not hold the sample names", tail(msg.vec, 1)))
stopifnot(IsSampleSheet("labs.csv") == 1, IsSampleSheet("lifestyle.csv") == 1, IsSampleSheet("bad.csv") == 0)
# numbers only (table = 1): sample IDs in the first column, even ones that look like gene symbols, are a phenome file;
# samples in the header are an omics table; people in the header still a phenome file
write.csv(data.frame(Sample = smpl, CRP = runif(20), Ferritin = runif(20)), "num_labs.csv", row.names = FALSE)
write.csv(data.frame(Gene = c("TP53", "CRP", "FTL"), matrix(runif(60), 3, dimnames = list(NULL, smpl)), check.names = FALSE), "genes.csv", row.names = FALSE)
write.csv(data.frame(Question = "Exercise_h_week", t(setNames(runif(10), sprintf("P%02d", 1:10))), check.names = FALSE), "num_people.csv", row.names = FALSE)
stopifnot(IsSampleSheet("num_labs.csv", 1) == 1, IsSampleSheet("genes.csv", 1) == 0, IsSampleSheet("genes.csv") == 1, IsSampleSheet("num_people.csv", 1) == 1)
cat("phenome file: ok\n")
