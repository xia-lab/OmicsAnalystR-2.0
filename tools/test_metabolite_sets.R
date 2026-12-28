## Self-check of the metabolite and lipid set libraries on the factor summary, clusters, lasso and differential network
## (.fa.set.libs -> .fa.met.keys / .fa.msea.lib / .fa.lipid.libs, util_factor_atlas.R; lipid names: .oa.lipid.parse;
## library from tools/build_msea_sets.R): lipid shorthand, make.names and Biocrates names are read, other
## metabolite names are not; a metabolite layer gets MetaboAnalyst's libraries keyed by KEGG else HMDB id; a lipid layer
## gets the lipid classes (its default), chain lengths and double bonds; a factor that one lipid class follows names that
## class, a random score names none. Rscript tools/test_metabolite_sets.R (from OmicsAnalystR/)
source("R/util_factor_atlas.R")
lib.path <- "../../data/"; .oa.lib.file <- function(rel) paste0(lib.path, rel)
ex <- function(f) read.csv(paste0(lib.path, "test/", f, ".csv"), check.names = FALSE)[[1]]

# names
p <- .oa.lipid.parse(c("PC.O.16.0.0.18.1.0", "TAG.52.2.0", "Cer.40.1.2", "PC(16:0_18:1(9Z))", "PE(P-18:0/20:4)", "SM d34:1",
                       "LysoPC(16:0/0:0)", "TG 52:2 [M+NH4]+", "PC aa C36:2", "PC ae C30:1", "lysoPC a C16:0", "SM C24:1", "C16:1",
                       "C3-DC (C4-OH)", "C14:1-OH", "Carnitine", "L-alanine", "HMDB0000001", "C5:1-DC", "C00583", "C05984"))
stopifnot(identical(p$name[1:13], c("PC O-16:0/18:1", "TG 52:2", "Cer 40:1;O2", "PC 16:0_18:1", "PE P-18:0/20:4", "SM 34:1;O2", "LPC 16:0",
                                    "TG 52:2", "PC 36:2", "PC O-30:1", "LPC 16:0", "SM 42:2;O2", "CAR 16:1")),
          identical(p$class[c(1, 5, 10)], c("PC O-", "PE P-", "PC O-")), all(is.na(p$name[14:21])),
          p$carbons[1] == 34, p$dbonds[5] == 4, p$ox[3] == 2, p$category[2] == "Glycerolipids")

# MetaboAnalyst's libraries: members keyed as the measured metabolites are
M <- .fa.msea.lib()
stopifnot(identical(names(M), .fa.msea.keep), !any(c("RaMP pathways", "Diseases (blood)", "Chemical sub classes") %in% names(M)),   # 4 of its 19 offered
          all(grepl("^(C[0-9]{5}|HMDB[0-9]{7})$", unlist(M[["SMPDB pathways"]]))))
stopifnot(identical(.fa.met.keys(c("C00031", "HMDB0000122", "HMDB00122", "Glucose", "L-Alanine", "HMDB9999999", "no such thing")),
                    c("C00031", "C00031", "C00031", "C00031", "C00041", "HMDB9999999", NA)))

# a polar metabolite layer (COVID): KEGG first, then MetaboAnalyst's; no lipid sets
s <- .fa.set.libs(ex("covid_met"), "hsa")
stopifnot(s$kind == "met", is.null(s$default), names(s$libs)[1] == "KEGG", "SMPDB pathways" %in% names(s$libs),
          !"Lipid classes" %in% names(s$libs), mean(!is.na(s$key)) > 0.6)
big <- vapply(s$libs, function(l) sum(lengths(lapply(l, intersect, s$key)) >= 5), 0)
cat("COVID metabolites, sets with 5+ measured:", paste(names(big), big, collapse = "; "), "\n")
stopifnot(big[["Chemical main classes"]] >= 1, big[["SMPDB pathways"]] >= 1)

s <- .fa.set.libs(.fa.met.keys(ex("covid_met")), "hsa")   # ids as after annotation: KEGG ids where matched
stopifnot(s$kind == "met", is.null(s$default), !"Lipid classes" %in% names(s$libs))

# lipid layers: islets (make.names) and weight loss (Biocrates); lipid classes are the default
for(f in c("normalized_lipids", "wl_met")){
  ids <- ex(f); s <- .fa.set.libs(ids, "hsa")
  stopifnot(s$kind == "met", identical(s$default, "Lipid classes"), all(c("Lipid classes", "Lipid chain length", "Lipid double bonds") %in% names(s$libs)),
            !anyDuplicated(s$key[!is.na(s$key)]))
  cat(f, ": lipid classes", paste(names(s$libs[["Lipid classes"]]), lengths(s$libs[["Lipid classes"]]), collapse = ", "), "\n")
}
ids <- ex("normalized_lipids"); s <- .fa.set.libs(ids, "hsa"); stopifnot(sum(!is.na(s$key)) == 116, lengths(s$libs[["Lipid classes"]])[["TG"]] == 29)
av <- .fa.libs.avail(list(list(ids = ids)), "hsa")
stopifnot(av$perLayer[[1]]$default == "Lipid classes", match("Lipid classes", av$libs) < match("SMPDB pathways", av$libs))

# a factor that the TGs follow names TG at the high end; a random one names nothing
set.seed(1)
n <- 40; X <- matrix(rnorm(116 * n), 116, dimnames = list(s$key, paste0("s", 1:n)))
tg <- s$key %in% s$libs[["Lipid classes"]][["TG"]]
sc <- rnorm(n); X[tg, ] <- X[tg, ] + outer(rep(1, sum(tg)), 1.5 * sc)
r <- .fa.perm.sets(X, sc, s$libs[["Lipid classes"]], minSize = 5, maxSize = 500, B = 500, nShow = 5,
                   lab = stats::setNames(ids, s$key), orig = stats::setNames(ids, s$key))$res
top <- r[r$side == "pos", ][order(r$p[r$side == "pos"]), ][1, ]
stopifnot(top$term == "TG", top$p < 0.01)
r0 <- .fa.perm.sets(X, rnorm(n), s$libs[["Lipid classes"]], minSize = 5, maxSize = 500, B = 500, nShow = 5,
                    lab = stats::setNames(ids, s$key), orig = stats::setNames(ids, s$key))$res
stopifnot(min(stats::p.adjust(r0$p, "BH")) > 0.05)

# the viewers' menus: codes; sets on the measured metabolites of the session's metabolite layers, or with none (a pasted
# list) the whole MetaboAnalyst library
stopifnot(.fa.met.code.label("msea_smpdb_pathway") == "SMPDB pathways", .fa.met.code.label("msea_kegg_gutbac") == "Gut bacteria pathways", is.na(.fa.met.code.label("msea_kegg_gutbachsa")),   # one not offered
          .fa.met.code.label("lipid_db") == "Lipid double bonds", is.na(.fa.met.code.label("keggm")), is.na(.fa.met.code.label("msea_nothing")))
data.org <- "hsa"; mdata.all <- list(lip = 1, rna = 1, cov = 1)
readDataset <- function(nm) switch(nm, lip = list(type = "met_t", enrich_ids = stats::setNames(ids, ids)), rna = list(type = "rna_b", enrich_ids = c(a = "1")),
                                   cov = list(type = "met_u", enrich_ids = stats::setNames(ex("covid_met"), ex("covid_met"))))
m <- .fa.met.measured("lipid_class"); stopifnot(length(m$key) == 116, setequal(unlist(m$sets), m$key), length(m$sets$TG) == 29)
m <- .fa.met.measured("msea_main_class"); stopifnot(all(unlist(m$sets) %in% m$key), "C00031" %in% m$key || length(m$key) > 20)
rm(mdata.all); m <- .fa.met.measured("msea_smpdb_pathway")
stopifnot(length(m$key) == 0, identical(m$sets, .fa.msea.lib()[["SMPDB pathways"]]), length(.fa.met.measured("lipid_class")$sets) == 0)
# the knowledge network: a lipid species as its class's KEGG compound (acylcarnitines by species), other names none
stopifnot(identical(.oa.lipid.kegg(c("PC 34:1", "PC.O.16.0.0.18.1.0", "TG(16:0/18:1/18:1)", "PC aa C36:2", "lysoPC a C16:0", "SM C24:1",
                                     "PE(P-18:0/20:4)", "C2", "C16", "C14:1", "L-alanine", "C00583")),
                    c("C00157", "C05212", "C00422", "C00157", "C04230", "C00550", "C04756", "C02571", "C02990", NA, NA, NA)))
stopifnot(mean(!is.na(.oa.lipid.kegg(ex("normalized_lipids")))) == 1)
cat("test_metabolite_sets: all checks passed\n")
