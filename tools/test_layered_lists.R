# The 3D overview's lists beside the tables (util_layered.R .layered.lists): a metabolite table whose glycolysis compounds
# load high on factor 1, and three lists none of whose items is measured. Glycolysis enzymes reach those compounds through
# KEGG's enzyme-compound links and lean to factor 1's high end (not factor 2's) against random gene lists reaching as
# many compounds; random genes lean nowhere; microbes reach nothing (no links), so get no test.
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_layered_lists.R
source("R/util_kg.R"); source("R/data_utils.R"); source("R/util_list_tests.R"); source("R/util_layered.R")
lib.path <- paste0(normalizePath("../../data"), "/"); .init.sqlite.path()
set.seed(7)
glyc <- c("C00031", "C00668", "C05345", "C05378", "C00118", "C00111", "C00197", "C00631", "C00074", "C00022", "C00186")
met <- .lt.pairs("met", "hsa")
other <- sample(setdiff(unique(met$x), glyc), 300)
ids <- c(glyc, other)
L <- cbind(c(rnorm(length(glyc), 2), rnorm(length(other))), rnorm(length(ids)))
subs <- list(met = list(ids = ids, label = met$xl[match(ids, met$x)], L = L))
enz <- c(HK2 = "3099", GPI = "2821", PFKM = "5213", ALDOA = "226", TPI1 = "7167", GAPDH = "2597", PGK1 = "5230", ENO1 = "2023", PKM = "5315", LDHA = "3939")
rnd <- sample(setdiff(unique(met$g), enz), 10)
lst <- c(rep("Enzymes", 10), rep("Random", 10), rep("Microbes", 2))
typ <- c(rep("gene", 20), rep("mic", 2))
forms <- c(paste(enz, enz, names(enz), "", sep = "\t"), paste(rnd, rnd, "", "", sep = "\t"), "Bacteroides\t\t\t", "Prevotella\t\t\t")
t0 <- Sys.time()
x <- .layered.lists(lst, typ, forms, subs, "hsa")
cat("in", format(Sys.time() - t0), "\n")
for (l in x$lists) cat(l$name, ": reached", l$reached, "| measured", sum(vapply(l$items, function(i) length(i$m) > 0, TRUE)),
                       "| z", if (is.null(l$factors)) "-" else vapply(l$factors, function(f) sprintf("%.2f (FDR %.3g)", f$z, f$fdr), ""), "\n")
e <- x$lists[[1]]; r <- x$lists[[2]]; m <- x$lists[[3]]
stopifnot(e$reached >= 8, all(vapply(e$items, function(i) length(i$m) == 0, TRUE)),   # nothing measured: reached through the links
          e$factors[[1]]$z >= 2, e$factors[[1]]$fdr < 0.05, abs(e$factors[[2]]$z) < 2,
          all(unlist(lapply(e$items, function(i) vapply(i$r, function(z) z[[3]], ""))) == "met"),
          is.null(r$factors) || r$factors[[1]]$fdr > 0.05,
          m$reached == 0, is.null(m$factors),
          all(x$ids$met %in% ids), "C00031" %in% x$ids$met)
t0 <- Sys.time(); y <- .layered.lists(lst, typ, forms, subs, "hsa"); stopifnot(identical(x, y), Sys.time() - t0 < 1)   # kept

# microbes beside a metabolite and a genus table: species of Alistipes and Odoribacter, none measured, reach the metabolites
# stool studies link to their genera (Muller 2022, the overview's lines) and lean with them to factor 1's high end (the
# other genera's metabolites none); a
# species whose genus is measured reaches that genus; a measured genus is measured
mm <- .layered.micmet.ref()$pairs; mk <- unique(mm$k[mm$g %in% c("Alistipes", "Odoribacter") & grepl("^C[0-9]{5}$", mm$k)])
mo <- setdiff(unique(mm$k[grepl("^C[0-9]{5}$", mm$k)]), mk)   # the other genera's: no lean
mids <- c(mk, mo, sample(setdiff(unique(met$x), mm$k), 300)); gen <- c("Bacteroides", "Prevotella", "Roseburia", "Blautia", "Alistipes")
subs2 <- list(met = list(ids = mids, label = met$xl[match(mids, met$x)], L = cbind(c(rnorm(length(mk), 2), rnorm(length(mo) + 300)), rnorm(length(mids)))),
              mic = list(ids = paste0("k__Bacteria;g__", gen), label = gen, L = matrix(rnorm(2 * length(gen)), ncol = 2)))
sp <- c("Alistipes_putredinis", "Alistipes_shahii", "Alistipes_onderdonkii", "Odoribacter_splanchnicus", "Prevotella")
z <- .layered.lists(rep("Microbes", 5), rep("mic", 5), paste(sp, sub("_", " ", sp), "", "", sep = "\t"), subs2, "hsa", types = c("met_t", "mic_m"))$lists[[1]]
cat("microbes: reached", z$reached, "| z", vapply(z$factors, function(f) sprintf("%.2f (FDR %.3g)", f$z, f$fdr), ""), "\n")
how <- function(i) unique(vapply(z$items[[i]]$r, function(v) v[[3]], ""))
stopifnot(z$reached >= length(mk), z$factors[[1]]$z >= 2, z$factors[[1]]$fdr < 0.05, abs(z$factors[[2]]$z) < 2,
          setequal(how(1), c("micmet", "genus")), identical(how(4), "micmet"), length(z$items[[5]]$m) == 1,
          is.null(.layered.lists("M", "mic", "Alistipes\t\t\t", subs2, "hsa")$lists[[1]]$factors))   # no layer types: no links
cat("ok\n")
