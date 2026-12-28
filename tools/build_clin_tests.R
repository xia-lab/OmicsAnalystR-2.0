# Clinical tests -> the molecule each measures, from the Ontology of Biological Attributes (OBA, CC0; Stefancsik et al. 2023,
# Mamm Genome 34:364): its "amount of <entity> in blood | blood serum | blood plasma" terms (the entity_attribute_location
# design pattern), the entity a protein (PR -> human UniProt -> Entrez: PR's promapping.txt and org.Hs.eg.db) or a chemical
# (ChEBI -> KEGG, tools/chebi_kegg.R). A test OBA has no term for: EFO's "<test> measurement" when it is about one protein
# or chemical (IAO 'is about'). Neither: the test is left out. The tests' names and the names people type for them stay
# ours (R/util_clin_tests.R); the molecule and the term it comes from are the ontologies'. Rewrites that file's table.
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/build_clin_tests.R
suppressMessages({ library(jsonlite) })
options(timeout = 900)
`%||%` <- function(a, b) if(is.null(a)) b else a
source("R/util_clin_tests.R"); T0 <- .clin.tests
norm <- .clin.norm
OBA <- "https://raw.githubusercontent.com/obophenotype/bio-attribute-ontology/master/src/patterns/data/default/entity_attribute_location.tsv"
PRM <- "https://proconsortium.org/download/current/promapping.txt"
OLS <- "https://www.ebi.ac.uk/ols4/api/"
dl <- function(u){   # curl, resumed (the servers drop connections now and then), kept in the R user cache (one download per file)
  d <- file.path(tools::R_user_dir("OmicsAnalystR", "cache"), "build_clin_tests"); dir.create(d, recursive = TRUE, showWarnings = FALSE)
  p <- file.path(d, basename(u)); if(file.exists(p) && file.size(p) > 1e5) return(p)
  for(k in 1:8) if(system2("curl", c("-s", "-L", "-C", "-", "--retry", "3", "-o", p, u)) == 0) break
  p
}

# OBA: amounts in blood, serum or plasma, of a protein or a chemical
eal <- utils::read.delim(dl(OBA), colClasses = "character", quote = "")
loc <- c("UBERON:0000178" = 1, "UBERON:0001977" = 2, "UBERON:0001969" = 3)   # blood first, then serum, plasma
eal <- eal[eal$attribute == "PATO:0000070" & eal$location %in% names(loc) & grepl("^(PR|CHEBI):", eal$entity), ];
eal$name <- ifelse(nzchar(eal$defined_class_name), eal$defined_class_name, eal$previous_label)
eal <- eal[order(eal$entity, loc[eal$location]), ]; eal <- eal[!duplicated(eal$entity), ]   # one term per entity: its blood one if any
cat("OBA amount terms in blood/serum/plasma:", nrow(eal), "entities\n")

# proteins: PR -> human UniProt -> Entrez and symbol
pm <- utils::read.delim(dl(PRM), header = FALSE, colClasses = "character", col.names = c("pr", "x", "rel"))
pm <- pm[startsWith(pm$x, "UniProtKB:") & pm$pr %in% eal$entity, ]
hu <- AnnotationDbi::keys(org.Hs.eg.db::org.Hs.eg.db, "UNIPROT")
pm$up <- sub("^UniProtKB:", "", sub("-[0-9]+$", "", pm$x)); pm <- pm[pm$up %in% hu, ]
up <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db::org.Hs.eg.db, unique(pm$up), c("ENTREZID", "SYMBOL"), "UNIPROT"))
pm <- merge(pm, up, by.x = "up", by.y = "UNIPROT")
gene <- lapply(split(pm[, c("ENTREZID", "SYMBOL")], pm$pr), function(d) d[!duplicated(d$ENTREZID), ])

# chemicals: ChEBI -> KEGG (with its conjugate acids/bases and tautomers)
for(f in c("relation.tsv.gz", "database_accession.tsv.gz")){   # ChEBI's FTP drops connections: curl, resumed until whole
  p <- file.path(tempdir(), f)
  for(k in 1:8) if(system2("curl", c("-s", "-C", "-", "--retry", "3", "-o", p, paste0("http://ftp.ebi.ac.uk/pub/databases/chebi/flat_files/", f))) == 0) break
}
cmp <- readRDS("../../data/compound_db.rds"); source("tools/chebi_kegg.R")
isa <- utils::read.delim(gzfile(file.path(tempdir(), "relation.tsv.gz")), colClasses = "character", quote = "")
isa <- isa[isa$relation_type_id == "5", c("init_id", "final_id")]   # 5: is a (relation_type.tsv)
# a chemical's KEGG ids (ChEBI's own links): its own and its kinds' two is_a levels down (OBA's glucose: D-glucose ->
# D-glucopyranose, KEGG's C00031; more than 6: a broad class, one level only). A class with none of its own (OBA's uric acid,
# estradiol, thyroxine): its kinds' whose KEGG name holds its name (17beta-estradiol's "Estradiol", not phosphoroselenoic
# acid for "phosphate"); none: its conjugate acid or base's (chebiKeg)
kn <- utils::read.delim("../../data/kegg_compound_id_name_map.tsv", colClasses = "character", header = FALSE)
kn <- stats::setNames(kn[[2]], kn[[1]])
keggOf <- function(i, nm){
  own <- function(ids) unique(acc$accession_number[acc$compound_id %in% ids])
  d1 <- isa$init_id[isa$final_id == i]; d2 <- isa$init_id[isa$final_id %in% d1]
  if(length(own(i))){ k <- own(c(i, d1, d2)); if(length(k) > 6) k <- own(c(i, d1)); return(k) }
  k <- own(c(d1, d2)); k <- k[vapply(k, function(x) grepl(norm(nm), norm(kn[x] %||% ""), fixed = TRUE), TRUE)]
  if(!length(k)) k <- unique(stats::na.omit(unlist(chebiKeg(i))))
  k
}
ch <- unique(sub("^CHEBI:", "", eal$entity[startsWith(eal$entity, "CHEBI:")]))
enm <- stats::setNames(eal$entity_name, eal$entity)
kegg <- stats::setNames(lapply(ch, function(i) keggOf(i, enm[[paste0("CHEBI:", i)]])), paste0("CHEBI:", ch))

molOf <- function(ent) {   # an entity's genes (data.frame ENTREZID, SYMBOL) and KEGG compounds
  list(g = do.call(rbind, gene[intersect(ent, names(gene))]), k = unique(unlist(kegg[intersect(ent, names(kegg))])))
}
# EFO: "<test> measurement" about one protein or chemical (not the generic protein, chemical entity or a process)
efo <- function(test){
  q <- utils::URLencode(paste(test, "measurement")); d <- tryCatch(fromJSON(paste0(OLS, "search?q=", q, "&ontology=efo&rows=5"))$response$docs, error = function(e) NULL)
  if(is.null(d) || !NROW(d)) return(NULL)
  d <- d[norm(d$label) == norm(paste(test, "measurement")), , drop = FALSE]
  if(!nrow(d)) return(NULL)
  e <- tryCatch(fromJSON(paste0(OLS, "v2/ontologies/efo/entities/", gsub("%", "%25", utils::URLencode(d$iri[1], reserved = TRUE), fixed = TRUE)), simplifyVector = FALSE), error = function(e) NULL)
  ab <- vapply(Filter(function(r) identical(r$property, "http://purl.obolibrary.org/obo/IAO_0000136") && is.character(r$value), e$relatedTo %||% list()), function(r) r$value, "")
  ent <- sub("_", ":", sub(".*/", "", ab)); ent <- ent[grepl("^(PR|CHEBI):", ent) & !ent %in% c("CHEBI:36080", "CHEBI:24431", "CHEBI:33695")]
  if(length(ent) != 1) return(NULL)
  list(id = d$obo_id[1], ent = ent)
}

rows <- list(); out <- character(0)
for(i in seq_len(nrow(T0))){
  t <- T0[i, ]; nm <- norm(c(sub("\\s*\\(.*\\)$", "", t$test), strsplit(t$syn, "|", fixed = TRUE)[[1]]))
  en <- norm(sub("\\s*\\(human\\)$", "", eal$entity_name))
  # by name: the entity is the test's molecule, or one of its chains ("ferritin light chain", "fibrinogen alpha chain")
  hit <- en %in% nm | vapply(en, function(x) any(startsWith(x, nm[nchar(nm) > 4]) & grepl("(alpha|beta|gamma|light|heavy)chain$", x)), TRUE)
  if(!any(hit)){   # else by the molecule we had: its protein's or compound's OBA term
    old <- strsplit(t$entrez, ";")[[1]]; ok <- strsplit(t$kegg, ";")[[1]]
    hit <- vapply(eal$entity, function(e) any(gene[[e]]$ENTREZID %in% old) || any(kegg[[e]] %in% ok), TRUE)
  }
  src <- character(0); m <- NULL
  if(any(hit)){ src <- eal$defined_class[hit]; m <- molOf(eal$entity[hit]) }
  if(is.null(m) || (!NROW(m$g) && !length(m$k))){   # OBA: none (or its molecule maps to no gene or compound): EFO
    f <- efo(sub("\\s*\\(.*\\)$", "", t$test)); src <- character(0)
    if(!is.null(f)){
      e <- f$ent
      if(startsWith(e, "PR:") && is.null(gene[[e]])){   # a protein OBA does not use: its human UniProt, as above
        x <- utils::read.delim(dl(PRM), header = FALSE, colClasses = "character", col.names = c("pr", "x", "rel"))
        x <- x[x$pr == e & startsWith(x$x, "UniProtKB:"), ]; u <- intersect(sub("^UniProtKB:", "", sub("-[0-9]+$", "", x$x)), hu)
        if(length(u)) gene[[e]] <- unique(suppressMessages(AnnotationDbi::select(org.Hs.eg.db::org.Hs.eg.db, u, c("ENTREZID", "SYMBOL"), "UNIPROT"))[, c("ENTREZID", "SYMBOL")])
      }
      if(startsWith(e, "CHEBI:") && is.null(kegg[[e]])) kegg[[e]] <- keggOf(sub("^CHEBI:", "", e), t$test)
      m <- molOf(e); if(NROW(m$g) || length(m$k)) src <- f$id
    }
  }
  if(!length(src)){ out <- c(out, t$test); next }
  g <- m$g; if(NROW(g)) g <- g[!duplicated(g$ENTREZID), ]
  rows[[length(rows) + 1]] <- data.frame(test = t$test, syn = t$syn, src = paste(src, collapse = ";"), sym = if(NROW(g)) paste(g$SYMBOL, collapse = ";") else "",
                                         entrez = if(NROW(g)) paste(g$ENTREZID, collapse = ";") else "", kegg = paste(m$k, collapse = ";"), stringsAsFactors = FALSE)
}
N <- do.call(rbind, rows)
cat("\n", nrow(N), "of", nrow(T0), "tests from the ontologies (", sum(startsWith(N$src, "OBA")), "OBA,", sum(startsWith(N$src, "EFO")), "EFO ); left out:", paste(out, collapse = ", "), "\n\n")
d <- merge(T0[, c("test", "sym", "kegg")], N[, c("test", "sym", "kegg", "src")], by = "test", suffixes = c(".old", ".new"))
d <- d[d$sym.old != d$sym.new | d$kegg.old != d$kegg.new, ]
if(nrow(d)){ cat("Changed from our curation:\n"); print(d, row.names = FALSE) }
cat("\nChemical tests:\n")
for(i in which(nzchar(N$kegg))) cat(sprintf("  %-22s %s\n", N$test[i], paste(vapply(strsplit(N$kegg[i], ";")[[1]], function(k) paste0(k, " ", kn[k] %||% "?"), ""), collapse = " | ")))

# the table in R/util_clin_tests.R, rewritten
f <- "R/util_clin_tests.R"; s <- readLines(f)
a <- grep('text = "$', s); b <- which(s %in% c('")', '");'))[1]
stopifnot(length(a) == 1, b > a)
tab <- c("test\\tsyn\\tsrc\\tsym\\tentrez\\tkegg", apply(N, 1, function(r) paste(r, collapse = "\\t")))
writeLines(c(s[seq_len(a)], tab, s[b:length(s)]), f)
cat("\nwrote", f, "\n")
