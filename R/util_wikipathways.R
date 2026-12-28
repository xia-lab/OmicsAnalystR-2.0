##################################################
## R script for OmicsAnalyst
## Description: WikiPathways diagrams for the 3D overview's Pathway plane (overview3d.js): the organism's pathways, and
##   one pathway's drawing (GPML 2013a: boxes, shapes, labels, arrows) with each gene or metabolite box matched to the
##   features of the layers. WikiPathways is CC0: the files are downloaded when first asked for and kept in the R cache.
##   KEGG maps are not drawn here (the KEGG pathway viewer has its own).
###################################################

# WikiPathways' species per organism code (data.org)
.wp.species <- c(hsa = "Homo sapiens", mmu = "Mus musculus", rno = "Rattus norvegicus", dre = "Danio rerio", dme = "Drosophila melanogaster",
                 cel = "Caenorhabditis elegans", sce = "Saccharomyces cerevisiae", ath = "Arabidopsis thaliana", bta = "Bos taurus", gga = "Gallus gallus");
.wp.org <- function() if(exists("data.org") && !is.null(data.org) && !is.na(data.org)) data.org else "hsa";

# a file from WikiPathways, kept in the R cache; the list again after a month, a diagram per revision (its name); an old copy
# when the site cannot be reached
.wp.file <- function(rel, url, days = Inf){
  f <- file.path(tools::R_user_dir("OmicsAnalystR", "cache"), "wikipathways", rel);
  if(file.exists(f) && difftime(Sys.time(), file.mtime(f), units = "days") < days) return(f);
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE);
  tmp <- paste0(f, ".part");
  ok <- tryCatch(utils::download.file(url, tmp, quiet = TRUE, mode = "wb") == 0, error = function(e) FALSE, warning = function(w) FALSE);
  if(ok) file.rename(tmp, f) else if(!file.exists(f)) stop("WikiPathways could not be reached");
  f;
}

# the organism's pathways: data.frame(id, name, revision), by name
.wp.list <- function(org = .wp.org()){
  sp <- .wp.species[org];
  if(is.na(sp)) return(data.frame(id = character(0), name = character(0), revision = character(0)));
  L <- jsonlite::fromJSON(.wp.file("listPathways.json", "https://www.wikipathways.org/json/listPathways.json", 30), simplifyVector = FALSE);
  o <- Filter(function(x) gsub("_", " ", x$latin) == sp, L$organisms);
  p <- if(length(o)) o[[1]]$pathways else list();
  x <- data.frame(id = vapply(p, function(q) as.character(q$id), ""), name = vapply(p, function(q) as.character(q$name %||% ""), ""),
                  revision = vapply(p, function(q) as.character(q$revision %||% ""), ""), stringsAsFactors = FALSE);
  x[order(tolower(x$name)), , drop = FALSE];
}

# JSON [[id, name], ...] for the page's search box; [] for an organism WikiPathways lacks
GetWikiPathwayList <- function(){
  x <- .wp.list();
  as.character(jsonlite::toJSON(unname(mapply(c, x$id, x$name, SIMPLIFY = FALSE, USE.NAMES = FALSE))));
}

# a GPML 2013a file as tables of what is drawn, in its own units (BoardWidth x BoardHeight). nodes: the boxes (DataNode:
# label, type, group, centre, size, shape, colour, font, Xref); shapes (compartments, frames), labels (text), edges (the
# Interactions' points, end marker, connector, colour, width, dash, which side the line leaves), complexes (GroupIds)
.wp.parse <- function(f){
  x <- xml2::read_xml(f); xml2::xml_ns_strip(x);
  at <- function(n, a) xml2::xml_attr(n, a);
  num <- function(n, a, d = NA_real_){ v <- suppressWarnings(as.numeric(at(n, a))); v[is.na(v)] <- d; v };
  box <- function(n){
    g <- xml2::xml_find_first(n, "Graphics");
    data.frame(x = num(g, "CenterX"), y = num(g, "CenterY"), w = num(g, "Width", 0), h = num(g, "Height", 0), shape = at(g, "ShapeType"),
               color = at(g, "Color"), fill = at(g, "FillColor"), fs = num(g, "FontSize", 12), bold = at(g, "FontWeight") %in% "Bold",
               lw = num(g, "LineThickness", 1), rot = num(g, "Rotation", 0), align = at(g, "Align"), stringsAsFactors = FALSE);
  };
  b <- xml2::xml_find_first(x, "/Pathway/Graphics");
  dn <- xml2::xml_find_all(x, "/Pathway/DataNode"); xr <- xml2::xml_find_first(dn, "Xref");
  nodes <- cbind(data.frame(label = at(dn, "TextLabel"), type = at(dn, "Type"), g = at(dn, "GroupRef"), db = at(xr, "Database"),
                            xid = trimws(at(xr, "ID")), stringsAsFactors = FALSE), box(dn));
  if(nrow(nodes) && all(is.na(nodes$x))) stop("This diagram is in a GPML format the viewer does not read");
  sh <- xml2::xml_find_all(x, "/Pathway/Shape");
  shapes <- cbind(box(sh), double = vapply(sh, function(s) length(xml2::xml_find_all(s, "Attribute[@Key='org.pathvisio.DoubleLineProperty']")) > 0, TRUE));
  lb <- xml2::xml_find_all(x, "/Pathway/Label");
  labels <- cbind(data.frame(text = at(lb, "TextLabel"), stringsAsFactors = FALSE), box(lb));
  gr <- xml2::xml_find_all(x, "/Pathway/Group");
  edges <- lapply(xml2::xml_find_all(x, "/Pathway/Interaction"), function(e){
    g <- xml2::xml_find_first(e, "Graphics"); p <- xml2::xml_find_all(g, "Point");
    if(length(p) < 2) return(NULL);
    heads <- at(p, "ArrowHead");
    list(pts = unname(cbind(num(p, "X"), num(p, "Y"))), head = heads[length(heads)] %||% NA, tail = heads[1], color = at(g, "Color"),
         lw = num(g, "LineThickness", 1), dash = at(g, "LineStyle") %in% "Broken", elbow = at(g, "ConnectorType") %in% "Elbow",
         h0 = abs(num(p[1], "RelX", 0)) == 1);   # leaves its start box sideways: an elbow goes across first
  });
  list(w = num(b, "BoardWidth", 800), h = num(b, "BoardHeight", 600), nodes = nodes, shapes = shapes, labels = labels,
       complexes = at(gr, "GroupId")[at(gr, "Style") %in% "Complex"], edges = Filter(Negate(is.null), edges));
}

# each box's features: list (per node) of data.frame(f = data file, id = the feature's row name). Genes, proteins and RNAs
# to Entrez (their Xref: NCBI Gene, Ensembl, UniProt, else the box's name as a symbol), in the gene layers; metabolites
# through the compound table (KEGG, HMDB, ChEBI, PubChem, else the name) to KEGG, the ID itself or the name, in the
# metabolite layers
.wp.match <- function(nodes, org = .wp.org(), feats = NULL){   # feats: data.frame(f, id, key) matched instead of the data files' (a meta-analysis)
  n <- nrow(nodes); out <- rep(list(data.frame(f = character(0), id = character(0))), n);
  if(!n) return(out);
  gene <- nodes$type %in% c("GeneProduct", "Protein", "Rna"); met <- nodes$type %in% "Metabolite";
  db <- tolower(ifelse(is.na(nodes$db), "", nodes$db)); xid <- ifelse(is.na(nodes$xid), "", nodes$xid);
  entrez <- rep(NA_character_, n);
  i <- gene & db %in% c("entrez gene", "ncbi gene") & grepl("^[0-9]+$", xid); entrez[i] <- xid[i];
  for(t in list(c("ensembl", "embl_gene"), c("uniprot-trembl", "uniprot"), c("uniprot-swissprot", "uniprot"), c("uniprot", "uniprot"), c("hgnc", "symbol"))){
    i <- gene & is.na(entrez) & db == t[1] & nzchar(xid);
    if(any(i)) entrez[i] <- tryCatch(as.character(doGeneIDMapping(xid[i], org, t[2])), error = function(e) NA);
  }
  i <- gene & is.na(entrez) & !is.na(nodes$label);
  if(any(i)) entrez[i] <- tryCatch(as.character(doGeneIDMapping(trimws(nodes$label[i]), org, "symbol")), error = function(e) NA);
  kegg <- rep(NA_character_, n);
  if(any(met)){
    cdb <- readRDS(.oa.lib.file("compound_db.rds"));
    hm <- function(v) sub("^HMDB0*", "", toupper(v));
    look <- function(col, v) as.character(cdb$kegg_id)[match(v, as.character(col))];
    i <- met & db == "kegg compound"; kegg[i] <- xid[i];
    i <- met & is.na(kegg) & db == "hmdb"; kegg[i] <- look(hm(cdb$hmdb_id), hm(xid[i]));
    i <- met & is.na(kegg) & db == "chebi"; kegg[i] <- look(cdb$chebi_id, sub("^CHEBI:", "", toupper(xid[i])));
    i <- met & is.na(kegg) & db == "pubchem-compound"; kegg[i] <- look(cdb$pubchem_id, xid[i]);
    i <- met & is.na(kegg); kegg[i] <- look(tolower(cdb$name), tolower(trimws(nodes$label[i])));
  }
  if(!is.null(feats)){
    key <- ifelse(gene, entrez, kegg);
    for(j in which(!is.na(key))){ i <- which(feats$key == toupper(key[j])); if(length(i)) out[[j]] <- feats[i, setdiff(colnames(feats), "key"), drop = FALSE] }
    return(out);
  }
  for(nm in names(mdata.all)[mdata.all == 1]){
    ds <- readDataset(nm); rn <- rownames(ds$data.proc); low <- tolower(rn);
    if(grepl("^(met|lipid)", ds$type)){
      for(j in which(met)){
        k <- unique(c(match(kegg[j], rn), match(tolower(c(xid[j], trimws(nodes$label[j]))), low)));
        k <- k[!is.na(k)][1];
        if(!is.na(k)) out[[j]] <- rbind(out[[j]], data.frame(f = nm, id = rn[k]));
      }
    } else if(!grepl("^(mic|mirna)", ds$type)){
      for(j in which(gene & !is.na(entrez))) if(entrez[j] %in% rn) out[[j]] <- rbind(out[[j]], data.frame(f = nm, id = entrez[j]));
    }
  }
  out;
}

# one pathway for the Pathway plane: JSON {id, name, w, h, nodes, shapes, labels, edges, complexes}; each node's m: its
# features [{f, id}]. The features are kept in pathway.member.ids (per data file), so the layered data (GenerateLayeredJson)
# includes them and the page can draw them on their layers.
GetWikiPathway <- function(id, meta = FALSE){   # meta: a meta-analysis (GetPathwayDiagram)
  L <- .wp.list(); r <- L[L$id == id, , drop = FALSE];
  if(nrow(r) == 0) return("{}");
  pw <- .wp.parse(.wp.file(paste0(id, "_", gsub("[^0-9A-Za-z-]", "", r$revision[1]), ".gpml"),
                           sprintf("https://www.wikipathways.org/wikipathways-assets/pathways/%s/%s.gpml", id, id)));
  m <- .wp.match(pw$nodes, feats = if(meta) .meta3d.features());
  all <- do.call(rbind, m);
  pathway.member.ids <<- if(is.null(all) || !nrow(all)) list() else split(all$id, all$f);
  nodes <- pw$nodes[, setdiff(colnames(pw$nodes), c("db", "xid")), drop = FALSE];
  nodes$m <- m;   # an empty table: []
  as.character(jsonlite::toJSON(list(id = id, name = r$name[1], w = pw$w, h = pw$h, nodes = nodes, shapes = pw$shapes, labels = pw$labels,
                                     edges = pw$edges, complexes = I(pw$complexes)), auto_unbox = TRUE, na = "null", digits = 4));
}
