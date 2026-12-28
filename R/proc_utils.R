
#'Mapping from different gene IDs
#'@param q.vec Input the genes to be mapped.
#'@param org Input the name of the organism.
#'@param q.type Input the query-type.
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
doGeneIDMapping <- function(q.vec, org, type){
 
  org <- data.org
  # protein groups ("P1;P2", MaxQuant/DIA-NN) and isoforms ("P1-2"): use the first member that maps
  if(type == "uniprot" && any(grepl(";|-[0-9]+$", q.vec))){
    parts <- lapply(strsplit(q.vec, ";", fixed = TRUE), function(p) sub("-[0-9]+$", "", trimws(p)));
    u <- unique(unlist(parts));
    hit <- setNames(as.character(doGeneIDMapping(u, org, type)), u);
    return(vapply(parts, function(p){ h <- hit[p][!is.na(hit[p])]; if(length(h) > 0) h[[1]] else NA_character_ }, ""));
  }
  suppressMessages(library(RSQLite))
  db.path <- .oa.sqlite.file(paste0(org, "_genes.sqlite"))
  con <- dbConnect(SQLite(), db.path)
  
  # Sanitize input to prevent SQL injection
  q.vec <- gsub("'", "''", q.vec)
  q.vec.in <- paste0("('", paste(q.vec, collapse = "','"), "')")
  
  if(type == "symbol"){
    query <- paste("SELECT gene_id, symbol FROM entrez WHERE symbol IN", q.vec.in)
    db.map <- dbGetQuery(con, query)
    hit.inx <- match(q.vec, db.map[, "symbol"])
    entrezs <- db.map[hit.inx, "gene_id"]
  } else if(type == "entrez"){
    query <- paste("SELECT gene_id FROM entrez WHERE gene_id IN", q.vec.in)
    db.map <- dbGetQuery(con, query)
    hit.inx <- match(q.vec, db.map[, "gene_id"])
    entrezs <- db.map[hit.inx, "gene_id"]
  } else {
    if(type == "gb"){
      table.name <- "entrez_gb"
    } else if(type == "embl_gene" || type == "embl"){
      table.name <- "entrez_embl_gene"
    } else if(type == "uniprot"){
      table.name <- "entrez_uniprot"
    } else if(type == "refseq"){
      table.name <- "entrez_refseq"
      q.mat <- do.call(rbind, strsplit(q.vec, "\\."))
      q.vec <- q.mat[,1]
      q.vec.in <- paste0("('", paste(q.vec, collapse = "','"), "')")
    } else if(type == "kos"){
      table.name <- "entrez_ortholog"
    }
    
    query <- paste("SELECT gene_id, accession FROM", table.name, "WHERE accession IN", q.vec.in)
    db.map <- dbGetQuery(con, query)
    hit.inx <- match(q.vec, db.map[, "accession"])
    entrezs <- db.map[hit.inx, "gene_id"]
  }
  
  dbDisconnect(con)
  return(entrezs)
}


doEntrez2SymbolMapping <- function(entrez.vec){
 
  if(data.org=="other"){
      return(entrez.vec);
  }
    gene.map <-  queryGeneDB("entrez", data.org);
    gene.map[] <- lapply(gene.map, as.character)

    hit.inx <- match(entrez.vec, gene.map[, "gene_id"]);
    symbols <- gene.map[hit.inx, "symbol"];

    # if not gene symbol, use id by itself
    na.inx <- is.na(symbols);
    symbols[na.inx] <- entrez.vec[na.inx];
    return(symbols);
}

# A gene or protein list's name map in a session holding data tables (OmicsNetR's GetListNameMapJson needs its engine,
# which these sessions do not load): each line's first token (a value may follow it) to Entrez and symbol. JSON
# {total, matched, rows: [{query, hit, symbol, name, matched}], truncated}, the first 1000 rows, as OmicsNetR's.
ListNameMapJson <- function(input_str, org, query_type){
  res <- tryCatch({
    if(!exists("data.org") || is.null(data.org)) data.org <<- org;
    q.vec <- trimws(sub("[\t,;| ].*$", "", unlist(strsplit(input_str, "\r\n|\r|\n"))));
    q.vec <- unique(q.vec[nchar(q.vec) > 0 & !startsWith(q.vec, "#")]);
    gid <- if(length(q.vec)) as.character(doGeneIDMapping(q.vec, data.org, query_type)) else character(0);
    ok <- !is.na(gid) & nchar(gid) > 0;
    sym <- ifelse(ok, doEntrez2SymbolMapping(ifelse(ok, gid, "")), "");
    list(total = length(q.vec), matched = sum(ok), truncated = length(q.vec) > 1000,
         rows = lapply(seq_len(min(length(q.vec), 1000L)), function(i)
           list(query = q.vec[i], hit = if(ok[i]) gid[i] else "", symbol = sym[i], name = "", matched = ok[i])));
  }, error = function(e) list(total = 0, matched = 0, rows = list(), error = conditionMessage(e)));
  jsonlite::toJSON(res, auto_unbox = TRUE);
}

#'Mapping from different metabolite IDs
#'@description For compound names to other ids, can do exact or approximate matches
#'For other IDs, except HMDB ID, all others may return multiple/non-unique hits
#'Multiple hits or non-unique hits will allow users to manually select
#'@param qvec Input the metabolites to be mapped.
#'@param q.type Input the query-type, "name" for compound names, "hmdb" for HMDB IDs, "kegg" for KEGG IDs, "pubchem"
#'for PubChem CIDs, "chebi" for ChEBI IDs, "metlin" for METLIN IDs, and "hmdb_kegg" for a both KEGG and HMDB IDs.
#'@author Jeff Xia \email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
MetaboliteMappingExact <- function(dataSet, qvec, q.type){
  # variables to record results
  hit.inx <- vector(mode='numeric', length=length(qvec)); # record hit index, initial 0
  names(hit.inx) <- qvec;
  match.values <- vector(mode='character', length=length(qvec)); # the best matched values (hit names), initial ""
  match.state <- vector(mode='numeric', length=length(qvec));  # match status - 0, no match; 1, exact match; initial 0 
  
  cmpd.db <- readRDS(.oa.lib.file("compound_db.rds")); 
  
  if(q.type == "hmdb"){
    n <- 5 # Number of digits for V3 of HMDB
    hmdb.digits <- as.vector(sapply(cmpd.db$hmdb, function(x) strsplit(x, "HMDB")[[1]][2]))
    hmdb.v3.ids <- paste0("HMDB", substr(hmdb.digits, nchar(hmdb.digits)-n+1, nchar(hmdb.digits)))
    hit.inx.v3 <- match(tolower(qvec), tolower(hmdb.v3.ids));
    hit.inx <- match(tolower(qvec), tolower(cmpd.db$hmdb));
    hit.inx[is.na(hit.inx)] <- hit.inx.v3[is.na(hit.inx)]
    match.values <- cmpd.db$name[hit.inx];
    match.state[!is.na(hit.inx)] <- 1;
  }else if(q.type == "pubchem"){
    hit.inx <- match(tolower(qvec), tolower(cmpd.db$pubchem));
    match.values <- cmpd.db$name[hit.inx];
    match.state[!is.na(hit.inx)] <- 1;
  }else if(q.type == "chebi"){
    hit.inx <- match(tolower(qvec), tolower(cmpd.db$chebi));
    match.values <- cmpd.db$name[hit.inx];
    match.state[!is.na(hit.inx)] <- 1;
  }else if(q.type == "metlin"){
    hit.inx <- match(tolower(qvec), tolower(cmpd.db$metlin));
    match.values <- cmpd.db$name[hit.inx];
    match.state[!is.na(hit.inx)] <- 1;
  }else if(q.type == "kegg"){
    hit.inx <- match(tolower(qvec), tolower(cmpd.db$kegg));
    match.values <- cmpd.db$name[hit.inx];
    match.state[!is.na(hit.inx)] <- 1;
  }else if(q.type == "name"){
    # first find exact match to the common compound names
    hit.inx <- match(tolower(qvec), tolower(cmpd.db$name));
    match.values <- cmpd.db$name[hit.inx];
    
    match.state[!is.na(hit.inx)] <- 1;
    
    # then try to find exact match to synanyms for the remaining unmatched query names one by one
    syn.db <- readRDS(.oa.lib.file("syn_nms.rds")); 
    syns.list <-  syn.db$syns.list;
    todo.inx <-which(is.na(hit.inx));
    if(length(todo.inx) > 0){
      for(i in 1:length(syns.list)){
        syns <-  syns.list[[i]];
        hitInx <- match(tolower(qvec[todo.inx]), tolower(syns));
        
        hitPos <- which(!is.na(hitInx));
        if(length(hitPos)>0){
          # record matched ones
          orig.inx<-todo.inx[hitPos];
          hit.inx[orig.inx] <- i;                  
          # match.values[orig.inx] <- syns[hitInx[hitPos]];  # show matched synnames
          match.values[orig.inx] <- cmpd.db$name[i];    # show common name
          match.state[orig.inx] <- 1;
          
          # update unmatched list
          todo.inx<-todo.inx[is.na(hitInx)];
        }
        if(length(todo.inx) == 0) break;
      }
    }
    
  }else{
    print(paste("Unknown compound ID type:", q.type));
    # guess a mix of kegg and hmdb ids
    hit.inx <- match(tolower(qvec), tolower(cmpd.db$hmdb_id));
    hit.inx2 <- match(tolower(qvec), tolower(cmpd.db$kegg_id));
    nohmdbInx <- is.na(hit.inx);
    hit.inx[nohmdbInx]<-hit.inx2[nohmdbInx]
    match.values <- cmpd.db$name[hit.inx];
    match.state[!is.na(hit.inx)] <- 1;
    
  }
  match.values[!is.na(match.values)] <- qvec[!is.na(hit.inx)]
  # empty memory
  gc();
  
  dataSet$query.vec <- qvec; 
  dataSet$name.map$hit.inx <- hit.inx;
  dataSet$name.map$hit.values <- match.values;
  dataSet$name.map$match.state <- match.state;
  ids <- cmpd.db$kegg_id[hit.inx];
  ids[is.na(ids) | ids == ""] <- qvec[is.na(ids) | ids == ""]
  # several features on one compound id (lipid species on their class: every PC on C00157) keep their own names, or
  # AnnotateMetaboliteData would average them into one row
  shared <- ids %in% ids[duplicated(ids)] & ids != qvec
  ids[shared] <- qvec[shared]
  nms <- match.values
  nms[is.na(nms)]<- qvec[is.na(nms)]
  dataSet$enrich_ids <- ids;
  names(dataSet$enrich_ids) = nms;
  dataSet$rawToEntrez <- ids
  names(dataSet$rawToEntrez) <- qvec;
  return(dataSet);
}


DoMetMapping <- function(mvec){
  
  hit.inx <- vector(mode='numeric', length=length(mvec)); # record hit index, initial 0
  names(hit.inx) <- mvec;
  match.values <- vector(mode='character', length=length(mvec)); # the best matched values (hit names), initial ""
  match.state <- vector(mode='numeric', length=length(mvec));  # match status - 0, no match; 1, exact match; initial 0 
  
  cmpd.db <- readRDS(.oa.lib.file("compound_db.rds")); 
  if(all(grepl("HMDB",mvec))){
    n <- 5 # Number of digits for V3 of HMDB
    hmdb.digits <- as.vector(sapply(cmpd.db$hmdb, function(x) strsplit(x, "HMDB")[[1]][2]))
    hmdb.v3.ids <- paste0("HMDB", substr(hmdb.digits, nchar(hmdb.digits)-n+1, nchar(hmdb.digits)))
    hit.inx.v3 <- match(tolower(qvec), tolower(hmdb.v3.ids));
    hit.inx <- match(tolower(qvec), tolower(cmpd.db$hmdb));
    hit.inx[is.na(hit.inx)] <- hit.inx.v3[is.na(hit.inx)]
    match.values <- cmpd.db$name[hit.inx];
    match.state[!is.na(hit.inx)] <- 1;
  }else if(all(grepl("^C",mvec))){
    hit.inx <- match(tolower(qvec), tolower(cmpd.db$kegg));
    match.values <- cmpd.db$name[hit.inx];
    match.state[!is.na(hit.inx)] <- 1;

  }else if(all(grepl("^[0-9]",mvec))){
    return("Unknown compound ID type")
  }else{
    hit.inx <- match(tolower(mvec), tolower(cmpd.db$name));
    match.values <- cmpd.db$name[hit.inx];
    
    match.state[!is.na(hit.inx)] <- 1;
    
    # then try to find exact match to synanyms for the remaining unmatched query names one by one
    syn.db <- readRDS(.oa.lib.file("syn_nms.rds")); 
    syns.list <-  syn.db$syns.list;
    todo.inx <-which(is.na(hit.inx));
    if(length(todo.inx) > 0){
      for(i in 1:length(syns.list)){
        syns <-  syns.list[[i]];
        hitInx <- match(tolower(mvec[todo.inx]), tolower(syns));
        
        hitPos <- which(!is.na(hitInx));
        if(length(hitPos)>0){
          # record matched ones
          orig.inx<-todo.inx[hitPos];
          hit.inx[orig.inx] <- i;                  
          # match.values[orig.inx] <- syns[hitInx[hitPos]];  # show matched synnames
          match.values[orig.inx] <- cmpd.db$name[i];    # show common name
          match.state[orig.inx] <- 1;
          
          # update unmatched list
          todo.inx<-todo.inx[is.na(hitInx)];
        }
        if(length(todo.inx) == 0) break;
      }
    }

  }
  match.values[!is.na(match.values)] <- mvec[!is.na(hit.inx)]
  # empty memory
  gc();

  query.vec <- mvec; 
  kegg.ids <- cmpd.db$kegg_id[hit.inx];
  hmdb.ids <- cmpd.db$hmdb_id[hit.inx]
 # ids[is.na(ids) | ids == ""] <- mvec[is.na(ids) | ids == ""]
  nms <- match.values
#  nms[is.na(nms)]<- mvec[is.na(nms)]
 
  res=data.frame(mvec=mvec,name=match.values,KEGG=kegg.ids,HMDB=hmdb.ids,stringsAsFactors = F)
  
  return(res)
  
}

M2Mscore <- function(qvec,mvec,taxlvl="Genus",dataGem="agora"){
  # omicsnet_<dataGem>'s table at the level, in the knowledge graph (kg_microbe.sqlite, util_kg.R)
  taxlvl <- tolower(taxlvl)
  r <- .kgdb.edges("microbe", dataGem, qvec, "src", where = sprintf("a.type = 'taxon:%s'", gsub("[^a-z]", "", taxlvl)));
  if(is.null(r)) return(0)
  m2m.dic <- data.frame(r$sid, metID = r$did, metabolite = r$dname, potential = r$score, ExcluUni = r$flag, stringsAsFactors = FALSE);
  names(m2m.dic)[1] <- taxlvl;
  metInfo <- readRDS(.oa.lib.file("metInfo.rds")); 
  
  m2m.dic$KEGG <- metInfo$KEGG[match(m2m.dic$metID,metInfo$metID)]
  m2m.dic$HMDB <- metInfo$HMDB[match(m2m.dic$metID,metInfo$metID)]
  rm(metInfo)
  m.vec <- DoMetMapping(mvec)
  
  
  keep.met.idx <- unique(which(m2m.dic$metabolite %in% m.vec$mvec | m2m.dic$metID %in% m.vec$metabolite[!(is.na(m.vec$name))] |
                                 m2m.dic$KEGG %in% m.vec$KEGG[!(is.na(m.vec$KEGG))] |  m2m.dic$HMDB %in% m.vec$HMDB[!(is.na(m.vec$HMDB))] ))
    
 
  m2m.dic <- m2m.dic[keep.met.idx,] 
  m2m.dic$KEGG[which(!(m2m.dic$KEGG %in% m.vec$KEGG))] <- NA
  m2m.dic$HMDB[which(!(m2m.dic$HMDB %in% m.vec$HMDB))] <- NA
  m2m.dic$metabolite[which(!(m2m.dic$metabolite %in% m.vec$mvec) & !(is.na(m2m.dic$KEGG)))] <- m.vec$mvec[match(  m2m.dic$KEGG[which(!(m2m.dic$metabolite %in% m.vec$mvec) & !(is.na(m2m.dic$KEGG)))],m.vec$KEGG)]
  m2m.dic$metabolite[which(!(m2m.dic$metabolite %in% m.vec$mvec) & !(is.na(m2m.dic$HMDB)))] <- m.vec$mvec[match(  m2m.dic$HMDB[which(!(m2m.dic$metabolite %in% m.vec$mvec) & !(is.na(m2m.dic$HMDB)))],m.vec$HMDB)]
  
  m2m.dic <- m2m.dic[,c(1,3,4)]
  names(m2m.dic)[1:2] <- c("from","to")
  
  if(nrow(m2m.dic) == 0){
    return(0)
  }
  
  return(m2m.dic)
  
}


ReadOmicsDataFile <- function(fileName, omics.type=NA) {
  suppressMessages(library(data.table))
  rdtSet <- .get.rdt.set()

  why <- tryCatch(TidyUploadFile(fileName), error = function(e) { print(e); "" });   # also the pages that do not guess first
  if (nzchar(why)) { AddErrMsg(why); return(0) }

  # Use fread for efficient reading, assuming it's a CSV or similar delimited file
  data <- tryCatch({
    fread(fileName, header = TRUE, data.table = FALSE, check.names = FALSE)
  }, error = function(e) {
    NULL
  })

  dataSet <- list()
  meta.info <- rdtSet$dataSet$meta.info

  if (is.null(data) || ncol(data) == 1) {
    AddErrMsg("Data format error. Failed to read in the data!")
    AddErrMsg("Make sure the data table is saved as comma separated values (.csv) format!")
    AddErrMsg("Please also check the followings: ")
    AddErrMsg("Either sample or feature names must in UTF-8 encoding; Latin, Greek letters are not allowed.")
    AddErrMsg("We recommend to use a combination of English letters, underscore, and numbers for naming purpose.")
    AddErrMsg("Make sure sample names and feature (peak, compound) names are unique.")
    AddErrMsg("Missing values should be blank or NA without quote.")
    AddErrMsg("Make sure the file delimeters are commas.")
    return(0)
  }

  if (length(dup <- .dup.samples(colnames(data)[-1]))) { AddErrMsg(dup); return(0) }

  # First column as row names (features)
  var.nms <- data[, 1]
  data <- data[, -1] # Remove the first column
  smpl.nms <- colnames(data) # Sample names are now column names

  # Convert data to matrix and then to data.table for efficient operations
  data_mat <- as.matrix(data)
  rownames(data_mat) <- var.nms

  # what reading changes, said in the data check: text cells read as missing, repeated features averaged, constant ones dropped
  notes <- .tidy.note(fileName);
  if (is.character(data_mat)) {
    v <- trimws(data_mat);
    txt <- v[!is.na(v) & !(v %in% c("", "NA", "NaN")) & is.na(suppressWarnings(as.numeric(v)))];
    if (length(txt)) notes <- c(notes, sprintf("%d text cell%s read as missing (e.g. \"%s\")", length(txt), if (length(txt) > 1) "s" else "", substr(txt[1], 1, 30)));
  }
  n.dup <- length(unique(var.nms[duplicated(var.nms)]));
  if (n.dup) notes <- c(notes, sprintf("%d feature name%s on several rows averaged", n.dup, if (n.dup > 1) "s" else ""));

  # Remove duplicates (assuming RemoveDuplicates is a custom function defined elsewhere)
  # It's crucial that RemoveDuplicates can handle matrix input and return a matrix
  data_mat <- RemoveDuplicates(data_mat, "mean", quiet = TRUE)

  # Convert to data.table for further processing, if not already
  data_dt <- as.data.table(data_mat, keep.rownames = TRUE)
  setnames(data_dt, "rn", "Feature")

  # Remove constant features
  # Calculate variance for each row (feature)
  # OPTIMIZED: Use matrixStats::rowVars() for 60-100x speedup
  constant_row_idx <- data_dt[, {
    sd_mat <- as.matrix(.SD)
    if(requireNamespace("matrixStats", quietly = TRUE)){
      vars <- matrixStats::rowVars(sd_mat, na.rm = TRUE)
    } else {
      vars <- apply(sd_mat, 1, var, na.rm = TRUE)
    }
    which(vars == 0 | is.na(vars))
  }, .SDcols = smpl.nms]

  if (length(constant_row_idx) > 0) {
    data_dt <- data_dt[-constant_row_idx, ]
    notes <- c(notes, sprintf("%d feature%s without variation left out", length(constant_row_idx), if (length(constant_row_idx) > 1) "s" else ""));
  }
  
  var.nms <- data_dt$Feature
  data_dt[, Feature := NULL] # Remove the Feature column before converting back to matrix if needed for data.proc

  msg <- paste("A total of ", ncol(data_dt), " samples and ", nrow(data_dt), " features were found")

  # Basic checks - no duplicate samples names
  if (length(unique(smpl.nms)) != length(smpl.nms)) {
    dup.nm <- paste(smpl.nms[duplicated(smpl.nms)], collapse = " ")
    AddErrMsg("Duplicate sample names are not allowed!")
    AddErrMsg(dup.nm)
    return(0)
  }

  # now check for special characters in the data labels
  if (sum(is.na(iconv(smpl.nms))) > 0) {
    na.inx <- is.na(iconv(smpl.nms))
    nms <- paste(smpl.nms[na.inx], collapse = "; ")
    AddErrMsg(paste("No special letters (i.e. Latin, Greek) are allowed in sample names!", nms, collapse = " "))
    return(0)
  }

  if (sum(is.na(iconv(var.nms))) > 0) {
    na.inx <- is.na(iconv(var.nms))
    nms <- paste(var.nms[na.inx], collapse = "; ")
    AddErrMsg(paste("No special letters (i.e. Latin, Greek) are allowed in feature names!", nms, collapse = " "))
    return(0)
  }

  # only keep alphabets, numbers, ",", "." "_", "-" "/"
  smpl.nms <- CleanNames(smpl.nms, "sample_name")

  # keep a copy of original names for saving tables
  orig.var.nms <- var.nms
  var.nms <- CleanNames(var.nms, "var_name") # allow space, comma and period
  names(orig.var.nms) <- var.nms

  current.msg <<- msg
  # now create the dataSet
  dataSet$read.notes <- notes
  dataSet$orig.var.nms <- orig.var.nms

  # Convert data.table back to a matrix or data frame if subsequent functions expect it
  data_final <- as.data.frame(data_dt) # Or as.matrix(data_dt) if that's what's truly expected later
  colnames(data_final) <- smpl.nms
  rownames(data_final) <- var.nms

  dataSet$data.proc <- data_final
  dataSet$data.annotated <- ""
  dataSet$data.missed <- ""
  dataSet$data.filtered <- ""
  dataSet$name <- fileName
  dataSet$de.method <- "NA"
  dataSet$type <- omics.type
  dataSet$readableType <- .readable.omics.type(omics.type)
  dataSet$enrich_ids = rownames(dataSet$data.proc)
  names(dataSet$enrich_ids) = rownames(dataSet$data.proc)
  dataSet$meta <- meta.info[which(rownames(meta.info) %in% colnames(dataSet$data.proc)), , drop = FALSE]
  dataSet$isValueNormalized <- "true"

  # create folder to store larger objects;
  dataSet$folderName <- paste0(dataSet$name, "_data")
  dir.create(dataSet$folderName)

  dataSet$data.annotated.path <- paste0(dataSet$folderName, "/data.annotated.qs")
  dataSet$data.raw.path <- paste0(dataSet$folderName, "/data.raw.qs")

  qs::qsave(data_final, dataSet$data.raw.path)
  # update current dataset
  RegisterData(dataSet)
  return(1)
}

.readable.omics.type <- function(omics.type) {
  no <- if (.is.clin(omics.type)) "" else sub("^.*?([0-9]*)$", "\\1", omics.type);   # a second table of a kind: "Proteomics 2"
  paste0(if (grepl("rna_b", omics.type)) "Transcriptomics"
  else if (grepl("met_u", omics.type)) "Metabolomics (spectra)"   # NMR, Raman bins: apart from a compound table's name
  else if (grepl("met_t", omics.type)) "Metabolomics"
  else if (grepl("mic_m", omics.type)) "Microbiome"
  else if (grepl("prot", omics.type)) "Proteomics"
  else if (grepl("mirna", omics.type)) "miRNA"
  else if (.is.clin(omics.type)) "Clinical/phenotype"
  else "Other", if (nzchar(no)) paste0(" ", no) else "")
}

# An omics type without its number: a second table of a kind is a layer of its own, typed prot2, rna_b2, ... (the upload
# page numbers them; met_t2, met_u2: metabolomics platforms), so the kind is checked on this
.base.type <- function(type) sub("[0-9]+$", "", as.character(type));

# Non-molecular layers (clinical/phenotype: metadata columns or phenome files, util_sheet_layer.R): clin, then clin2, ...
.is.clin <- function(type) grepl("^clin[0-9]*$", as.character(type));

# Upload page: change a table's omics type after it was read (the drop zone guesses it).
SetOmicsDataType <- function(dataName, omics.type) {
  dataSet <- readDataset(dataName);
  dataSet$type <- omics.type;
  dataSet$readableType <- .readable.omics.type(omics.type);
  # spectra (met_u: NMR, Raman bins) are used as uploaded: Harmonization does not normalize them as intensities
  spec <- .base.type(omics.type) == "met_u";
  if (spec || identical(dataSet$state.by, "spectra are used as uploaded")) {
    dataSet$declared.state <- if (spec) "normalized"; dataSet$state.by <- if (spec) "spectra are used as uploaded";
  }
  RegisterData(dataSet);
  return(1);
}

# Several tables of one kind: each named by its file, "Metabolomics (C8_pos)"; "" puts back the kind's name.
SetLayerLabel <- function(dataName, label) {
  dataSet <- readDataset(dataName);
  dataSet$readableType <- if (nzchar(label)) label else .readable.omics.type(dataSet$type);
  RegisterData(dataSet);
  return(1);
}

# a metadata file by its name (the same rule as OmicsUploadBean.META_NAME): "metadata", "tcga_metafile", "wl_meta", not
# "metabolomics", "metagenome" or "phenolics"
.meta.name.re <- "metadata|(^|[^a-z])meta([^a-z]|file|info|sheet|table|$)|pheno(?!l)|design";

# ---- An uploaded text file as people save it -> one plain table (comma-separated, UTF-8), before anything else reads it. A
# file with nothing to repair is not touched. Repaired: Excel's Unicode text (UTF-16) and Windows accents, semicolons, decimal
# commas and thousands separators, rows cut short, note lines above the header, empty rows, columns and samples. Refused,
# with the reason: a workbook, and rows with more cells than the header (their values would be under the wrong samples).
# Returns "" or the reason; what was changed: .tidy.note(fileName), shown in the data check.
.tidy.notes <- list();
.tidy.note <- function(fileName) as.character(.tidy.notes[[basename(fileName)]]);
.tidy.add <- function(fileName, note) { n <- .tidy.notes; n[[basename(fileName)]] <- unique(c(n[[basename(fileName)]], note)); .tidy.notes <<- n };
.some <- function(x, n = 3) paste0(paste(head(x, n), collapse = ", "), if (length(x) > n) sprintf(" and %d more", length(x) - n) else "");

TidyUploadFile <- function(fileName) {
  nm <- basename(fileName); size <- file.size(fileName);
  if (is.na(size) || size == 0) return("The file is empty.");
  b <- readBin(fileName, "raw", size); h <- as.integer(head(b, 4));
  if (length(h) > 1 && h[1] == 0x1f && h[2] == 0x8b) return("");   # .gz: read as it is
  if (identical(h, c(0x50L, 0x4bL, 3L, 4L)) || identical(h, c(0xd0L, 0xcfL, 0x11L, 0xe0L)))
    return("This is an Excel workbook. In Excel, use Save As and choose CSV, then upload that file.");
  fixed <- FALSE;
  if (length(h) > 1 && ((h[1] == 0xff && h[2] == 0xfe) || (h[1] == 0xfe && h[2] == 0xff))) {
    s <- iconv(list(b), "UTF-16", "UTF-8"); fixed <- TRUE;
  } else {
    if (any(b == as.raw(0))) return("This is not a text file. Save the table as .csv or tab-delimited .txt.");
    s <- rawToChar(b); Encoding(s) <- "UTF-8";
    if (!validUTF8(s)) { s <- iconv(rawToChar(b), "CP1252", "UTF-8", sub = ""); fixed <- TRUE }
  }
  if (is.na(s)) return("The text could not be read. Save the table as CSV UTF-8.");
  s <- sub("^\ufeff", "", s);
  l <- strsplit(gsub("\r+\n?", "\n", s), "\n", fixed = TRUE)[[1]]; rm(b, s);
  # a cell with a line break inside its quotes: its lines joined (a lone quote mark: left as it is)
  if (any(q <- grepl("\"", l, fixed = TRUE))) {
    odd <- integer(length(l)); odd[q] <- nchar(gsub("[^\"]", "", l[q])) %% 2L;
    if (any(odd == 1L)) {
      open <- cumsum(odd) %% 2L; g <- cumsum(c(1L, 1L - head(open, -1)));
      if (sum(odd) %% 2L || max(table(g)) > 20) return("");
      l <- vapply(split(l, g), paste, "", collapse = " "); fixed <- TRUE;
    }
  }
  l <- l[grepl("[^[:space:],;\"]", l)];   # no empty rows, nor rows of commas only
  if (!length(l)) return("The file is empty.");
  bare <- if (any(q)) gsub("\"[^\"]*\"", "", l) else l;
  cnt <- function(x, ch) nchar(x, "bytes") - nchar(gsub(ch, "", x, fixed = TRUE), "bytes");
  k <- seq_len(min(200, length(l))); top <- bare[k];
  second <- sub("^[^;]*;([^;]*).*$", "\\1", l[k]);   # "P12345;Q67890": a protein group, not two columns
  sep <- if (mean(cnt(top, "\t") > 0) >= 0.5) "\t"
         else if (mean(cnt(top, ";") > 0) >= 0.9 && !any(grepl("__", top, fixed = TRUE)) && mean(grepl(.uniprot.re, second)) < 0.5 &&
                  { w <- which.max(cnt(top, ";")); cnt(top[w[1]], ";") >= cnt(top[w[1]], ",") || cnt(top[1], ";") > cnt(top[1], ",") }) ";"
         else if (any(grepl(",", top, fixed = TRUE))) "," else "";
  if (sep == "") { if (fixed) writeLines(l, fileName, useBytes = TRUE); return("") }   # a list: one ID a line
  nf <- cnt(bare, sep) + 1L; M <- as.integer(names(which.max(table(nf))));
  hd <- which(nf >= max(2L, M - 1L))[1];
  if (is.na(hd) || hd == length(l)) return("Only one row was found: the table needs a header row and a row for each feature.");
  notes <- character(0);
  if (hd > 1) { notes <- sprintf("%d note line%s above the header left out", hd - 1L, if (hd > 2) "s" else ""); l <- l[-seq_len(hd - 1L)]; nf <- nf[-seq_len(hd - 1L)] }
  rown <- nf[1] == M - 1L && all(nf[-1] == M);   # R's write.table: no name above the first column
  W <- nf[1] + rown; short <- sum(nf[-1] < W); long <- which(nf > W);
  blank <- function(x) grepl(paste0(sep, "(NA|\"\")?[ ]*(", sep, "|$)"), x);
  commas <- if (sep == ",") any(grepl("\"[ ]*-?[0-9]{1,3}(,[0-9]+)+(\\.[0-9]+)?[ ]*\"", l)) else any(grepl("[0-9],[0-9]", l));
  if (!fixed && !length(notes) && sep != ";" && !rown && !short && !length(long) && !commas && !blank(l[1]) && !blank(l[2]) && !blank(l[which(!grepl("^\"?#", l[-1]))[1] + 1L])) return("");   # nor in the first row below #CLASS
  d <- tryCatch(data.table::fread(text = l, sep = sep, header = FALSE, fill = max(nf), colClasses = "character", na.strings = NULL, quote = "\"", data.table = FALSE),
                error = function(e) NULL);
  if (is.null(d) || nrow(d) < 2 || ncol(d) < 2) return("It could not be read as a table: save it as .csv or tab-delimited .txt, names in the first column.");
  hdr <- trimws(unlist(d[1, ], use.names = FALSE)); d <- d[-1, , drop = FALSE];
  if (rown) hdr <- c("ID", hdr[seq_len(W - 1L)], hdr[-seq_len(W)]);
  empty <- function(v) all(trimws(v) %in% c("", "NA"));
  if (ncol(d) > W) {
    extra <- which(rowSums(as.matrix(d[, -seq_len(W), drop = FALSE]) != "") > 0);
    if (length(extra)) return(sprintf("%d row%s more cells than the header (%s). Put names that contain a comma in quotes, or remove the extra cells.",
      length(extra), if (length(extra) > 1) "s have" else " has", .some(d[[1]][extra])));
    d <- d[, seq_len(W), drop = FALSE]; hdr <- hdr[seq_len(W)];
  }
  if (short) notes <- c(notes, sprintf("%d row%s shorter than the header: the cells not there read as missing", short, if (short > 1) "s" else ""));
  data <- !startsWith(d[[1]], "#");   # not the #CLASS rows
  gone <- vapply(d[data, , drop = FALSE], empty, TRUE); gone[1] <- FALSE;
  if (any(gone & nzchar(hdr)) && length(hdr) > 3) notes <- c(notes, sprintf("%s: no values, left out", .some(hdr[gone & nzchar(hdr)])))
  else gone <- gone & !nzchar(hdr);
  d <- d[, !gone, drop = FALSE]; hdr <- hdr[!gone];
  if (commas) {
    m <- trimws(as.matrix(d[data, -1, drop = FALSE])); v <- m[grepl("^-?[0-9.]*,[0-9,.]+([eE][-+]?[0-9]+)?$", m)];
    th <- "^-?[1-9][0-9]{0,2}(,[0-9]{3})+(\\.[0-9]+)?$";
    if (length(v)) {
      us <- grepl(th, v);
      thousands <- if (any(us & grepl(",.*[,.]", v))) TRUE else if (!all(us)) FALSE
                   else sep == "," || (sep == "\t" && any(grepl("^-?[0-9]+(\\.[0-9]+)?$", m)));
      dots <- !thousands && any(grepl("^-?[0-9]{1,3}(\\.[0-9]{3})+,[0-9]+$", v));   # 1.234,5
      f <- function(x) { y <- trimws(x);
        if (thousands) { i <- grepl(th, y); y[i] <- gsub(",", "", y[i], fixed = TRUE) }
        else { if (dots) { i <- grepl("^-?[0-9]{1,3}(\\.[0-9]{3})+(,[0-9]+)?$", y); y[i] <- gsub(".", "", y[i], fixed = TRUE) }
               i <- grepl("^-?[0-9]*,[0-9]+([eE][-+]?[0-9]+)?$", y); y[i] <- sub(",", ".", y[i], fixed = TRUE) }
        y };
      d[data, -1] <- lapply(d[data, -1, drop = FALSE], f);
      v <- c(v[!grepl("0$", v)], v)[1];   # the example: 9,834, not 8,000
      notes <- c(notes, sprintf(if (thousands) "commas read as thousands separators (%s is %s)" else "commas read as decimal points (%s is %s)", v, f(v)));
    }
  }
  data.table::fwrite(stats::setNames(d, hdr), fileName, na = "");
  .tidy.add(fileName, notes);
  "";
}

# Columns of text between the feature names and the samples (a description, a chromosome): their positions in table d. Known
# by their headers, or, with the metadata read, by the samples: the other columns are named there and these are not.
.annot.re <- "(?i)descr|annot|chrom|^chr$|gene.?(name|symbol|id|type)|^symbol|biotype|strand|definition|protein.?name|^names?$|organism|formula|^(kegg|hmdb|entrez|ensembl|uniprot|pubchem|chebi)|accession|synonym";
.annot.cols <- function(d, samples = NULL) {
  if (ncol(d) < 5) return(integer(0));
  num <- vapply(d, function(v) { v <- as.character(v); mean(is.na(v) | v %in% c("", "NA") | !is.na(suppressWarnings(as.numeric(v)))) }, 0);
  i <- 2L; while (i < ncol(d) && num[i] < 0.5) i <- i + 1L;
  if (i == 2L || ncol(d) - i < 2 || any(num[i:ncol(d)] < 0.5)) return(integer(0));
  a <- 2:(i - 1L); rest <- colnames(d)[-(1:(i - 1L))];
  hit <- function(x) mean(.clean.smpl.nms(x) %in% samples);
  if (all(grepl(.annot.re, colnames(d)[a], perl = TRUE)) || (length(samples) && hit(rest) >= 0.5 && hit(colnames(d)[a]) == 0)) a else integer(0);
}

# Upload page drop zone: is the file the metadata or a data table, and for a table its omics type and
# ID type, guessed from the feature names and the file name. Returns c(role, type, ID type); role "bad"
# when the file cannot be read as a table (then the reason), "list" for a feature list (IDs, maybe a fold change column).
# The user can change type and ID type before Proceed.
GuessUploadFile <- function(fileName) {
  .tidy.notes[[basename(fileName)]] <<- NULL;   # a corrected file under the same name: not the notes of the one before
  why <- tryCatch(TidyUploadFile(fileName), error = function(e) { print(e); "" });
  if (nzchar(why)) return(c("bad", why, ""));
  # no tab or comma: one name per line (fread would split names such as "Kynurenic acid" at the space)
  # shortcut: a one-column list of names with commas is read as a csv, as before
  l <- tryCatch(readLines(fileName, n = 200, warn = FALSE), error = function(e) character(0));
  if (length(l) && !any(grepl("[\t,]", l))) return(c("list", "", ""));
  d <- tryCatch(data.table::fread(fileName, header = TRUE, data.table = FALSE, check.names = FALSE, nrows = 1000),
                error = function(e) NULL);
  if (!is.null(d) && ncol(d) == 1) return(c("list", "", ""));
  if (is.null(d) || ncol(d) < 2) return(c("bad", "other", "NA"));
  named.meta <- grepl(.meta.name.re, tolower(basename(fileName)), perl = TRUE);
  if (!named.meta && length(an <- .annot.cols(d, rownames(.get.rdt.set()$dataSet$meta.info)))) {
    full <- data.table::fread(fileName, header = TRUE, data.table = FALSE, check.names = FALSE, colClasses = "character", na.strings = NULL);
    .tidy.add(fileName, sprintf("text column%s not samples, left out: %s", if (length(an) > 1) "s" else "", .some(colnames(d)[an])));
    data.table::fwrite(full[, -an, drop = FALSE], fileName); d <- d[, -an, drop = FALSE];
  }
  # a metadata column holds labels (group, sex, ...); a data table's columns are numbers, maybe with a few "<LOD"
  num <- vapply(d[, -1, drop = FALSE], function(v) mean(is.na(v) | v == "" | !is.na(suppressWarnings(as.numeric(v)))), 0);
  if (any(num < 0.5) || named.meta) return(c("meta", "", ""));
  ids <- as.character(d[[1]]);
  type <- .guess.omics.type(ids, fileName);
  if (ncol(d) == 2 && type != "other") return(c("list", "", ""));   # features and one number: a list with fold changes
  if (length(dup <- .dup.samples(colnames(d)[-1]))) return(c("bad", dup, ""));
  c("table", type, .guess.id.type(ids, type));
}
.dup.samples <- function(x) { x <- unique(x[duplicated(x) & nzchar(x)]);
  if (length(x)) sprintf("%s: this sample name is on more than one column. Give each sample its own name, as in the metadata.", .some(x)) }

# ID type the table's IDs were last mapped as ("" = never): Proceed maps again when the user changed it.
GetDataIdType <- function(dataName) {
  id <- readDataset(dataName)$idType;
  if (is.null(id)) "" else as.character(id);
}

GuessUploadIdType <- function(dataName, omics.type) {
  .guess.id.type(unname(readDataset(dataName)$orig.var.nms), omics.type);
}

.id.frac <- function(ids, re) if (length(ids)) mean(grepl(re, ids, perl = TRUE)) else 0;
.uniprot.re <- "^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})(-[0-9]+)?$";

# Compound names written without spaces: "2-aminobutyrate", "1-methylhistidine", "glucose"
.compound.re <- "(?i)^(?=.*[a-z]{4})([0-9,'a-z]{1,6}-)*[a-z-]*(ate|ine|ose|ide|itol|nol|one|acid)$";

# Distinctive IDs first (miRBase, taxonomy, HMDB/KEGG, UniProt), then the file name for IDs that several
# omics share (Entrez, Ensembl, symbols), then the IDs again. "other" = not known: the user picks.
.guess.omics.type <- function(ids, fileName = "") {
  ids <- head(ids[!is.na(ids) & nzchar(ids)], 1000);
  f <- function(re) .id.frac(ids, re);
  if (f("^[a-z]{3}-(miR|let|lin|mir)-|^MIMAT[0-9]") > 0.5) return("mirna");
  if (.id.frac(sub(";.*", "", ids), .uniprot.re) > 0.5) return("prot");   # protein groups: "P12345;Q67890"
  if (f("__|;|^(OTU|ASV|Otu|otu)[_0-9]") > 0.5) return("mic_m");
  if (f("^HMDB[0-9]+$|^C[0-9]{5}$") > 0.5) return("met_t");
  nm <- tolower(basename(fileName));
  hint <- c(mirna = "mirna|(^|[^a-z])mir([^a-z]|$)", prot = "prot",
            met_t = "metabo|lipid|nmr|(^|[^a-z])met([^a-z]|$)",
            mic_m = "microb|16s|otu|asv|taxa|genus|(^|[^a-z])mic([^a-z]|$)",
            rna_b = "rna|gene|transcript|express");
  for (t in names(hint)) if (grepl(hint[[t]], nm)) return(t);
  if (f("^ENS[A-Z]*[GT][0-9]") > 0.5 || f("^[0-9]+$") > 0.8) return("rna_b");
  if (f("[ ,():']") > 0.2) return("met_t");             # compound names: spaces, commas, brackets
  if (f(.compound.re) > 0.4) return("met_t");           # or their endings
  if (f("^[A-Z][A-Z0-9-]+$") > 0.6) return("rna_b");    # human gene symbols
  "other"
}

.guess.id.type <- function(ids, omics.type) {
  ids <- head(ids[!is.na(ids) & nzchar(ids)], 1000);
  f <- function(re) .id.frac(ids, re);
  switch(.base.type(omics.type),
         mirna = if (f("^MIMAT") > 0.5) "mir_acc" else "mir_id",
         mic_m = if (f("__|;") > 0.5) "taxa" else "otu",
         met_t = if (f("^HMDB") > 0.5) "hmdb" else if (f("^C[0-9]{5}$") > 0.5) "kegg" else if (f("^[0-9]+$") > 0.8) "pubchem" else "name",
         rna_b = , prot = if (f("^[0-9]+$") > 0.8) "entrez" else if (f("^ENS[A-Z]*G[0-9]") > 0.5) "embl_gene"
                  else if (.base.type(omics.type) == "rna_b" && f("^ENS[A-Z]*T[0-9]") > 0.5) "embl_transcript"
                  else if (.id.frac(sub(";.*", "", ids), .uniprot.re) > 0.5) "uniprot" else if (f("^[A-Za-z][A-Za-z0-9.-]*$") > 0.8) "symbol" else "NA",
         "NA");
}

SanityCheckMeta <- function(){
    infoSet <- readSet(infoSet, "infoSet");
    rdtSet <- .get.rdt.set();
    sel.nms <- names(mdata.all)
    data.list = list();

    for(i in 1:length(sel.nms)){
        dataSet <- readDataset(sel.nms[i])
        data.list[[i]] <- dataSet$meta;
        mdata.all[[i]] <- 1;
    } 
    samples_intersect <- intersect_rownames(data.list);
    overlap <- .sample.overlap(sel.nms, rdtSet$dataSet$meta.info, samples_intersect);
    jsonlite::write_json(overlap, "sample_overlap.json", auto_unbox = TRUE);
    infoSet$paramSet$sampleOverlap <- overlap;
    # partial overlap: samples outside the intersection stay available to per-layer analyses
    # (.layer.data / .meta.all in multi_omics.R); joint analyses keep using the shared samples
    meta.full <- rdtSet$dataSet$meta.info;
    all.smpl <- unique(unlist(lapply(data.list, rownames)));
    extra <- setdiff(all.smpl, samples_intersect);
    rdtSet$dataSet$shared.samples <- samples_intersect;
    rdtSet$dataSet$meta.extra <- meta.full[extra, , drop = FALSE];
    rdtSet$dataSet$partial.overlap <- length(extra) > 0;
    meta.info <- meta.full[samples_intersect, , drop = FALSE];
    meta.info <- droplevels(meta.info);
    rdtSet$dataSet$meta.info <- meta.info;
    rdtSet$dataSet.origin <- rdtSet$dataSet;
    for(i in 1:length(sel.nms)){
        dataSet <- readDataset(sel.nms[i])
        dataSet$meta <- rdtSet$dataSet$meta.info;
        dataSet$extra.samples <- intersect(extra, rownames(data.list[[i]]));
        dataSet$data.proc <- dataSet$data.proc.origin <- dataSet$data.proc[,samples_intersect];
        RegisterData(dataSet);
        }
    .set.rdt.set(rdtSet)

    disc.vec <- paste(names(rdtSet$dataSet$disc.inx)[which(rdtSet$dataSet$disc.inx)],collapse=", ")  
    cont.vec <- paste(names(rdtSet$dataSet$cont.inx)[which(rdtSet$dataSet$cont.inx)],collapse=", ")  
    na.vec <- na.check(meta.info)
    infoSet$paramSet$summaryVecMeta <- c(ncol(meta.info),length(which(rdtSet$dataSet$disc.inx)),disc.vec,
         length(which(rdtSet$dataSet$cont.inx)),cont.vec,names(meta.info)[1],length(unique(meta.info[,1])),paste(unique(meta.info[,1]),collapse=", "),na.vec );
    saveSet(infoSet);
    return(infoSet$paramSet$summaryVecMeta);
}

# Why data columns have no metadata row, and what to change: "" when every one has a row. The usual causes are tried
# in turn on the unmatched names of both sides (a cause must explain at least half of them).
.name.mismatch.hint <- function(smpl, meta) {
  d <- setdiff(smpl, rownames(meta)); m <- setdiff(rownames(meta), smpl);
  if (!length(d)) return("");
  q <- function(x) paste0("'", x, "'", collapse = ", ");
  if (sum(d %in% colnames(meta)) >= max(2, length(d) / 2))
    return("The metadata looks transposed (your sample names are its column names): put one sample per row, the names in the first column.");
  all.used <- !length(m);   # another layer's samples took every row: the names may still be those rows' in another spelling
  if (all.used) m <- rownames(meta);
  add.rows <- sprintf("Add metadata rows for %s, or these samples are left out.", q(head(d, 3)));
  same <- function(f, why) {
    i <- match(f(d), f(m));
    if (sum(!is.na(i)) < max(1, length(d) / 2)) return(NULL);
    k <- which(!is.na(i))[1];
    sprintf("%d of %d sample names differ from the metadata only %s (data %s, metadata %s): make them the same in both files.",
            sum(!is.na(i)), length(d), why, q(d[k]), q(m[i[k]]));
  }
  hint <- same(toupper, "in upper/lower case") %||%
    same(function(x) gsub("[-._]", "", x), "in separators (- . _)") %||%
    same(function(x) toupper(gsub("[-._]", "", x)), "in case and separators") %||%
    same(function(x) sub("^X(?=[0-9])", "", x, perl = TRUE), "by an X before a leading number (added by R or Excel exports)") %||%
    same(function(x) sub("^0+(?=[0-9])", "", x, perl = TRUE), "in leading zeros");
  if (!is.null(hint)) return(hint);
  # a longer form of the same id (e.g. TCGA-A1-A0SB-01A vs TCGA-A1-A0SB, or Sample_S01 vs S01)
  dd <- head(d, 200);
  hit <- vapply(dd, function(x) { j <- which(startsWith(x, m) | startsWith(m, x) | endsWith(x, m) | endsWith(m, x)); if (length(j) == 1) j else NA_integer_ }, 1L);
  if (sum(!is.na(hit)) >= max(1, length(dd) / 2)) {
    k <- which(!is.na(hit))[1];
    return(sprintf("Sample names in the data and the metadata are different lengths of the same id (data %s, metadata %s): use the same form in both files.",
                   q(dd[k]), q(m[hit[k]])));
  }
  if (all.used) return(add.rows);
  sprintf("%d samples have no metadata row (e.g. %s) and %d metadata rows match no sample (e.g. %s): the metadata's first column must hold the data's column names, spelled the same.",
          length(d), q(head(d, 2)), length(m), q(head(m, 2)));
}

# Which samples each omics layer has, before layers are reduced to their shared samples:
# per layer (samples with metadata, samples without a metadata row), the samples shared by every
# layer, and each combination of layers with its sample count (an UpSet-style summary).
.sample.overlap <- function(sel.nms, meta.all, shared) {
  layers <- lapply(sel.nms, function(nm) {
    ds <- readDataset(nm);
    smpl <- colnames(ds$data.proc);
    no.meta <- setdiff(smpl, rownames(meta.all));
    list(name = nm, type = ds$readableType %||% ds$type, samples = smpl[smpl %in% rownames(meta.all)],
         noMeta = no.meta, features = nrow(ds$data.proc), naPct = round(100 * mean(is.na(ds$data.proc)), 1));
  });
  all.smpl <- unique(unlist(lapply(layers, `[[`, "samples")));
  member <- vapply(layers, function(l) all.smpl %in% l$samples, logical(length(all.smpl)));
  member <- matrix(member, nrow = length(all.smpl));
  key <- apply(member, 1, function(r) paste(which(r), collapse = ","));
  combos <- lapply(names(sort(table(key), decreasing = TRUE)), function(k) {
    idx <- as.integer(strsplit(k, ",")[[1]]);
    list(layers = I(sel.nms[idx]), n = sum(key == k), samples = I(head(all.smpl[key == k], 50)));
  });
  list(
    hint = .name.mismatch.hint(unique(unlist(lapply(layers, function(l) c(l$samples, l$noMeta)))), meta.all),
    layers = lapply(layers, function(l) list(name = l$name, type = l$type, n = length(l$samples),
                                             features = l$features, naPct = l$naPct,
                                             notShared = length(setdiff(l$samples, shared)),
                                             noMeta = length(l$noMeta), noMetaExamples = I(head(l$noMeta, 10)))),
    shared = length(shared),
    union = length(all.smpl),
    metaOnly = length(setdiff(rownames(meta.all), all.smpl)),
    combos = combos);
}

# JSON of the sample overlap computed by SanityCheckMeta (for the Data Overview page).
GetSampleOverlapJson <- function() {
  if (!file.exists("sample_overlap.json")) return("");
  paste(readLines("sample_overlap.json", warn = FALSE), collapse = "");
}

intersect_rownames <- function(df_list) {
  # Find the intersection of row names across all data frames
  row_names <- Reduce(intersect, lapply(df_list, row.names))
  return(row_names)
}


NormalizingDataOmics <-function (data, norm.opt="NA", colNorm="NA", scaleNorm="NA"){
  msg <- ""
  rnms <- rownames(data)
  cnms <- colnames(data)

  # column(sample)-wise normalization
  if(colNorm=="SumNorm"){
    data<-t(apply(data, 2, SumNorm));
    rownm<-"Normalization to constant sum";
  }else if(colNorm=="MedianNorm"){
    data<-t(apply(data, 2, MedianNorm));
    rownm<-"Normalization to sample median";
  }else{
    # nothing to do
    rownm<-"N/A";
  }
  
  if(norm.opt=="log"){
    min.val <- min(data[data>0], na.rm=T)/10;
    numberOfNeg = sum(data<=0, na.rm = TRUE) + 1; 
    totalNumber = length(data)
    data[data<=0] <- min.val;
    data <- log2(data);
    msg <- paste(msg, "Log2 transformation.", collapse=" ");
  }else if(norm.opt=="vsn"){
    require(limma);
    data <- normalizeVSN(data);
    msg <- paste(msg, "VSN normalization.", collapse=" ");
  }else if(norm.opt=="quantile"){
    require('preprocessCore');
    data <- normalize.quantiles(as.matrix(data), copy=TRUE);
    msg <- paste(msg, "Quantile normalization.", collapse=" ");
  }else if(norm.opt=="combined"){
    require(limma);
    data <- normalizeVSN(data);
    require('preprocessCore');
    data <- normalize.quantiles(as.matrix(data), copy=TRUE);
    msg <- paste(msg, "VSN followed by quantile normalization.", collapse=" ");
  }else if(norm.opt=="logcount"){ # for count data, do it in DE analysis, as it is dependent on design matrix
    require(edgeR);
    nf <- calcNormFactors(data);
    y <- voom(data,plot=F,lib.size=colSums(data)*nf);
    data <- y$E; # copy per million
    msg <- paste(msg, "Limma based on log2-counts per million transformation.", collapse=" ");
  } else if(norm.opt=="rle"){
    data <- edgeRnorm(data,method="RLE");
    msg <- c(msg, paste("Performed RLE Normalization"));
  }else if(norm.opt=="TMM"){
    data <- edgeRnorm(data,method="TMM");
    msg <- c(msg, paste("Performed TMM Normalization"));
  }else if(norm.opt=="clr"){
    data <- apply(data, 2, clr_transform);
    msg <- "Performed centered-log-ratio normalization.";
  }else if(norm.opt=='LogNorm'){
    min.val <- min(abs(data[data!=0]))/10;
    data<-apply(data, 2, LogNorm, min.val);
  }else if(norm.opt=='CrNorm'){
    norm.data <- abs(data)^(1/3);
    norm.data[data<0] <- - norm.data[data<0];
    data <- norm.data;
  }
  
  
  # scaling
  if(scaleNorm=='MeanCenter'){
    data<-apply(data, 1, MeanCenter);
    scalenm<-"Mean Centering";
  }else if(scaleNorm=='AutoNorm'){
    data<-apply(data, 1, AutoNorm);
    scalenm<-"Autoscaling";
  }else if(scaleNorm=='ParetoNorm'){
    data<-apply(data, 1, ParetoNorm);
    scalenm<-"Pareto Scaling";
  }else if(scaleNorm=='RangeNorm'){
    data<-apply(data, 1, RangeNorm);
    scalenm<-"Range Scaling";
  }else if(scaleNorm=="colsum"){
    data <- sweep(data, 2, colSums(data), FUN="/")
    data <- data*10000000;
    msg <- c(msg, paste("Performed total sum normalization."));
  }else if(scaleNorm=="upperquartile"){
    suppressMessages(library(edgeR))
    otuUQ <- edgeRnorm(data,method="upperquartile");
    data <- as.matrix(otuUQ$counts);
    msg <- c(msg, paste("Performed upper quartile normalization"));
  }else if(scaleNorm=="CSS"){
    suppressMessages(library(metagenomeSeq))
    #biom and mothur data also has to be in class(matrix only not in phyloseq:otu_table)
    data1 <- as(data,"matrix");
    dataMR <- newMRexperiment(data1);
    data <- cumNorm(dataMR,p=cumNormStat(dataMR));
    data <- MRcounts(data,norm = T);
    msg <- c(msg, paste("Performed cumulative sum scaling normalization"));
  }else{
    scalenm<-"N/A";
  }
  if(scaleNorm %in% c('MeanCenter', 'AutoNorm', 'ParetoNorm', 'RangeNorm')){
    data <- t(data)
  }
  
  data <- as.data.frame(data)
  rownames(data) <- rnms;
  colnames(data) <- cnms;

  df_complete <- data[complete.cases(data), ]
  dim1 <- dim(data);
  dim2 <- dim(df_complete);

  if (dim1[1] != dim2[1]) {
    removed.num <- dim2[1] - dim1[1];
    msg <- c(msg, paste(removed.num, "features have been removed for having NA values after normalization!"));
  }

  msg.vec <<- msg;
  return(df_complete)
}


##
## perform unsupervised data filter based on common measures
##
PerformFeatureFilter <- function(int.mat, filter, filter.cutoff, anal.type, privilidged){

    nm <- NULL;
    msg <- "";

    # first compute rank based on filter selected
    # OPTIMIZED: Use matrixStats functions for 60-100x speedup
    if(!is.matrix(int.mat)) int.mat <- as.matrix(int.mat)

    if (filter == "rsd"){
      if(requireNamespace("matrixStats", quietly = TRUE)){
        sds <- matrixStats::colSds(int.mat, na.rm=T);
      } else {
        sds <- apply(int.mat, 2, sd, na.rm=T);
      }
      mns <- colMeans(int.mat, na.rm=T);
      filter.val <- abs(sds/mns);
      nm <- "Relative standard deviation";
    }else if (filter == "nrsd" ){
      mads <- apply(int.mat, 2, mad, na.rm=T);
      # OPTIMIZED: Use matrixStats::colMedians() for 10-20x speedup
      if(requireNamespace("matrixStats", quietly = TRUE)){
        meds <- matrixStats::colMedians(int.mat, na.rm=T);
      } else {
        meds <- apply(int.mat, 2, median, na.rm=T);
      }
      filter.val <- abs(mads/meds);
      nm <- "Non-paramatric relative standard deviation";
    }else if (filter == "mean"){
      filter.val <- colMeans(int.mat, na.rm=T);
      nm <- "mean";
    }else if (filter == "sd"){
      if(requireNamespace("matrixStats", quietly = TRUE)){
        filter.val <- matrixStats::colSds(int.mat, na.rm=T);
      } else {
        filter.val <- apply(int.mat, 2, sd, na.rm=T);
      }
      nm <- "standard deviation";
    }else if (filter == "mad"){
      mads <- apply(int.mat, 2, mad, na.rm=T);
      filter.val <- mads;
      nm <- "Median absolute deviation";
    }else if (filter == "median"){
      # OPTIMIZED: Use matrixStats::colMedians() for 10-20x speedup
      if(requireNamespace("matrixStats", quietly = TRUE)){
        filter.val <- matrixStats::colMedians(int.mat, na.rm=T);
      } else {
        filter.val <- apply(int.mat, 2, median, na.rm=T);
      }
      nm <- "median";
    }else{ # iqr
      filter.val <- apply(int.mat, 2, IQR, na.rm=T);
      nm <- "Interquartile range";
    }
    
    # get the rank of the filtered variables
    rk <- rank(-filter.val, ties.method = "first");

    remain.num <- ncol(int.mat)*(1-(filter.cutoff/100));
    remain <- rk <= remain.num;
    msg <- paste(msg, "Feature filtering based on", nm);

    if(!privilidged){
        max.allow <- .get.max.allow(anal.type);  
        if(sum(remain) > max.allow){
            remain <- rk <= max.allow;
            msg <- paste(msg, paste("Further reduced to", max.allow, "features based on", nm));   
        }
    }
    # save a copy for user 
    fast.write.csv(cbind(filter=filter.val, t(int.mat)), file=paste0("data_prefilter_", filter, ".csv"));

    #print(msg);
    return(list(data=int.mat[, remain], msg=msg));
}
 
